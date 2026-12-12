//! The card: finding graphics cards, loading OpenCL when the program runs, buffers, running kernels.
//!
//! OpenCL comes through `opencl3` with its `dynamic` feature: nothing links against the OpenCL library when
//! `kt` is built, and the library (`OpenCL.dll` on Windows, `libOpenCL.so.1` on Linux, or a path in
//! `OPENCL_DYLIB_PATH`) is loaded the first time a card is asked for. Without it, or with a driver but no
//! graphics card, [`devices`] is an empty list and [`Card::open`] an error that says so.
//!
//! Test hook: the environment variable `KT_GPU_OPENCL_LIBRARY` names a library that must load before OpenCL
//! is asked anything. A name that does not exist makes the program behave as on a PC with no OpenCL library
//! (so a run of the whole test suite can show that nothing fails for want of one).

use crate::arith::{fits, fits_signed, layout, local_memory_need, Arith, J2, K_BITS, LB, NK, PRIMES};
use crate::model::kdigits;
use opencl3::command_queue::CommandQueue;
use opencl3::context::Context;
use opencl3::device::{get_all_devices, Device, CL_DEVICE_TYPE_GPU};
use opencl3::event::Event;
use opencl3::kernel::Kernel;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_mem, cl_uint, CL_BLOCKING};
use std::cell::Cell;
use std::collections::HashMap;
use std::ffi::{OsStr, OsString};
use std::ptr;

/// What `kt` says when it finds no card.
pub const NO_CARD: &str = "no graphics card found (no OpenCL library, or no graphics card behind it)";

/// A graphics card as its driver names it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CardInfo {
    pub name: String,
    pub vendor: String,
    pub memory_bytes: u64,
}

/// The test hook's library name, if set.
fn hook() -> Option<OsString> {
    std::env::var_os("KT_GPU_OPENCL_LIBRARY")
}

/// The graphics cards of every OpenCL platform, in the drivers' order, with their ids. Empty when the library
/// named by `lib` (the hook) does not load, when OpenCL itself does not load, or when it finds no card.
fn found(lib: Option<&OsStr>) -> Vec<(Device, CardInfo)> {
    if let Some(name) = lib {
        if dlopen2::raw::Library::open(name).is_err() {
            return Vec::new();
        }
    }
    let Ok(ids) = get_all_devices(CL_DEVICE_TYPE_GPU) else {
        return Vec::new();
    };
    ids.into_iter()
        .map(Device::new)
        .map(|d| {
            let info = CardInfo {
                name: d.name().unwrap_or_default().trim().to_string(),
                vendor: d.vendor().unwrap_or_default().trim().to_string(),
                memory_bytes: d.global_mem_size().unwrap_or(0),
            };
            (d, info)
        })
        .collect()
}

fn devices_from(lib: Option<&OsStr>) -> Vec<CardInfo> {
    found(lib).into_iter().map(|(_, i)| i).collect()
}

/// The graphics cards found, in the drivers' order (the index [`Card::open`] takes). Empty without an OpenCL
/// library or without a card; never panics.
pub fn devices() -> Vec<CardInfo> {
    devices_from(hook().as_deref())
}

/// An OpenCL error as text, with what was being done.
pub(crate) fn cl_err<E: std::fmt::Display>(what: &str) -> impl Fn(E) -> String + '_ {
    move |e| format!("graphics card: {what} failed: {e}")
}

/// One graphics card, opened: its context and command queue, and after [`Card::load`] the kernels and
/// buffers of one arithmetic and batch.
pub struct Card {
    info: CardInfo,
    device: Device,
    set: Option<Setup>,
    /// The base family's chain ([`Card::load_base`]).
    bset: Option<BaseSetup>,
    queue: CommandQueue,
    ctx: Context,
    /// The programs built so far, by their whole build options (the arithmetic, the batch size and m's layout).
    programs: HashMap<String, Program>,
    /// Programs built from the kernels' source (test-visible count).
    compiles: u64,
    reads: Cell<Reads>,
    /// Calls that reach the driver (test-visible count).
    calls: Cell<u64>,
}

/// The blocking reads since the last [`Card::load`]: all of them, and those after which more kernels ran (the card
/// waited for each of those in the middle of its work).
#[derive(Clone, Copy, Debug, Default)]
struct Reads {
    total: u64,
    mid: u64,
    /// Reads since the last kernel, and whether a kernel has run since the load.
    pending: u64,
    started: bool,
}

/// What `kt` says for card number `index` when `found` cards were found.
pub fn no_such_card(index: usize, found: usize) -> String {
    format!("no graphics card number {index}: {found} found (numbers start at 0)")
}

fn open_from(lib: Option<&OsStr>, index: usize) -> Result<Card, String> {
    let mut list = found(lib);
    if list.is_empty() && index == 0 {
        return Err(NO_CARD.to_string());
    }
    if index >= list.len() {
        return Err(no_such_card(index, list.len()));
    }
    let (dev, info) = list.swap_remove(index);
    let ctx = Context::from_device(&dev).map_err(cl_err("making a context"))?;
    let queue = CommandQueue::create_default_with_properties(&ctx, 0, 0).map_err(cl_err("making a queue"))?;
    Ok(Card { info, device: dev, set: None, bset: None, queue, ctx, programs: HashMap::new(), compiles: 0, reads: Cell::new(Reads::default()), calls: Cell::new(0) })
}

/// A point in the card's queue ([`Card::mark`]).
pub struct Mark(Event);

impl Mark {
    /// Returns once the card has done the work queued before the mark.
    pub fn wait(&self) -> Result<(), String> {
        self.0.wait().map_err(cl_err("waiting for the card"))
    }
}

/// The digit buffers of a batch: the chain (X, which the squarings and products work on), the running product
/// of the check (D), the product kept for the check (Kept), the start value (Start) and a spare (Prev, where the
/// batch test keeps d_(t-1) until the read-back at the end). Each holds the digits of every number of the batch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Slot {
    X,
    D,
    Kept,
    Start,
    Prev,
}

impl Slot {
    fn index(self) -> usize {
        self as usize
    }
}

/// Digit buffers besides the five slots: the product's second factor, and where X waits while another slot
/// is worked on.
const BY: usize = 5;
const SAVE: usize = 6;
/// Digit buffers in all.
const DIGIT_BUFS: usize = 7;

/// The generator of each prime's multiplicative group.
const GEN: [u64; 3] = [3, 31, 29];

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

/// 1/p mod 2^32 (p odd).
fn inv32(p: u32) -> u32 {
    let mut x = p;
    for _ in 0..5 {
        x = x.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(x)));
    }
    x
}

/// Montgomery form x·2^32 mod p.
fn to_mont(x: u64, p: u64) -> u32 {
    (((x % p) << 32) % p) as u32
}

/// The twiddle tables (forward, inverse) of the first `primes` primes in Montgomery form, `len` words per prime:
/// entry h + i holds w_(2h)^i for h a power of two below `len`.
fn twiddles(len: usize, primes: u32) -> (Vec<u32>, Vec<u32>) {
    let npr = primes as usize;
    let mut twf = vec![0u32; npr * len];
    let mut twi = vec![0u32; npr * len];
    for (pr, &p) in PRIMES[..npr].iter().enumerate() {
        let mut h = 1usize;
        while h < len {
            let w = powmod(GEN[pr], (p - 1) / (2 * h as u64), p);
            debug_assert_eq!(powmod(w, h as u64, p), p - 1, "not a primitive root");
            let wi = powmod(w, p - 2, p);
            let (mut x, mut xi) = (1u64, 1u64);
            for i in 0..h {
                twf[pr * len + h + i] = to_mont(x, p);
                twi[pr * len + h + i] = to_mont(xi, p);
                x = x * w % p;
                xi = xi * wi % p;
            }
            h *= 2;
        }
    }
    (twf, twi)
}

/// A kernel with its global size and its work-group size (None: the driver chooses).
type Kn = (Kernel, usize, Option<usize>);

/// The kernels and buffers of one arithmetic and batch.
struct Setup {
    a: Arith,
    b: usize,
    /// Digits in use per number (the rest of each lane is zero).
    n: usize,
    /// X, D, Kept, Start, Prev, the product's second factor, the place X waits in.
    digits: Vec<Buffer<cl_uint>>,
    /// The squarings: `first` once before a run, then `body` for every squaring but the last, `last` for it.
    first: Vec<Kn>,
    body: Vec<Kn>,
    last: Vec<Kn>,
    /// X ← X·(second factor)·R⁻¹.
    product: Vec<Kn>,
    /// Kept alive while the kernels hold them.
    _bufs: Vec<Buffer<cl_uint>>,
}

/// What the base family's chain keeps on the card (`kernels.cl`, BASE): the digits of every number (D = len/2 signed
/// digits base b each), the bits of the exponent for the steps of one call, the numbers' flags, the transform's
/// kernels of one square and the kernel `bstep`.
struct BaseSetup {
    batch: usize,
    half: usize,
    bw: usize,
    digits: Buffer<cl_uint>,
    bits: Buffer<cl_uint>,
    flags: Buffer<cl_uint>,
    square: Vec<Kn>,
    bstep: Kn,
    _bufs: Vec<Buffer<cl_uint>>,
}

/// The card memory of the base family's chain for a batch of `b` numbers at length `len` with `primes` primes and
/// `bw` words of exponent bits per number, in bytes; an error naming the batch when the card's memory is too small.
pub fn base_memory_check(len: usize, primes: u32, b: usize, bw: usize, memory_bytes: u64) -> Result<u64, String> {
    let npr = primes as usize;
    let words = b * len / 2 + 2 * npr * b * len + 2 * npr * len + b * bw + 5 * b;
    let need = 4 * words as u64;
    if need > memory_bytes {
        return Err(format!(
            "graphics card: a batch of {b} numbers at length {len} needs {} MB of card memory; the card has {} MB",
            need >> 20,
            memory_bytes >> 20
        ));
    }
    Ok(need)
}

/// The card memory a batch of `b` numbers in the arithmetic `a` needs (the digit buffers, two transform buffers of
/// one array per prime, t, the twiddles and K'), in bytes; an error naming the batch and the memory when the
/// card's `memory_bytes` are too few. Needs no call to the card, so a batch can be refused before the processor's
/// work for it.
pub fn memory_check(a: &Arith, b: usize, memory_bytes: u64) -> Result<u64, String> {
    let (len, half, npr) = (a.len, a.len / 2, a.primes as usize);
    let words = DIGIT_BUFS * b * half + 2 * npr * b * len + if a.outer.is_empty() { 0 } else { b * len } + 2 * npr * len + b * NK;
    let need = 4 * words as u64;
    if need > memory_bytes {
        return Err(format!(
            "graphics card: a batch of {b} numbers at length {len} needs {} MB of card memory; the card has {} MB",
            need >> 20,
            memory_bytes >> 20
        ));
    }
    Ok(need)
}

/// The largest single buffer a batch of `b` numbers in the arithmetic `a` makes, in bytes: a transform buffer, one
/// array of the length per prime and number. OpenCL caps one buffer at the card's largest allocation
/// (CL_DEVICE_MAX_MEM_ALLOC_SIZE, often a quarter of its memory), which can refuse a batch that its memory holds.
pub fn largest_buffer(a: &Arith, b: usize) -> u64 {
    4 * (a.primes as u64) * (b as u64) * (a.len as u64)
}

/// Programs kept at most (a few sizes' worth: up to three per size, for two members at the four lane counts of a
/// base hunt's part batches, `base::PART_LANES` and the batch); more, and those kept are dropped before the next are
/// built.
pub(crate) const PROGRAMS_KEPT: usize = 24;

const SRC: &str = include_str!("kernels.cl");

/// Two different buffers of a list, the first to read, the second to write.
fn two<T>(v: &mut [T], from: usize, to: usize) -> (&T, &mut T) {
    assert_ne!(from, to);
    if from < to {
        let (lo, hi) = v.split_at_mut(to);
        (&lo[from], &mut hi[0])
    } else {
        let (lo, hi) = v.split_at_mut(from);
        (&hi[0], &mut lo[to])
    }
}

impl Card {
    /// Opens card number `index` of [`devices`]. An error that says so when there is no card or no such number.
    pub fn open(index: usize) -> Result<Card, String> {
        open_from(hook().as_deref(), index)
    }

    /// The card's name, maker and memory.
    pub fn info(&self) -> &CardInfo {
        &self.info
    }

    /// The card's largest single buffer, in bytes (CL_DEVICE_MAX_MEM_ALLOC_SIZE; 0 when the driver does not say).
    pub fn max_alloc(&self) -> u64 {
        self.device.max_mem_alloc_size().unwrap_or(0)
    }

    /// The card's local memory per work group, in bytes (0 when the driver does not say).
    pub fn local_memory(&self) -> u64 {
        self.device.local_mem_size().unwrap_or(0)
    }

    fn setup(&self) -> Result<&Setup, String> {
        self.set.as_ref().ok_or_else(|| "graphics card: no batch loaded".to_string())
    }

    /// Builds the kernels for the arithmetic `a` (or takes them from an earlier load with the same build options:
    /// the arithmetic, the batch size and m's layout) and sets up a batch of the numbers K·2^m − 1, K in `ks` (one
    /// number per K). The digit slots hold nothing defined until written. Replaces an earlier batch.
    pub fn load(&mut self, a: &Arith, ks: &[u64], m: u32) -> Result<(), String> {
        self.load_signed(a, ks, m, false)
    }

    /// [`Card::load`] for the numbers K·2^m − 1, or with `plus` for K·2^m + 1: the same kernels built with the
    /// option PLUS, which changes the fold alone (see `kernels.cl`). Without `plus` the build options, and so the
    /// programs, are those of [`Card::load`].
    pub fn load_signed(&mut self, a: &Arith, ks: &[u64], m: u32, plus: bool) -> Result<(), String> {
        self.called();
        self.set = None;
        self.bset = None;
        self.reads.set(Reads::default());
        let b = ks.len();
        if b == 0 {
            return Err("graphics card: an empty batch".into());
        }
        if let Some(&k) = ks.iter().find(|&&k| k & 1 == 0 || k >> K_BITS != 0) {
            return Err(format!("graphics card: K = {k} is not odd and below 2^{K_BITS}"));
        }
        let len = a.len;
        let len_log = len.trailing_zeros();
        if !len.is_power_of_two() || !fits(a.primes, a.d, len, m) {
            return Err(format!("graphics card: m = {m} does not fit length {len} at {} bits per digit with {} primes", a.d, a.primes));
        }
        if !fits_signed(a.primes, a.d, len, m, plus) {
            return Err(format!(
                "graphics card: K*2^m+1 at m = {m} does not fit length {len} at {} bits per digit with {} primes",
                a.d, a.primes
            ));
        }
        let lfirst = a.outer.is_empty();
        if a.outer.len() > 2 || a.outer.contains(&0) || a.outer.iter().sum::<u32>() + a.local != len_log || (lfirst && a.local != len_log) {
            return Err(format!("graphics card: passes {:?} and {} local stages do not make length {len}", a.outer, a.local));
        }
        let j = a.join();
        let half = len / 2;
        let need = memory_check(a, b, self.info.memory_bytes)?;
        let max_alloc = self.device.max_mem_alloc_size().map_err(cl_err("asking the largest allocation"))?;
        if largest_buffer(a, b) > max_alloc {
            return Err(format!(
                "graphics card: a batch of {b} numbers at length {len} needs one buffer of {} MB; the card's largest \
                 allocation is {} MB (a smaller batch fits)",
                largest_buffer(a, b) >> 20,
                max_alloc >> 20
            ));
        }
        let max_wg = self.device.max_work_group_size().map_err(cl_err("asking the work-group size"))?;
        let lmem = self.device.local_mem_size().map_err(cl_err("asking the local memory"))?;
        let lneed = local_memory_need(a);
        if a.lwg > max_wg || (!lfirst && j.jlwg > max_wg) || lneed > lmem {
            return Err(format!(
                "graphics card: the kernels need {} threads per group and {lneed} bytes of local memory; the card has {max_wg} and {lmem}",
                if lfirst { a.lwg } else { a.lwg.max(j.jlwg) }
            ));
        }
        // The outermost pass (in the joined kernels) and the middle one, if there are two.
        let r = a.outer.first().copied().unwrap_or(0);
        let mid = a.outer.get(1).copied();
        if !lfirst && (!(len >> r).is_multiple_of(j.jw) || !j.jw.is_multiple_of(j.jlb) || !j.jw.is_multiple_of(j.jtj)) {
            return Err(format!("graphics card: the joined kernels' settings {j:?} do not fit length {len}"));
        }

        let ctx = &self.ctx;
        let queue = &self.queue;
        let l = layout(a.d, m);
        let (p1, p2, p3) = (PRIMES[0], PRIMES[1], PRIMES[2]);
        let leninv = |p: u64| powmod(len as u64, p - 2, p);
        // 1/len·2^64 mod p, so that mm(mm(x, y), sc) = x·y/len in Montgomery form.
        let sc = |p: u64| to_mont(to_mont(leninv(p), p) as u64, p);
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        let mut base = format!(
            "-DP1={p1}u -DP2={p2}u -DNK={NK} -DJ2={J2} -DLEN_LOG={len_log} -DB={b} -DD={} -DQ0={} -DLB={LB} \
             -DP1INV={}u -DP2INV={}u -DSC1={}u -DSC2={}u -DG12={g12}u",
            a.d,
            l.q0,
            inv32(p1 as u32),
            inv32(p2 as u32),
            sc(p1),
            sc(p2)
        );
        // The third prime: P1 mod P3 and 1/(P1·P2) mod P3 in Montgomery form for the rebuild (Garner's third step).
        if a.primes == 3 {
            let c13 = to_mont(p1 % p3, p3);
            let g3 = to_mont(powmod(p1 % p3 * (p2 % p3) % p3, p3 - 2, p3), p3);
            base += &format!(" -DP3={p3}u -DP3INV={}u -DSC3={}u -DC13={c13}u -DG3={g3}u", inv32(p3 as u32), sc(p3));
        }
        if plus {
            base += " -DPLUS";
        }
        let npr = a.primes as usize;
        // The programs, each by its whole build options: built once, then taken from those kept.
        let local = format!("-DLOGM={s} -DLS={s} -DLWG={}{}", a.lwg, if lfirst { " -DLFIRST" } else { "" }, s = a.local);
        // Three primes have no whole squaring in one kernel (`lnum` holds every prime of a number in one group).
        let lnum = lfirst && a.primes == 2;
        let mut opts: Vec<String> = if lnum {
            vec![format!("{base} {local}"), format!("{base} {local} -DLNUM")]
        } else if lfirst {
            vec![format!("{base} {local}")]
        } else {
            vec![
                format!("{base} {local}"),
                format!("{base} -DLOGR={r}"),
                format!("{base} -DJOIN -DJW={} -DJLB={} -DJLWG={} -DJTJ={} -DLOGR={r}", j.jw, j.jlb, j.jlwg, j.jtj),
            ]
        };
        // The middle pass's program (the outermost pass's when both have the same stages).
        if let Some(r2) = mid {
            opts.push(format!("{base} -DLOGR={r2}"));
        }
        if self.programs.len() + opts.len() > PROGRAMS_KEPT {
            self.programs.clear();
        }
        for o in &opts {
            if !self.programs.contains_key(o) {
                let p = Program::create_and_build_from_source(ctx, SRC, o)
                    .map_err(|log| format!("graphics card: building the kernels failed:\n{log}"))?;
                self.compiles += 1;
                self.programs.insert(o.clone(), p);
            }
        }
        let progs = &self.programs;
        let main = &progs[&opts[0]];

        let mk = |count: usize| -> Result<Buffer<cl_uint>, String> {
            unsafe { Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, count, ptr::null_mut()) }.map_err(|e| {
                format!(
                    "graphics card: making a buffer of {} MB for a batch of {b} numbers at length {len} ({} MB in all) failed: {e}",
                    (4 * count as u64) >> 20,
                    need >> 20
                )
            })
        };
        let digits = (0..DIGIT_BUFS).map(|_| mk(b * half)).collect::<Result<Vec<_>, _>>()?;
        let abuf = mk(npr * b * len)?;
        let b2 = mk(npr * b * len)?;
        let tb = mk(if lfirst { 1 } else { b * len })?;
        let mut kdb = mk(b * NK)?;
        let (twf, twi) = twiddles(len, a.primes);
        let mut twfb = mk(twf.len())?;
        let mut twib = mk(twi.len())?;
        let kd: Vec<u32> = ks.iter().flat_map(|&k| kdigits(a, k, m)).collect();
        unsafe {
            queue.enqueue_write_buffer(&mut kdb, CL_BLOCKING, 0, &kd, &[]).map_err(cl_err("writing K'"))?;
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).map_err(cl_err("writing twiddles"))?;
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).map_err(cl_err("writing twiddles"))?;
        }
        let (zd, zb) = (digits[Slot::X.index()].get(), digits[BY].get());
        let (am, b2m, tbm, kdm, tfm, tim) = (abuf.get(), b2.get(), tb.get(), kdb.get(), twfb.get(), twib.get());

        // A kernel with its arguments (buffers and numbers, in order).
        enum Arg {
            Mem(cl_mem),
            U(cl_uint),
        }
        let kern = |prog: &Program, name: &str, args: &[Arg], gws: usize, lws: Option<usize>| -> Result<Kn, String> {
            let k = Kernel::create(prog, name).map_err(cl_err("making a kernel"))?;
            for (i, arg) in args.iter().enumerate() {
                unsafe {
                    match arg {
                        Arg::Mem(m) => k.set_arg(i as cl_uint, m),
                        Arg::U(u) => k.set_arg(i as cl_uint, u),
                    }
                }
                .map_err(cl_err("setting a kernel argument"))?;
            }
            // Kernels without a work-group size of their own take the tuned one where it divides.
            let lws = lws.or(Some(j.lws).filter(|l| gws.is_multiple_of(*l)));
            Ok((k, gws, lws))
        };
        use Arg::{Mem, U};
        let gloc = npr * b * (len >> a.local) * a.lwg;
        let gfold = b * half / LB;

        let (first, body, last, product) = if lfirst && !lnum {
            // Three primes without an outer pass: the local kernel reads the digits, one prime per group, then the
            // rebuild, carries and fold.
            let square = || -> Result<Vec<Kn>, String> {
                Ok(vec![
                    kern(main, "lsq", &[Mem(am), Mem(tfm), Mem(tim), Mem(zd)], gloc, Some(a.lwg))?,
                    kern(main, "foldtop", &[Mem(am), Mem(kdm), Mem(zd)], gfold, None)?,
                ])
            };
            let product = vec![
                kern(main, "lmul", &[Mem(am), Mem(b2m), Mem(tfm), Mem(tim), Mem(zd), Mem(zb)], gloc, Some(a.lwg))?,
                kern(main, "foldtop", &[Mem(am), Mem(kdm), Mem(zd)], gfold, None)?,
            ];
            (vec![], square()?, square()?, product)
        } else if lfirst {
            let pnum = &progs[&opts[1]];
            let lnum = || kern(pnum, "lnum", &[Mem(tfm), Mem(tim), Mem(zd), Mem(kdm)], b * a.lwg, Some(a.lwg));
            let product = vec![
                kern(main, "lmul", &[Mem(am), Mem(b2m), Mem(tfm), Mem(tim), Mem(zd), Mem(zb)], gloc, Some(a.lwg))?,
                kern(main, "foldtop", &[Mem(am), Mem(kdm), Mem(zd)], gfold, None)?,
            ];
            (vec![], vec![lnum()?], vec![lnum()?], product)
        } else {
            let (outer, jprog) = (&progs[&opts[1]], &progs[&opts[2]]);
            let gouter = npr * b * (len >> r);
            let jgroups = b * ((len >> r) / j.jw);
            let lsq = || kern(main, "lsq", &[Mem(am), Mem(tfm), Mem(tim), Mem(zd)], gloc, Some(a.lwg));
            let invr = || kern(jprog, "invr", &[Mem(am), Mem(tim), Mem(tbm)], jgroups * j.jlwg, Some(j.jlwg));
            // The middle pass, if any, at the level just above the local stages: forward in place on a buffer, and
            // inverse in place on the transform buffer. Empty lists with one outer pass.
            let midf = |buf: cl_mem| -> Result<Vec<Kn>, String> {
                mid.map(|r2| kern(&progs[&opts[3]], "fwd", &[Mem(buf), Mem(tfm), U(a.local)], npr * b * (len >> r2), None))
                    .into_iter()
                    .collect()
            };
            let midi = || -> Result<Vec<Kn>, String> {
                mid.map(|r2| kern(&progs[&opts[3]], "inv", &[Mem(am), Mem(tim), U(a.local)], npr * b * (len >> r2), None))
                    .into_iter()
                    .collect()
            };
            // The kernel lists, joined in order.
            let cat = |parts: Vec<Vec<Kn>>| -> Vec<Kn> { parts.into_iter().flatten().collect() };
            let first = cat(vec![vec![kern(outer, "fwd0", &[Mem(zd), Mem(am), Mem(tfm)], gouter, None)?], midf(am)?]);
            let body = cat(vec![
                vec![lsq()?],
                midi()?,
                vec![
                    invr()?,
                    kern(jprog, "foldtfwd", &[Mem(tbm), Mem(kdm), Mem(tfm), Mem(am)], jgroups * j.jlwg, Some(j.jlwg))?,
                ],
                midf(am)?,
            ]);
            let last =
                cat(vec![vec![lsq()?], midi()?, vec![invr()?, kern(jprog, "foldt", &[Mem(tbm), Mem(kdm), Mem(zd)], gfold, None)?]]);
            let product = cat(vec![
                vec![
                    kern(outer, "fwd0", &[Mem(zd), Mem(am), Mem(tfm)], gouter, None)?,
                    kern(outer, "fwd0", &[Mem(zb), Mem(b2m), Mem(tfm)], gouter, None)?,
                ],
                midf(am)?,
                midf(b2m)?,
                vec![kern(main, "lmul", &[Mem(am), Mem(b2m), Mem(tfm), Mem(tim), Mem(zd), Mem(zb)], gloc, Some(a.lwg))?],
                midi()?,
                vec![
                    kern(outer, "inv", &[Mem(am), Mem(tim), U(len_log - r)], gouter, None)?,
                    kern(main, "foldtop", &[Mem(am), Mem(kdm), Mem(zd)], gfold, None)?,
                ],
            ]);
            (first, body, last, product)
        };
        self.set = Some(Setup {
            a: a.clone(),
            b,
            n: l.n,
            digits,
            first,
            body,
            last,
            product,
            _bufs: vec![abuf, b2, tb, kdb, twfb, twib],
        });
        Ok(())
    }

    /// Builds the kernels of the base family's chain (`kernels.cl` built with BASE = `base`: 1 for b^(2^n) + 1, 2 for
    /// Φ_(3·2^n)(b), 3 for b^(2^n) − b^(2^(n−1)) − 1) for the transform of the arithmetic `a` (two or three primes; its outer passes, local stages and work
    /// group; its digit size is not used) and a batch of `params.len()` numbers, each with its [b, K, ⌈b/2⌉, h]
    /// (`crate::base`), and `bw` words of exponent bits per number per call of [`Card::base_steps`]. Replaces an
    /// earlier batch of either chain.
    pub fn load_base(&mut self, a: &Arith, params: &[[u32; 4]], base: u32, bw: usize) -> Result<(), String> {
        self.called();
        self.set = None;
        self.bset = None;
        self.reads.set(Reads::default());
        let b = params.len();
        if b == 0 || bw == 0 {
            return Err("graphics card: an empty batch".into());
        }
        if !(1..=3).contains(&base) || !(2..=3).contains(&a.primes) {
            return Err("graphics card: the base family's chain takes b^(2^n)+1 and the two cyclotomic members, with two or three primes".into());
        }
        let npr = a.primes as usize;
        let len = a.len;
        let len_log = len.trailing_zeros();
        let lfirst = a.outer.is_empty();
        if !len.is_power_of_two()
            || len < 1 << 12
            || a.outer.len() > 2
            || a.outer.contains(&0)
            || a.outer.iter().sum::<u32>() + a.local != len_log
            || (lfirst && a.local != len_log)
        {
            return Err(format!("graphics card: passes {:?} and {} local stages do not make length {len}", a.outer, a.local));
        }
        let half = len / 2;
        let need = base_memory_check(len, a.primes, b, bw, self.info.memory_bytes)?;
        let max_alloc = self.device.max_mem_alloc_size().map_err(cl_err("asking the largest allocation"))?;
        if 4 * npr as u64 * (b as u64) * (len as u64) > max_alloc {
            return Err(format!(
                "graphics card: a batch of {b} numbers at length {len} needs one buffer of {} MB; the card's largest \
                 allocation is {} MB (a smaller batch fits)",
                (4 * npr as u64 * (b as u64) * (len as u64)) >> 20,
                max_alloc >> 20
            ));
        }
        let max_wg = self.device.max_work_group_size().map_err(cl_err("asking the work-group size"))?;
        let lmem = self.device.local_mem_size().map_err(cl_err("asking the local memory"))?;
        let lneed = 4 * ((1u64 << a.local) + ((1u64 << a.local) >> 5));
        if a.lwg > max_wg || lneed > lmem {
            return Err(format!(
                "graphics card: the kernels need {} threads per group and {lneed} bytes of local memory; the card has {max_wg} and {lmem}",
                a.lwg
            ));
        }
        let r = a.outer.first().copied().unwrap_or(0);
        let mid = a.outer.get(1).copied();
        let ctx = &self.ctx;
        let queue = &self.queue;
        let (p1, p2) = (PRIMES[0], PRIMES[1]);
        let leninv = |p: u64| powmod(len as u64, p - 2, p);
        let sc = |p: u64| to_mont(to_mont(leninv(p), p) as u64, p);
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        // The K·2^m numbers' options (NK, J2, D, Q0, LB) are needed by the source and not used by this chain.
        let mut opts_base = format!(
            "-DP1={p1}u -DP2={p2}u -DNK={NK} -DJ2={J2} -DLEN_LOG={len_log} -DB={b} -DD=21 -DQ0={} -DLB={LB} \
             -DP1INV={}u -DP2INV={}u -DSC1={}u -DSC2={}u -DG12={g12}u -DBASE={base}",
            half / 21,
            inv32(p1 as u32),
            inv32(p2 as u32),
            sc(p1),
            sc(p2)
        );
        // The third prime's options, as the K·2^m chain gives them (Garner's third step).
        if npr == 3 {
            let p3 = PRIMES[2];
            let c13 = to_mont(p1 % p3, p3);
            let g3 = to_mont(powmod(p1 % p3 * (p2 % p3) % p3, p3 - 2, p3), p3);
            opts_base += &format!(" -DP3={p3}u -DP3INV={}u -DSC3={}u -DC13={c13}u -DG3={g3}u", inv32(p3 as u32), sc(p3));
        }
        let local = format!("-DLOGM={s} -DLS={s} -DLWG={}{}", a.lwg, if lfirst { " -DLFIRST" } else { "" }, s = a.local);
        let mut opts = vec![format!("{opts_base} {local}")];
        if !lfirst {
            opts.push(format!("{opts_base} -DLOGR={r}"));
        }
        if let Some(r2) = mid {
            opts.push(format!("{opts_base} -DLOGR={r2}"));
        }
        if self.programs.len() + opts.len() > PROGRAMS_KEPT {
            self.programs.clear();
        }
        for o in &opts {
            if !self.programs.contains_key(o) {
                let p = Program::create_and_build_from_source(ctx, SRC, o)
                    .map_err(|log| format!("graphics card: building the kernels failed:\n{log}"))?;
                self.compiles += 1;
                self.programs.insert(o.clone(), p);
            }
        }
        let progs = &self.programs;
        let main = &progs[&opts[0]];
        let mk = |count: usize| -> Result<Buffer<cl_uint>, String> {
            unsafe { Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, count, ptr::null_mut()) }.map_err(|e| {
                format!(
                    "graphics card: making a buffer of {} MB for a batch of {b} numbers at length {len} ({} MB in all) failed: {e}",
                    (4 * count as u64) >> 20,
                    need >> 20
                )
            })
        };
        let digits = mk(b * half)?;
        let abuf = mk(npr * b * len)?;
        let bits = mk(b * bw)?;
        let mut flags = mk(b)?;
        let mut bpb = mk(4 * b)?;
        let (twf, twi) = twiddles(len, a.primes);
        let mut twfb = mk(twf.len())?;
        let mut twib = mk(twi.len())?;
        let bp: Vec<u32> = params.iter().flatten().copied().collect();
        unsafe {
            queue.enqueue_write_buffer(&mut bpb, CL_BLOCKING, 0, &bp, &[]).map_err(cl_err("writing b"))?;
            queue.enqueue_write_buffer(&mut flags, CL_BLOCKING, 0, &vec![0u32; b], &[]).map_err(cl_err("writing flags"))?;
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).map_err(cl_err("writing twiddles"))?;
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).map_err(cl_err("writing twiddles"))?;
        }
        let (zd, am, bm, fm, pm, tfm, tim) = (digits.get(), abuf.get(), bits.get(), flags.get(), bpb.get(), twfb.get(), twib.get());
        enum Arg {
            Mem(cl_mem),
            U(cl_uint),
        }
        let lws_default = 64usize;
        let kern = |prog: &Program, name: &str, args: &[Arg], gws: usize, lws: Option<usize>| -> Result<Kn, String> {
            let k = Kernel::create(prog, name).map_err(cl_err("making a kernel"))?;
            for (i, arg) in args.iter().enumerate() {
                unsafe {
                    match arg {
                        Arg::Mem(m) => k.set_arg(i as cl_uint, m),
                        Arg::U(u) => k.set_arg(i as cl_uint, u),
                    }
                }
                .map_err(cl_err("setting a kernel argument"))?;
            }
            let lws = lws.or(Some(lws_default).filter(|l| gws.is_multiple_of(*l)));
            Ok((k, gws, lws))
        };
        use Arg::{Mem, U};
        let gloc = npr * b * (len >> a.local) * a.lwg;
        let lsq = kern(main, "lsq", &[Mem(am), Mem(tfm), Mem(tim), Mem(zd)], gloc, Some(a.lwg))?;
        let square = if lfirst {
            vec![lsq]
        } else {
            let outer = &progs[&opts[1]];
            let gouter = npr * b * (len >> r);
            let mut v = vec![kern(outer, "fwd0", &[Mem(zd), Mem(am), Mem(tfm)], gouter, None)?];
            if let Some(r2) = mid {
                v.push(kern(&progs[&opts[2]], "fwd", &[Mem(am), Mem(tfm), U(a.local)], npr * b * (len >> r2), None)?);
            }
            v.push(lsq);
            if let Some(r2) = mid {
                v.push(kern(&progs[&opts[2]], "inv", &[Mem(am), Mem(tim), U(a.local)], npr * b * (len >> r2), None)?);
            }
            v.push(kern(outer, "inv", &[Mem(am), Mem(tim), U(len_log - r)], gouter, None)?);
            v
        };
        let bstep = kern(
            main,
            "bstep",
            &[Mem(am), Mem(zd), Mem(pm), Mem(bm), Mem(fm), U(bw as cl_uint), U(0)],
            b * (half / 16),
            None,
        )?;
        self.bset = Some(BaseSetup { batch: b, half, bw, digits, bits, flags, square, bstep, _bufs: vec![abuf, bpb, twfb, twib] });
        Ok(())
    }

    fn base_setup(&self) -> Result<&BaseSetup, String> {
        self.bset.as_ref().ok_or_else(|| "graphics card: no batch of the base family loaded".to_string())
    }

    /// Writes the digits of every number of the base family's batch (one lane of D signed digits per number).
    pub fn base_write(&mut self, lanes: &[Vec<i32>]) -> Result<(), String> {
        self.called();
        let set = self.bset.as_mut().ok_or("graphics card: no batch of the base family loaded")?;
        if lanes.len() != set.batch || lanes.iter().any(|z| z.len() != set.half) {
            return Err(format!("graphics card: {} lanes written to a batch of {} of {} digits", lanes.len(), set.batch, set.half));
        }
        let words: Vec<u32> = lanes.iter().flat_map(|z| z.iter().map(|&v| v as u32)).collect();
        unsafe { self.queue.enqueue_write_buffer(&mut set.digits, CL_BLOCKING, 0, &words, &[]) }
            .map(drop)
            .map_err(cl_err("writing digits"))
    }

    /// The digits of every number of the base family's batch (waits for the card).
    pub fn base_read(&self) -> Result<Vec<Vec<i32>>, String> {
        self.called();
        let set = self.base_setup()?;
        let mut words = vec![0u32; set.batch * set.half];
        unsafe { self.queue.enqueue_read_buffer(&set.digits, CL_BLOCKING, 0, &mut words, &[]) }
            .map_err(cl_err("reading digits"))?;
        Ok(words.chunks(set.half).map(|c| c.iter().map(|&v| v as i32).collect()).collect())
    }

    /// The numbers' flags since the last call (waits for the card), and clears them: nonzero where a bound of the
    /// chain was passed.
    pub fn base_flags(&mut self) -> Result<Vec<u32>, String> {
        self.called();
        let set = self.bset.as_mut().ok_or("graphics card: no batch of the base family loaded")?;
        let mut f = vec![0u32; set.batch];
        unsafe { self.queue.enqueue_read_buffer(&set.flags, CL_BLOCKING, 0, &mut f, &[]) }.map_err(cl_err("reading flags"))?;
        if f.iter().any(|&x| x != 0) {
            let zero = vec![0u32; set.batch];
            unsafe { self.queue.enqueue_write_buffer(&mut set.flags, CL_BLOCKING, 0, &zero, &[]) }
                .map_err(cl_err("writing flags"))?;
        }
        Ok(f)
    }

    /// `count` steps x ← x²·3^bit of every number of the base family's batch, step i (0 ≤ i < count ≤ 32·bw) with
    /// bit i of the number's `bw` words in `bits` (word w of number l at l·bw + w).
    pub fn base_steps(&mut self, bits: &[u32], count: u32) -> Result<(), String> {
        self.called();
        let set = self.bset.as_mut().ok_or("graphics card: no batch of the base family loaded")?;
        if bits.len() != set.batch * set.bw || count as usize > 32 * set.bw {
            return Err(format!("graphics card: {} words of bits for {count} steps of a batch of {} ({} words each)", bits.len(), set.batch, set.bw));
        }
        if count == 0 {
            return Ok(());
        }
        unsafe { self.queue.enqueue_write_buffer(&mut set.bits, CL_BLOCKING, 0, bits, &[]) }
            .map_err(cl_err("writing the exponent's bits"))?;
        let set = self.base_setup()?;
        for i in 0..count {
            for k in &set.square {
                self.run(k)?;
            }
            unsafe { set.bstep.0.set_arg(6, &i) }.map_err(cl_err("setting a kernel argument"))?;
            self.run(&set.bstep)?;
            if i % 64 == 63 {
                self.queue.flush().map_err(cl_err("flushing"))?;
            }
        }
        self.queue.flush().map_err(cl_err("flushing"))
    }

    /// Probe: seconds for `count` squarings of the loaded batch of the base family (its transform kernels alone),
    /// then for `count` runs of `bstep` alone (rebuild, reduction and carries), each waited for. Leaves the batch's
    /// digits meaningless; for timing only.
    #[doc(hidden)]
    pub fn base_parts_time(&mut self, count: u32) -> Result<(f64, f64), String> {
        let set = self.base_setup()?;
        self.queue.finish().map_err(cl_err("waiting"))?;
        let t = std::time::Instant::now();
        for _ in 0..count {
            for k in &set.square {
                self.run(k)?;
            }
        }
        self.queue.finish().map_err(cl_err("waiting"))?;
        let sq = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        for _ in 0..count {
            self.run(&set.bstep)?;
        }
        self.queue.finish().map_err(cl_err("waiting"))?;
        Ok((sq, t.elapsed().as_secs_f64()))
    }

    fn run(&self, k: &Kn) -> Result<(), String> {
        let mut r = self.reads.get();
        if r.started {
            r.mid += r.pending;
        }
        r.pending = 0;
        r.started = true;
        self.reads.set(r);
        let lws = k.2;
        unsafe {
            self.queue.enqueue_nd_range_kernel(
                k.0.get(),
                1,
                ptr::null(),
                &k.1,
                lws.as_ref().map_or(ptr::null(), |x| x as *const usize),
                &[],
            )
        }
        .map(drop)
        .map_err(cl_err("running a kernel"))
    }

    fn copy_index(&mut self, from: usize, to: usize) -> Result<(), String> {
        if from == to {
            return Ok(());
        }
        let set = self.set.as_mut().ok_or("graphics card: no batch loaded")?;
        let bytes = 4 * set.b * set.a.len / 2;
        let (src, dst) = two(&mut set.digits, from, to);
        unsafe { self.queue.enqueue_copy_buffer(src, dst, 0, 0, bytes, &[]) }.map(drop).map_err(cl_err("copying"))
    }

    /// Runs `f` on X with `slot` in its place (X itself waits in another buffer), or on X if `slot` is X.
    fn on_x(&mut self, slot: Slot, f: impl FnOnce(&mut Card) -> Result<(), String>) -> Result<(), String> {
        if slot == Slot::X {
            return f(self);
        }
        let (x, s) = (Slot::X.index(), slot.index());
        self.copy_index(x, SAVE)?;
        self.copy_index(s, x)?;
        f(self)?;
        self.copy_index(x, s)?;
        self.copy_index(SAVE, x)
    }

    /// Writes the digits of every number into a slot: one lane per number, each `a.len` digits of which only
    /// the first n (the digits a residue uses) may be nonzero; digits may be a little above 2^d.
    pub fn write(&mut self, slot: Slot, lanes: &[Vec<u32>]) -> Result<(), String> {
        self.called();
        let set = self.set.as_mut().ok_or("graphics card: no batch loaded")?;
        let (len, n) = (set.a.len, set.n);
        if lanes.len() != set.b {
            return Err(format!("graphics card: {} lanes written to a batch of {}", lanes.len(), set.b));
        }
        if let Some(i) = lanes.iter().position(|z| z.len() != len || z[n..].iter().any(|&v| v != 0)) {
            return Err(format!("graphics card: lane {i} is not {len} digits with zeros from digit {n} on"));
        }
        let words: Vec<u32> = lanes.iter().flat_map(|z| z[..len / 2].iter().copied()).collect();
        let buf = &mut set.digits[slot.index()];
        unsafe { self.queue.enqueue_write_buffer(buf, CL_BLOCKING, 0, &words, &[]) }
            .map(drop)
            .map_err(cl_err("writing digits"))
    }

    /// The digits of every number in a slot, one lane of `a.len` digits per number (waits for the card).
    pub fn read(&self, slot: Slot) -> Result<Vec<Vec<u32>>, String> {
        self.called();
        let set = self.setup()?;
        let mut r = self.reads.get();
        r.total += 1;
        r.pending += 1;
        self.reads.set(r);
        let (len, half) = (set.a.len, set.a.len / 2);
        let mut words = vec![0u32; set.b * half];
        unsafe { self.queue.enqueue_read_buffer(&set.digits[slot.index()], CL_BLOCKING, 0, &mut words, &[]) }
            .map_err(cl_err("reading digits"))?;
        Ok(words
            .chunks(half)
            .map(|c| {
                let mut z = c.to_vec();
                z.resize(len, 0);
                z
            })
            .collect())
    }

    /// `times` squarings z → z²·R⁻¹ mod N of every number in `slot`.
    pub fn square(&mut self, slot: Slot, times: u32) -> Result<(), String> {
        self.called();
        self.setup()?;
        if times == 0 {
            return Ok(());
        }
        self.on_x(slot, |card| {
            let set = card.setup()?;
            for k in &set.first {
                card.run(k)?;
            }
            for i in 0..times {
                for k in if i + 1 == times { &set.last } else { &set.body } {
                    card.run(k)?;
                }
                if i % 64 == 63 {
                    card.queue.flush().map_err(cl_err("flushing"))?;
                }
            }
            card.queue.flush().map_err(cl_err("flushing"))
        })
    }

    /// into ← into·by·R⁻¹ mod N for every number; `by` keeps its digits (it may be `into` itself).
    pub fn product(&mut self, into: Slot, by: Slot) -> Result<(), String> {
        self.called();
        self.copy_index(by.index(), BY)?;
        self.on_x(into, |card| {
            let set = card.setup()?;
            for k in &set.product {
                card.run(k)?;
            }
            card.queue.flush().map_err(cl_err("flushing"))
        })
    }

    /// to ← from.
    pub fn copy(&mut self, from: Slot, to: Slot) -> Result<(), String> {
        self.called();
        self.copy_index(from.index(), to.index())
    }

    /// A mark after the work queued so far, which the card goes on with ([`Mark::wait`] waits for it).
    pub fn mark(&self) -> Result<Mark, String> {
        self.called();
        let e = unsafe { self.queue.enqueue_marker_with_wait_list(&[]) }.map_err(cl_err("marking the queue"))?;
        self.queue.flush().map_err(cl_err("flushing"))?;
        Ok(Mark(e))
    }

    /// Test hook: the blocking reads since the last [`Card::load`], and how many of them were followed by more
    /// kernels (the card sat idle for each of those until the read was done).
    #[doc(hidden)]
    pub fn read_counts(&self) -> (u64, u64) {
        let r = self.reads.get();
        (r.total, r.mid)
    }

    fn called(&self) {
        self.calls.set(self.calls.get() + 1);
    }

    /// Test hook: the calls of this card's methods that reach the driver since it was opened.
    #[doc(hidden)]
    pub fn calls(&self) -> u64 {
        self.calls.get()
    }

    /// Test hook: the batch (numbers side by side) of the base family's chain now loaded, if any.
    #[doc(hidden)]
    pub fn base_batch(&self) -> Option<usize> {
        self.bset.as_ref().map(|s| s.batch)
    }

    /// Test hook: the programs built from the kernels' source since the card was opened.
    #[doc(hidden)]
    pub fn compiles(&self) -> u64 {
        self.compiles
    }

    /// Test hook: asks the driver for something it must refuse (a read past the end of a buffer), so that a real
    /// OpenCL error comes back through the same path as any other.
    #[doc(hidden)]
    pub fn provoke_error(&self) -> Result<(), String> {
        self.called();
        let set = self.setup()?;
        let mut word = [0u32; 1];
        let past = 4 * set.b * set.a.len;
        unsafe { self.queue.enqueue_read_buffer(&set.digits[Slot::X.index()], CL_BLOCKING, past, &mut word, &[]) }
            .map(drop)
            .map_err(cl_err("reading digits (test fault)"))
    }
}

// The general engine (`general.rs`) builds its own programs and buffers on this card's context and queue.
impl Card {
    pub(crate) fn general_parts(&self) -> (&Context, &CommandQueue, &Device) {
        (&self.ctx, &self.queue, &self.device)
    }
}

/// The twiddle tables of [`twiddles`], for the general engine.
pub(crate) fn general_twiddles(len: usize, primes: u32) -> (Vec<u32>, Vec<u32>) {
    twiddles(len, primes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn devices_never_panics() {
        let list = devices();
        for c in &list {
            assert!(!c.name.is_empty(), "a card has a name");
        }
        // The same through a library name that does not exist: an empty list, no panic.
        assert!(devices_from(Some(NO_SUCH_LIBRARY.as_ref())).is_empty());
        println!("{} graphics card(s) found", list.len());
    }

    #[test]
    fn open_without_card_says_so() {
        if devices().is_empty() {
            let e = Card::open(0).err().expect("no card: open is an error");
            assert!(e.contains("no graphics card"), "{e}");
        }
        // Without an OpenCL library (a name that does not exist), on any PC.
        let e = open_from(Some(NO_SUCH_LIBRARY.as_ref()), 0).err().expect("no library: open is an error");
        assert!(e.contains("no graphics card"), "{e}");
    }

    #[test]
    fn open_bad_index_says_so() {
        let n = devices().len();
        let e = Card::open(n).err().expect("an index past the list is an error");
        assert!(e.contains("no graphics card"), "{e}");
        if n > 0 {
            assert!(e.contains(&format!("number {n}")), "{e}");
            let c = Card::open(0).unwrap();
            assert_eq!(c.info(), &devices()[0]);
        }
    }

    const NO_SUCH_LIBRARY: &str = "kt-no-such-opencl-library";

    /// Every prime is c·2^k + 1 with k at least the longest length's log, and its generator is a non-residue,
    /// so the twiddles' roots have the order the transform needs at every length up to 2^MAX_LEN_LOG. The third
    /// prime is 51·2^25 + 1. Needs no card.
    #[test]
    fn primes_have_the_roots() {
        use crate::arith::MAX_LEN_LOG;
        assert_eq!(PRIMES[2], 51 * (1 << 25) + 1);
        assert_eq!((PRIMES[2] - 1).trailing_zeros(), 25);
        for (pr, &p) in PRIMES.iter().enumerate() {
            assert!(rug::Integer::from(p).is_probably_prime(40) != rug::integer::IsPrime::No, "{p}");
            assert!((p - 1).trailing_zeros() >= MAX_LEN_LOG, "{p}");
            assert_eq!(powmod(GEN[pr], (p - 1) / 2, p), p - 1, "{p}: the generator is a non-residue");
            let w = powmod(GEN[pr], (p - 1) >> MAX_LEN_LOG, p);
            assert_eq!(powmod(w, 1 << (MAX_LEN_LOG - 1), p), p - 1, "{p}: a root of order 2^{MAX_LEN_LOG}");
        }
        // The tables of three primes: the third's root of order 2^24 among them, the first two as with two primes.
        // The first prime has no root of order 2^25: the table can go no longer with these primes.
        assert_eq!((PRIMES[0] - 1).trailing_zeros(), MAX_LEN_LOG);
        let len = 1 << MAX_LEN_LOG;
        let (f3, i3) = twiddles(len, 3);
        let (f2, i2) = twiddles(len, 2);
        assert_eq!((&f3[..2 * len], &i3[..2 * len]), (&f2[..], &i2[..]));
        let p = PRIMES[2];
        let half = len / 2;
        let w = powmod(GEN[2], (p - 1) / len as u64, p);
        assert_eq!(f3[2 * len + half + 1], to_mont(w, p));
    }

    /// The first card, or None after printing the skip line.
    fn card() -> Option<Card> {
        if devices().is_empty() {
            println!("skipped: no graphics card");
            return None;
        }
        Some(Card::open(0).expect("a card was found, so it opens"))
    }

    fn arith(m: u32) -> Arith {
        crate::arith::arith_for(&kt_core::family::Form { k: rug::Integer::from(1099511627791u64), m }).unwrap()
    }

    /// T53's rows, at their batch and at its double (the batch trial's largest), fit a card of 12 GB with room to
    /// spare; a card too small for a batch is told so. Needs no card.
    #[test]
    fn memory_check_takes_the_large_rows() {
        let gb12 = 12u64 << 30;
        for m in [666_674u32, 1_290_007, 1_660_927] {
            let a = arith(m);
            for b in [a.batch, 2 * a.batch] {
                let need = memory_check(&a, b, gb12).unwrap_or_else(|e| panic!("m = {m}, batch {b}: {e}"));
                assert!(need < gb12 / 16, "m = {m}, batch {b}: {} MB", need >> 20);
                let e = memory_check(&a, b, need - 1).unwrap_err();
                assert!(e.contains(&format!("batch of {b}")), "{e}");
            }
        }
    }

    /// A second batch of the same arithmetic does not build the kernels again; another size does.
    #[test]
    fn programs_built_once_per_arithmetic() {
        let Some(mut c) = card() else { return };
        let m = 33178;
        let a = arith(m);
        let ks: Vec<u64> = (0..8).map(|i| 1099511627791 + 2 * i).collect();
        let ks2: Vec<u64> = (0..8).map(|i| 1099511627791 + 1000 + 2 * i).collect();
        c.load(&a, &ks, m).unwrap();
        let first = c.compiles();
        assert!(first > 0);
        c.load(&a, &ks2, m).unwrap();
        assert_eq!(c.compiles(), first, "the same arithmetic with other K: nothing built again");
        let m2 = 166096;
        c.load(&arith(m2), &ks, m2).unwrap();
        assert!(c.compiles() > first, "another size builds its kernels");
        println!("{first} programs for the first load, {} after another size", c.compiles());
    }

    /// A buffer the driver refuses (larger than one allocation may be): the error names the batch and the
    /// megabytes asked for.
    #[test]
    fn buffer_error_names_batch_and_megabytes() {
        let Some(mut c) = card() else { return };
        let m = 33178;
        let a = arith(m);
        let max_alloc = c.device.max_mem_alloc_size().unwrap();
        // The product's buffer holds 2·B·len words: one more number than fits one allocation.
        let b = (max_alloc / (8 * a.len as u64)) as usize + 1;
        let ks: Vec<u64> = (0..b as u64).map(|i| 3 + 2 * i).collect();
        let e = c.load(&a, &ks, m).expect_err("a buffer above the largest allocation is refused");
        if e.contains("of card memory; the card has") {
            println!("skipped: this card's largest allocation is not below a quarter of its memory ({e})");
            return;
        }
        assert!(e.contains(&format!("batch of {b}")) && e.contains("MB"), "{e}");
        println!("{e}");
    }
}
