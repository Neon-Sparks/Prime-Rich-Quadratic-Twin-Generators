//! T45: timing trial of batched modular squarings of K·2^m − 1 on a graphics
//! card. Throwaway code, not part of `kt`; the test's text in `TESTS.md` says
//! what it is for and what counts.
//!
//! A residue z of N = K·2^m − 1 is kept as digits of D bits. With
//! s = Q0·D ≤ m, e = m − s and K' = K·2^e, N = K'·2^s − 1, so 2^(−s) ≡ K'.
//! One squaring on the card:
//!
//! 1. T = z², by an exact transform modulo two 31-bit primes, zero-padded;
//! 2. the fold: T = Lo + H·2^s → V = H + K'·Lo ≡ T·2^(−s);
//! 3. a second, short Montgomery step that removes the factor K' again:
//!    with j = J2 digits, mlow = V mod B^j,
//!    W = (V − mlow)/B^j + mlow·K'·B^(Q0−j) ≡ V·B^(−j), and W < 1.04·N.
//!
//! So the card computes z ← z²·R^(−1) mod N with R = B^(Q0+J2), which the
//! processor repeats with GMP for the check. Digits are allowed to stay a
//! little above 2^D ("every digit passes its carry on, twice"); every step
//! keeps the exact value, and nothing is ever negative on the −1 side.

use opencl3::command_queue::CommandQueue;
use opencl3::context::Context;
use opencl3::device::{get_all_devices, Device, CL_DEVICE_TYPE_GPU};
use opencl3::kernel::Kernel;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_uint, CL_BLOCKING};
use rug::integer::Order;
use rug::Integer;
use std::ptr;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::time::Instant;

mod chain;
mod three;

const SRC: &str = include_str!("kernels.cl");
const P: [u64; 2] = [2130706433, 2013265921];
const GEN: [u64; 2] = [3, 31];
const NK: usize = 4;
const J2: usize = 5;
const LB: usize = 16;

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

fn inv32(p: u32) -> u32 {
    let mut x = p;
    for _ in 0..5 {
        x = x.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(x)));
    }
    assert_eq!(x.wrapping_mul(p), 1);
    x
}

/// Montgomery form x·2^32 mod p.
fn to_mont(x: u64, p: u64) -> u32 {
    (((x % p) << 32) % p) as u32
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
}

#[derive(Clone, Debug)]
struct Params {
    m: u32,
    d: u32,
    len_log: u32,
    b: usize,
    q0: usize,
    e: u32,
    n: usize,
    nvp: usize,
    plan: Vec<u32>,
    logm: u32,
    /// Products by twiddle factors: false = Montgomery (the default), true = Shoup with
    /// values left in [0, 2p) inside the transforms (`--mul shoup`).
    shoup: bool,
    /// `--local S`: the inner S stages, the square and their inverse in one work-group
    /// in local memory (S = logm), with `lwg` threads per group.
    local: Option<u32>,
    lwg: usize,
    /// T51 switches. `split`: the square taken out of the local kernel into its own trip
    /// (the reverse of join (a), to measure what (a) is worth). `jr` (b1): rebuild and
    /// carries joined to the last inverse pass. `jf` (b2): the fold joined to the next
    /// forward pass. With no outer pass (10,000 digits) both are done by one work-group
    /// per number that holds both primes.
    split: bool,
    jr: bool,
    jf: bool,
    /// Columns per work-group, digits per fold item, threads, coefficients per rebuild item.
    jw: usize,
    jlb: usize,
    jlwg: usize,
    jtj: usize,
}

impl Params {
    fn new(m: u32, d: u32, len_log: u32, b: usize, plan: Vec<u32>, logm: u32) -> Self {
        let q0 = (m / d) as usize;
        let e = m - q0 as u32 * d;
        let n = q0 + NK + 1;
        let nvp = (q0 + 12).div_ceil(LB) * LB;
        let len = 1usize << len_log;
        assert!(2 * n + 2 <= len, "length too short: 2n+2 = {} > {}", 2 * n + 2, len);
        assert_eq!(plan.iter().sum::<u32>() + logm, len_log, "plan does not add up to the length");
        assert!(47 + d - 1 <= NK as u32 * d, "K' does not fit NK digits");
        assert!(J2 as u32 * d >= 47 + d - 1 + 5, "second step too short");
        // Rebuilt coefficients must stay below P1*P2.
        let zmax = (1u128 << d) + (1u128 << 12);
        assert!((n as u128) * zmax * zmax < (P[0] as u128) * (P[1] as u128));
        Params {
            m, d, len_log, b, q0, e, n, nvp, plan, logm, shoup: false, local: None, lwg: 256,
            split: false, jr: false, jf: false, jw: 64, jlb: 8, jlwg: 128, jtj: 4,
        }
    }
    fn len(&self) -> usize {
        1 << self.len_log
    }
    fn mask(&self) -> u64 {
        (1u64 << self.d) - 1
    }
    fn kdigits(&self, k: u64) -> [u32; NK] {
        assert!(k & 1 == 1 && k < (1u64 << 47));
        let kp = (k as u128) << self.e;
        assert!(kp >> (NK as u32 * self.d) == 0);
        let mut out = [0u32; NK];
        for (l, o) in out.iter_mut().enumerate() {
            *o = ((kp >> (l as u32 * self.d)) as u64 & self.mask()) as u32;
        }
        out
    }
    fn modulus(&self, k: u64) -> Integer {
        (Integer::from(k) << self.m) - 1u32
    }
    /// R^(-1) mod N for R = B^(Q0+J2).
    fn rinv(&self, n: &Integer) -> Integer {
        let r = Integer::from(1) << ((self.q0 + J2) as u32 * self.d);
        r.invert(n).expect("R is a power of two and N is odd")
    }
}

/// The value of a digit vector (digits may be above 2^d).
fn digits_to_int(z: &[u32], d: u32) -> Integer {
    let mask = (1u64 << d) - 1;
    let nbits = (z.len() + 4) * d as usize;
    let mut limbs = vec![0u64; nbits / 64 + 2];
    let mut carry = 0u64;
    let put = |i: usize, dig: u64, limbs: &mut Vec<u64>| {
        let bit = i * d as usize;
        let (w, s) = (bit / 64, bit % 64);
        limbs[w] |= dig << s;
        if s + d as usize > 64 {
            limbs[w + 1] |= dig >> (64 - s);
        }
    };
    for (i, &x) in z.iter().enumerate() {
        let t = x as u64 + carry;
        put(i, t & mask, &mut limbs);
        carry = t >> d;
    }
    let mut i = z.len();
    while carry > 0 {
        put(i, carry & mask, &mut limbs);
        carry >>= d;
        i += 1;
    }
    Integer::from_digits(&limbs, Order::Lsf)
}

/// Canonical digits of a value, zero-padded to `len`.
fn int_to_digits(x: &Integer, d: u32, len: usize) -> Vec<u32> {
    let limbs = x.to_digits::<u64>(Order::Lsf);
    let mask = (1u64 << d) - 1;
    let mut out = vec![0u32; len];
    let nd = (limbs.len() * 64).div_ceil(d as usize);
    assert!(nd <= len + 4);
    for (i, o) in out.iter_mut().enumerate().take(nd.min(len)) {
        let bit = i * d as usize;
        let (w, s) = (bit / 64, bit % 64);
        if w >= limbs.len() {
            break;
        }
        let mut v = limbs[w] >> s;
        if s + d as usize > 64 && w + 1 < limbs.len() {
            v |= limbs[w + 1] << (64 - s);
        }
        *o = (v & mask) as u32;
    }
    assert_eq!(&digits_to_int(&out, d), x, "value does not fit the digits");
    out
}

// ---------------------------------------------------------------------------
// The processor's model of what the kernels do, entry for entry.

fn model_conv(p: &Params, x: &[u32], y: &[u32]) -> Vec<u64> {
    let mut c = vec![0u64; p.len()];
    for i in 0..p.n + 2 {
        if x[i] == 0 {
            continue;
        }
        for j in 0..p.n + 2 {
            c[i + j] += x[i] as u64 * y[j] as u64;
        }
    }
    c
}

fn model_fold(p: &Params, kd: &[u32; NK], c: &[u64]) -> Vec<u64> {
    let (d, mask, len) = (p.d, p.mask(), p.len() as i64);
    let cg = |x: i64| if x < 0 || x >= len { 0 } else { c[x as usize] };
    let u = |x: i64| (cg(x) & mask) + (cg(x - 1) >> d);
    let t = |x: i64| (u(x) & mask) + (u(x - 1) >> d);
    let mut v = vec![0u64; p.nvp];
    for (j, vj) in v.iter_mut().enumerate() {
        let mut s = t((p.q0 + j) as i64);
        for (l, &k) in kd.iter().enumerate() {
            let x = j as i64 - l as i64;
            if x >= 0 && x < p.q0 as i64 {
                s += k as u64 * t(x);
            }
        }
        *vj = s;
    }
    v
}

fn model_top(p: &Params, kd: &[u32; NK], v: &[u64]) -> Vec<u32> {
    let (d, mask) = (p.d, p.mask());
    let mut cym = 0u64;
    let mut md = [0u64; J2];
    for q in 0..J2 {
        let t = v[q] + cym;
        md[q] = t & mask;
        cym = t >> d;
    }
    let cn = J2 + NK - 1;
    let mut conv = vec![0u64; cn];
    for q in 0..J2 {
        for l in 0..NK {
            conv[q + l] += md[q] * kd[l] as u64;
        }
    }
    let ca = (p.q0 - J2) as i64;
    let wget = |i: i64| -> u64 {
        if i < 0 || i + J2 as i64 >= p.nvp as i64 {
            return 0;
        }
        let mut w = v[(i + J2 as i64) as usize];
        if i == 0 {
            w += cym;
        }
        if i >= ca && i < ca + cn as i64 {
            w += conv[(i - ca) as usize];
        }
        w
    };
    let mut z = vec![0u32; p.len()];
    for (i, zi) in z.iter_mut().enumerate() {
        let i = i as i64;
        let u = (wget(i) & mask) + (wget(i - 1) >> d);
        let up = (wget(i - 1) & mask) + (wget(i - 2) >> d);
        *zi = ((u & mask) + (up >> d)) as u32;
    }
    z
}

fn model_step(p: &Params, kd: &[u32; NK], z: &[u32]) -> Vec<u32> {
    let c = model_conv(p, z, z);
    model_top(p, kd, &model_fold(p, kd, &c))
}

// ---------------------------------------------------------------------------
// The batch of numbers of a run.

struct Batch {
    ks: Vec<u64>,
    kd: Vec<u32>,
    z0: Vec<u32>, // b * len digits
}

/// Number 0: an ordinary K. Number 1: K just below 2^47. Number 2: K just
/// below 2^47 and the start value N − 2^s (every low digit at its largest
/// value). Number 3: start value N − 1. The rest: random K and start values.
fn make_batch(p: &Params, seed: u64) -> Batch {
    let mut rng = Rng(seed);
    let len = p.len();
    let mut ks = Vec::new();
    let mut kd = Vec::new();
    let mut z0 = vec![0u32; p.b * len];
    for nb in 0..p.b {
        let k = match nb {
            0 => 15898321815u64,
            1 => (1u64 << 47) - 1,
            2 => (1u64 << 47) - 3,
            _ => (rng.next() >> 17) | 1 | (1 << 40),
        };
        let n = p.modulus(k);
        let start = match nb {
            2 => Integer::from(&n - (Integer::from(1) << (p.q0 as u32 * p.d))),
            3 => Integer::from(&n - 1u32),
            _ => {
                let words: Vec<u64> = (0..(p.m as usize + 47) / 64 + 2).map(|_| rng.next()).collect();
                Integer::from_digits(&words, Order::Lsf) % &n
            }
        };
        z0[nb * len..(nb + 1) * len].copy_from_slice(&int_to_digits(&start, p.d, len));
        ks.push(k);
        kd.extend_from_slice(&p.kdigits(k));
    }
    Batch { ks, kd, z0 }
}

/// x ← x²·R^(-1) mod N, `steps` times, with GMP.
fn reference(p: &Params, k: u64, start: &Integer, steps: usize) -> Integer {
    let n = p.modulus(k);
    let rinv = p.rinv(&n);
    let mut x = start.clone();
    for _ in 0..steps {
        x.square_mut();
        x %= &n;
        x *= &rinv;
        x %= &n;
    }
    x
}

// ---------------------------------------------------------------------------
// The card.

/// A kernel, its global size, and a work-group size it must have (the local variant's
/// kernels), which then wins over --lws.
type Kn = (Kernel, usize, Option<usize>);

/// T51: a joined squaring. `first` runs once before a run of squarings; squaring i runs
/// body[i % body.len()], the last one last[...] if given (the ping-pong of b2 alone).
struct Joined {
    first: Vec<Kn>,
    body: Vec<Vec<Kn>>,
    last: Option<Vec<Vec<Kn>>>,
    what: String,
}

struct Card {
    queue: CommandQueue,
    zd: Buffer<cl_uint>,
    zb: Buffer<cl_uint>,
    a: Buffer<cl_uint>,
    _b2: Buffer<cl_uint>,
    _kd: Buffer<cl_uint>,
    _twf: Buffer<cl_uint>,
    _twi: Buffer<cl_uint>,
    fwd_a: Vec<Kn>,
    fwd_b: Vec<Kn>,
    inv_a: Vec<Kn>,
    mid: Kn,
    midmul: Kn,
    foldtop: Kn,
    /// Part of the memory diagnostic (mode `pass`): the second outer forward pass as it
    /// is, with loads and stores only, and with one constant twiddle.
    diag: Vec<Kn>,
    joined: Option<Joined>,
    _a2: Option<Buffer<cl_uint>>,
    _tb: Option<Buffer<cl_uint>>,
    info: String,
    lws: Option<usize>,
    name: String,
    _progs: Vec<Program>,
    _ctx: Context,
}

fn twiddles(len: usize) -> (Vec<u32>, Vec<u32>) {
    let mut twf = vec![0u32; 2 * len];
    let mut twi = vec![0u32; 2 * len];
    for pr in 0..2 {
        let p = P[pr];
        let mut h = 1usize;
        while h < len {
            let w = powmod(GEN[pr], (p - 1) / (2 * h as u64), p);
            assert_eq!(powmod(w, h as u64, p), p - 1, "not a primitive root");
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

/// The same tables for `--mul shoup`: pairs (w, w') per entry, w plain and below p,
/// w' = floor(w * 2^32 / p), so each table holds 2 * 2 * len words.
fn twiddles_shoup(len: usize) -> (Vec<u32>, Vec<u32>) {
    let mut twf = vec![0u32; 4 * len];
    let mut twi = vec![0u32; 4 * len];
    let pair = |t: &mut Vec<u32>, at: usize, x: u64, p: u64| {
        t[2 * at] = x as u32;
        t[2 * at + 1] = (((x as u128) << 32) / p as u128) as u32;
    };
    for pr in 0..2 {
        let p = P[pr];
        let mut h = 1usize;
        while h < len {
            let w = powmod(GEN[pr], (p - 1) / (2 * h as u64), p);
            assert_eq!(powmod(w, h as u64, p), p - 1, "not a primitive root");
            let wi = powmod(w, p - 2, p);
            let (mut x, mut xi) = (1u64, 1u64);
            for i in 0..h {
                pair(&mut twf, pr * len + h + i, x, p);
                pair(&mut twi, pr * len + h + i, xi, p);
                x = x * w % p;
                xi = xi * wi % p;
            }
            h *= 2;
        }
    }
    (twf, twi)
}

fn run(queue: &CommandQueue, k: &Kn, lws: Option<usize>) {
    let gws = k.1;
    let l = k.2.or(lws.filter(|l| gws % l == 0));
    unsafe {
        queue
            .enqueue_nd_range_kernel(
                k.0.get(),
                1,
                ptr::null(),
                &gws,
                l.as_ref().map_or(ptr::null(), |x| x as *const usize),
                &[],
            )
            .expect("enqueue failed");
    }
}

impl Card {
    fn new(p: &Params, kd: &[u32], lws: Option<usize>) -> Self {
        let ids = get_all_devices(CL_DEVICE_TYPE_GPU).expect("no OpenCL driver");
        let dev = ids
            .iter()
            .map(|&id| Device::new(id))
            .find(|d| d.vendor().unwrap_or_default().to_uppercase().contains("NVIDIA"))
            .or_else(|| ids.first().map(|&id| Device::new(id)))
            .expect("no graphics card found by OpenCL");
        let name = format!(
            "{} ({})",
            dev.name().unwrap_or_default().trim(),
            dev.version().unwrap_or_default().trim()
        );
        let ctx = Context::from_device(&dev).expect("context");
        let queue = CommandQueue::create_default_with_properties(&ctx, 0, 0).expect("queue");
        let len = p.len();
        let (p1, p2) = (P[0], P[1]);
        let leninv = |pp: u64| powmod(len as u64, pp - 2, pp);
        // scale = len^-1 * R^2 mod p, as a plain number handed to mm().
        let sc = |pp: u64| to_mont(to_mont(leninv(pp), pp) as u64, pp);
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        let base = format!(
            "-DLEN_LOG={} -DB={} -DD={} -DQ0={} -DLB={} -DP1INV={}u -DP2INV={}u -DSC1={}u -DSC2={}u -DG12={}u",
            p.len_log, p.b, p.d, p.q0, LB,
            inv32(p1 as u32), inv32(p2 as u32), sc(p1), sc(p2), g12
        );
        // The Shoup variant is a compile-time switch; without it the kernels are the old ones.
        let base = if p.shoup { format!("{base} -DSHOUP") } else { base };
        let build = |extra: String| {
            Program::create_and_build_from_source(&ctx, SRC, &format!("{base} {extra}"))
                .unwrap_or_else(|log| panic!("kernel build failed:\n{log}"))
        };
        let main = match p.local {
            None => build(format!("-DLOGM={}", p.logm)),
            Some(s) => build(format!(
                "-DLOGM={s} -DLS={s} -DLWG={}{}",
                p.lwg,
                if p.plan.is_empty() { " -DLFIRST" } else { "" }
            )),
        };
        let mut radices: Vec<u32> = p.plan.clone();
        radices.sort();
        radices.dedup();
        let outer: Vec<(u32, Program)> = radices.iter().map(|&r| (r, build(format!("-DLOGR={r}")))).collect();

        let mk_u32 = |count: usize| unsafe {
            Buffer::<cl_uint>::create(&ctx, CL_MEM_READ_WRITE, count, ptr::null_mut()).expect("buffer")
        };
        let zd = mk_u32(p.b * len / 2);
        let zb = mk_u32(p.b * len / 2);
        let a = mk_u32(2 * p.b * len);
        let b2 = mk_u32(2 * p.b * len);
        let mut kdb = mk_u32(p.b * NK);
        let (twf, twi) = if p.shoup { twiddles_shoup(len) } else { twiddles(len) };
        let mut twfb = mk_u32(twf.len());
        let mut twib = mk_u32(twi.len());
        unsafe {
            queue.enqueue_write_buffer(&mut kdb, CL_BLOCKING, 0, kd, &[]).expect("write");
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).expect("write");
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).expect("write");
        }

        let prog_of = |r: u32| &outer.iter().find(|(x, _)| *x == r).unwrap().1;
        // Forward: the first pass reads the digits; inverse: all passes in place.
        let fwd = |digits: &Buffer<cl_uint>, data: &Buffer<cl_uint>| -> Vec<Kn> {
            let mut out = Vec::new();
            let mut top = p.len_log;
            for (n, &r) in p.plan.iter().enumerate() {
                let lu0: cl_uint = top - r;
                let k = Kernel::create(prog_of(r), if n == 0 { "fwd0" } else { "fwd" }).expect("kernel");
                unsafe {
                    if n == 0 {
                        k.set_arg(0, &digits.get()).unwrap();
                        k.set_arg(1, &data.get()).unwrap();
                        k.set_arg(2, &twfb.get()).unwrap();
                    } else {
                        k.set_arg(0, &data.get()).unwrap();
                        k.set_arg(1, &twfb.get()).unwrap();
                        k.set_arg(2, &lu0).unwrap();
                    }
                }
                out.push((k, 2 * p.b * (len >> r), None));
                top -= r;
            }
            out
        };
        let fwd_a = fwd(&zd, &a);
        let fwd_b = fwd(&zb, &b2);
        let mut inv_a = Vec::new();
        let mut top = p.len_log;
        for &r in &p.plan {
            let lu0: cl_uint = top - r;
            let k = Kernel::create(prog_of(r), "inv").expect("kernel");
            unsafe {
                k.set_arg(0, &a.get()).unwrap();
                k.set_arg(1, &twib.get()).unwrap();
                k.set_arg(2, &lu0).unwrap();
            }
            inv_a.push((k, 2 * p.b * (len >> r), None));
            top -= r;
        }
        inv_a.reverse();

        let local = p.local.is_some();
        let mid = Kernel::create(&main, if local { "lsq" } else { "mid" }).expect("kernel");
        let midmul = Kernel::create(&main, if local { "lmul" } else { "midmul" }).expect("kernel");
        let foldtop = Kernel::create(&main, "foldtop").expect("kernel");
        unsafe {
            mid.set_arg(0, &a.get()).unwrap();
            mid.set_arg(1, &twfb.get()).unwrap();
            mid.set_arg(2, &twib.get()).unwrap();
            midmul.set_arg(0, &a.get()).unwrap();
            midmul.set_arg(1, &b2.get()).unwrap();
            midmul.set_arg(2, &twfb.get()).unwrap();
            midmul.set_arg(3, &twib.get()).unwrap();
            foldtop.set_arg(0, &a.get()).unwrap();
            foldtop.set_arg(1, &kdb.get()).unwrap();
            foldtop.set_arg(2, &zd.get()).unwrap();
            if local {
                mid.set_arg(3, &zd.get()).unwrap();
                midmul.set_arg(4, &zd.get()).unwrap();
                midmul.set_arg(5, &zb.get()).unwrap();
            }
        }
        // The local variant runs one work-group of lwg threads per block.
        let (gmid, mid_lws) = if local {
            (2 * p.b * (len >> p.logm) * p.lwg, Some(p.lwg))
        } else {
            (2 * p.b * (len >> p.logm), None)
        };
        // The memory diagnostic on the second outer pass, if there is one.
        let mut diag = Vec::new();
        if p.plan.len() > 1 {
            let r = p.plan[1];
            let lu0: cl_uint = p.len_log - p.plan[0] - r;
            let gws = 2 * p.b * (len >> r);
            let k = Kernel::create(prog_of(r), "fwd").expect("kernel");
            let kc = Kernel::create(prog_of(r), "fwdcopy").expect("kernel");
            let kk = Kernel::create(prog_of(r), "fwdconst").expect("kernel");
            let (zero, cw): (cl_uint, cl_uint) = (0, twf[len + len / 2 + 7]);
            unsafe {
                k.set_arg(0, &a.get()).unwrap();
                k.set_arg(1, &twfb.get()).unwrap();
                k.set_arg(2, &lu0).unwrap();
                kc.set_arg(0, &a.get()).unwrap();
                kc.set_arg(1, &lu0).unwrap();
                kc.set_arg(2, &zero).unwrap();
                kk.set_arg(0, &a.get()).unwrap();
                kk.set_arg(1, &lu0).unwrap();
                kk.set_arg(2, &cw).unwrap();
            }
            diag = vec![(k, gws, None), (kc, gws, None), (kk, gws, None)];
        }
        let info = format!(
            "local memory {} bytes, global memory cache {} bytes (line {} bytes), largest work-group {}",
            dev.local_mem_size().unwrap_or(0),
            dev.global_mem_cache_size().unwrap_or(0),
            dev.global_mem_cacheline_size().unwrap_or(0),
            dev.max_work_group_size().unwrap_or(0)
        );
        // T51: the joined squarings.
        let mut progs = vec![];
        let (mut a2, mut tbuf) = (None, None);
        let joined = if p.split || p.jr || p.jf {
            let s = p.local.expect("the T51 switches need --local");
            let lfirst = p.plan.is_empty();
            let jprog = build(format!(
                "-DJOIN -DJW={} -DJLB={} -DJLWG={} -DJTJ={}{}",
                p.jw, p.jlb, p.jlwg, p.jtj,
                if lfirst { String::new() } else { format!(" -DLOGR={}", p.plan[0]) }
            ));
            let tb = mk_u32(p.b * len);
            let a2b = mk_u32(2 * p.b * len);
            let lsq_on = |buf: &Buffer<cl_uint>| -> Kn {
                let k = Kernel::create(&main, "lsq").expect("kernel");
                unsafe {
                    k.set_arg(0, &buf.get()).unwrap();
                    k.set_arg(1, &twfb.get()).unwrap();
                    k.set_arg(2, &twib.get()).unwrap();
                    k.set_arg(3, &zd.get()).unwrap();
                }
                (k, gmid, mid_lws)
            };
            let foldtop_on = |buf: &Buffer<cl_uint>| -> Kn {
                let k = Kernel::create(&main, "foldtop").expect("kernel");
                unsafe {
                    k.set_arg(0, &buf.get()).unwrap();
                    k.set_arg(1, &kdb.get()).unwrap();
                    k.set_arg(2, &zd.get()).unwrap();
                }
                (k, p.b * (len / 2) / LB, None)
            };
            let foldt = || -> Kn {
                let k = Kernel::create(&jprog, "foldt").expect("kernel");
                unsafe {
                    k.set_arg(0, &tb.get()).unwrap();
                    k.set_arg(1, &kdb.get()).unwrap();
                    k.set_arg(2, &zd.get()).unwrap();
                }
                (k, p.b * (len / 2) / LB, None)
            };
            let fwd0_on = |buf: &Buffer<cl_uint>| -> Kn {
                let r = p.plan[0];
                let k = Kernel::create(prog_of(r), "fwd0").expect("kernel");
                unsafe {
                    k.set_arg(0, &zd.get()).unwrap();
                    k.set_arg(1, &buf.get()).unwrap();
                    k.set_arg(2, &twfb.get()).unwrap();
                }
                (k, 2 * p.b * (len >> r), None)
            };
            let inv_on = |buf: &Buffer<cl_uint>| -> Kn {
                let r = p.plan[0];
                let lu0: cl_uint = p.len_log - r;
                let k = Kernel::create(prog_of(r), "inv").expect("kernel");
                unsafe {
                    k.set_arg(0, &buf.get()).unwrap();
                    k.set_arg(1, &twib.get()).unwrap();
                    k.set_arg(2, &lu0).unwrap();
                }
                (k, 2 * p.b * (len >> r), None)
            };
            let jgroups = if lfirst { 0 } else { p.b * ((len >> p.plan[0]) / p.jw) };
            let invr = || -> Kn {
                let k = Kernel::create(&jprog, "invr").expect("kernel");
                unsafe {
                    k.set_arg(0, &a.get()).unwrap();
                    k.set_arg(1, &twib.get()).unwrap();
                    k.set_arg(2, &tb.get()).unwrap();
                }
                (k, jgroups * p.jlwg, Some(p.jlwg))
            };
            let foldfwd = |name: &str, src: &Buffer<cl_uint>, dst: &Buffer<cl_uint>| -> Kn {
                let k = Kernel::create(&jprog, name).expect("kernel");
                unsafe {
                    k.set_arg(0, &src.get()).unwrap();
                    k.set_arg(1, &kdb.get()).unwrap();
                    k.set_arg(2, &twfb.get()).unwrap();
                    k.set_arg(3, &dst.get()).unwrap();
                }
                (k, jgroups * p.jlwg, Some(p.jlwg))
            };
            let mut lprogs = Vec::new();
            let mut lnum = |lin: u32, lout: u32| -> Kn {
                let pr = build(format!(
                    "-DLOGM={s} -DLS={s} -DLWG={} -DLFIRST -DLNUM -DLIN={lin} -DLOUT={lout}",
                    p.lwg
                ));
                let k = Kernel::create(&pr, "lnum").expect("kernel");
                unsafe {
                    k.set_arg(0, &a.get()).unwrap();
                    k.set_arg(1, &twfb.get()).unwrap();
                    k.set_arg(2, &twib.get()).unwrap();
                    k.set_arg(3, &zd.get()).unwrap();
                    k.set_arg(4, &kdb.get()).unwrap();
                    k.set_arg(5, &tb.get()).unwrap();
                }
                lprogs.push(pr);
                (k, p.b * p.lwg, Some(p.lwg))
            };
            let split_seq = || -> Vec<Kn> {
                let kf = Kernel::create(&main, "lfwdk").expect("kernel");
                let kq = Kernel::create(&main, "lsqpt").expect("kernel");
                let ki = Kernel::create(&main, "linvk").expect("kernel");
                unsafe {
                    kf.set_arg(0, &a.get()).unwrap();
                    kf.set_arg(1, &twfb.get()).unwrap();
                    kf.set_arg(2, &zd.get()).unwrap();
                    kq.set_arg(0, &a.get()).unwrap();
                    ki.set_arg(0, &a.get()).unwrap();
                    ki.set_arg(1, &twib.get()).unwrap();
                }
                vec![(kf, gmid, mid_lws), (kq, 2 * p.b * len, None), (ki, gmid, mid_lws)]
            };
            let (first, body, last, what): (Vec<Kn>, Vec<Vec<Kn>>, Option<Vec<Vec<Kn>>>, &str) =
                match (lfirst, p.split, p.jr, p.jf) {
                    (_, true, false, false) => {
                        let mut v = Vec::new();
                        if !lfirst {
                            v.push(fwd0_on(&a));
                        }
                        v.extend(split_seq());
                        if !lfirst {
                            v.push(inv_on(&a));
                        }
                        v.push(foldtop_on(&a));
                        (vec![], vec![v], None, "square in its own trip (split)")
                    }
                    (true, false, true, false) => (vec![], vec![vec![lnum(0, 1), foldt()]], None, "b1: rebuild in the local kernel, both primes per group"),
                    (true, false, false, true) => (
                        vec![lsq_on(&a)],
                        vec![vec![lnum(1, 0)]],
                        Some(vec![vec![foldtop_on(&a)]]),
                        "b2: fold in the local kernel, both primes per group",
                    ),
                    (true, false, true, true) => (vec![], vec![vec![lnum(0, 2)]], None, "b1+b2: whole squaring in one kernel"),
                    (false, false, true, false) => (
                        vec![],
                        vec![vec![fwd0_on(&a), lsq_on(&a), invr(), foldt()]],
                        None,
                        "b1: rebuild and carries in the last inverse pass",
                    ),
                    (false, false, false, true) => (
                        vec![fwd0_on(&a)],
                        vec![
                            vec![lsq_on(&a), inv_on(&a), foldfwd("foldfwd", &a, &a2b)],
                            vec![lsq_on(&a2b), inv_on(&a2b), foldfwd("foldfwd", &a2b, &a)],
                        ],
                        Some(vec![
                            vec![lsq_on(&a), inv_on(&a), foldtop_on(&a)],
                            vec![lsq_on(&a2b), inv_on(&a2b), foldtop_on(&a2b)],
                        ]),
                        "b2: fold in the next first forward pass",
                    ),
                    (false, false, true, true) => (
                        vec![fwd0_on(&a)],
                        vec![vec![lsq_on(&a), invr(), foldfwd("foldtfwd", &tb, &a)]],
                        Some(vec![vec![lsq_on(&a), invr(), foldt()]]),
                        "b1+b2: rebuild in the last inverse pass, fold in the next forward pass",
                    ),
                    _ => panic!("--split-sq goes alone"),
                };
            if !lfirst {
                assert_eq!(p.plan.len(), 1, "the joined kernels take one outer pass");
                assert_eq!((len >> p.plan[0]) % p.jw, 0, "--jw must divide the columns");
                assert_eq!(p.jw % p.jlb, 0);
                assert_eq!(p.jw % p.jtj, 0);
            }
            progs.push(jprog);
            progs.extend(lprogs);
            a2 = Some(a2b);
            tbuf = Some(tb);
            Some(Joined { first, body, last, what: what.to_string() })
        } else {
            None
        };
        progs.push(main);
        progs.extend(outer.into_iter().map(|(_, pr)| pr));
        Card {
            queue,
            zd,
            zb,
            a,
            _b2: b2,
            _kd: kdb,
            _twf: twfb,
            _twi: twib,
            fwd_a,
            fwd_b,
            inv_a,
            mid: (mid, gmid, mid_lws),
            midmul: (midmul, gmid, mid_lws),
            foldtop: (foldtop, p.b * (len / 2) / LB, None),
            diag,
            joined,
            _a2: a2,
            _tb: tbuf,
            info,
            lws,
            name,
            _progs: progs,
            _ctx: ctx,
        }
    }

    /// Digits of every number (the lower half of each, the rest is zero).
    fn load(&mut self, which: u8, z: &[u32], p: &Params) {
        let (len, half) = (p.len(), p.len() / 2);
        let mut d = Vec::with_capacity(p.b * half);
        for nb in 0..p.b {
            assert!(z[nb * len + half..(nb + 1) * len].iter().all(|&x| x == 0));
            d.extend_from_slice(&z[nb * len..nb * len + half]);
        }
        let buf = match which {
            0 => &mut self.zd,
            1 => &mut self.zb,
            _ => unreachable!(),
        };
        unsafe {
            self.queue.enqueue_write_buffer(buf, CL_BLOCKING, 0, &d, &[]).expect("write");
        }
    }

    fn read_a(&self, count: usize) -> Vec<u32> {
        let mut out = vec![0u32; count];
        unsafe {
            self.queue.enqueue_read_buffer(&self.a, CL_BLOCKING, 0, &mut out, &[]).expect("read");
        }
        out
    }

    /// The digits back, zero-padded to the full length per number.
    fn read_z(&self, p: &Params) -> Vec<u32> {
        let (len, half) = (p.len(), p.len() / 2);
        let mut d = vec![0u32; p.b * half];
        unsafe {
            self.queue.enqueue_read_buffer(&self.zd, CL_BLOCKING, 0, &mut d, &[]).expect("read");
        }
        let mut out = vec![0u32; p.b * len];
        for nb in 0..p.b {
            out[nb * len..nb * len + half].copy_from_slice(&d[nb * half..(nb + 1) * half]);
        }
        out
    }

    fn transform_square(&self) {
        for k in &self.fwd_a {
            run(&self.queue, k, self.lws);
        }
        run(&self.queue, &self.mid, self.lws);
        for k in &self.inv_a {
            run(&self.queue, k, self.lws);
        }
    }

    fn square(&self) {
        self.transform_square();
        run(&self.queue, &self.foldtop, self.lws);
    }

    /// zd <- zd * zb * R^(-1); zb keeps its digits.
    fn product(&self) {
        for k in &self.fwd_a {
            run(&self.queue, k, self.lws);
        }
        for k in &self.fwd_b {
            run(&self.queue, k, self.lws);
        }
        run(&self.queue, &self.midmul, self.lws);
        for k in &self.inv_a {
            run(&self.queue, k, self.lws);
        }
        run(&self.queue, &self.foldtop, self.lws);
    }

    fn finish(&self) {
        self.queue.finish().expect("finish");
    }

    /// `count` squarings of zd in place, flushed every 64; joined if a T51 switch is on.
    fn squares(&self, count: usize) {
        let Some(j) = &self.joined else {
            for i in 0..count {
                self.square();
                if i % 64 == 63 {
                    self.queue.flush().unwrap();
                }
            }
            return;
        };
        for k in &j.first {
            run(&self.queue, k, self.lws);
        }
        for i in 0..count {
            let par = i % j.body.len();
            let seq = match (&j.last, i + 1 == count) {
                (Some(l), true) => &l[par % l.len()],
                _ => &j.body[par],
            };
            for k in seq {
                run(&self.queue, k, self.lws);
            }
            if i % 64 == 63 {
                self.queue.flush().unwrap();
            }
        }
    }
}

/// T50: the two-prime card as the chain mode uses it.
struct Chain2 {
    card: Card,
    extra: chain::Extra,
    p: Params,
}

impl Chain2 {
    fn new(p: &Params, lws: Option<usize>) -> Self {
        let kd = vec![0u32; p.b * NK];
        let card = Card::new(p, &kd, lws);
        let extra = chain::Extra::new(&card._ctx, card.zd.get(), card.zb.get(), p.b * p.len() / 2);
        Chain2 { card, extra, p: p.clone() }
    }
}

impl chain::ChainCard for Chain2 {
    fn batch(&self) -> usize {
        self.p.b
    }
    fn m(&self) -> u32 {
        self.p.m
    }
    fn rbits(&self) -> u32 {
        (self.p.q0 + J2) as u32 * self.p.d
    }
    fn set_ks(&mut self, ks: &[u64]) {
        assert_eq!(ks.len(), self.p.b);
        let kd: Vec<u32> = ks.iter().flat_map(|&k| self.p.kdigits(k)).collect();
        unsafe {
            self.card.queue.enqueue_write_buffer(&mut self.card._kd, CL_BLOCKING, 0, &kd, &[]).expect("write");
        }
    }
    fn load_z(&mut self, vals: &[Integer]) {
        let half = self.p.len() / 2;
        let mut d = Vec::with_capacity(self.p.b * half);
        for v in vals {
            d.extend_from_slice(&int_to_digits(v, self.p.d, half));
        }
        unsafe {
            self.card.queue.enqueue_write_buffer(&mut self.card.zd, CL_BLOCKING, 0, &d, &[]).expect("write");
        }
    }
    fn read_z(&self) -> Vec<Integer> {
        let half = self.p.len() / 2;
        let mut d = vec![0u32; self.p.b * half];
        unsafe {
            self.card.queue.enqueue_read_buffer(&self.card.zd, CL_BLOCKING, 0, &mut d, &[]).expect("read");
        }
        d.chunks(half).map(|c| digits_to_int(c, self.p.d)).collect()
    }
    fn square(&self) {
        self.card.square();
    }
    fn product(&self) {
        self.card.product();
    }
    fn copy(&self, from: chain::Buf, to: chain::Buf) {
        self.extra.copy(&self.card.queue, from, to);
    }
    fn flush(&self) {
        self.card.queue.flush().unwrap();
    }
    fn finish(&self) {
        self.card.finish();
    }
    fn inject(&mut self, nb: usize) {
        let half = self.p.len() / 2;
        unsafe {
            self.card
                .queue
                .enqueue_write_buffer(&mut self.card.zd, CL_BLOCKING, (nb * half + 3) * 4, &[1000u32], &[])
                .expect("write");
        }
        println!("  fault: digit 3 of number {nb} set to 1000");
    }
    fn name(&self) -> String {
        self.card.name.clone()
    }
    fn describe(&self) -> String {
        format!(
            "two primes, length {}, D = {}, batch {}, outer {:?}, local {:?} in {} threads, lws {:?}",
            self.p.len(), self.p.d, self.p.b, self.p.plan, self.p.local, self.p.lwg, self.card.lws
        )
    }
}

// ---------------------------------------------------------------------------
// Modes.

fn size_params(size: &str, b: Option<usize>, plan: Option<(Vec<u32>, u32)>) -> Params {
    let (m, d, len_log, b0, dplan, dlogm): (u32, u32, u32, usize, Vec<u32>, u32) = match size {
        "tiny" => (1500, 17, 8, 4, vec![4], 4),
        "10k" => (33178, 17, 12, 256, vec![4, 4], 4),
        "50k" => (166096, 21, 14, 64, vec![5, 5], 4),
        "100k" => (333645, 21, 15, 32, vec![5, 5], 5),
        // T46: the sizes in bits of the second form at n = 13 and n = 14
        "72k" => (240561, 21, 15, 32, vec![4, 4, 4], 3),
        "145k" => (481122, 21, 16, 16, vec![4, 4, 4], 4),
        _ => panic!("size must be tiny, 10k, 50k, 72k, 100k or 145k"),
    };
    let (plan, logm) = plan.unwrap_or((dplan, dlogm));
    Params::new(m, d, len_log, b.unwrap_or(b0), plan, logm)
}

/// The processor's model against GMP: the arithmetic of the design itself.
fn mode_model(p: &Params, steps: usize) -> bool {
    let batch = make_batch(p, 1);
    let len = p.len();
    let mut ok = true;
    for nb in 0..p.b.min(4) {
        let kd: [u32; NK] = batch.kd[nb * NK..(nb + 1) * NK].try_into().unwrap();
        let mut z = batch.z0[nb * len..(nb + 1) * len].to_vec();
        let start = digits_to_int(&z, p.d);
        let mut maxd = 0u32;
        for _ in 0..steps {
            z = model_step(p, &kd, &z);
            maxd = maxd.max(*z.iter().max().unwrap());
            assert!(z[p.n..].iter().all(|&x| x == 0), "digits beyond n");
        }
        let n = p.modulus(batch.ks[nb]);
        let got = digits_to_int(&z, p.d);
        let want = reference(p, batch.ks[nb], &start, steps);
        let same = Integer::from(&got % &n) == want;
        let ratio = Integer::from(&got / &n);
        println!(
            "model, number {nb} (K = {}): {} after {steps} steps; largest digit 2^{} + {}; value / N = {}",
            batch.ks[nb],
            if same { "agrees with GMP" } else { "DIFFERS from GMP" },
            p.d,
            maxd as i64 - (1i64 << p.d),
            ratio
        );
        ok &= same;
    }
    ok
}

/// One squaring on the card, compared with the model after the transforms
/// and after the last kernel.
fn mode_trace(p: &Params, lws: Option<usize>) -> bool {
    let batch = make_batch(p, 1);
    let len = p.len();
    let mut card = Card::new(p, &batch.kd, lws);
    println!("card: {}", card.name);
    card.load(0, &batch.z0, p);
    card.transform_square();
    card.finish();
    let a = card.read_a(2 * p.b * len);
    let mut ok = true;
    let mut cs = Vec::new();
    for nb in 0..p.b {
        let z = &batch.z0[nb * len..(nb + 1) * len];
        let c = model_conv(p, z, z);
        for pr in 0..2 {
            let got = &a[(pr * p.b + nb) * len..(pr * p.b + nb + 1) * len];
            let bad = (0..len).find(|&i| got[i] as u64 != c[i] % P[pr]);
            if let Some(i) = bad {
                println!("transform: number {nb}, prime {pr}: first difference at index {i}: card {} model {}", got[i], c[i] % P[pr]);
                ok = false;
            }
        }
        cs.push(c);
    }
    println!("transform and square: {}", if ok { "same as the model" } else { "DIFFERENT" });
    if !ok {
        return false;
    }
    run(&card.queue, &card.foldtop, card.lws);
    card.finish();
    let z = card.read_z(p);
    for nb in 0..p.b {
        let kd: [u32; NK] = batch.kd[nb * NK..(nb + 1) * NK].try_into().unwrap();
        let mz = model_top(p, &kd, &model_fold(p, &kd, &cs[nb]));
        let got = &z[nb * len..(nb + 1) * len];
        if let Some(i) = (0..len).find(|&i| got[i] != mz[i]) {
            println!("fold and top: number {nb}: first difference at index {i}: card {} model {}", got[i], mz[i]);
            ok = false;
        }
    }
    println!("fold and top: {}", if ok { "same as the model" } else { "DIFFERENT" });
    ok
}

/// Compares numbers `which` of the card's buffer with GMP.
fn verify(p: &Params, batch: &Batch, a: &[u32], which: &[usize], steps: usize, label: &str) -> bool {
    let len = p.len();
    let mut ok = true;
    for &nb in which {
        let n = p.modulus(batch.ks[nb]);
        let start = digits_to_int(&batch.z0[nb * len..(nb + 1) * len], p.d);
        let want = reference(p, batch.ks[nb], &start, steps);
        let got = digits_to_int(&a[nb * len..(nb + 1) * len], p.d) % &n;
        if got != want {
            println!("{label}: number {nb} (K = {}): DIFFERS from GMP after {steps} squarings", batch.ks[nb]);
            ok = false;
        }
    }
    ok
}

/// The registered correctness check: 1,000 squarings of the four special
/// numbers on the card against GMP, bit for bit; and one product.
fn mode_check(p: &Params, steps: usize, lws: Option<usize>) -> bool {
    let batch = make_batch(p, 1);
    let len = p.len();
    let mut card = Card::new(p, &batch.kd, lws);
    println!("card: {}", card.name);
    card.load(0, &batch.z0, p);
    if let Some(j) = &card.joined {
        println!("joined: {}", j.what);
    }
    card.squares(steps);
    card.finish();
    let a = card.read_z(p);
    let which: Vec<usize> = (0..p.b.min(4)).collect();
    let ok = verify(p, &batch, &a, &which, steps, "squarings");
    println!(
        "check, m = {}, length {}, {} bits per digit, batch {}: {} squarings of {} numbers: {}",
        p.m, len, p.d, p.b, steps, which.len(),
        if ok { "all agree with GMP bit for bit" } else { "FAILED" }
    );
    // One product: (z0 squared `steps` times) * z0 * R^-1.
    card.load(1, &batch.z0, p);
    card.product();
    card.finish();
    let a2 = card.read_z(p);
    let mut okp = true;
    for &nb in &which {
        let n = p.modulus(batch.ks[nb]);
        let x = digits_to_int(&a[nb * len..(nb + 1) * len], p.d);
        let y = digits_to_int(&batch.z0[nb * len..(nb + 1) * len], p.d);
        let want = Integer::from(&x * &y) % &n * p.rinv(&n) % &n;
        let got = digits_to_int(&a2[nb * len..(nb + 1) * len], p.d) % &n;
        okp &= got == want;
    }
    println!("check, one product of two residues: {}", if okp { "agrees with GMP" } else { "FAILED" });
    ok && okp
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Samples the card's own power sensor while `stop` is false.
fn power_sampler(stop: Arc<AtomicBool>, every_ms: u64) -> std::thread::JoinHandle<Vec<f64>> {
    std::thread::spawn(move || {
        let mut out = Vec::new();
        let t0 = Instant::now();
        let mut i = 0u64;
        while !stop.load(Ordering::Relaxed) {
            // One sample per period on a fixed grid (the call itself takes a while).
            i += 1;
            let due = std::time::Duration::from_millis(every_ms * i);
            if let Ok(o) = std::process::Command::new("nvidia-smi")
                .args(["--query-gpu=power.draw", "--format=csv,noheader,nounits"])
                .output()
            {
                if let Ok(w) = String::from_utf8_lossy(&o.stdout).trim().parse::<f64>() {
                    out.push(w);
                }
            }
            std::thread::sleep(due.saturating_sub(t0.elapsed()));
        }
        out
    })
}

fn mode_time(p: &Params, lws: Option<usize>, n_sq: usize, warm: usize, rounds: usize, power_secs: f64) -> bool {
    let batch = make_batch(p, 1);
    let len = p.len();
    let mut card = Card::new(p, &batch.kd, lws);
    card.load(0, &batch.z0, p);
    if let Some(j) = &card.joined {
        println!("joined: {}", j.what);
    }
    let burst = |card: &Card, count: usize| {
        card.squares(count);
        card.finish();
    };
    burst(&card, warm);
    let mut times = Vec::new();
    for _ in 0..rounds {
        let t = Instant::now();
        burst(&card, n_sq);
        times.push(t.elapsed().as_secs_f64());
    }
    let total = warm + rounds * n_sq;
    let a = card.read_z(p);
    let which: Vec<usize> = (0..p.b.min(4)).collect();
    // T51 screening runs only (not the registered timings): --no-verify skips the GMP check.
    let screen = std::env::args().any(|a| a == "--no-verify");
    let ok = screen || verify(p, &batch, &a, &which, total, "timed run");
    if screen {
        println!("screening run: not compared with GMP");
    }
    if std::env::var("KT_SPIKE_AFTER").is_ok() {
        // Diagnostic: the same rounds again straight after the check on the processor.
        let mut us = Vec::new();
        for _ in 0..8 {
            let t = Instant::now();
            burst(&card, n_sq);
            us.push(((t.elapsed().as_secs_f64() / n_sq as f64 / p.b as f64 * 1e6) * 1000.0).round() / 1000.0);
        }
        println!("rounds after the check (us per squaring per number): {:?}", us);
    }

    // A longer run of the same loop for the card's power sensor (the three
    // rounds are too short for it), and its own speed beside the rounds'.
    let (mut watts, mut us_long) = (Vec::new(), f64::NAN);
    if power_secs > 0.0 {
        let per_sq = median(times.clone()) / n_sq as f64;
        let n_long = ((power_secs / per_sq) as usize).max(n_sq);
        burst(&card, n_sq); // the card slowed its clock during the check
        let stop = Arc::new(AtomicBool::new(false));
        let sampler = power_sampler(stop.clone(), 400);
        let t = Instant::now();
        burst(&card, n_long);
        us_long = t.elapsed().as_secs_f64() / n_long as f64 / p.b as f64 * 1e6;
        stop.store(true, Ordering::Relaxed);
        watts = sampler.join().unwrap();
        if watts.len() > 4 {
            watts.drain(..2); // the first samples still show the idle draw
        }
    }

    // Each kind of kernel alone (the values are not used afterwards).
    let alone = |ks: &[&Kn], reps: usize| -> f64 {
        let go = |count: usize| {
            for i in 0..count {
                for k in ks {
                    run(&card.queue, k, card.lws);
                }
                if i % 64 == 63 {
                    card.queue.flush().unwrap();
                }
            }
            card.finish();
        };
        go(reps); // the card slows its clock while the processor checks; wake it first
        let t = Instant::now();
        go(reps);
        t.elapsed().as_secs_f64() / reps as f64
    };
    let reps = n_sq;
    let mut tr: Vec<&Kn> = card.fwd_a.iter().collect();
    tr.push(&card.mid);
    tr.extend(card.inv_a.iter());
    // With a T51 switch the parts are not separate kernels; not measured then.
    let (t_tr, t_fold) = if card.joined.is_some() {
        (f64::NAN, f64::NAN)
    } else {
        (alone(&tr, reps), alone(&[&card.foldtop], reps))
    };

    // The product kernel, timed apart.
    card.load(0, &batch.z0, p);
    card.load(1, &batch.z0, p);
    let mut t_prod = 0.0;
    for _ in 0..2 {
        card.finish();
        let t = Instant::now();
        for i in 0..reps {
            card.product();
            if i % 64 == 63 {
                card.queue.flush().unwrap();
            }
        }
        card.finish();
        t_prod = t.elapsed().as_secs_f64() / reps as f64;
    }

    let med = median(times.clone());
    let us = med / n_sq as f64 / p.b as f64 * 1e6;
    let tests = 1.0 / (us * 1e-6 * p.m as f64);
    let w = if watts.is_empty() { f64::NAN } else { watts.iter().sum::<f64>() / watts.len() as f64 };
    let per = |x: f64| x / p.b as f64 * 1e6;
    println!(
        "time m={} len={} d={} B={} plan={:?}+{} lws={:?}: rounds {:?} s; median {:.4} us per squaring per number; {:.4} tests/s; long run {:.4} us, card {:.0} W ({} samples), {:.5} tests/J; parts (us per number): transforms {:.4}, carries and fold {:.4}; product {:.4}; check after {} squarings: {}",
        p.m, len, p.d, p.b, p.plan, p.logm, lws,
        times.iter().map(|t| (t * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
        us, tests, us_long, w, watts.len(), 1.0 / (us_long * 1e-6 * p.m as f64) / w,
        per(t_tr), per(t_fold), per(t_prod),
        total, if ok { "agrees with GMP" } else { "FAILED" }
    );
    ok
}

/// Diagnostic (not a registered measurement): the same timed rounds after a quiet pause, after a busy
/// processor thread, and after reading the residues back, to see which of them slows the card (T45's
/// open point).
fn mode_probe(p: &Params, lws: Option<usize>, n_sq: usize, pause_secs: f64) -> bool {
    let batch = make_batch(p, 1);
    let mut card = Card::new(p, &batch.kd, lws);
    card.load(0, &batch.z0, p);
    let burst = |card: &Card, count: usize| {
        for i in 0..count {
            card.square();
            if i % 64 == 63 {
                card.queue.flush().unwrap();
            }
        }
        card.finish();
    };
    let rounds = |card: &Card, label: &str| {
        let mut us = Vec::new();
        for _ in 0..4 {
            let t = Instant::now();
            burst(card, n_sq);
            us.push(t.elapsed().as_secs_f64() / n_sq as f64 / p.b as f64 * 1e6);
        }
        println!(
            "probe {}: us per squaring per number in four rounds: {:?}",
            label,
            us.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>()
        );
    };
    burst(&card, 200);
    rounds(&card, "at the start");
    std::thread::sleep(std::time::Duration::from_secs_f64(pause_secs));
    rounds(&card, "after a quiet pause");
    let t = Instant::now();
    let mut x = 1u64;
    while t.elapsed().as_secs_f64() < pause_secs {
        for _ in 0..1_000_000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        }
    }
    std::hint::black_box(x);
    rounds(&card, "after one busy processor thread");
    let a = card.read_z(p);
    rounds(&card, "after reading the residues back");
    let n = p.modulus(batch.ks[0]);
    let t = Instant::now();
    let mut y = digits_to_int(&a[..p.len()], p.d) % &n;
    while t.elapsed().as_secs_f64() < pause_secs {
        y = Integer::from(&y * &y) % &n;
    }
    std::hint::black_box(&y);
    rounds(&card, "after GMP arithmetic on one thread");
    rounds(&card, "straight on");
    // One long burst with a single wait at its end (as the 12-second run of `time` does).
    let t = Instant::now();
    burst(&card, 10 * n_sq);
    println!(
        "probe one burst of {} squarings: {:.3} us per squaring per number",
        10 * n_sq,
        t.elapsed().as_secs_f64() / (10 * n_sq) as f64 / p.b as f64 * 1e6
    );
    rounds(&card, "after the long burst");
    // The same rounds while the power sensor is read every 0.4 s by a second program.
    let stop = Arc::new(AtomicBool::new(false));
    let sampler = power_sampler(stop.clone(), 400);
    rounds(&card, "while the power sensor is read");
    rounds(&card, "while the power sensor is read, again");
    stop.store(true, Ordering::Relaxed);
    let w = sampler.join().unwrap();
    println!("probe power samples: {:?}", w);
    rounds(&card, "sensor reading stopped");
    // The transform kernels alone, then the carry and fold kernel alone, in rounds.
    let mut tr: Vec<&Kn> = card.fwd_a.iter().collect();
    tr.push(&card.mid);
    tr.extend(card.inv_a.iter());
    let fold = [&card.foldtop];
    for (label, ks) in [("transforms alone", &tr[..]), ("carries and fold alone", &fold[..])] {
        let mut us = Vec::new();
        for _ in 0..4 {
            let t = Instant::now();
            for i in 0..n_sq {
                for k in ks {
                    run(&card.queue, k, card.lws);
                }
                if i % 64 == 63 {
                    card.queue.flush().unwrap();
                }
            }
            card.finish();
            us.push(((t.elapsed().as_secs_f64() / n_sq as f64 / p.b as f64 * 1e6) * 1000.0).round() / 1000.0);
        }
        println!("probe {}: {:?}", label, us);
    }
    rounds(&card, "whole squaring again");
    true
}

/// Diagnostic for the memory question (not a registered measurement): the second outer
/// forward pass (a) as it is, (b) with loads and stores only, (c) with one constant
/// twiddle instead of the table; each repeated `reps` times, best of three rounds.
fn mode_pass(p: &Params, lws: Option<usize>, reps: usize) -> bool {
    let batch = make_batch(p, 1);
    let mut card = Card::new(p, &batch.kd, lws);
    println!("card: {}; {}", card.name, card.info);
    if card.diag.is_empty() {
        println!("pass: the plan needs at least two outer passes");
        return false;
    }
    card.load(0, &batch.z0, p);
    for _ in 0..50 {
        card.square();
    }
    card.finish();
    let bytes = 2.0 * p.b as f64 * p.len() as f64 * 4.0;
    let mut out = Vec::new();
    for k in &card.diag {
        let mut best = f64::INFINITY;
        for _ in 0..3 {
            let t = Instant::now();
            for i in 0..reps {
                run(&card.queue, k, card.lws);
                if i % 64 == 63 {
                    card.queue.flush().unwrap();
                }
            }
            card.finish();
            best = best.min(t.elapsed().as_secs_f64() / reps as f64);
        }
        out.push(best);
    }
    let per = |x: f64| x / p.b as f64 * 1e6;
    let gbs = |x: f64| 2.0 * bytes / x / 1e9;
    println!(
        "pass m={} len={} B={} plan={:?} lws={:?}, {:.1} MB of transform data: us per number for one pass: (a) as it is {:.4} ({:.0} GB/s), (b) loads and stores only {:.4} ({:.0} GB/s), (c) constant twiddle {:.4} ({:.0} GB/s)",
        p.m, p.len(), p.b, p.plan, lws, bytes / 1e6,
        per(out[0]), gbs(out[0]), per(out[1]), gbs(out[1]), per(out[2]), gbs(out[2])
    );
    true
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: kt-gpu-spike model|trace|check|time|probe|pass <tiny|10k|50k|72k|100k|145k> [--b N] [--plan 4,4:4] [--lws N] [--steps N] [--rounds N] [--mul mont|shoup] [--local S --lwg N] [--primes 2|3 [--lb N]]");
        std::process::exit(2);
    }
    let opt = |name: &str| args.iter().position(|a| a == name).map(|i| args[i + 1].clone());
    // T50: the modes that do not use the card.
    match args[1].as_str() {
        "cands" => {
            let ok = chain::mode_cands(
                &args[2],
                opt("--count").expect("--count").parse().unwrap(),
                opt("--lo").map_or((1u64 << 40) + 1, |s| s.parse().unwrap()),
                opt("--depth").map_or(10_000_000_000, |s| s.parse::<f64>().unwrap() as u64),
                &opt("--out").expect("--out"),
            );
            std::process::exit(if ok { 0 } else { 1 });
        }
        "cpu" => {
            let ks = chain::read_cands(
                &opt("--cands").expect("--cands"),
                opt("--skip").map_or(0, |s| s.parse().unwrap()),
                opt("--count").map(|s| s.parse().unwrap()),
            );
            let th = opt("--threads")
                .map_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), |s| s.parse().unwrap());
            let ok = chain::mode_cpu(&args[2], &ks, &opt("--out").expect("--out"), th);
            std::process::exit(if ok { 0 } else { 1 });
        }
        "plus" => {
            let ks: Vec<u64> = opt("--k").expect("--k a,b").split(',').map(|s| s.parse().unwrap()).collect();
            let ok = chain::mode_plus(&args[2], &ks, &opt("--out").expect("--out"));
            std::process::exit(if ok { 0 } else { 1 });
        }
        "gmpres" => {
            let files: Vec<String> = opt("--res").expect("--res a,b").split(',').map(String::from).collect();
            let ok = chain::mode_gmpres(&args[2], &files, &opt("--out").expect("--out"));
            std::process::exit(if ok { 0 } else { 1 });
        }
        _ => {}
    }
    // T49 variant B: three primes, signed digits, half the length (src/three.rs).
    match opt("--primes").as_deref() {
        None | Some("2") => {}
        Some("3") => std::process::exit(if three::main3(&args) { 0 } else { 1 }),
        Some(x) => panic!("--primes must be 2 or 3, not {x}"),
    }
    let b = opt("--b").map(|s| s.parse().unwrap());
    let lws = opt("--lws").map(|s| s.parse().unwrap());
    let plan = opt("--plan").map(|s| {
        let (outer, mid) = s.split_once(':').expect("plan is outer,outer:mid");
        let outer: Vec<u32> = if outer.is_empty() { Vec::new() } else { outer.split(',').map(|x| x.parse().unwrap()).collect() };
        (outer, mid.parse::<u32>().unwrap())
    });
    let mut p = size_params(&args[2], b, plan);
    p.shoup = match opt("--mul").as_deref() {
        None | Some("mont") => false,
        Some("shoup") => true,
        Some(x) => panic!("--mul must be mont or shoup, not {x}"),
    };
    if p.shoup {
        println!("products by twiddle factors: Shoup, lazy reduction");
    }
    if let Some(s) = opt("--local").map(|s| s.parse::<u32>().unwrap()) {
        // --plan then lists the outer passes only and its middle part must be S.
        assert!(!p.shoup, "--local uses Montgomery products only");
        // At least two steps of the local kernel (S >= 5); two blocks of 2^S words must
        // fit the local memory for the product kernel (S <= 12 on a 48 KB card).
        assert!((5..=12).contains(&s), "--local S: S from 5 to 12");
        assert_eq!(p.logm, s, "with --local S, --plan must end in :S");
        p.local = Some(s);
        p.lwg = opt("--lwg").map(|s| s.parse().unwrap()).unwrap_or(256);
        println!("local variant: {s} inner stages in one work-group of {} threads", p.lwg);
    }
    // T51 switches.
    p.split = args.iter().any(|a| a == "--split-sq");
    p.jr = args.iter().any(|a| a == "--join-rebuild");
    p.jf = args.iter().any(|a| a == "--join-fold");
    if let Some(x) = opt("--jw") { p.jw = x.parse().unwrap(); }
    if let Some(x) = opt("--jlb") { p.jlb = x.parse().unwrap(); }
    if let Some(x) = opt("--jlwg") { p.jlwg = x.parse().unwrap(); }
    if let Some(x) = opt("--jtj") { p.jtj = x.parse().unwrap(); }
    if p.split || p.jr || p.jf {
        println!(
            "T51 switches: split-sq {}, join-rebuild {}, join-fold {} (jw {}, jlb {}, jlwg {}, jtj {})",
            p.split, p.jr, p.jf, p.jw, p.jlb, p.jlwg, p.jtj
        );
    }
    let steps: usize = opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(1000);
    let ok = match args[1].as_str() {
        "model" => mode_model(&p, opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(20)),
        "trace" => mode_trace(&p, lws),
        "chain" => {
            let (o, ks) = chain::chain_opts(&args, "two");
            let mut c = Chain2::new(&p, lws);
            chain::run_chain(&mut c, &ks, &o)
        }
        "check" => mode_check(&p, steps, lws),
        "time" => {
            let rounds = opt("--rounds").map(|s| s.parse().unwrap()).unwrap_or(3);
            let n_sq = opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(2000);
            let secs = opt("--power-secs").map(|s| s.parse().unwrap()).unwrap_or(12.0);
            mode_time(&p, lws, n_sq, 200, rounds, secs)
        }
        "pass" => mode_pass(&p, lws, opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(2000)),
        "probe" => mode_probe(&p, lws, opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(2000), opt("--pause").map(|s| s.parse().unwrap()).unwrap_or(20.0)),
        _ => panic!("unknown mode"),
    };
    std::process::exit(if ok { 0 } else { 1 });
}
