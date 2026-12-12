//! The general engine on the card (step 4 of `research/card_all_kinds_design.md`): exact Montgomery products modulo
//! any odd N, for a batch of numbers of the same length, and on them the checked Fermat test a^(N−1) mod N under the
//! Gerbicz–Li check. The fallback card path for every kind and the only one planned for `gmult`. The design as
//! built, the bound and its proof, and what the tests show: `research/card_all_kinds_design.md`, "General engine
//! (step 4)".
//!
//! **The residue.** D unsigned digits base B = 2^w (D a power of two from [`D_MIN`] to [`D_MAX`], w from [`W_MIN`] to
//! [`W_MAX`], 30 by default), R = B^D, every digit at most h (the bound's digit bound, a little above B − 1, below
//! the smallest prime P3, so that it enters the transform as it is). The chain keeps x·R mod N (the Montgomery form)
//! as such a vector whose value is below 2N.
//!
//! **One step** U = (f·X·Y + m·N)/R with m ≡ f·X·Y·N' (mod R), N' = −1/N mod R, f = 1 or the base a: three exact
//! products of length D on the card's three-prime transform (zero-padded cyclic, length 2D, P1·P2·P3 ≈ 2^92.6), each
//! coefficient rebuilt whole in 128 bits (Garner), with two rounds of carries base B after each (`general.cl`):
//! T = f·X·Y (2D digits), m = the low D digits of T_low·N' (carries out of the top dropped: multiples of R), then
//! S = m·N + T and U = the digits of S from place D on, plus c = 1 where S's low half is R (it is 0 or R, and its
//! digit D − 1 is not zero exactly when it is R). The transforms of N and N' are made once per batch; a squaring is
//! three forward and three inverse transforms, a product four forward.
//!
//! **The bound** ([`bound`]), a proof in integer arithmetic, not a measurement: every rebuilt coefficient below
//! P1·P2·P3 (so Garner's value is the coefficient), every value cut into K pieces of w bits (the pieces of a place
//! sum to at most K·(B − 1), a digit after the second round to at most B + K − 2), every digit fed to the transform
//! below P3, S's low half below 2R, and for N at most [`n_limit`] the output below 2N whenever the inputs are. The
//! kernels check the values they carry against B^K (every value of T and of m's product; of S only those from place
//! D − K − 1 on, which reach U's digits) and that nothing lands past the top of T or S, and flag the number where one
//! fails (never on a sound card inside the bound); a flagged number is tested with GMP. S's lower values enter U only
//! through c and are not checked: on a faulty card a wrong one there goes unflagged, and the Gerbicz–Li check is what
//! catches it.
//!
//! **The check** ([`fermat_checked_general`]): the same Gerbicz–Li scheme as `kt_core::vsq::base::fermat_with`
//! (blocks of L steps, the running product d_i on the processor with GMP, L more steps from d_(t−1)·a^(S_hi)), with
//! the base a in place of 3. A failed check or a flag hands the number to GMP; so a result is either checked or
//! GMP's.

use crate::arith::{digits_to_int, int_to_digits, prime_product, rows, Arith, J2, LB, NK, PRIMES};
use crate::card::{cl_err, general_twiddles, Card};
use kt_core::device::{DeviceReport, FermatDevice, GeneralDevice};
use kt_core::family::Form;
use kt_core::proof::{ArithStats, FermatResult};
use opencl3::command_queue::CommandQueue;
use opencl3::context::Context;
use opencl3::kernel::Kernel;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_mem, cl_uint, CL_BLOCKING};
use rayon::prelude::*;
use rug::integer::Order;
use rug::Integer;
use std::ptr;
use std::sync::{Arc, Mutex};

pub type Result<T> = std::result::Result<T, String>;

/// The digit sizes the engine takes: w from 16 (fewer bits only make more pieces per value) to 30 (a digit, a little
/// above B − 1, must stay below the smallest prime P3 = 1711276033 ≈ 1.59·2^30).
pub const W_MIN: u32 = 16;
pub const W_MAX: u32 = 30;
/// The digits per residue: powers of two from 16 (the carry kernels' item) to 2^23 (the transform length 2^24, the
/// longest the card's table builds and the longest the first prime has roots for).
pub const D_MIN: usize = 16;
pub const D_MAX: usize = 1 << 23;
/// The most pieces a value is cut into.
pub const K_MAX: u32 = 8;
/// The smallest N the card's checked powers take (both engines, `crate::sparse` too): 64 bits, N ≥ 2^63. Below it
/// a number goes to the processor. The Gerbicz–Li check compares two residues modulo N; a wrong pair agrees by
/// chance about once in N, so the floor keeps that chance below 2^−63 per number.
pub const MIN_BITS: u32 = 64;
/// The shortest exponent a checked chain takes; a shorter one is computed on the processor (a few products) and
/// counted as a fallback. See [`chain_blocks`].
pub const EXP_MIN_BITS: u32 = 16;
/// The lowest bits of the check's sum S whose power of the base the processor makes (at most; L if shorter): see
/// `checked_chain`. 20 bits: a power with GMP of 20 squarings, and a wrong factor slips through only where those
/// bits and S_hi are all zero (or the factors' ratio has a small order modulo N).
pub const CHECK_BASE_BITS: u64 = 20;

/// The proved numbers of one digit size w, length D and base a: the digit bound h of a residue (input and output of
/// a step), the pieces K and digit bounds of T (kt, ht) and m (km, hm), the pieces of S (ku), and the largest
/// coefficient of the first product, D·h².
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bound {
    pub w: u32,
    pub d: usize,
    pub a: u64,
    pub h: u64,
    pub kt: u32,
    pub ht: u64,
    pub km: u32,
    pub hm: u64,
    pub ku: u32,
    pub coef: u128,
}

/// The least K with v < B^K (B = 2^w), at least 1.
fn pieces(v: u128, w: u32) -> u32 {
    let mut k = 1;
    while k * w < 128 && v >> (k * w) != 0 {
        k += 1;
    }
    k
}

/// The bound of the module notes for w, D and a: Some where every step is exact for residues in digits up to h, None
/// where it is not proved (or w, D or a is outside the engine's range). Pure integer arithmetic.
///
/// From h = B − 1 (the digits the processor writes), each round: the first product's coefficients are at most D·h²
/// (≤ P − 1, P = P1·P2·P3) and T's values at most a·D·h², cut into kt pieces, so T's digits are at most
/// ht = B + kt − 2; the second product's (T_low·N', N' in digits below B) at most D·ht·(B − 1) ≤ P − 1, km pieces,
/// m's digits at most hm = B + km − 2; the third's at most D·hm·(B − 1) ≤ P − 1, and with T's digit added
/// D·hm·(B − 1) + ht, ku pieces, S's digits at most B + ku − 2 ≤ 2(B − 1) (so S's low half is below 2R), U's
/// at most that plus c, B + ku − 1. The round is made again from that h until it no longer grows. Every digit that
/// enters a transform (h, ht, hm) must be below P3, and every K at most [`K_MAX`].
pub fn bound(w: u32, d: usize, a: u64) -> Option<Bound> {
    if !(W_MIN..=W_MAX).contains(&w) || !d.is_power_of_two() || !(D_MIN..=D_MAX).contains(&d) || !(2..=u64::from(u32::MAX)).contains(&a) {
        return None;
    }
    let big_b = 1u128 << w;
    let p = prime_product(3);
    let p3 = u128::from(PRIMES[2]);
    let (dd, aa) = (d as u128, u128::from(a));
    let mut h = big_b - 1;
    for _ in 0..16 {
        let coef = dd * h * h;
        if coef > p - 1 || h >= p3 {
            return None;
        }
        let kt = pieces(aa * coef, w);
        let ht = big_b + u128::from(kt) - 2;
        let cm = dd * ht * (big_b - 1);
        if cm > p - 1 {
            return None;
        }
        let km = pieces(cm, w);
        let hm = big_b + u128::from(km) - 2;
        let cu = dd * hm * (big_b - 1);
        if cu > p - 1 {
            return None;
        }
        let ku = pieces(cu + ht, w);
        let hl = big_b + u128::from(ku) - 2;
        if hl > 2 * (big_b - 1) || ht >= p3 || hm >= p3 || hl + 1 >= p3 || kt.max(km).max(ku) > K_MAX {
            return None;
        }
        if hl < h {
            return Some(Bound { w, d, a, h: h as u64, kt, ht: ht as u64, km, hm: hm as u64, ku, coef });
        }
        h = hl + 1;
    }
    None
}

/// The largest N the bound `b` takes: ⌊R·(2(B − 1) − hm) / (4a·(B − 1))⌋. For N at most this and inputs below 2N
/// the output is below 2N: f·X·Y < 4a·N², m < hm·R/(B − 1), so U = (f·X·Y + m·N)/R < 4a·N²/R + hm·N/(B − 1) ≤ 2N.
pub fn n_limit(b: &Bound) -> Integer {
    let r = Integer::from(1) << (b.w as usize * b.d) as u32;
    let bm1 = (1u64 << b.w) - 1;
    let num = r * (2 * bm1 - b.hm);
    let den = Integer::from(4u32) * b.a * bm1;
    num / den
}

/// The bound for N with base a at digit size w: the least D whose bound holds and whose [`n_limit`] takes N. An error
/// in plain words for an even N, N below 3, or an N above the longest length's limit.
pub fn choose(n: &Integer, a: u64, w: u32) -> Result<Bound> {
    if *n < 3 || n.is_even() {
        return Err(format!("the general engine takes odd N from 3 on, not {}", if *n < 3 { n.to_string() } else { "an even N".into() }));
    }
    let mut d = D_MIN;
    while d <= D_MAX {
        if n.significant_bits() as usize <= w as usize * d {
            let b = bound(w, d, a).ok_or_else(|| format!("the general engine has no proved bound for w = {w}, D = {d}, a = {a}"))?;
            if *n <= n_limit(&b) {
                return Ok(b);
            }
        }
        d *= 2;
    }
    let digits = (f64::from(n.significant_bits()) * 2f64.log10()).ceil() as u64;
    Err(format!(
        "N of about {digits} digits is above the largest the general engine takes with a = {a} ({} bits: D = 2^23 digits of {w} \
         bits, transform length 2^24, the longest the card builds)",
        largest_bits(a, w)
    ))
}

/// The bits of the largest N the engine takes with base a at digit size w (the limit at D = 2^23); 0 where the
/// bound does not hold there.
pub fn largest_bits(a: u64, w: u32) -> u64 {
    bound(w, D_MAX, a).map_or(0, |b| u64::from(n_limit(&b).significant_bits()))
}

/// The D digits (below B) of N and of N' = −1/N mod R.
pub fn modulus_digits(n: &Integer, b: &Bound) -> (Vec<u32>, Vec<u32>) {
    let r = Integer::from(1) << (b.w as usize * b.d) as u32;
    let inv = n.clone().invert(&r).expect("N is odd");
    let np = r - inv;
    (int_to_digits(n, b.w, b.d), int_to_digits(&np, b.w, b.d))
}

// ---------------------------------------------------------------------------------------------------------------
// The plain model of the card's step: the same products (exact, by GMP), the same carries, the same flags.

/// The acyclic product of two digit vectors, every coefficient exact (each below 2^128), padded to `len`.
fn convolution(x: &[u32], y: &[u32], len: usize) -> Vec<u128> {
    let pack = |z: &[u32]| -> Integer {
        let words: Vec<u64> = z.iter().flat_map(|&v| [u64::from(v), 0]).collect();
        Integer::from_digits(&words, Order::Lsf)
    };
    let prod = pack(x) * pack(y);
    let words = prod.to_digits::<u64>(Order::Lsf);
    (0..len)
        .map(|j| {
            let lo = words.get(2 * j).copied().unwrap_or(0);
            let hi = words.get(2 * j + 1).copied().unwrap_or(0);
            u128::from(lo) | u128::from(hi) << 64
        })
        .collect()
}

/// Piece k of v (bits k·w to k·w + w − 1).
fn piece(v: u128, k: u32, w: u32) -> u64 {
    if k * w >= 128 {
        0
    } else {
        ((v >> (k * w)) & ((1u128 << w) - 1)) as u64
    }
}

/// The carries of the kernels for values `v` (index i, zero outside [0, v.len())): s(j) = Σ_k piece(v(j − k), k),
/// digit(j) = (s(j) mod B) + ⌊s(j − 1)/B⌋.
struct Carry<'v> {
    v: &'v [u128],
    k: u32,
    w: u32,
}

impl Carry<'_> {
    fn s(&self, j: i64) -> u64 {
        (0..self.k)
            .filter_map(|k| {
                let i = j - i64::from(k);
                (i >= 0 && (i as usize) < self.v.len()).then(|| piece(self.v[i as usize], k, self.w))
            })
            .sum()
    }
    fn digit(&self, j: i64) -> u32 {
        let mask = (1u64 << self.w) - 1;
        ((self.s(j) & mask) + (self.s(j - 1) >> self.w)) as u32
    }
    /// Whether a value with index in [from, v.len()) does not fit k pieces.
    fn over(&self, from: usize) -> bool {
        self.v[from..].iter().any(|&x| self.k * self.w < 128 && x >> (self.k * self.w) != 0)
    }
    /// Whether anything lands at or above place v.len() (the kernels' top check).
    fn past_top(&self) -> bool {
        let top = self.v.len() as i64;
        if self.s(top - 1) >> self.w != 0 {
            return true;
        }
        (top - i64::from(self.k) + 1..top).filter(|&i| i >= 0).any(|i| (top - i..i64::from(self.k)).any(|k| piece(self.v[i as usize], k as u32, self.w) != 0))
    }
}

/// What the model's step makes: T's 2D digits, m's D digits, U's D digits, the flag, and the largest coefficient of
/// the first product.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trace {
    pub t: Vec<u32>,
    pub m: Vec<u32>,
    pub out: Vec<u32>,
    pub flag: bool,
    pub max_coef: u128,
}

/// The model of the card's step for one number with N's and N''s digits `nd`, `npd` (from [`modulus_digits`]): the
/// inputs x, y (D digits each, any digits up to the bound's h), the factor f (1 or a). Word for word what the card
/// does (digits and flag), as long as every coefficient stays below P1·P2·P3 (the bound).
pub fn model_trace(b: &Bound, nd: &[u32], npd: &[u32], x: &[u32], y: &[u32], f: u64) -> Trace {
    let (d, w) = (b.d, b.w);
    let len = 2 * d;
    let c1 = convolution(x, y, len);
    let max_coef = c1.iter().copied().max().unwrap_or(0);
    let vt: Vec<u128> = c1.iter().map(|&c| c * u128::from(f)).collect();
    let ct = Carry { v: &vt, k: b.kt, w };
    let t: Vec<u32> = (0..len as i64).map(|j| ct.digit(j)).collect();
    let mut flag = ct.over(0) || ct.past_top();
    let c2 = convolution(&t[..d], npd, len);
    let vm = &c2[..d];
    let cm = Carry { v: vm, k: b.km, w };
    let m: Vec<u32> = (0..d as i64).map(|j| cm.digit(j)).collect();
    flag |= cm.over(0);
    let c3 = convolution(&m, nd, len);
    let vu: Vec<u128> = c3.iter().zip(&t).map(|(&c, &tj)| c + u128::from(tj)).collect();
    let cu = Carry { v: &vu, k: b.ku, w };
    let mut out: Vec<u32> = (0..d as i64).map(|q| cu.digit(d as i64 + q)).collect();
    if cu.digit(d as i64 - 1) != 0 {
        out[0] += 1;
    }
    flag |= cu.over((d as i64 - i64::from(b.ku) - 1).max(0) as usize) || cu.past_top();
    Trace { t, m, out, flag, max_coef }
}

/// The model's output digits and flag ([`model_trace`]).
pub fn model_step(b: &Bound, nd: &[u32], npd: &[u32], x: &[u32], y: &[u32], f: u64) -> (Vec<u32>, bool) {
    let tr = model_trace(b, nd, npd, x, y, f);
    (tr.out, tr.flag)
}

// ---------------------------------------------------------------------------------------------------------------
// The card.

const SRC: &str = concat!(include_str!("kernels.cl"), "\n", include_str!("general.cl"));

/// The transform's settings for length `len` with three primes: the table's row where it has one with an outer pass
/// or wholly local up to 2^12; below 2^12 wholly local (one block, the local kernels reading the digits); at 2^13
/// one outer pass of 3 stages and 10 local stages (as the base family's chain). None outside 32 to 2^24.
pub fn general_arith(len: usize) -> Option<Arith> {
    if !len.is_power_of_two() || !(2 * D_MIN..=2 * D_MAX).contains(&len) {
        return None;
    }
    let all = rows(3);
    let r14 = all.iter().find(|a| a.len == 1 << 14)?.clone();
    if let Some(a) = all.iter().find(|a| a.len == len && (!a.outer.is_empty() || a.local <= 12)) {
        return Some(a.clone());
    }
    let ll = len.trailing_zeros();
    Some(if ll <= 12 {
        Arith { len, outer: vec![], local: ll, lwg: if ll >= 12 { 256 } else { 64 }, batch: 1, ..r14 }
    } else {
        Arith { len, outer: vec![3], local: ll - 3, lwg: 64, batch: 1, ..r14 }
    })
}

/// The card memory of a batch of `b` numbers at length `len` (digits D = len/2), with the product's buffers or
/// without, and `bw` words of exponent bits per number, in bytes.
pub fn general_memory(len: usize, b: usize, products: bool, bw: usize) -> u64 {
    let half = len / 2;
    let big = 3 * b * len;
    let words = (4 + usize::from(products)) * b * half + (3 + usize::from(products)) * big + 6 * len + b * bw + b;
    4 * words as u64
}

pub(crate) fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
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

pub(crate) fn inv32(p: u32) -> u32 {
    let mut x = p;
    for _ in 0..5 {
        x = x.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(x)));
    }
    x
}

pub(crate) fn to_mont(x: u64, p: u64) -> u32 {
    (((x % p) << 32) % p) as u32
}

/// A kernel with its global size and its work-group size (None: the driver chooses).
pub(crate) type Kn = (Kernel, usize, Option<usize>);

pub(crate) enum Arg {
    Mem(cl_mem),
    U(cl_uint),
}
use Arg::{Mem, U};

pub(crate) fn kern(prog: &Program, name: &str, args: &[Arg], gws: usize, lws: Option<usize>) -> Result<Kn> {
    let k = Kernel::create(prog, name).map_err(cl_err("making a kernel"))?;
    for (i, arg) in args.iter().enumerate() {
        unsafe {
            match arg {
                Mem(m) => k.set_arg(i as cl_uint, m),
                U(u) => k.set_arg(i as cl_uint, u),
            }
        }
        .map_err(cl_err("setting a kernel argument"))?;
    }
    let lws = lws.or(Some(64).filter(|l| gws.is_multiple_of(*l)));
    Ok((k, gws, lws))
}

pub(crate) fn run(queue: &CommandQueue, k: &Kn) -> Result<()> {
    unsafe { queue.enqueue_nd_range_kernel(k.0.get(), 1, ptr::null(), &k.1, k.2.as_ref().map_or(ptr::null(), |x| x as *const usize), &[]) }
        .map(drop)
        .map_err(cl_err("running a kernel"))
}

/// The programs built on each card, kept for the next chain: by the card's context and the whole build options (the
/// length's settings, the batch and the digit size). A kept program holds its context, so a context's handle is
/// not reused while it is in this list. At most [`PROGRAMS_KEPT`] are kept; past that the oldest are dropped (a
/// chain holds its own).
struct Kept {
    progs: Vec<(usize, String, Arc<Program>)>,
    /// Programs built, per context (test-visible).
    built: Vec<(usize, u64)>,
}

static KEPT: Mutex<Kept> = Mutex::new(Kept { progs: Vec::new(), built: Vec::new() });

/// Programs kept at most over all cards.
const PROGRAMS_KEPT: usize = 24;

/// The programs of these build options on the context: taken from those kept, or built and kept.
fn programs(ctx: &Context, opts: &[String]) -> Result<Vec<Arc<Program>>> {
    let key = ctx.get() as usize;
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let mut out = Vec::with_capacity(opts.len());
    for o in opts {
        if let Some((_, _, p)) = kept.progs.iter().find(|(c, s, _)| *c == key && s == o) {
            out.push(Arc::clone(p));
            continue;
        }
        let p = Arc::new(Program::create_and_build_from_source(ctx, SRC, o).map_err(|log| format!("graphics card: building the kernels failed:\n{log}"))?);
        match kept.built.iter_mut().find(|(c, _)| *c == key) {
            Some((_, n)) => *n += 1,
            None => kept.built.push((key, 1)),
        }
        if kept.progs.len() >= PROGRAMS_KEPT {
            kept.progs.remove(0);
        }
        kept.progs.push((key, o.clone(), Arc::clone(&p)));
        out.push(p);
    }
    Ok(out)
}

/// Test hook: the general engine's programs built on this card's context so far.
#[doc(hidden)]
pub fn general_compiles(card: &Card) -> u64 {
    let key = card.general_parts().0.get() as usize;
    let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    kept.built.iter().find(|(c, _)| *c == key).map_or(0, |(_, n)| *n)
}

/// The programs, buffers and kernels of one batch.
struct Setup {
    progs: Vec<Arc<Program>>,
    /// The main program's index in `progs`, and the outer and middle passes' (None without them).
    outer: Option<usize>,
    mid: Option<usize>,
    zx: Buffer<cl_uint>,
    zy: Option<Buffer<cl_uint>>,
    bits: Buffer<cl_uint>,
    flags: Buffer<cl_uint>,
    am: Buffer<cl_uint>,
    twf: Buffer<cl_uint>,
    twi: Buffer<cl_uint>,
    square: Vec<Kn>,
    gtcar: Kn,
    rest: Vec<Kn>,
    product: Vec<Kn>,
    /// T's halves, m, the transforms of N and N' and the product's second transform (kept alive while the kernels
    /// hold them).
    _bufs: Vec<Buffer<cl_uint>>,
}

/// Test hook: a fault in the card's chain: at step `step` (counted over the chain's steps, the check's included),
/// before it, digit `digit` of lane `lane` changes by `delta` (as a 32-bit word).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DigitFault {
    pub lane: usize,
    pub step: u64,
    pub digit: usize,
    pub delta: i64,
}

/// Test hook: a systematic fault, the same at every step of one lane (the chain's and the check's), as a wrong
/// program or a broken card would make it: `Digit` changes digit `digit` before every step in a way that keeps the
/// digit inside its bound (so no kernel flags it: the general engine clears the digit's lowest bit, the three-term
/// path negates it); `Base` makes the card multiply by `base` where the lane's base is due (a wrong factor, every
/// step).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Systematic {
    Digit { lane: usize, digit: usize },
    Base { lane: usize, base: u64 },
}

/// The verdict of one number: whether a^(N−1) ≡ 1 (mod N), the residue a^(N−1) mod N, and the counts
/// (`gerbicz_checks` 1 where the card's chain was checked; `fft_fallbacks` or `gerbicz_failures` 1 where the number
/// went to GMP).
#[derive(Clone, Debug, PartialEq)]
pub struct Verdict {
    pub prp: bool,
    pub residue: Integer,
    pub stats: ArithStats,
}

/// A batch of residues on the card, one modulus per lane, all of D digits: the chain x ← x²·a^bit (and products) in
/// Montgomery form, with the processor's copy of the digits and values.
pub struct GeneralChain<'c> {
    card: &'c Card,
    b: Bound,
    arith: Arith,
    batch: usize,
    used: usize,
    bw: usize,
    moduli: Vec<Integer>,
    /// The base a of each lane (the factor of a step whose bit is 1).
    bases: Vec<u64>,
    /// R mod N and 1/R mod N per lane.
    rm: Vec<Integer>,
    ri: Vec<Integer>,
    host: Vec<Vec<u32>>,
    host_fresh: bool,
    card_fresh: bool,
    values: Vec<Option<Integer>>,
    failed: Vec<bool>,
    stats: Vec<ArithStats>,
    steps_done: u64,
    fault: Option<DigitFault>,
    every: Option<Systematic>,
    set: Setup,
}

impl<'c> GeneralChain<'c> {
    /// A chain for the moduli `ns` (1 to `batch` of them, each odd and taken by [`choose`] with base a at 30 bits per
    /// digit; the batch's D is the largest any of them needs), its kernels built for `batch` numbers and calls of up
    /// to `block` steps.
    pub fn new(card: &'c Card, ns: &[Integer], a: u64, batch: usize, block: u64) -> Result<GeneralChain<'c>> {
        Self::new_bases(card, ns, &vec![a; ns.len()], batch, block)
    }

    /// [`GeneralChain::new`] at D digits (a power of two whose bound takes every N of `ns`).
    pub fn new_at(card: &'c Card, ns: &[Integer], a: u64, d: usize, batch: usize, block: u64) -> Result<GeneralChain<'c>> {
        Self::new_at_bases(card, ns, &vec![a; ns.len()], d, batch, block)
    }

    /// [`GeneralChain::new`] with a base per number (`bases[i]` for `ns[i]`, each from 2 to 2^32 − 1): the bound is
    /// the one of the largest base, which takes every smaller base too (each value with a smaller factor is smaller),
    /// so every N must be within the limit of the largest base.
    pub fn new_bases(card: &'c Card, ns: &[Integer], bases: &[u64], batch: usize, block: u64) -> Result<GeneralChain<'c>> {
        let amax = bases.iter().copied().max().unwrap_or(2);
        let mut d = D_MIN;
        for n in ns {
            d = d.max(choose(n, amax, W_MAX)?.d);
        }
        Self::new_at_bases(card, ns, bases, d, batch, block)
    }

    /// [`GeneralChain::new_bases`] at D digits.
    pub fn new_at_bases(card: &'c Card, ns: &[Integer], bases: &[u64], d: usize, batch: usize, block: u64) -> Result<GeneralChain<'c>> {
        if ns.is_empty() || ns.len() > batch {
            return Err(format!("graphics card: {} numbers in a batch of {batch}", ns.len()));
        }
        if bases.len() != ns.len() || bases.iter().any(|&x| x < 2) {
            return Err(format!("graphics card: {} bases for {} numbers, each 2 or more", bases.len(), ns.len()));
        }
        let a = bases.iter().copied().max().expect("not empty");
        let b = bound(W_MAX, d, a).ok_or_else(|| format!("graphics card: the general engine has no proved bound at D = {d} with a = {a}"))?;
        let lim = n_limit(&b);
        if let Some(n) = ns.iter().find(|n| **n < 3 || n.is_even() || **n > lim) {
            return Err(format!("graphics card: N of {} bits is not an odd number from 3 to the limit of D = {d}", n.significant_bits()));
        }
        let arith = general_arith(2 * d).ok_or("graphics card: no length for this D")?;
        let bw = (block as usize).div_ceil(32).max(1);
        let lanes: Vec<&Integer> = (0..batch).map(|i| &ns[if i < ns.len() { i } else { 0 }]).collect();
        let digits: Vec<(Vec<u32>, Vec<u32>)> = lanes.par_iter().map(|n| modulus_digits(n, &b)).collect();
        let fas: Vec<u32> = (0..batch).map(|i| bases[if i < ns.len() { i } else { 0 }] as u32).collect();
        let set = Self::load(card, &b, &arith, batch, bw, &digits, &fas)?;
        let r = Integer::from(1) << (b.w as usize * d) as u32;
        let (rm, ri): (Vec<Integer>, Vec<Integer>) =
            ns.par_iter().map(|n| (Integer::from(&r % n), r.clone().invert(n).expect("N is odd"))).unzip();
        let one0 = int_to_digits(&rm[0], b.w, d);
        let mut ch = GeneralChain {
            card,
            b,
            arith,
            batch,
            used: ns.len(),
            bw,
            moduli: ns.to_vec(),
            bases: bases.to_vec(),
            rm,
            ri,
            host: vec![one0; batch],
            host_fresh: true,
            card_fresh: false,
            values: vec![None; ns.len()],
            failed: vec![false; ns.len()],
            stats: vec![ArithStats::default(); ns.len()],
            steps_done: 0,
            fault: None,
            every: None,
            set,
        };
        for lane in 0..ch.used {
            ch.set_one(lane)?;
        }
        Ok(ch)
    }

    /// Builds the programs, buffers and kernels and the transforms of N and N'.
    fn load(card: &Card, b: &Bound, a: &Arith, batch: usize, bw: usize, nds: &[(Vec<u32>, Vec<u32>)], fas: &[u32]) -> Result<Setup> {
        let (ctx, queue, device) = card.general_parts();
        let (len, half, npr) = (a.len, a.len / 2, 3usize);
        let len_log = len.trailing_zeros();
        let lfirst = a.outer.is_empty();
        let memory = device.global_mem_size().map_err(cl_err("asking the memory"))?;
        let need = general_memory(len, batch, false, bw);
        if need > memory {
            return Err(format!(
                "graphics card: a batch of {batch} numbers at length {len} needs {} MB of card memory; the card has {} MB",
                need >> 20,
                memory >> 20
            ));
        }
        let max_alloc = device.max_mem_alloc_size().map_err(cl_err("asking the largest allocation"))?;
        if 4 * (npr * batch * len) as u64 > max_alloc {
            return Err(format!(
                "graphics card: a batch of {batch} numbers at length {len} needs one buffer of {} MB; the card's largest \
                 allocation is {} MB (a smaller batch fits)",
                (4 * (npr * batch * len) as u64) >> 20,
                max_alloc >> 20
            ));
        }
        let max_wg = device.max_work_group_size().map_err(cl_err("asking the work-group size"))?;
        let lmem = device.local_mem_size().map_err(cl_err("asking the local memory"))?;
        let lnp = (1u64 << a.local) + ((1u64 << a.local) >> 5);
        let lneed = if lfirst { 8 * lnp } else { 4 * lnp };
        if a.lwg > max_wg || lneed > lmem {
            return Err(format!("graphics card: the kernels need {} threads per group and {lneed} bytes of local memory; the card has {max_wg} and {lmem}", a.lwg));
        }
        let (p1, p2, p3) = (PRIMES[0], PRIMES[1], PRIMES[2]);
        let leninv = |p: u64| powmod(len as u64, p - 2, p);
        let sc = |p: u64| to_mont(to_mont(leninv(p), p) as u64, p);
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        let c13 = to_mont(p1 % p3, p3);
        let g3 = to_mont(powmod(p1 % p3 * (p2 % p3) % p3, p3 - 2, p3), p3);
        // The K·2^m numbers' options (NK, J2, D, Q0, LB) are needed by kernels.cl and not used by this engine.
        let opts_base = format!(
            "-DP1={p1}u -DP2={p2}u -DNK={NK} -DJ2={J2} -DLEN_LOG={len_log} -DB={batch} -DD=21 -DQ0={} -DLB={LB} \
             -DP1INV={}u -DP2INV={}u -DSC1={}u -DSC2={}u -DG12={g12}u -DP3={p3}u -DP3INV={}u -DSC3={}u -DC13={c13}u -DG3={g3}u \
             -DGW={}",
            (half / 21).max(1),
            inv32(p1 as u32),
            inv32(p2 as u32),
            sc(p1),
            sc(p2),
            inv32(p3 as u32),
            sc(p3),
            b.w
        );
        let r = a.outer.first().copied().unwrap_or(0);
        let mid = a.outer.get(1).copied();
        let mut opts = vec![format!("{opts_base} -DLOGM={s} -DLS={s} -DLWG={}{}", a.lwg, if lfirst { " -DLFIRST" } else { "" }, s = a.local)];
        if !lfirst {
            opts.push(format!("{opts_base} -DLOGR={r}"));
        }
        if let Some(r2) = mid {
            opts.push(format!("{opts_base} -DLOGR={r2}"));
        }
        let progs = programs(ctx, &opts)?;
        let mk = |count: usize| -> Result<Buffer<cl_uint>> {
            unsafe { Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, count.max(1), ptr::null_mut()) }.map_err(|e| {
                format!(
                    "graphics card: making a buffer of {} MB for a batch of {batch} numbers at length {len} ({} MB in all) failed: {e}",
                    (4 * count as u64) >> 20,
                    need >> 20
                )
            })
        };
        let zx = mk(batch * half)?;
        let tl = mk(batch * half)?;
        let th = mk(batch * half)?;
        let mut mz = mk(batch * half)?;
        let am = mk(npr * batch * len)?;
        let nh = mk(npr * batch * len)?;
        let nph = mk(npr * batch * len)?;
        let bits = mk(batch * bw)?;
        let mut flags = mk(batch)?;
        let mut fab = mk(batch)?;
        let (twf, twi) = general_twiddles(len, 3);
        let mut twfb = mk(twf.len())?;
        let mut twib = mk(twi.len())?;
        unsafe {
            queue.enqueue_write_buffer(&mut flags, CL_BLOCKING, 0, &vec![0u32; batch], &[]).map_err(cl_err("writing flags"))?;
            queue.enqueue_write_buffer(&mut fab, CL_BLOCKING, 0, fas, &[]).map_err(cl_err("writing the bases"))?;
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).map_err(cl_err("writing twiddles"))?;
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).map_err(cl_err("writing twiddles"))?;
        }
        let (zxm, tlm, thm, mzm, amm, nhm, nphm, bm, fm, tfm, tim) =
            (zx.get(), tl.get(), th.get(), mz.get(), am.get(), nh.get(), nph.get(), bits.get(), flags.get(), twfb.get(), twib.get());
        let main = &progs[0];
        let (outer, midp) = (if lfirst { None } else { Some(1) }, mid.map(|_| 2));
        let gloc = npr * batch * (len >> a.local) * a.lwg;
        let gouter = npr * batch * (len >> r);
        // The forward transform of digits `src` into `dst` up to the local steps (nothing with LFIRST, where the local
        // kernels read the digits), and the inverse passes after them.
        let fwd_to = |src: cl_mem, dst: cl_mem| -> Result<Vec<Kn>> {
            let mut v = Vec::new();
            if let Some(o) = outer {
                v.push(kern(&progs[o], "fwd0", &[Mem(src), Mem(dst), Mem(tfm)], gouter, None)?);
            }
            if let (Some(m), Some(r2)) = (midp, mid) {
                v.push(kern(&progs[m], "fwd", &[Mem(dst), Mem(tfm), U(a.local)], npr * batch * (len >> r2), None)?);
            }
            Ok(v)
        };
        let inv_back = || -> Result<Vec<Kn>> {
            let mut v = Vec::new();
            if let (Some(m), Some(r2)) = (midp, mid) {
                v.push(kern(&progs[m], "inv", &[Mem(amm), Mem(tim), U(a.local)], npr * batch * (len >> r2), None)?);
            }
            if let Some(o) = outer {
                v.push(kern(&progs[o], "inv", &[Mem(amm), Mem(tim), U(len_log - r)], gouter, None)?);
            }
            Ok(v)
        };
        // The transforms of N and N': their digits through mz, the forward passes and the local forward steps.
        for (i, dst) in [nhm, nphm].into_iter().enumerate() {
            let words: Vec<u32> = nds.iter().flat_map(|(n, np)| if i == 0 { n.clone() } else { np.clone() }).collect();
            unsafe { queue.enqueue_write_buffer(&mut mz, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing N"))?;
            let mut ks = fwd_to(mzm, dst)?;
            ks.push(kern(main, "lfwdc", &[Mem(dst), Mem(tfm), Mem(mzm)], gloc, Some(a.lwg))?);
            for k in &ks {
                run(queue, k)?;
            }
            queue.finish().map_err(cl_err("waiting for the card"))?;
        }
        let cat = |parts: Vec<Vec<Kn>>| -> Vec<Kn> { parts.into_iter().flatten().collect() };
        let square = cat(vec![fwd_to(zxm, amm)?, vec![kern(main, "lsq", &[Mem(amm), Mem(tfm), Mem(tim), Mem(zxm)], gloc, Some(a.lwg))?], inv_back()?]);
        let gtcar = kern(
            main,
            "gtcar",
            &[Mem(amm), Mem(tlm), Mem(thm), Mem(bm), Mem(fm), U(bw as cl_uint), U(0), U(1), Mem(fab.get()), U(b.kt)],
            batch * (len / 16),
            None,
        )?;
        let rest = cat(vec![
            fwd_to(tlm, amm)?,
            vec![kern(main, "lmulc", &[Mem(amm), Mem(nphm), Mem(tfm), Mem(tim), Mem(tlm)], gloc, Some(a.lwg))?],
            inv_back()?,
            vec![kern(main, "gmcar", &[Mem(amm), Mem(mzm), Mem(fm), U(b.km)], batch * (half / 16), None)?],
            fwd_to(mzm, amm)?,
            vec![kern(main, "lmulc", &[Mem(amm), Mem(nhm), Mem(tfm), Mem(tim), Mem(mzm)], gloc, Some(a.lwg))?],
            inv_back()?,
            vec![kern(main, "gucar", &[Mem(amm), Mem(tlm), Mem(thm), Mem(zxm), Mem(fm), U(b.ku)], batch * (half / 16), None)?],
        ]);
        Ok(Setup {
            progs,
            outer,
            mid: midp,
            zx,
            zy: None,
            bits,
            flags,
            am,
            twf: twfb,
            twi: twib,
            square,
            gtcar,
            rest,
            product: Vec::new(),
            _bufs: vec![tl, th, mz, nh, nph, fab],
        })
    }

    /// The product's buffers and kernels, made the first time a product is asked for.
    fn product_kernels(&mut self) -> Result<()> {
        if self.set.zy.is_some() {
            return Ok(());
        }
        let card = self.card;
        let (ctx, _, device) = card.general_parts();
        let (a, batch) = (&self.arith, self.batch);
        let (len, half) = (a.len, a.len / 2);
        let memory = device.global_mem_size().map_err(cl_err("asking the memory"))?;
        let need = general_memory(len, batch, true, self.bw);
        if need > memory {
            return Err(format!("graphics card: products of a batch of {batch} at length {len} need {} MB of card memory", need >> 20));
        }
        let mk = |count: usize| -> Result<Buffer<cl_uint>> {
            unsafe { Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, count.max(1), ptr::null_mut()) }.map_err(cl_err("making a buffer"))
        };
        let zy = mk(batch * half)?;
        let b2 = mk(3 * batch * len)?;
        let s = &self.set;
        let (zxm, zym, amm, b2m, tfm, tim) = (s.zx.get(), zy.get(), s.am.get(), b2.get(), s.twf.get(), s.twi.get());
        let lfirst = a.outer.is_empty();
        let r = a.outer.first().copied().unwrap_or(0);
        let gloc = 3 * batch * (len >> a.local) * a.lwg;
        let gouter = 3 * batch * (len >> r);
        let mut v = Vec::new();
        if let Some(o) = s.outer {
            v.push(kern(&s.progs[o], "fwd0", &[Mem(zxm), Mem(amm), Mem(tfm)], gouter, None)?);
            v.push(kern(&s.progs[o], "fwd0", &[Mem(zym), Mem(b2m), Mem(tfm)], gouter, None)?);
        }
        if let (Some(m), Some(&r2)) = (s.mid, a.outer.get(1)) {
            for buf in [amm, b2m] {
                v.push(kern(&s.progs[m], "fwd", &[Mem(buf), Mem(tfm), U(a.local)], 3 * batch * (len >> r2), None)?);
            }
        }
        v.push(kern(&s.progs[0], "lmul", &[Mem(amm), Mem(b2m), Mem(tfm), Mem(tim), Mem(zxm), Mem(zym)], gloc, Some(a.lwg))?);
        if let (Some(m), Some(&r2)) = (s.mid, a.outer.get(1)) {
            v.push(kern(&s.progs[m], "inv", &[Mem(amm), Mem(tim), U(a.local)], 3 * batch * (len >> r2), None)?);
        }
        if !lfirst {
            let o = s.outer.expect("an outer pass");
            v.push(kern(&s.progs[o], "inv", &[Mem(amm), Mem(tim), U(len.trailing_zeros() - r)], gouter, None)?);
        }
        self.set.product = v;
        self.set.zy = Some(zy);
        self.set._bufs.push(b2);
        Ok(())
    }

    /// The bound of the batch.
    pub fn bound(&self) -> &Bound {
        &self.b
    }

    /// The numbers in the batch.
    pub fn used(&self) -> usize {
        self.used
    }

    /// The base of a lane.
    pub fn base(&self, lane: usize) -> u64 {
        self.bases[lane]
    }

    /// N of a lane.
    pub fn modulus(&self, lane: usize) -> &Integer {
        &self.moduli[lane]
    }

    /// The lane's counts.
    pub fn stats(&self, lane: usize) -> ArithStats {
        self.stats[lane]
    }

    /// Test hook: the fault of the next steps (see [`DigitFault`]).
    #[doc(hidden)]
    pub fn inject(&mut self, f: DigitFault) {
        self.fault = Some(f);
    }

    /// Test hook: a systematic fault from now on (see [`Systematic`]).
    #[doc(hidden)]
    pub fn systematic(&mut self, s: Systematic) -> Result<()> {
        if let Systematic::Base { lane, base } = s {
            let fas: Vec<u32> = (0..self.batch).map(|i| if i == lane { base as u32 } else { self.bases[if i < self.used { i } else { 0 }] as u32 }).collect();
            let (_, queue, _) = self.card.general_parts();
            unsafe { queue.enqueue_write_buffer(&mut self.set._bufs[5], CL_BLOCKING, 0, &fas, &[]) }.map_err(cl_err("writing the bases"))?;
        }
        self.every = Some(s);
        Ok(())
    }

    fn sync_host(&mut self) -> Result<()> {
        if !self.host_fresh {
            let card = self.card;
        let (_, queue, _) = card.general_parts();
            let half = self.b.d;
            let mut words = vec![0u32; self.batch * half];
            unsafe { queue.enqueue_read_buffer(&self.set.zx, CL_BLOCKING, 0, &mut words, &[]) }.map_err(cl_err("reading digits"))?;
            self.host = words.chunks(half).map(|c| c.to_vec()).collect();
            self.host_fresh = true;
        }
        Ok(())
    }

    fn sync_card(&mut self) -> Result<()> {
        if !self.card_fresh {
            let card = self.card;
        let (_, queue, _) = card.general_parts();
            let words: Vec<u32> = self.host.iter().flatten().copied().collect();
            unsafe { queue.enqueue_write_buffer(&mut self.set.zx, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing digits"))?;
            self.card_fresh = true;
        }
        Ok(())
    }

    /// The lane's residue becomes x (0 ≤ x < N); a failed lane is usable again.
    pub fn set(&mut self, lane: usize, x: &Integer) -> Result<()> {
        assert!(*x >= 0 && *x < self.moduli[lane], "graphics card: residue out of range");
        self.sync_host()?;
        let xr = Integer::from(x * &self.rm[lane]) % &self.moduli[lane];
        self.host[lane] = int_to_digits(&xr, self.b.w, self.b.d);
        self.card_fresh = false;
        self.values[lane] = Some(x.clone());
        self.failed[lane] = false;
        Ok(())
    }

    /// The lane's residue becomes 1.
    pub fn set_one(&mut self, lane: usize) -> Result<()> {
        self.set(lane, &Integer::from(1u32))
    }

    /// Test hook: lane `lane` holds these D digits (each up to the bound's h) as they are; its value is read back as
    /// their value times 1/R mod N.
    #[doc(hidden)]
    pub fn set_digits(&mut self, lane: usize, z: &[u32]) -> Result<()> {
        if z.len() != self.b.d || z.iter().any(|&v| u64::from(v) > self.b.h) {
            return Err(format!("graphics card: a start of {} digits outside 0 to {}", z.len(), self.b.h));
        }
        self.sync_host()?;
        self.host[lane] = z.to_vec();
        self.card_fresh = false;
        self.values[lane] = None;
        self.failed[lane] = false;
        Ok(())
    }

    /// Test hook: the lane's digits as the card holds them.
    #[doc(hidden)]
    pub fn digits(&mut self, lane: usize) -> Result<Vec<u32>> {
        self.sync_host()?;
        Ok(self.host[lane].clone())
    }

    /// The lane's residue in [0, N).
    pub fn get(&mut self, lane: usize) -> Result<Integer> {
        if let Some(v) = &self.values[lane] {
            return Ok(v.clone());
        }
        self.sync_host()?;
        let (host, ri, moduli, w) = (&self.host, &self.ri, &self.moduli, self.b.w);
        let got: Vec<Integer> = (0..self.used).into_par_iter().map(|l| digits_to_int(&host[l], w) * &ri[l] % &moduli[l]).collect();
        for (slot, v) in self.values.iter_mut().zip(got) {
            *slot = Some(v);
        }
        Ok(self.values[lane].clone().expect("just made"))
    }

    /// Whether a kernel flagged this lane since its last `set`.
    pub fn failed(&mut self, lane: usize) -> Result<bool> {
        Ok(self.failed[lane])
    }

    /// Reads and clears the flags; marks the lanes flagged.
    fn read_flags(&mut self, was: &[bool], count: u64) -> Result<()> {
        let card = self.card;
        let (_, queue, _) = card.general_parts();
        let mut f = vec![0u32; self.batch];
        unsafe { queue.enqueue_read_buffer(&self.set.flags, CL_BLOCKING, 0, &mut f, &[]) }.map_err(cl_err("reading flags"))?;
        if f.iter().any(|&x| x != 0) {
            let zero = vec![0u32; self.batch];
            unsafe { queue.enqueue_write_buffer(&mut self.set.flags, CL_BLOCKING, 0, &zero, &[]) }.map_err(cl_err("writing flags"))?;
        }
        for lane in 0..self.used {
            if was[lane] {
                continue;
            }
            self.stats[lane].fft_squarings += count;
            if f[lane] != 0 {
                self.failed[lane] = true;
            }
        }
        Ok(())
    }

    /// Steps of one call to the card (at most 32·bw), then its flags.
    fn run_steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        let count = (range.end - range.start) as usize;
        if count == 0 {
            return Ok(());
        }
        self.sync_card()?;
        let mut words = vec![0u32; self.batch * self.bw];
        for lane in 0..self.batch {
            let src = if lane < self.used { lane } else { 0 };
            for (j, i) in range.clone().enumerate() {
                if bit(src, i) {
                    words[lane * self.bw + j / 32] |= 1 << (j % 32);
                }
            }
        }
        let was = self.failed.clone();
        let card = self.card;
        let (_, queue, _) = card.general_parts();
        unsafe { queue.enqueue_write_buffer(&mut self.set.bits, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing the exponent's bits"))?;
        let s = &self.set;
        for i in 0..count as u32 {
            for k in &s.square {
                run(queue, k)?;
            }
            unsafe { s.gtcar.0.set_arg(6, &i) }.map_err(cl_err("setting a kernel argument"))?;
            run(queue, &s.gtcar)?;
            for k in &s.rest {
                run(queue, k)?;
            }
            if i % 16 == 15 {
                queue.flush().map_err(cl_err("flushing"))?;
            }
        }
        queue.flush().map_err(cl_err("flushing"))?;
        self.host_fresh = false;
        self.values.iter_mut().for_each(|v| *v = None);
        self.read_flags(&was, count as u64)?;
        self.steps_done += count as u64;
        Ok(())
    }

    /// Steps x ← x²·a^(bit(lane, i)) for i in `range`, in order, in every lane.
    pub fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        if let Some(Systematic::Digit { lane, digit }) = self.every {
            for i in range {
                self.sync_host()?;
                self.host[lane][digit] &= !1;
                self.card_fresh = false;
                self.values[lane] = None;
                self.run_steps(i..i + 1, bit)?;
            }
            return Ok(());
        }
        let call = 32 * self.bw as u64;
        let mut i = range.start;
        while i < range.end {
            let mut end = range.end.min(i + call);
            // A fault due inside this call: run up to it, change the digit, go on.
            if let Some(f) = self.fault {
                if let Some(off) = f.step.checked_sub(self.steps_done).filter(|&o| o < end - i) {
                    self.run_steps(i..i + off, bit)?;
                    i += off;
                    self.sync_host()?;
                    let v = &mut self.host[f.lane][f.digit];
                    *v = (i64::from(*v) + f.delta) as u32;
                    self.card_fresh = false;
                    self.values[f.lane] = None;
                    self.fault = None;
                    end = range.end.min(i + call);
                }
            }
            self.run_steps(i..end, bit)?;
            i = end;
        }
        Ok(())
    }

    /// x ← x·y mod N in every lane (y in [0, N), one per lane in use), by the card's product.
    pub fn multiply(&mut self, ys: &[Integer]) -> Result<()> {
        if ys.len() != self.used {
            return Err(format!("graphics card: {} factors for {} numbers", ys.len(), self.used));
        }
        let (rm, moduli, w, d) = (&self.rm, &self.moduli, self.b.w, self.b.d);
        let zs: Vec<Vec<u32>> = ys.iter().enumerate().map(|(l, y)| int_to_digits(&(Integer::from(y * &rm[l]) % &moduli[l]), w, d)).collect();
        self.multiply_digits(&zs)
    }

    /// Test hook: x ← Mont(x, y) in every lane with the second factor's digits as they are (each up to h).
    #[doc(hidden)]
    pub fn multiply_digits(&mut self, ys: &[Vec<u32>]) -> Result<()> {
        if ys.len() != self.used || ys.iter().any(|z| z.len() != self.b.d || z.iter().any(|&v| u64::from(v) > self.b.h)) {
            return Err("graphics card: factors of the wrong length or outside the bound".into());
        }
        self.product_kernels()?;
        self.sync_card()?;
        let words: Vec<u32> = (0..self.batch).flat_map(|l| ys[if l < self.used { l } else { 0 }].iter().copied()).collect();
        let card = self.card;
        let (_, queue, _) = card.general_parts();
        let zy = self.set.zy.as_mut().expect("made");
        unsafe { queue.enqueue_write_buffer(zy, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing digits"))?;
        let s = &self.set;
        let zero = 0u32;
        unsafe { s.gtcar.0.set_arg(7, &zero) }.map_err(cl_err("setting a kernel argument"))?;
        for k in s.product.iter().chain([&s.gtcar]).chain(&s.rest) {
            run(queue, k)?;
        }
        let one = 1u32;
        unsafe { s.gtcar.0.set_arg(7, &one) }.map_err(cl_err("setting a kernel argument"))?;
        queue.flush().map_err(cl_err("flushing"))?;
        self.host_fresh = false;
        self.values.iter_mut().for_each(|v| *v = None);
        let was = self.failed.clone();
        self.read_flags(&was, 0)
    }
}

/// What one checkpoint product (reading the batch back, its conversions and the GMP products) costs in steps of the
/// card's batch: sets the blocks. An estimate, not measured in a recorded test; it does not touch the check's
/// soundness.
pub const PRODUCT_COST: f64 = 60.0;

/// The blocks (t, L) of a checked test with `bits` bits of exponent (every lane's that long).
pub fn blocks(bits: u64) -> (u64, u64) {
    chain_blocks(bits.max(2), bits.max(2), PRODUCT_COST)
}

/// The blocks (t, L) of a checked chain whose exponents have from `min_bits` (at least 2) to `max_bits` bits, one
/// checkpoint costing about `cost` steps: t about √(max_bits/cost), but **t ≥ 2 and L < min_bits**. Both are what
/// make the Gerbicz–Li check compare two different computations. With t = 1 the check's L steps from d_0·a^0 = 1
/// with the bits of S = E are the chain itself, step for step, so an error that repeats (a wrong program, a broken
/// unit) repeats in both and passes. With t ≥ 2 and every exponent longer than L, some chunk c_i (i < t − 1) is not
/// zero, so S_lo ≠ c_(t−1) and the check's last L steps differ from the chain's last block in their bits (and as a
/// rule in their start, d_(t−1)·a^(S_hi) against y_(t−1)).
pub fn chain_blocks(max_bits: u64, min_bits: u64, cost: f64) -> (u64, u64) {
    assert!(min_bits >= 2 && max_bits >= min_bits, "chain_blocks({max_bits}, {min_bits})");
    let mut t = ((max_bits as f64 / cost).sqrt().round() as u64).max(2);
    // L = ⌈max/t⌉ ≤ min − 1.
    t = t.max(max_bits.div_ceil(min_bits - 1)).min(max_bits);
    (t, max_bits.div_ceil(t))
}

/// [`chain_blocks`] for these exponents (each of [`EXP_MIN_BITS`] bits or more).
pub(crate) fn exp_blocks(exps: &[Integer], cost: f64) -> Result<(u64, u64)> {
    let max = exps.iter().map(|e| u64::from(e.significant_bits())).max().unwrap_or(0);
    let min = exps.iter().map(|e| u64::from(e.significant_bits())).min().unwrap_or(0);
    if min < u64::from(EXP_MIN_BITS) {
        return Err(format!("graphics card: an exponent of {min} bits in a checked chain (the least is {EXP_MIN_BITS})"));
    }
    Ok(chain_blocks(max, min, cost))
}

/// The checked Fermat test to base a of each N of `ns` (odd, each taken by [`choose`]; at most `batch` of them,
/// tested together at the largest D any needs) on the card: per N whether a^(N−1) ≡ 1 (mod N), the residue and the
/// counts. The case E = N − 1 of [`power_checked_general`].
pub fn fermat_checked_general(card: &Card, ns: &[Integer], a: u64, batch: usize) -> Result<Vec<Verdict>> {
    fermat_checked_general_with(card, ns, a, batch, None)
}

/// [`fermat_checked_general`] with a test fault in the chain (see [`power_checked_general_with`]).
#[doc(hidden)]
pub fn fermat_checked_general_with(card: &Card, ns: &[Integer], a: u64, batch: usize, fault: Option<DigitFault>) -> Result<Vec<Verdict>> {
    let jobs: Vec<PowerJob> = ns.iter().map(|n| PowerJob { n: n.clone(), a, e: Integer::from(n - 1u32) }).collect();
    let got = power_checked_general_with(card, &jobs, batch, fault)?;
    Ok(got.into_iter().map(|p| Verdict { prp: p.residue == 1u32, residue: p.residue, stats: p.stats }).collect())
}

/// One power of a batch: a^E mod N for an odd N, a base a from 2 to 2^32 − 1 and an exponent E ≥ 1.
#[derive(Clone, Debug, PartialEq)]
pub struct PowerJob {
    pub n: Integer,
    pub a: u64,
    pub e: Integer,
}

/// The result of one checked power: a^E mod N and the counts (`gerbicz_checks` 1 where the card's chain was checked;
/// `fft_fallbacks` or `gerbicz_failures` 1 where the number went to GMP).
#[derive(Clone, Debug, PartialEq)]
pub struct Power {
    pub residue: Integer,
    pub stats: ArithStats,
}

/// The checked power a^E mod N of each job on the card, at most `batch` of them in one chain at the largest D any
/// needs, each with its own base and exponent. Refused (an error, nothing run): E = 0, a base below 2 or at or above
/// 2^32, an N that is even, below 3, or above the limit of the batch's **largest** base (the bound of the batch).
pub fn power_checked_general(card: &Card, jobs: &[PowerJob], batch: usize) -> Result<Vec<Power>> {
    power_checked_general_with(card, jobs, batch, None)
}

/// [`power_checked_general`] with a test fault in the chain.
///
/// **The chain.** E by left-to-right binary exponentiation, y ← y²·a^bit (a the lane's own base, the kernels'
/// factor per lane), every exponent written with T bits (T the longest of the batch). With (t, L) =
/// [`chain_blocks`] (t ≥ 2 and L shorter than every exponent of the batch) the bits are read as t·L bits from the
/// top (the leading steps where every lane holds 1 skipped), in t chunks c_i of L bits: y_(i+1) = y_i^(2^L)·a^(c_i),
/// y_0 = 1. **The check (Gerbicz–Li).** d_i = d_(i−1)·y_i mod N with GMP (d_0 = 1); then d_t =
/// (d_(t−1)·a^(S_hi))^(2^L)·a^(S_lo) with S = Σ c_i = S_hi·2^L + S_lo: L more steps on the card from
/// d_(t−1)·a^(S_hi), the factor taken at the bits of S_lo − s, times a^s with GMP, s the lowest
/// [`CHECK_BASE_BITS`] bits of S_lo (or 2^z where they are zero; see `checked_chain`). A wrong residue anywhere
/// breaks the identity except by a chance of about 1/N; a zero d_t is a failed check. The conditions on t and L make
/// the check's steps differ from the chain's, so an error that repeats at every step is caught too, and the
/// processor's a^(S_hi) and a^s make the base itself enter the identity (a card multiplying by a wrong factor at
/// every step computes a true power of the wrong base, which the card's steps alone cannot see). **Results.** A lane flagged by a kernel or failing the check is computed with GMP
/// (`fft_fallbacks` or `gerbicz_failures` 1) and takes GMP's residue; otherwise the residue is y_t from a checked
/// chain. **Shared factors.** A job with gcd(a, N) > 1 never goes on the card (its chain would reach a d_t that is
/// not a unit, which the check could not tell from a fault): it is computed with GMP before the chain and counted as
/// a fallback (`fft_fallbacks` 1), not as a failed check. With gcd(a, N) = 1 every y_i and d_i is a unit, so a zero
/// d_t can only come from a fault. An exponent shorter than [`EXP_MIN_BITS`] bits is computed with GMP too (a few
/// products; a fallback). A base at or above N needs nothing more: the factor a enters the step as it is, inside the
/// bound. N below [`MIN_BITS`] bits is refused. An empty call gives an empty result. The fault's lane counts the jobs
/// put on the card.
#[doc(hidden)]
pub fn power_checked_general_with(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>) -> Result<Vec<Power>> {
    power_general(card, jobs, batch, fault, None)
}

/// [`power_checked_general`] with a systematic test fault (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_general_systematic(card: &Card, jobs: &[PowerJob], batch: usize, s: Systematic) -> Result<Vec<Power>> {
    power_general(card, jobs, batch, None, Some(s))
}

fn power_general(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>, sys: Option<Systematic>) -> Result<Vec<Power>> {
    // The same refusals as the chain's (a base, an exponent or an N the engine does not take), before any job goes
    // to GMP; N against the limit of the batch's largest base.
    let amax = jobs.iter().map(|j| j.a).max().unwrap_or(2);
    for j in jobs {
        if j.e < 1 {
            return Err("graphics card: the general engine's power needs an exponent of 1 or more".into());
        }
        if j.a < 2 {
            return Err(format!("graphics card: base {} (the general engine takes 2 to 2^32 - 1)", j.a));
        }
        if j.n.significant_bits() < MIN_BITS {
            return Err(format!("graphics card: N of {} bits (the card's checked powers take {MIN_BITS} bits or more)", j.n.significant_bits()));
        }
        choose(&j.n, amax, W_MAX)?;
    }
    // On the card: a base prime to N and an exponent of EXP_MIN_BITS bits or more. Otherwise GMP (a fallback).
    let coprime: Vec<bool> = jobs
        .iter()
        .map(|j| j.e.significant_bits() >= EXP_MIN_BITS && Integer::from(j.n.gcd_ref(&Integer::from(j.a))) == 1u32)
        .collect();
    let on_card: Vec<PowerJob> = jobs.iter().zip(&coprime).filter(|(_, &c)| c).map(|(j, _)| j.clone()).collect();
    let mut card_out = if on_card.is_empty() { Vec::new() } else { power_on_card(card, &on_card, batch, fault, sys)? }.into_iter();
    let mut out = Vec::with_capacity(jobs.len());
    for (j, &c) in jobs.iter().zip(&coprime) {
        if c {
            out.push(card_out.next().expect("one result per job on the card"));
        } else {
            let residue = Integer::from(j.a).pow_mod(&j.e, &j.n).expect("positive modulus");
            out.push(Power { residue, stats: ArithStats { fft_fallbacks: 1, ..ArithStats::default() } });
        }
    }
    Ok(out)
}

/// The chain and check of [`power_checked_general_with`] for jobs whose base is prime to N.
fn power_on_card(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>, sys: Option<Systematic>) -> Result<Vec<Power>> {
    let moduli: Vec<Integer> = jobs.iter().map(|j| j.n.clone()).collect();
    let bases: Vec<u64> = jobs.iter().map(|j| j.a).collect();
    let exps: Vec<Integer> = jobs.iter().map(|j| j.e.clone()).collect();
    let (t, l) = exp_blocks(&exps, PRODUCT_COST)?;
    let mut ch = GeneralChain::new_bases(card, &moduli, &bases, batch, l)?;
    if let Some(f) = fault {
        ch.inject(f);
    }
    if let Some(s) = sys {
        ch.systematic(s)?;
    }
    checked_chain(&mut ch, &moduli, &bases, &exps, t, l)
}

/// A batch of residues on the card that steps x ← x²·a^bit per lane: what the checked power needs of a chain (the
/// general engine's and the three-term path's, `crate::sparse`).
pub(crate) trait PowerChain {
    fn used(&self) -> usize;
    fn failed(&mut self, lane: usize) -> Result<bool>;
    fn get(&mut self, lane: usize) -> Result<Integer>;
    fn set(&mut self, lane: usize, x: &Integer) -> Result<()>;
    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()>;
    fn stats(&self, lane: usize) -> ArithStats;
}

impl PowerChain for GeneralChain<'_> {
    fn used(&self) -> usize {
        GeneralChain::used(self)
    }
    fn failed(&mut self, lane: usize) -> Result<bool> {
        GeneralChain::failed(self, lane)
    }
    fn get(&mut self, lane: usize) -> Result<Integer> {
        GeneralChain::get(self, lane)
    }
    fn set(&mut self, lane: usize, x: &Integer) -> Result<()> {
        GeneralChain::set(self, lane, x)
    }
    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        GeneralChain::steps(self, range, bit)
    }
    fn stats(&self, lane: usize) -> ArithStats {
        GeneralChain::stats(self, lane)
    }
}

/// The chain and Gerbicz–Li check of [`power_checked_general_with`] on any [`PowerChain`] whose lanes hold the
/// moduli, bases and exponents given (bases prime to their N), with blocks (t, L).
pub(crate) fn checked_chain<C: PowerChain>(ch: &mut C, moduli: &[Integer], bases: &[u64], exps: &[Integer], t: u64, l: u64) -> Result<Vec<Power>> {
    let bits = exps.iter().map(|e| u64::from(e.significant_bits())).max().unwrap_or(1).max(1);
    // The conditions of a true check (see `chain_blocks`); refused rather than run unchecked.
    if t < 2 || t * l < bits || exps.iter().any(|e| u64::from(e.significant_bits()) <= l) {
        return Err(format!("graphics card: blocks t = {t}, L = {l} do not give a true check for exponents of up to {bits} bits"));
    }
    let used = ch.used();
    let total = t * l;
    let skip = total - bits;
    let bit_of = |e: &Integer, i: u64| -> bool {
        let pos = total - 1 - i;
        pos < bits && e.get_bit(pos as u32)
    };
    let all_failed = |ch: &mut C| -> Result<bool> {
        for lane in 0..used {
            if !ch.failed(lane)? {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let mut d: Vec<Integer> = vec![Integer::from(1u32); used];
    let mut before = d.clone();
    let mut end = d.clone();
    let mut sums: Vec<Integer> = vec![Integer::new(); used];
    for block in 0..t {
        ch.steps((block * l).max(skip)..(block + 1) * l, &|lane, i| bit_of(&exps[lane], i))?;
        if all_failed(ch)? {
            break;
        }
        for lane in 0..used {
            let lo = (t - 1 - block) * l;
            let chunk = Integer::from(&exps[lane] >> lo as u32).keep_bits(l as u32);
            sums[lane] += chunk;
            if ch.failed(lane)? {
                continue;
            }
            let y = ch.get(lane)?;
            if block == t - 1 {
                before[lane] = d[lane].clone();
                end[lane] = y.clone();
            }
            d[lane] *= &y;
            d[lane] %= &moduli[lane];
        }
    }
    let mut lost = vec![false; used];
    for (lane, x) in lost.iter_mut().enumerate() {
        *x = ch.failed(lane)?;
    }
    // The check's own steps take the bits of S_lo except its lowest z; a^(those z bits) is the processor's (a short
    // power with GMP). So the base enters the identity through the processor as well as the card: a card that
    // multiplies by a wrong factor at every step, chain and check alike, keeps the chain consistent with itself
    // (it computes a true power of the wrong base) and would pass a check whose every factor is the card's.
    // The processor's part is never empty: S mod 2^z, or 2^z where those bits are zero and S_lo reaches 2^z; where
    // S_lo is 0, S_hi ≥ 1 (an exponent longer than L has a chunk below the last that is not zero) and the base
    // enters through a^(S_hi). (The hunts' exponents, such as (N − 1)/2 of gm-norm, are sparse: their sums often
    // end in many zero bits.)
    let z = l.min(CHECK_BASE_BITS);
    let low: Vec<Integer> = sums
        .iter()
        .map(|s| {
            let lw = Integer::from(s.keep_bits_ref(z as u32));
            let s_lo = Integer::from(s.keep_bits_ref(l as u32));
            if lw == 0u32 && s_lo >= (Integer::from(1) << z as u32) {
                Integer::from(1) << z as u32
            } else {
                lw
            }
        })
        .collect();
    let s_lo: Vec<Integer> = sums.iter().zip(&low).map(|(s, lw)| Integer::from(s.keep_bits_ref(l as u32)) - lw).collect();
    for lane in (0..used).filter(|&lane| !lost[lane]) {
        let s_hi = Integer::from(&sums[lane] >> l as u32);
        let n = &moduli[lane];
        let mut start = Integer::from(bases[lane]).pow_mod(&s_hi, n).expect("positive modulus");
        start *= &before[lane];
        start %= n;
        ch.set(lane, &start)?;
    }
    if !all_failed(ch)? {
        ch.steps(0..l, &|lane, i| s_lo[lane].get_bit((l - 1 - i) as u32))?;
    }
    let mut out = Vec::with_capacity(used);
    for lane in 0..used {
        let mut stats = ch.stats(lane);
        let n = &moduli[lane];
        let gmp = || Integer::from(bases[lane]).pow_mod(&exps[lane], n).expect("positive modulus");
        let failed = ch.failed(lane)?;
        let residue = if lost[lane] || failed {
            stats.fft_fallbacks = 1;
            gmp()
        } else {
            stats.gerbicz_checks = 1;
            let mut right = ch.get(lane)?;
            right *= Integer::from(bases[lane]).pow_mod(&low[lane], n).expect("positive modulus");
            right %= n;
            if right != d[lane] || d[lane].is_zero() {
                stats.gerbicz_failures = 1;
                gmp()
            } else {
                end[lane].clone()
            }
        };
        out.push(Power { residue, stats });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------------------------
// Batches for the hunts.

/// The most numbers [`general_batch`] gives.
pub const BATCH_CAP: usize = 32;

/// The largest batch the card's memory takes for numbers of `bits` bits with base a (products included, and the
/// exponent bits of a test of that size): the most b up to [`BATCH_CAP`] whose [`general_memory`] fits the card's
/// memory and whose largest buffer (three arrays of the length per number) fits its largest allocation, the same
/// two checks a chain makes. At least 1 (a size the card cannot take at all is refused when the chain is made).
pub fn general_batch(card: &Card, bits: u64, a: u64) -> usize {
    let (_, _, device) = card.general_parts();
    let memory = device.global_mem_size().unwrap_or(0);
    let max_alloc = device.max_mem_alloc_size().unwrap_or(0);
    general_batch_for(bits, a, memory, max_alloc)
}

/// [`general_batch`] for a card of `memory` bytes whose largest allocation is `max_alloc` bytes (no call to the card).
pub fn general_batch_for(bits: u64, a: u64, memory: u64, max_alloc: u64) -> usize {
    let n = (Integer::from(1) << bits.clamp(2, u64::from(u32::MAX)) as u32) - 1u32;
    let Ok(b) = choose(&n, a.max(2), W_MAX) else { return 1 };
    let len = 2 * b.d;
    let bw = (blocks(bits).1 as usize).div_ceil(32).max(1);
    let fits = |k: usize| general_memory(len, k, true, bw) <= memory && 4 * (3 * k * len) as u64 <= max_alloc;
    (1..=BATCH_CAP).rev().find(|&k| fits(k)).unwrap_or(1)
}

/// The result of one number of a batch for the hunts: what the use decides, the residue it was decided from, and the
/// counts (a flagged or failed lane already answered by GMP).
#[derive(Clone, Debug, PartialEq)]
pub struct Outcome<T> {
    pub result: T,
    pub residue: Integer,
    pub stats: ArithStats,
}

/// The jobs in batches of [`general_batch`] at the largest size and base among them (the order kept).
fn in_batches(card: &Card, jobs: &[PowerJob]) -> Result<Vec<Power>> {
    let mut out = Vec::with_capacity(jobs.len());
    if jobs.is_empty() {
        return Ok(out);
    }
    let bits = jobs.iter().map(|j| u64::from(j.n.significant_bits())).max().unwrap_or(2);
    let amax = jobs.iter().map(|j| j.a).max().unwrap_or(2);
    let size = general_batch(card, bits, amax);
    for part in jobs.chunks(size) {
        out.extend(power_checked_general(card, part, size)?);
    }
    Ok(out)
}

/// The spiral kinds' test (gspiral, gspiral-mirror, gmult, espiral): Fermat's test to base 3 with the verdict of
/// `kt_core::kind::cm_proof::prp_checked` — true for a probable prime. N below 5 or even is decided on the
/// processor as that function does (2 and 3 true; 0, 1, 4 and every other even N false; the residue GMP's, 0 for
/// N = 0), and so is an odd N below the floor of [`MIN_BITS`] bits (3^(N−1) mod N with GMP); both counted as a
/// fallback.
pub fn fermat_batch(card: &Card, ns: &[Integer]) -> Result<Vec<Outcome<bool>>> {
    let tiny = |n: &Integer| *n < 5 || n.is_even();
    let small = |n: &Integer| tiny(n) || n.significant_bits() < MIN_BITS;
    let jobs: Vec<PowerJob> = ns.iter().filter(|n| !small(n)).map(|n| PowerJob { n: n.clone(), a: 3, e: Integer::from(n - 1u32) }).collect();
    let mut got = in_batches(card, &jobs)?.into_iter();
    Ok(ns
        .iter()
        .map(|n| {
            if small(n) {
                let residue = if *n > 1 { Integer::from(3).pow_mod(&Integer::from(n - 1u32), n).unwrap_or_default() } else { Integer::new() };
                let result = if tiny(n) { *n == 2 || *n == 3 } else { residue == 1u32 };
                Outcome { result, residue, stats: ArithStats { fft_fallbacks: 1, ..ArithStats::default() } }
            } else {
                let p = got.next().expect("one result per number on the card");
                Outcome { result: p.residue == 1u32, residue: p.residue, stats: p.stats }
            }
        })
        .collect())
}

/// Fermat's test to base 3 of each N with GMP on the processor (counted as fallbacks): the last resort where the card
/// could not answer.
pub fn fermat_on_processor(ns: &[Integer]) -> Vec<Outcome<bool>> {
    ns.par_iter()
        .map(|n| {
            let tiny = *n < 5 || n.is_even();
            let residue = if *n > 1 { Integer::from(3).pow_mod(&Integer::from(n - 1u32), n).unwrap_or_default() } else { Integer::new() };
            let result = if tiny { *n == 2 || *n == 3 } else { residue == 1u32 };
            Outcome { result, residue, stats: ArithStats { fft_fallbacks: 1, ..ArithStats::default() } }
        })
        .collect()
}

/// The roof's and gm-norm's test: r = a^((N−1)/2) mod N with each number's base a (Jacobi (a/N) = −1, chosen by the
/// caller); the result is r = N − 1, which proves N prime (Proth); anything else proves it composite (Euler). Each
/// N odd, of [`MIN_BITS`] bits or more; one number refused (below the floor, above the limit) refuses the whole
/// call (an error, nothing answered), as on the three-term path.
pub fn half_power_batch(card: &Card, jobs: &[(Integer, u64)]) -> Result<Vec<Outcome<bool>>> {
    let pj: Vec<PowerJob> = jobs.iter().map(|(n, a)| PowerJob { n: n.clone(), a: *a, e: Integer::from(n - 1u32) >> 1u32 }).collect();
    let got = in_batches(card, &pj)?;
    Ok(got
        .into_iter()
        .zip(jobs)
        .map(|(p, (n, _))| Outcome { result: p.residue == Integer::from(n - 1u32), residue: p.residue, stats: p.stats })
        .collect())
}

/// What c = a^((N−1)/3) mod N says for em-norm.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cubic {
    /// c² + c + 1 ≡ 0 (mod N): N is prime (Pocklington, F = 3^h > √N).
    Prime,
    /// c = 1: a is a cubic residue; nothing is decided, the next base is to be tried.
    NextBase,
    /// Anything else: N is composite.
    Composite,
}

/// em-norm's test: c = a^((N−1)/3) mod N with each number's base a (2, 5, 7, 11, …, chosen by the caller) and what
/// it says ([`Cubic`]). Each N odd, of [`MIN_BITS`] bits or more, with 3 dividing N − 1; one number refused refuses
/// the whole call, as in [`half_power_batch`].
pub fn third_power_batch(card: &Card, jobs: &[(Integer, u64)]) -> Result<Vec<Outcome<Cubic>>> {
    if let Some((n, _)) = jobs.iter().find(|(n, _)| !Integer::from(n - 1u32).is_divisible_u(3)) {
        return Err(format!("graphics card: N - 1 is not divisible by 3 for N of {} bits", n.significant_bits()));
    }
    let pj: Vec<PowerJob> = jobs.iter().map(|(n, a)| PowerJob { n: n.clone(), a: *a, e: Integer::from(n - 1u32) / 3u32 }).collect();
    let got = in_batches(card, &pj)?;
    Ok(got
        .into_iter()
        .zip(jobs)
        .map(|(p, (n, _))| {
            let c = &p.residue;
            let result = if *c == 1u32 {
                Cubic::NextBase
            } else if (Integer::from(c.square_ref()) + c + 1u32).is_divisible(n) {
                Cubic::Prime
            } else {
                Cubic::Composite
            };
            Outcome { result, residue: p.residue, stats: p.stats }
        })
        .collect())
}

// ---------------------------------------------------------------------------------------------------------------
// The device of the hunts of the sparse and spiral kinds.

/// The largest base a hunt gives the engine: em-norm's bases are the primes up to 1000 other than 3 (a gm-norm base of
/// Jacobi −1 is found far below); the sizes the device takes and its batch are those of this base, which holds for
/// every smaller one.
pub const HUNT_BASE_MAX: u64 = 1000;

/// The pre-hunt check: a chain of `steps` steps x ← x²·a^bit on the card for the hunt's numbers `ns` with their bases
/// (a random start and random bits per lane, from a seed made of the numbers), each lane compared with GMP. An error
/// in plain words when a lane differs or is flagged: the card's arithmetic at this size is not to be trusted.
pub fn check_general(card: &Card, ns: &[Integer], bases: &[u64], steps: u64) -> Result<()> {
    if ns.is_empty() || ns.len() != bases.len() {
        return Err("graphics card: the general engine's check needs one base per number".into());
    }
    let mut ch = GeneralChain::new_bases(card, ns, bases, ns.len(), steps.max(1))?;
    let mut seed = ns.iter().fold(0x51_7CC1_B727_220Au64, |s, n| s ^ u64::from(n.significant_bits()).rotate_left(17) ^ n.to_u64_wrapping());
    let mut next = || {
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    let mut xs = Vec::with_capacity(ns.len());
    for (lane, n) in ns.iter().enumerate() {
        let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| next()).collect();
        let x = Integer::from_digits(&words, rug::integer::Order::Lsf) % n;
        ch.set(lane, &x)?;
        xs.push(x);
    }
    let pattern: Vec<u64> = (0..ns.len()).map(|_| next()).collect();
    let bit = |lane: usize, i: u64| (pattern[lane] >> (i % 64)) & 1 == 1;
    ch.steps(0..steps, &bit)?;
    for (lane, n) in ns.iter().enumerate() {
        let mut want = xs[lane].clone();
        for i in 0..steps {
            want.square_mut();
            if bit(lane, i) {
                want *= bases[lane];
            }
            want %= n;
        }
        if ch.failed(lane)? || ch.get(lane)? != want {
            return Err(format!(
                "graphics card: the general engine differs from GMP after {steps} steps (a number of {} bits, base {}); \
                 the card's arithmetic is not to be trusted",
                n.significant_bits(),
                bases[lane]
            ));
        }
    }
    Ok(())
}

/// The share of a test's time spent in its squarings (the rest: the check's products and its last L steps, the
/// readings and the work on the processor), a rough factor from short runs; the trial's rate is scaled by it.
pub const GENERAL_WHOLE_TEST_FACTOR: f64 = 0.85;

/// The card's rate from [`general_trial`]: its report and whether the rate is from whole tests (false: from part of
/// a test, an estimate).
pub struct GeneralTrial {
    pub report: DeviceReport,
    pub whole: bool,
}

/// A short trial of the card's rate for a hunt whose numbers are like `ns` (a few of the hunt's, one base a), on a
/// batch of [`general_batch`] numbers (the given ones repeated). A few steps are timed first; when a whole test of
/// the batch fits in about 3 × `secs` seconds, the batch's whole checked tests are made (Fermat's test to base 3 of
/// each, as a hunt makes them) and the rate is the batch over their time, measured. Otherwise the batch makes steps
/// for about `secs` seconds, its last state checked against GMP, and the rate is batch × steps per second / the bits
/// of the exponent × [`GENERAL_WHOLE_TEST_FACTOR`]: an estimate from part of a test.
pub fn general_trial(card: &Card, ns: &[Integer], a: u64, secs: f64) -> Result<GeneralTrial> {
    let bits = ns.iter().map(|n| u64::from(n.significant_bits())).max().ok_or("graphics card: no number for the trial")?;
    let batch = general_batch(card, bits, HUNT_BASE_MAX);
    let lanes: Vec<Integer> = (0..batch).map(|i| ns[i % ns.len()].clone()).collect();
    let mut ch = GeneralChain::new_bases(card, &lanes, &vec![a; batch], batch, 64)?;
    let d = ch.bound().d;
    let report = |rate: f64| DeviceReport {
        name: card.info().name.clone(),
        batch,
        arith: format!("general engine, D = {d} digits of 30 bits, three-prime transform of length {}", 2 * d),
        trial: vec![(batch, rate)],
        tests_per_second: rate,
    };
    let starts: Vec<Integer> = lanes.iter().map(|n| Integer::from(n / 3u32) + 7u32).collect();
    for (l, x) in starts.iter().enumerate() {
        ch.set(l, x)?;
    }
    let no = |_: usize, _: u64| false;
    let probe = 8u64;
    let t = std::time::Instant::now();
    ch.steps(0..probe, &no)?;
    ch.get(0)?;
    let per = t.elapsed().as_secs_f64().max(1e-9) / probe as f64;
    if per * bits as f64 <= 3.0 * secs {
        // Whole tests: the batch's checked Fermat tests, their verdicts compared with GMP's.
        drop(ch);
        let t = std::time::Instant::now();
        let got = fermat_batch(card, &lanes)?;
        let seconds = t.elapsed().as_secs_f64().max(1e-9);
        for (n, o) in ns.iter().zip(&got) {
            if o.result != Integer::from(3).pow_mod(&Integer::from(n - 1u32), n).is_ok_and(|r| r == 1u32) {
                return Err(format!(
                    "graphics card: the general engine's trial test of a number of {} bits differs from GMP; the card's \
                     arithmetic is not to be trusted",
                    n.significant_bits()
                ));
            }
        }
        return Ok(GeneralTrial { report: report(batch as f64 / seconds), whole: true });
    }
    let steps = ((secs / per) as u64).clamp(8, 1_000_000);
    let t = std::time::Instant::now();
    ch.steps(0..steps, &no)?;
    let last = ch.get(batch - 1)?;
    let seconds = t.elapsed().as_secs_f64().max(1e-9);
    let total = probe + steps;
    let want = starts[batch - 1].clone().pow_mod(&(Integer::from(1) << total as u32), &lanes[batch - 1]).expect("positive modulus");
    if ch.failed(batch - 1)? || last != want {
        return Err(format!(
            "graphics card: the general engine's trial differs from GMP after {total} steps (batch {batch}, {bits} bits); \
             the card's arithmetic is not to be trusted"
        ));
    }
    let rate = batch as f64 * steps as f64 / seconds / bits as f64 * GENERAL_WHOLE_TEST_FACTOR;
    Ok(GeneralTrial { report: report(rate), whole: false })
}

// The card as the general device of a hunt of the sparse or spiral family (`kt_core::device::GeneralDevice`): the
/// batches of [`fermat_batch`], [`half_power_batch`] and [`third_power_batch`], one call at a time.
pub struct GeneralCardDevice {
    card: Mutex<Card>,
    name: String,
}

impl GeneralCardDevice {
    pub fn new(card: Card) -> Self {
        let name = card.info().name.clone();
        GeneralCardDevice { card: Mutex::new(card), name }
    }

    fn card(&self) -> Result<std::sync::MutexGuard<'_, Card>> {
        self.card.lock().map_err(|_| format!("graphics card {}: its lock was poisoned by an earlier failure", self.name))
    }
}

impl FermatDevice for GeneralCardDevice {
    fn name(&self) -> String {
        self.name.clone()
    }
    fn accepts(&self, _form: &Form) -> bool {
        false
    }
    fn fermat(&self, _forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        Err(format!("device {}: made for a hunt of the sparse or spiral family, it does not test K*2^m-1", self.name))
    }
    fn general(&self) -> Option<&dyn GeneralDevice> {
        Some(self)
    }
}

impl GeneralDevice for GeneralCardDevice {
    fn general_name(&self) -> String {
        self.name.clone()
    }
    /// N of [`MIN_BITS`] bits or more up to the general engine's limit: every such number is taken by the general
    /// engine, and those of a sparse shape inside the three-term path's bound go there instead (`crate::sparse`),
    /// those of a spiral kind inside the base-z path's bound to it (`crate::spiral`), so the answer holds for all
    /// three. Smaller numbers go to the processor.
    fn takes(&self, bits: u64, a: u64) -> bool {
        (2..1 << 32).contains(&a) && bits >= u64::from(MIN_BITS) && bits <= largest_bits(a.max(HUNT_BASE_MAX), W_MAX)
    }
    fn batch(&self, bits: u64) -> usize {
        self.card().map_or(1, |c| general_batch(&c, bits, HUNT_BASE_MAX))
    }
    /// The numbers the base-z path takes (`crate::spiral::routes` with base 3: gspiral, gspiral-mirror and espiral
    /// numbers with a primitive generator, inside its bound; the search stops after a few numbers in a row of no
    /// spiral shape) go there, the rest (gmult among them) to the general engine; the results in the caller's order.
    /// The fallback is narrow: a number the base-z path cannot hold goes to the general engine, and only numbers the
    /// general engine also fails on are decided on the processor.
    fn fermat3(&self, ns: &[Integer]) -> Result<Vec<(bool, ArithStats)>> {
        let card = self.card()?;
        let general = |xs: &[Integer]| -> Result<Vec<Outcome<bool>>> { Ok(fermat_batch(&card, xs).unwrap_or_else(|_| fermat_on_processor(xs))) };
        let routes = crate::spiral::routes(ns, 3);
        let (mut zs, mut zl, mut gs) = (Vec::new(), Vec::new(), Vec::new());
        for (n, r) in ns.iter().zip(&routes) {
            match r {
                crate::spiral::Route::Lane(l) => {
                    zs.push(n.clone());
                    zl.push((**l).clone());
                }
                _ => gs.push(n.clone()),
            }
        }
        let mut z = if zs.is_empty() { Vec::new() } else { crate::spiral::fermat_planned_or(&card, &zs, zl, &general).unwrap_or_else(|_| fermat_on_processor(&zs)) }.into_iter();
        let mut g = if gs.is_empty() { Vec::new() } else { general(&gs)? }.into_iter();
        Ok(routes
            .iter()
            .map(|r| if matches!(r, crate::spiral::Route::Lane(_)) { z.next() } else { g.next() }.expect("one result per number"))
            .map(|o| (o.result, o.stats))
            .collect())
    }
    fn half_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(bool, ArithStats)>> {
        let card = self.card()?;
        let got = routed(jobs, |js| crate::sparse::half_power_batch(&card, js), |js| half_power_batch(&card, js))?;
        Ok(got.into_iter().map(|o| (o.result, o.stats)).collect())
    }
    fn third_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(Integer, ArithStats)>> {
        let card = self.card()?;
        let got = routed(jobs, |js| crate::sparse::third_power_batch(&card, js), |js| third_power_batch(&card, js))?;
        Ok(got.into_iter().map(|o| (o.residue, o.stats)).collect())
    }
}

/// The jobs the three-term path takes (`crate::sparse::takes`) to `sparse`, the rest to `general`; the results in
/// the jobs' order.
fn routed<T>(
    jobs: &[(Integer, u64)],
    sparse: impl FnOnce(&[(Integer, u64)]) -> Result<Vec<Outcome<T>>>,
    general: impl FnOnce(&[(Integer, u64)]) -> Result<Vec<Outcome<T>>>,
) -> Result<Vec<Outcome<T>>> {
    let three: Vec<bool> = jobs.par_iter().map(|(n, a)| crate::sparse::takes(n, *a)).collect();
    let pick = |want: bool| -> Vec<(Integer, u64)> { jobs.iter().zip(&three).filter(|(_, &s)| s == want).map(|(j, _)| j.clone()).collect() };
    let (sj, gj) = (pick(true), pick(false));
    let mut s = if sj.is_empty() { Vec::new() } else { sparse(&sj)? }.into_iter();
    let mut g = if gj.is_empty() { Vec::new() } else { general(&gj)? }.into_iter();
    Ok(three.iter().map(|&t| if t { s.next() } else { g.next() }.expect("one result per job")).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The carries keep the value: Σ digit(j)·B^j = Σ v_i·B^i for values at the largest K pieces hold, every digit
    /// at most B + K − 2. Needs no card.
    #[test]
    fn carries_keep_the_value() {
        let w = 30;
        for k in 1..=5u32 {
            let top = if k * w >= 128 { u128::MAX } else { (1u128 << (k * w)) - 1 };
            let v: Vec<u128> = (0..40).map(|i| if i % 3 == 0 { top } else { top / (i as u128 + 1) }).collect();
            let c = Carry { v: &v, k, w };
            assert!(!c.over(0));
            let digits: Vec<u32> = (0..(v.len() as i64 + i64::from(k) + 1)).map(|j| c.digit(j)).collect();
            assert!(digits.iter().all(|&dg| u64::from(dg) <= (1u64 << w) + u64::from(k) - 2), "k = {k}");
            let mut want = Integer::new();
            for (i, &x) in v.iter().enumerate() {
                want += Integer::from(x) << (w as usize * i) as u32;
            }
            assert_eq!(digits_to_int(&digits, w), want, "k = {k}");
        }
    }
}
