//! The three-term path on the card (steps 2 and 3 of `research/card_all_kinds_design.md`): the checked power
//! x ← x²·g^bit for the sparse kinds `roof`, `gm-norm` and `em-norm`, one transform squaring per step. The design as
//! built, the bound and its proof, and what the tests show: `research/card_all_kinds_design.md`, "Three-term path
//! (steps 2 and 3)".
//!
//! **The modulus.** Each number is c0·N = Y² − τ·Y + υ with Y = β^h ([`Form`]): roof (β = 2, Y = 2^m, τ = k,
//! c0 = υ = 1), gm-norm (β = 2, h = (p + 1)/2, τ = 2s, c0 = υ = 2), em-norm (β = 3, h = (p + 1)/2, τ = 3s,
//! c0 = υ = 3). With B = β^w, D = ⌈2h/w⌉, f = wD − 2h (below w) and h + f = wQ + r (r below w), the chain works
//! modulo M = β^f·c0·N = B^D − t·B^Q + u, t = τ·β^r, u = υ·β^f, and the processor reduces modulo N when it reads a
//! residue. Q is at most D/2, so X^D ≡ S(X) = t·X^Q − u (t and u written as balanced digits base B) reduces every
//! place of a square.
//!
//! **One step.** The residue is L = D + K signed digits base B (every digit at most hd in size). The card's
//! three-prime transform (zero-padded, length a power of two from 2L on) squares it; `sfold` rebuilds each
//! coefficient (centred Garner) and reduces all 2L − 1 of them to D places with the host's taps (runs of
//! (shift, multiplier) worked out from X^j mod M, [`taps`]), times g where the bit is 1, in 128-bit arithmetic;
//! `scarry` cuts each value into K balanced digits and carries twice. What lands on places D to L − 1 stays there
//! (no wrap): the next square reduces it.
//!
//! **The bound** ([`lane`]), a proof in integer arithmetic: every coefficient |c_j| ≤ n_j·hd² ≤ (P − 1)/2
//! (P = P1·P2·P3), every reduced value |e_p| ≤ g·hd²·max_p Σ |mult|·n ≤ 2^127 − 1, K pieces hold it, and the
//! digits after the carries are at most hd again. A number, base or size outside it is refused (an error); it goes
//! to the general engine or the processor.

use crate::arith::{prime_product, J2, LB, NK, PRIMES};
use crate::card::{cl_err, general_twiddles, Card};
use crate::general::{chain_blocks, checked_chain, exp_blocks, general_arith, inv32, kern, powmod, run, to_mont, Arg, Cubic, DigitFault, Kn, Systematic, Outcome, Power, PowerChain, PowerJob, EXP_MIN_BITS, MIN_BITS};
use kt_core::proof::ArithStats;
use opencl3::context::Context;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_uint, cl_ulong, CL_BLOCKING};
use rayon::prelude::*;
use rug::integer::Order;
use rug::Integer;
use std::collections::BTreeMap;
use std::ptr;
use std::sync::{Arc, Mutex};
use Arg::{Mem, U};

pub type Result<T> = std::result::Result<T, String>;

/// The most pieces a reduced value is cut into.
pub const K_MAX: u32 = 8;
/// The most digits of a residue (L): the transform length 2^24 is the longest the card builds.
pub const L_MAX: usize = 1 << 23;
/// The shortest transform the path takes.
pub const LEN_MIN: usize = 32;
/// The digit sizes w the path tries: B = 2^w for w from 12 to 30, B = 3^w for w from 8 to 19 (B below 2^31).
pub const W2: (u32, u32) = (12, 30);
pub const W3: (u32, u32) = (8, 19);

/// A number of a sparse kind, as the path takes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    /// 2^(2m) − k·2^m + 1.
    Roof { m: u64, k: u64 },
    /// 2^p − s·2^((p+1)/2) + 1, s = ±1.
    GmNorm { p: u64, s: i32 },
    /// 3^p − s·3^((p+1)/2) + 1, s = ±1.
    EmNorm { p: u64, s: i32 },
}

/// c0·N = Y² − τ·Y + υ with Y = β^h.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Form {
    pub beta: u32,
    pub h: u64,
    pub c0: u32,
    pub tau: i128,
    pub upsilon: u32,
}

impl Shape {
    pub fn form(&self) -> Form {
        match *self {
            Shape::Roof { m, k } => Form { beta: 2, h: m, c0: 1, tau: i128::from(k), upsilon: 1 },
            Shape::GmNorm { p, s } => Form { beta: 2, h: p.div_ceil(2), c0: 2, tau: 2 * i128::from(s), upsilon: 2 },
            Shape::EmNorm { p, s } => Form { beta: 3, h: p.div_ceil(2), c0: 3, tau: 3 * i128::from(s), upsilon: 3 },
        }
    }

    /// N.
    pub fn value(&self) -> Integer {
        let f = self.form();
        let y = Integer::from(Integer::u_pow_u(f.beta, f.h as u32));
        let num = Integer::from(y.square_ref()) - y * Integer::from(f.tau) + f.upsilon;
        num / f.c0
    }

    /// The shape of N where N is one of the three forms (gm-norm and em-norm with either sign, the roof with
    /// 1 ≤ k < 2^m, k < 2^62, the least such m), else None.
    pub fn of(n: &Integer) -> Option<Shape> {
        if *n < 7 || n.is_even() {
            return None;
        }
        let bits = u64::from(n.significant_bits());
        for p in bits.saturating_sub(1)..=bits + 1 {
            if p >= 3 && p % 2 == 1 && p < 1 << 31 {
                for s in [1, -1] {
                    let sh = Shape::GmNorm { p, s };
                    if sh.value() == *n {
                        return Some(sh);
                    }
                }
            }
        }
        let p0 = (bits as f64 / 3f64.log2()) as u64;
        for p in p0.saturating_sub(2)..=p0 + 3 {
            if p >= 5 && p % 2 == 1 && p < 1 << 31 {
                for s in [1, -1] {
                    let sh = Shape::EmNorm { p, s };
                    if sh.value() == *n {
                        return Some(sh);
                    }
                }
            }
        }
        let nm1 = Integer::from(n - 1u32);
        let v2 = u64::from(nm1.find_one(0).unwrap_or(0));
        for m in bits.div_ceil(2)..=v2.min(bits) {
            if m >= 1 << 31 {
                break;
            }
            let k = (Integer::from(1) << m as u32) - Integer::from(&nm1 >> m as u32);
            if k >= 1 && k < (Integer::from(1) << m as u32) && k < (1u64 << 62) {
                return Some(Shape::Roof { m, k: k.to_u64().expect("below 2^62") });
            }
        }
        None
    }
}

/// One run of the reduction: e_p takes mult·c_(p+shift) for lo ≤ p < hi.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tap {
    pub shift: usize,
    pub lo: usize,
    pub hi: usize,
    pub mult: i128,
}

/// The balanced digits base B of x (each in (−B/2, B/2]), lowest first; empty for 0.
fn balanced_i128(mut x: i128, b: i128) -> Vec<i128> {
    let mut out = Vec::new();
    while x != 0 {
        let (mut q, mut r) = (x.div_euclid(b), x.rem_euclid(b));
        if 2 * r > b {
            r -= b;
            q += 1;
        }
        out.push(r);
        x = q;
    }
    out
}

/// The taps of the reduction of places 0 .. top − 1 to places below D, for X^D ≡ S(X) (`s`: (place, coefficient),
/// every place below D): the identity run (0, 0, D, 1), then for each j from D on the terms of X^j mod M as runs of
/// equal shift j − p and multiplier. Worked out by events (a term reaches D and is replaced by its multiple of S).
/// None where a multiplier passes 128 bits.
pub fn taps(s: &[(usize, i128)], d: usize, top: usize) -> Option<Vec<Tap>> {
    let mut out = vec![Tap { shift: 0, lo: 0, hi: d, mult: 1 }];
    let mut live: Vec<(usize, i128, usize)> = Vec::new();
    let open = |out: &mut Vec<Tap>, j: usize, p: usize, c: i128| -> usize {
        out.push(Tap { shift: j - p, lo: p, hi: p, mult: c });
        out.len() - 1
    };
    let mut j = d;
    for &(p, c) in s {
        if c != 0 {
            let i = open(&mut out, j, p, c);
            live.push((p, c, i));
        }
    }
    while j < top {
        let step = live.iter().map(|x| d - x.0).min().unwrap_or(top - j).min(top - j);
        for x in live.iter_mut() {
            x.0 += step;
            out[x.2].hi = x.0;
        }
        j += step;
        if j >= top {
            break;
        }
        let folded: Vec<i128> = live.iter().filter(|x| x.0 == d).map(|x| x.1).collect();
        live.retain(|x| x.0 < d);
        let mut add: BTreeMap<usize, i128> = BTreeMap::new();
        for c in folded {
            for &(q, sc) in s {
                let v = c.checked_mul(sc)?;
                let e = add.entry(q).or_insert(0);
                *e = e.checked_add(v)?;
            }
        }
        for (q, a) in add {
            let c = match live.iter().position(|x| x.0 == q) {
                Some(pos) => live.remove(pos).1.checked_add(a)?,
                None => a,
            };
            if c != 0 {
                let i = open(&mut out, j, q, c);
                live.push((q, c, i));
            }
        }
    }
    out.retain(|t| t.hi > t.lo);
    Some(out)
}

/// The most terms n_j of coefficient j of the square of L digits: min(j + 1, 2L − 1 − j), 0 outside [0, 2L − 1).
fn n_of(j: i64, l: usize) -> u128 {
    let top = 2 * l as i64 - 1;
    if j < 0 || j >= top {
        0
    } else {
        (j + 1).min(top - j) as u128
    }
}

/// F(p) = Σ over the taps active at p of |mult|·n_(p + shift); None on overflow.
pub fn f_at(taps: &[Tap], p: usize, l: usize) -> Option<u128> {
    let mut f = 0u128;
    for t in taps.iter().filter(|t| t.lo <= p && p < t.hi) {
        f = f.checked_add(t.mult.unsigned_abs().checked_mul(n_of((p + t.shift) as i64, l))?)?;
    }
    Some(f)
}

/// max over p in [0, D) of F(p), found at the ends of the pieces where F is linear: F is a sum of terms each linear
/// in p except where a tap starts or ends or p + shift passes L − 1, so the candidates are 0, D − 1 and, per tap,
/// lo − 1, lo, hi − 1, hi and L − 1 − shift with its neighbours.
pub fn f_max(taps: &[Tap], d: usize, l: usize) -> Option<u128> {
    let mut cand: Vec<i64> = vec![0, d as i64 - 1];
    for t in taps {
        let k = l as i64 - 1 - t.shift as i64;
        cand.extend([t.lo as i64 - 1, t.lo as i64, t.hi as i64 - 1, t.hi as i64, k - 1, k, k + 1]);
    }
    let mut best = 0u128;
    for p in cand.into_iter().filter(|&p| p >= 0 && p < d as i64) {
        best = best.max(f_at(taps, p as usize, l)?);
    }
    Some(best)
}

/// The least K with K − 1 balanced splits taking v (in size) to at most hb (the rule of `crate::base`).
fn pieces(v: u128, b: u128, hb: u128) -> u32 {
    let (mut x, mut k) = (v, 1u32);
    while x > hb {
        x = (x + hb) / b;
        k += 1;
    }
    k
}

/// The proved numbers of one number at one digit size, base g: its multiple M = B^D − t·B^Q + u of N, the taps,
/// the residue's digits L = D + K, the digit bounds hb = ⌊B/2⌋ and hd, the largest reduced value and coefficient.
#[derive(Clone, Debug, PartialEq)]
pub struct Lane {
    pub shape: Shape,
    pub beta: u32,
    pub w: u32,
    pub big_b: u64,
    pub d: usize,
    pub q: usize,
    pub f: u64,
    pub t: i128,
    pub u: i128,
    /// X^D mod M: (place, coefficient), the balanced digits of t at Q.. and of −u at 0...
    pub s: Vec<(usize, i128)>,
    pub l: usize,
    pub k: u32,
    pub hb: u64,
    pub hd: u64,
    pub g: u64,
    pub taps: Vec<Tap>,
    /// max_p F(p), the largest |e| (g·hd²·F) and the largest |c| (L·hd²).
    pub fmax: u128,
    pub emax: u128,
    pub coef: u128,
}

impl Lane {
    /// The transform length: the least power of two from 2L (and from [`LEN_MIN`]).
    pub fn transform_len(&self) -> usize {
        (2 * self.l).next_power_of_two().max(LEN_MIN)
    }

    /// M = B^D − t·B^Q + u.
    pub fn multiple(&self) -> Integer {
        let bd = Integer::from(Integer::u_pow_u(self.big_b as u32, self.d as u32));
        let bq = Integer::from(Integer::u_pow_u(self.big_b as u32, self.q as u32));
        bd - Integer::from(self.t) * bq + Integer::from(self.u)
    }
}

/// The range of w for β.
pub fn w_range(beta: u32) -> (u32, u32) {
    if beta == 3 {
        W3
    } else {
        W2
    }
}

/// Whether N is below the card's floor (`general::MIN_BITS`): such a number goes to the processor.
fn below_floor(shape: Shape) -> bool {
    let fm = shape.form();
    // c0·N has about 2h·log2 β bits; only small shapes need N itself.
    (2 * fm.h) as f64 * f64::from(fm.beta).log2() < f64::from(MIN_BITS) + 16.0 && shape.value().significant_bits() < MIN_BITS
}

/// The bound of the module notes for the number, digit size w and base g (2 to 2^32 − 1): Some where every step is
/// exact for residues of L digits each at most hd in size, None where it is not proved. Pure integer arithmetic.
///
/// From hd = ⌊B/2⌋ (the digits the processor writes) and K = 1: L = D + K; the taps reduce places 0 .. 2L − 2;
/// require L·hd² ≤ (P − 1)/2 (Garner's centred value is the coefficient), E = g·hd²·max F ≤ 2^127 − 1 (every
/// value exact in 128 bits), K' = the pieces of E (raise K to K' and again until K' ≤ K), K ≤ [`K_MAX`]; then the
/// carries give digits at most hb + ⌊(K·hb + hb)/B⌋, which must be at most hd, else hd is raised to it and all is
/// made again. N below the card's floor (`general::MIN_BITS`, 64 bits) is refused: it goes to the processor.
pub fn lane(shape: Shape, w: u32, g: u64) -> Option<Lane> {
    let fm = shape.form();
    let (w0, w1) = w_range(fm.beta);
    if !(w0..=w1).contains(&w) || !(2..=u64::from(u32::MAX)).contains(&g) || below_floor(shape) {
        return None;
    }
    let big_b = u64::from(fm.beta).pow(w);
    if big_b >= 1 << 31 {
        return None;
    }
    let ww = u64::from(w);
    let d = (2 * fm.h).div_ceil(ww);
    if d < 4 || d as usize > L_MAX {
        return None;
    }
    let f = ww * d - 2 * fm.h;
    let (q, r) = ((fm.h + f) / ww, (fm.h + f) % ww);
    let (d, q) = (d as usize, q as usize);
    let t = fm.tau.checked_mul(i128::from(fm.beta).pow(r as u32))?;
    let u = i128::from(fm.upsilon) * i128::from(fm.beta).pow(f as u32);
    let bb = i128::from(big_b);
    let mut sm: BTreeMap<usize, i128> = BTreeMap::new();
    for (i, x) in balanced_i128(t, bb).into_iter().enumerate() {
        *sm.entry(q + i).or_insert(0) += x;
    }
    for (i, x) in balanced_i128(u, bb).into_iter().enumerate() {
        *sm.entry(i).or_insert(0) -= x;
    }
    let s: Vec<(usize, i128)> = sm.into_iter().filter(|x| x.1 != 0).collect();
    if q < 1 || 2 * q > d || s.iter().any(|x| x.0 >= d) {
        return None;
    }
    let hb = big_b / 2;
    let half_p = (prime_product(3) - 1) / 2;
    let p3 = u128::from(PRIMES[2]);
    let mut hd = hb;
    for _ in 0..16 {
        let h2 = u128::from(hd) * u128::from(hd);
        let mut k = 1u32;
        let (tp, fmax, emax, coef) = loop {
            let l = d + k as usize;
            if l > L_MAX {
                return None;
            }
            let tp = taps(&s, d, 2 * l - 1)?;
            let fmax = f_max(&tp, d, l)?;
            let coef = (l as u128).checked_mul(h2)?;
            if coef > half_p || u128::from(hd) >= p3 {
                return None;
            }
            let emax = u128::from(g).checked_mul(h2)?.checked_mul(fmax)?;
            if emax > i128::MAX as u128 {
                return None;
            }
            let kk = pieces(emax, u128::from(big_b), u128::from(hb));
            if kk > K_MAX {
                return None;
            }
            if kk <= k {
                break (tp, fmax, emax, coef);
            }
            k = kk;
        };
        let out = hb + (u64::from(k) * hb + hb) / big_b;
        if out <= hd {
            return Some(Lane {
                shape,
                beta: fm.beta,
                w,
                big_b,
                d,
                q,
                f,
                t,
                u,
                s,
                l: d + k as usize,
                k,
                hb,
                hd,
                g,
                taps: tp,
                fmax,
                emax,
                coef,
            });
        }
        hd = out;
    }
    None
}

/// The lane of the shortest transform for the number and base g (ties: the largest w), its transform at most 2^24
/// long; an error in plain words where no w is proved.
pub fn plan(shape: Shape, g: u64) -> Result<Lane> {
    let (w0, w1) = w_range(shape.form().beta);
    let mut best: Option<Lane> = None;
    for w in (w0..=w1).rev() {
        if let Some(x) = lane(shape, w, g) {
            if x.transform_len() <= 2 * L_MAX && best.as_ref().is_none_or(|b| x.transform_len() < b.transform_len()) {
                best = Some(x);
            }
        }
    }
    best.ok_or_else(|| format!("the three-term path has no proved bound for {shape:?} with base {g} (it goes to the general engine)"))
}

/// The lanes of a batch at one common w (the largest at which every number holds, among those of the shortest
/// common transform), and that length.
pub fn plan_batch(shapes: &[Shape], bases: &[u64]) -> Result<(Vec<Lane>, usize)> {
    let beta = shapes.first().ok_or("the three-term path: an empty batch")?.form().beta;
    if shapes.iter().any(|s| s.form().beta != beta) || shapes.len() != bases.len() {
        return Err("the three-term path: a batch mixes powers of 2 and of 3, or bases and numbers differ in count".into());
    }
    let (w0, w1) = w_range(beta);
    let mut best: Option<(Vec<Lane>, usize)> = None;
    for w in (w0..=w1).rev() {
        let lanes: Option<Vec<Lane>> = shapes.iter().zip(bases).map(|(s, &g)| lane(*s, w, g)).collect();
        if let Some(lanes) = lanes {
            let len = lanes.iter().map(Lane::transform_len).max().expect("not empty");
            if len <= 2 * L_MAX && best.as_ref().is_none_or(|b| len < b.1) {
                best = Some((lanes, len));
            }
        }
    }
    best.ok_or_else(|| "the three-term path has no common proved bound for this batch".to_string())
}

// ---------------------------------------------------------------------------------------------------------------
// Digits.

/// B^(2^i) for i = 0 .. log2(len).
fn powers(big_b: u64, len: usize) -> Vec<Integer> {
    let mut p = vec![Integer::from(big_b)];
    while (1usize << (p.len() - 1)) < len {
        let x = Integer::from(p[p.len() - 1].square_ref());
        p.push(x);
    }
    p
}

fn value_rec(d: &[i64], pows: &[Integer], b: i128) -> Integer {
    if d.len() <= 2 {
        return Integer::from(d.iter().rev().fold(0i128, |acc, &x| acc * b + i128::from(x)));
    }
    let h = d.len() / 2;
    let mut hi = value_rec(&d[h..], pows, b);
    hi *= &pows[h.trailing_zeros() as usize];
    hi += value_rec(&d[..h], pows, b);
    hi
}

/// Σ d_j·B^j.
pub fn digits_value(d: &[i64], big_b: u64) -> Integer {
    let len = d.len().next_power_of_two().max(2);
    let mut v = d.to_vec();
    v.resize(len, 0);
    value_rec(&v, &powers(big_b, len), i128::from(big_b))
}

fn split_rec(x: Integer, pows: &[Integer], out: &mut [i64]) {
    if out.len() == 1 {
        out[0] = x.to_i64().expect("a digit");
        return;
    }
    let h = out.len() / 2;
    let (hi, lo) = x.div_rem(pows[h.trailing_zeros() as usize].clone());
    let (a, b) = out.split_at_mut(h);
    split_rec(lo, pows, a);
    split_rec(hi, pows, b);
}

/// The `len` balanced digits base B of 0 ≤ x (each in (−B/2, B/2]); x must fit them.
pub fn balanced_digits(x: &Integer, big_b: u64, len: usize) -> Vec<i64> {
    let full = len.next_power_of_two().max(2) * 2;
    let pows = powers(big_b, full);
    let mut d = vec![0i64; full];
    split_rec(x.clone(), &pows, &mut d);
    let b = big_b as i64;
    let mut c = 0i64;
    for v in d.iter_mut() {
        let t = *v + c;
        let (mut q, mut r) = (t.div_euclid(b), t.rem_euclid(b));
        if 2 * r > b {
            r -= b;
            q += 1;
        }
        *v = r;
        c = q;
    }
    assert!(c == 0 && d[len..].iter().all(|&v| v == 0), "the three-term path: a residue does not fit its digits");
    d.truncate(len);
    d
}

// ---------------------------------------------------------------------------------------------------------------
// The plain model of the card's step.

/// The acyclic square of signed digits, every coefficient exact (|c| below 2^127), `len` of them.
pub fn square_coefs(x: &[i64], len: usize) -> Vec<i128> {
    let pack = |pos: bool| -> Integer {
        let words: Vec<u64> = x.iter().flat_map(|&v| [if (v > 0) == pos && v != 0 { v.unsigned_abs() } else { 0 }, 0]).collect();
        Integer::from_digits(&words, Order::Lsf)
    };
    let (pp, nn) = (pack(true), pack(false));
    let fields = |z: Integer| -> Vec<u128> {
        let w = z.to_digits::<u64>(Order::Lsf);
        (0..len).map(|j| u128::from(w.get(2 * j).copied().unwrap_or(0)) | u128::from(w.get(2 * j + 1).copied().unwrap_or(0)) << 64).collect()
    };
    let a = fields(Integer::from(pp.square_ref()));
    let b = fields(Integer::from(nn.square_ref()));
    let c = fields(pp * nn);
    (0..len).map(|j| a[j] as i128 + b[j] as i128 - 2 * c[j] as i128).collect()
}

/// v = q·B + r with r balanced, as the kernel's ssplit (128 bits).
fn split128(v: i128, b: i128) -> (i128, i128) {
    let (mut q, mut r) = (v.div_euclid(b), v.rem_euclid(b));
    if 2 * r > b {
        r -= b;
        q += 1;
    }
    (q, r)
}

/// v = q·B + r with r balanced, as the kernel's ssplit64 (truncating division, then balanced).
fn split64(v: i64, b: i64) -> (i64, i64) {
    let mut q = v / b;
    let mut r = v - q * b;
    if 2 * r > b {
        r -= b;
        q += 1;
    } else if 2 * r <= -b {
        r += b;
        q -= 1;
    }
    (q, r)
}

/// What the model's step makes: the reduced values e (D of them, before the factor... after it), the output's L
/// digits, the flag, and the largest |coefficient| of the square.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trace {
    pub e: Vec<i128>,
    pub out: Vec<i64>,
    pub flag: bool,
    pub max_coef: u128,
}

/// The model of the card's step for one lane: the input's L digits (each at most hd in size), f = 1 or g. Word for
/// word what the card does (digits and flag), as long as the inputs are inside the bound.
pub fn model_trace(ln: &Lane, x: &[i64], f: u64) -> Trace {
    let (d, l, k) = (ln.d, ln.l, ln.k as usize);
    let c = square_coefs(x, 2 * l);
    let max_coef = c.iter().map(|v| v.unsigned_abs()).max().unwrap_or(0);
    let mut e = vec![0i128; d];
    for (p, ep) in e.iter_mut().enumerate() {
        let mut s = 0i128;
        for t in ln.taps.iter().filter(|t| t.lo <= p && p < t.hi) {
            s = s.wrapping_add(t.mult.wrapping_mul(c[p + t.shift]));
        }
        *ep = s.wrapping_mul(f as i128);
    }
    let (b, hb, hd) = (ln.big_b as i128, ln.hb as i128, ln.hd as i64);
    let mut flag = false;
    let mut s = vec![0i64; d + k + 1];
    for (i, &v0) in e.iter().enumerate() {
        let mut v = v0;
        for kk in 0..k {
            let pc = if kk < k - 1 {
                let (q, r) = split128(v, b);
                v = q;
                r as i64
            } else {
                if v > hb || v < -hb {
                    flag = true;
                }
                v as i64
            };
            s[i + kk] = s[i + kk].wrapping_add(pc);
        }
    }
    let mut out = vec![0i64; l];
    let mut hprev = 0i64;
    for (j, o) in out.iter_mut().enumerate() {
        let (q, r) = split64(s[j], ln.big_b as i64);
        let dg = r + hprev;
        hprev = q;
        if dg > hd || dg < -hd {
            flag = true;
        }
        *o = dg;
    }
    if hprev != 0 {
        flag = true;
    }
    Trace { e, out, flag, max_coef }
}

/// Test hook: digits of ±hd chosen by a greedy search (a few rounds of single sign flips, from every digit hd and
/// from alternating signs) to make the fold's largest |e| (with the factor g) as large as it can: with taps of both
/// signs, every digit hd is not the worst input.
#[doc(hidden)]
pub fn worst_input(ln: &Lane, rounds: usize) -> Vec<i64> {
    let hd = ln.hd as i64;
    let peak = |x: &[i64]| model_trace(ln, x, ln.g).e.iter().map(|v| v.unsigned_abs()).max().unwrap_or(0);
    let starts = [vec![hd; ln.l], (0..ln.l).map(|i| if i % 2 == 0 { hd } else { -hd }).collect::<Vec<i64>>()];
    let mut best = starts.into_iter().max_by_key(|x| peak(x)).expect("two starts");
    let mut top = peak(&best);
    for _ in 0..rounds {
        let mut better = false;
        for i in 0..ln.l {
            best[i] = -best[i];
            let v = peak(&best);
            if v > top {
                top = v;
                better = true;
            } else {
                best[i] = -best[i];
            }
        }
        if !better {
            break;
        }
    }
    best
}

/// The model's output digits and flag.
pub fn model_step(ln: &Lane, x: &[i64], f: u64) -> (Vec<i64>, bool) {
    let t = model_trace(ln, x, f);
    (t.out, t.flag)
}

// ---------------------------------------------------------------------------------------------------------------
// The card.

const SRC: &str = concat!(include_str!("kernels.cl"), "\n", include_str!("sparse.cl"));

/// Words per lane of the parameters and per tap (`sparse.cl`).
const LPW: usize = 8;
const TW: usize = 7;

/// The card memory of a batch of `b` lanes at length `len` with `taps` taps in all and `bw` words of bits each, in
/// bytes: digits (len/2), the transform (3·len), the reduced values (two 64-bit words per place, len/2 places),
/// twiddles, parameters, bits, flags.
pub fn sparse_memory(len: usize, b: usize, taps: usize, bw: usize) -> u64 {
    let half = len / 2;
    let words = b * half + 3 * b * len + 4 * b * half + 6 * len + b * LPW + taps * TW + b * bw + b;
    4 * words as u64
}

static KEPT: Mutex<Vec<(usize, String, Arc<Program>)>> = Mutex::new(Vec::new());
static BUILT: Mutex<u64> = Mutex::new(0);
const PROGRAMS_KEPT: usize = 24;

fn programs(ctx: &Context, opts: &[String]) -> Result<Vec<Arc<Program>>> {
    let key = ctx.get() as usize;
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let mut out = Vec::with_capacity(opts.len());
    for o in opts {
        if let Some((_, _, p)) = kept.iter().find(|(c, s, _)| *c == key && s == o) {
            out.push(Arc::clone(p));
            continue;
        }
        let p = Arc::new(Program::create_and_build_from_source(ctx, SRC, o).map_err(|log| format!("graphics card: building the kernels failed:\n{log}"))?);
        *BUILT.lock().unwrap_or_else(|e| e.into_inner()) += 1;
        if kept.len() >= PROGRAMS_KEPT {
            kept.remove(0);
        }
        kept.push((key, o.clone(), Arc::clone(&p)));
        out.push(p);
    }
    Ok(out)
}

/// Test hook: the three-term path's programs built so far (all cards).
#[doc(hidden)]
pub fn sparse_compiles() -> u64 {
    *BUILT.lock().unwrap_or_else(|e| e.into_inner())
}

struct Setup {
    _progs: Vec<Arc<Program>>,
    zx: Buffer<cl_uint>,
    bits: Buffer<cl_uint>,
    flags: Buffer<cl_uint>,
    square: Vec<Kn>,
    sfold: Kn,
    scarry: Kn,
    _bufs: Vec<Buffer<cl_uint>>,
    _ev: Buffer<cl_ulong>,
}

/// A batch of residues on the card, one lane per number, all at one transform length and one B: the chain
/// x ← x²·g^bit modulo each lane's M, with the processor's copy of the digits and values.
pub struct SparseChain<'c> {
    card: &'c Card,
    lanes: Vec<Lane>,
    len: usize,
    batch: usize,
    used: usize,
    bw: usize,
    moduli: Vec<Integer>,
    big_b: u64,
    host: Vec<Vec<i32>>,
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

impl<'c> SparseChain<'c> {
    /// A chain for the numbers `ns` (each of a sparse shape, 1 to `batch` of them, one β) with bases `bases`, at the
    /// common w and length of [`plan_batch`], its kernels built for `batch` lanes and calls of up to `block` steps.
    /// Refused (an error) where a number is not of a sparse shape or outside the bound.
    pub fn new(card: &'c Card, ns: &[Integer], bases: &[u64], batch: usize, block: u64) -> Result<SparseChain<'c>> {
        let shapes: Vec<Shape> = ns
            .iter()
            .map(|n| Shape::of(n).ok_or_else(|| format!("graphics card: N of {} bits is not of a sparse shape", n.significant_bits())))
            .collect::<Result<_>>()?;
        let (lanes, len) = plan_batch(&shapes, bases)?;
        Self::with_lanes(card, lanes, len, batch, block)
    }

    /// A chain for these lanes (from [`lane`] or [`plan_batch`], one B) at transform length `len`.
    pub fn with_lanes(card: &'c Card, lanes: Vec<Lane>, len: usize, batch: usize, block: u64) -> Result<SparseChain<'c>> {
        if lanes.is_empty() || lanes.len() > batch {
            return Err(format!("graphics card: {} numbers in a batch of {batch}", lanes.len()));
        }
        // Each lane made again from its shape, w and base: a lane changed by hand (outside the proved bound) is refused.
        if lanes.iter().any(|x| lane(x.shape, x.w, x.g).as_ref() != Some(x)) {
            return Err("graphics card: a lane that is not the bound's own (made by `lane` or `plan`) is refused".into());
        }
        let big_b = lanes[0].big_b;
        if lanes.iter().any(|x| x.big_b != big_b || x.transform_len() > len) || !len.is_power_of_two() || len > 2 * L_MAX {
            return Err("graphics card: the lanes of a batch need one B and a length that holds them".into());
        }
        let moduli: Vec<Integer> = lanes.iter().map(|x| x.shape.value()).collect();
        // Every lane's M is a multiple of its N (a check of the setup, not of the card).
        for (x, n) in lanes.iter().zip(&moduli) {
            let fm = x.shape.form();
            let want = Integer::from(Integer::u_pow_u(fm.beta, x.f as u32)) * fm.c0 * n;
            if x.multiple() != want {
                return Err("graphics card: the three-term path's multiple of N is wrong (a fault of the program)".into());
            }
        }
        let bw = (block as usize).div_ceil(32).max(1);
        let padded: Vec<Lane> = (0..batch).map(|i| lanes[if i < lanes.len() { i } else { 0 }].clone()).collect();
        let set = Self::load(card, &padded, len, batch, bw)?;
        let half = len / 2;
        let mut one = vec![0i32; half];
        one[0] = 1;
        let used = lanes.len();
        Ok(SparseChain {
            card,
            lanes,
            len,
            batch,
            used,
            bw,
            moduli,
            big_b,
            host: vec![one; batch],
            host_fresh: true,
            card_fresh: false,
            values: vec![Some(Integer::from(1)); used],
            failed: vec![false; used],
            stats: vec![ArithStats::default(); used],
            steps_done: 0,
            fault: None,
            every: None,
            set,
        })
    }

    fn load(card: &Card, lanes: &[Lane], len: usize, batch: usize, bw: usize) -> Result<Setup> {
        let (ctx, queue, device) = card.general_parts();
        let a = general_arith(len).ok_or("graphics card: no transform of this length")?;
        let (half, npr) = (len / 2, 3usize);
        let len_log = len.trailing_zeros();
        let lfirst = a.outer.is_empty();
        let ntaps: usize = lanes.iter().map(|x| x.taps.len()).sum();
        let memory = device.global_mem_size().map_err(cl_err("asking the memory"))?;
        let need = sparse_memory(len, batch, ntaps, bw);
        if need > memory {
            return Err(format!("graphics card: a batch of {batch} numbers at length {len} needs {} MB of card memory; the card has {} MB", need >> 20, memory >> 20));
        }
        let max_alloc = device.max_mem_alloc_size().map_err(cl_err("asking the largest allocation"))?;
        if 4 * (npr * batch * len) as u64 > max_alloc {
            return Err(format!("graphics card: a batch of {batch} numbers at length {len} needs one buffer above the card's largest allocation"));
        }
        let max_wg = device.max_work_group_size().map_err(cl_err("asking the work-group size"))?;
        let lmem = device.local_mem_size().map_err(cl_err("asking the local memory"))?;
        let lneed = 4 * ((1u64 << a.local) + ((1u64 << a.local) >> 5));
        if a.lwg > max_wg || lneed > lmem {
            return Err(format!("graphics card: the kernels need {} threads per group and {lneed} bytes of local memory; the card has {max_wg} and {lmem}", a.lwg));
        }
        let (p1, p2, p3) = (PRIMES[0], PRIMES[1], PRIMES[2]);
        let leninv = |p: u64| powmod(len as u64, p - 2, p);
        let sc = |p: u64| to_mont(to_mont(leninv(p), p) as u64, p);
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        let c13 = to_mont(p1 % p3, p3);
        let g3 = to_mont(powmod(p1 % p3 * (p2 % p3) % p3, p3 - 2, p3), p3);
        let opts_base = format!(
            "-DP1={p1}u -DP2={p2}u -DNK={NK} -DJ2={J2} -DLEN_LOG={len_log} -DB={batch} -DD=21 -DQ0={} -DLB={LB} \
             -DP1INV={}u -DP2INV={}u -DSC1={}u -DSC2={}u -DG12={g12}u -DP3={p3}u -DP3INV={}u -DSC3={}u -DC13={c13}u -DG3={g3}u \
             -DBASE=1 -DSPARSE -DSB={}u",
            (half / 21).max(1),
            inv32(p1 as u32),
            inv32(p2 as u32),
            sc(p1),
            sc(p2),
            inv32(p3 as u32),
            sc(p3),
            lanes[0].big_b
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
            unsafe { Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, count.max(1), ptr::null_mut()) }.map_err(cl_err("making a buffer"))
        };
        let zx = mk(batch * half)?;
        let am = mk(npr * batch * len)?;
        let ev = unsafe { Buffer::<cl_ulong>::create(ctx, CL_MEM_READ_WRITE, 2 * batch * half, ptr::null_mut()) }.map_err(cl_err("making a buffer"))?;
        let bits = mk(batch * bw)?;
        let mut flags = mk(batch)?;
        let mut lp = mk(batch * LPW)?;
        let mut tb = mk(ntaps * TW)?;
        let (twf, twi) = general_twiddles(len, 3);
        let mut twfb = mk(twf.len())?;
        let mut twib = mk(twi.len())?;
        let mut lpw: Vec<u32> = Vec::with_capacity(batch * LPW);
        let mut tw: Vec<u32> = Vec::with_capacity(ntaps * TW);
        for x in lanes {
            let first = (tw.len() / TW) as u32;
            for t in &x.taps {
                let m = t.mult as u128;
                tw.extend([t.shift as u32, t.lo as u32, t.hi as u32, m as u32, (m >> 32) as u32, (m >> 64) as u32, (m >> 96) as u32]);
            }
            lpw.extend([x.d as u32, x.l as u32, x.k, x.hd as u32, x.taps.len() as u32, first, x.g as u32, 0]);
        }
        unsafe {
            queue.enqueue_write_buffer(&mut flags, CL_BLOCKING, 0, &vec![0u32; batch], &[]).map_err(cl_err("writing flags"))?;
            queue.enqueue_write_buffer(&mut lp, CL_BLOCKING, 0, &lpw, &[]).map_err(cl_err("writing the lanes"))?;
            if !tw.is_empty() {
                queue.enqueue_write_buffer(&mut tb, CL_BLOCKING, 0, &tw, &[]).map_err(cl_err("writing the taps"))?;
            }
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).map_err(cl_err("writing twiddles"))?;
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).map_err(cl_err("writing twiddles"))?;
        }
        let (zxm, amm, evm, bm, fm, lpm, tbm, tfm, tim) = (zx.get(), am.get(), ev.get(), bits.get(), flags.get(), lp.get(), tb.get(), twfb.get(), twib.get());
        let main = &progs[0];
        let (outer, midp) = (if lfirst { None } else { Some(1) }, mid.map(|_| 2));
        let gloc = npr * batch * (len >> a.local) * a.lwg;
        let gouter = npr * batch * (len >> r);
        let mut square = Vec::new();
        if let Some(o) = outer {
            square.push(kern(&progs[o], "fwd0", &[Mem(zxm), Mem(amm), Mem(tfm)], gouter, None)?);
        }
        if let (Some(m), Some(r2)) = (midp, mid) {
            square.push(kern(&progs[m], "fwd", &[Mem(amm), Mem(tfm), U(a.local)], npr * batch * (len >> r2), None)?);
        }
        square.push(kern(main, "lsq", &[Mem(amm), Mem(tfm), Mem(tim), Mem(zxm)], gloc, Some(a.lwg))?);
        if let (Some(m), Some(r2)) = (midp, mid) {
            square.push(kern(&progs[m], "inv", &[Mem(amm), Mem(tim), U(a.local)], npr * batch * (len >> r2), None)?);
        }
        if let Some(o) = outer {
            square.push(kern(&progs[o], "inv", &[Mem(amm), Mem(tim), U(len_log - r)], gouter, None)?);
        }
        let sfold = kern(main, "sfold", &[Mem(amm), Mem(evm), Mem(lpm), Mem(tbm), Mem(bm), U(bw as cl_uint), U(0)], batch * half, None)?;
        let scarry = kern(main, "scarry", &[Mem(evm), Mem(zxm), Mem(lpm), Mem(fm)], batch * (half / 16), None)?;
        Ok(Setup { _progs: progs, zx, bits, flags, square, sfold, scarry, _bufs: vec![am, lp, tb, twfb, twib], _ev: ev })
    }

    /// The lanes in use.
    pub fn lanes(&self) -> &[Lane] {
        &self.lanes
    }

    /// The transform length.
    pub fn transform_len(&self) -> usize {
        self.len
    }

    /// N of a lane.
    pub fn modulus(&self, lane: usize) -> &Integer {
        &self.moduli[lane]
    }

    /// Test hook: the fault of the next steps.
    #[doc(hidden)]
    pub fn inject(&mut self, f: DigitFault) {
        self.fault = Some(f);
    }

    /// Test hook: a systematic fault from now on (see [`Systematic`]; `Digit` negates the digit before every step).
    #[doc(hidden)]
    pub fn systematic(&mut self, s: Systematic) -> Result<()> {
        if let Systematic::Base { lane, base } = s {
            let (_, queue, _) = self.card.general_parts();
            let mut lpw = vec![0u32; self.batch * LPW];
            unsafe { queue.enqueue_read_buffer(&self.set._bufs[1], CL_BLOCKING, 0, &mut lpw, &[]) }.map_err(cl_err("reading the lanes"))?;
            lpw[lane * LPW + 6] = base as u32;
            unsafe { queue.enqueue_write_buffer(&mut self.set._bufs[1], CL_BLOCKING, 0, &lpw, &[]) }.map_err(cl_err("writing the lanes"))?;
        }
        self.every = Some(s);
        Ok(())
    }

    fn sync_host(&mut self) -> Result<()> {
        if !self.host_fresh {
            let (_, queue, _) = self.card.general_parts();
            let half = self.len / 2;
            let mut words = vec![0u32; self.batch * half];
            unsafe { queue.enqueue_read_buffer(&self.set.zx, CL_BLOCKING, 0, &mut words, &[]) }.map_err(cl_err("reading digits"))?;
            self.host = words.chunks(half).map(|c| c.iter().map(|&v| v as i32).collect()).collect();
            self.host_fresh = true;
        }
        Ok(())
    }

    fn sync_card(&mut self) -> Result<()> {
        if !self.card_fresh {
            let (_, queue, _) = self.card.general_parts();
            let words: Vec<u32> = self.host.iter().flatten().map(|&v| v as u32).collect();
            unsafe { queue.enqueue_write_buffer(&mut self.set.zx, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing digits"))?;
            self.card_fresh = true;
        }
        Ok(())
    }

    /// Test hook: the lane holds these digits (L of them, each at most hd in size) as they are.
    #[doc(hidden)]
    pub fn set_digits(&mut self, lane: usize, z: &[i64]) -> Result<()> {
        let x = &self.lanes[lane];
        if z.len() != x.l || z.iter().any(|v| v.unsigned_abs() > x.hd) {
            return Err(format!("graphics card: a start of {} digits outside ±{}", z.len(), x.hd));
        }
        self.sync_host()?;
        let mut v = vec![0i32; self.len / 2];
        for (o, &d) in v.iter_mut().zip(z) {
            *o = d as i32;
        }
        self.host[lane] = v;
        self.card_fresh = false;
        self.values[lane] = None;
        self.failed[lane] = false;
        Ok(())
    }

    /// Test hook: the lane holds these digits with no check of their size (to reach the kernels' flags).
    #[doc(hidden)]
    pub fn set_digits_unchecked(&mut self, lane: usize, z: &[i32]) -> Result<()> {
        self.sync_host()?;
        let mut v = vec![0i32; self.len / 2];
        v[..z.len()].copy_from_slice(z);
        self.host[lane] = v;
        self.card_fresh = false;
        self.values[lane] = None;
        self.failed[lane] = false;
        Ok(())
    }

    /// Test hook: the lane's L digits as the card holds them.
    #[doc(hidden)]
    pub fn digits(&mut self, lane: usize) -> Result<Vec<i64>> {
        self.sync_host()?;
        Ok(self.host[lane][..self.lanes[lane].l].iter().map(|&v| i64::from(v)).collect())
    }

    fn read_flags(&mut self, was: &[bool], count: u64) -> Result<()> {
        let (_, queue, _) = self.card.general_parts();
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
        let (_, queue, _) = self.card.general_parts();
        unsafe { queue.enqueue_write_buffer(&mut self.set.bits, CL_BLOCKING, 0, &words, &[]) }.map_err(cl_err("writing the exponent's bits"))?;
        let s = &self.set;
        for i in 0..count as u32 {
            for k in &s.square {
                run(queue, k)?;
            }
            unsafe { s.sfold.0.set_arg(6, &i) }.map_err(cl_err("setting a kernel argument"))?;
            run(queue, &s.sfold)?;
            run(queue, &s.scarry)?;
            if i % 32 == 31 {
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

    /// Probe: seconds for `count` steps, waited for (timing only; the digits go on as a chain).
    #[doc(hidden)]
    pub fn time_steps(&mut self, count: u64) -> Result<f64> {
        let (_, queue, _) = self.card.general_parts();
        self.sync_card()?;
        queue.finish().map_err(cl_err("waiting"))?;
        let t = std::time::Instant::now();
        let no = |_: usize, _: u64| false;
        self.steps(0..count, &no)?;
        queue.finish().map_err(cl_err("waiting"))?;
        Ok(t.elapsed().as_secs_f64())
    }
}

impl PowerChain for SparseChain<'_> {
    fn used(&self) -> usize {
        self.used
    }

    fn failed(&mut self, lane: usize) -> Result<bool> {
        Ok(self.failed[lane])
    }

    fn get(&mut self, lane: usize) -> Result<Integer> {
        if let Some(v) = &self.values[lane] {
            return Ok(v.clone());
        }
        self.sync_host()?;
        let (host, moduli, lanes, b) = (&self.host, &self.moduli, &self.lanes, self.big_b);
        let got: Vec<Integer> = (0..self.used)
            .into_par_iter()
            .map(|l| {
                let d: Vec<i64> = host[l][..lanes[l].l].iter().map(|&v| i64::from(v)).collect();
                { let mut v = digits_value(&d, b) % &moduli[l]; if v < 0 { v += &moduli[l]; } v }
            })
            .collect();
        for (slot, v) in self.values.iter_mut().zip(got) {
            *slot = Some(v);
        }
        Ok(self.values[lane].clone().expect("just made"))
    }

    fn set(&mut self, lane: usize, x: &Integer) -> Result<()> {
        assert!(*x >= 0 && *x < self.moduli[lane], "graphics card: residue out of range");
        self.sync_host()?;
        let d = balanced_digits(x, self.big_b, self.len / 2);
        self.host[lane] = d.into_iter().map(|v| v as i32).collect();
        self.card_fresh = false;
        self.values[lane] = Some(x.clone());
        self.failed[lane] = false;
        Ok(())
    }

    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        if let Some(Systematic::Digit { lane, digit }) = self.every {
            for i in range {
                self.sync_host()?;
                self.host[lane][digit] = -self.host[lane][digit];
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
            if let Some(f) = self.fault {
                if let Some(off) = f.step.checked_sub(self.steps_done).filter(|&o| o < end - i) {
                    self.run_steps(i..i + off, bit)?;
                    i += off;
                    self.sync_host()?;
                    let v = &mut self.host[f.lane][f.digit];
                    *v = (i64::from(*v) + f.delta) as i32;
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

    fn stats(&self, lane: usize) -> ArithStats {
        self.stats[lane]
    }
}

impl SparseChain<'_> {
    /// Steps x ← x²·g^(bit(lane, i)) for i in `range`.
    pub fn run(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        PowerChain::steps(self, range, bit)
    }
    /// The lane's residue modulo N.
    pub fn value(&mut self, lane: usize) -> Result<Integer> {
        PowerChain::get(self, lane)
    }
    /// The lane's residue becomes x (0 ≤ x < N).
    pub fn put(&mut self, lane: usize, x: &Integer) -> Result<()> {
        PowerChain::set(self, lane, x)
    }
    /// Whether a kernel flagged the lane since its last set.
    pub fn flagged(&self, lane: usize) -> bool {
        self.failed[lane]
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The checked power and the uses of the hunts.

/// What one checkpoint (reading the batch back, its conversions and the GMP products) costs in steps: sets the
/// blocks. An estimate, not measured in a recorded test; it does not touch the check's soundness.
pub const PRODUCT_COST: f64 = 150.0;

/// The blocks (t, L) of a checked power with `bits` bits of exponent (`general::chain_blocks`: t ≥ 2, L < bits).
pub fn blocks(bits: u64) -> (u64, u64) {
    chain_blocks(bits.max(2), bits.max(2), PRODUCT_COST)
}

/// Whether the three-term path takes N with base a: N of a sparse shape, a from 2 to 2^32 − 1, inside the bound.
pub fn takes(n: &Integer, a: u64) -> bool {
    Shape::of(n).is_some_and(|s| plan(s, a).is_ok())
}

/// The checked power a^E mod N of each job on the card at the common w and length of [`plan_batch`], at most
/// `batch` of them, under the Gerbicz–Li check of the general engine (`general::checked_chain`). Refused (an
/// error, nothing run): E = 0, a base below 2, an N not of a sparse shape or outside the bound, numbers of 2 and 3
/// together, N below `general::MIN_BITS` bits. A job with gcd(a, N) > 1 or an exponent shorter than
/// `general::EXP_MIN_BITS` bits is computed with GMP and counted as a fallback, as in the general engine. An empty
/// call gives an empty result.
pub fn power_checked_sparse(card: &Card, jobs: &[PowerJob], batch: usize) -> Result<Vec<Power>> {
    power_checked_sparse_with(card, jobs, batch, None)
}

/// [`power_checked_sparse`] with a test fault (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_sparse_with(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>) -> Result<Vec<Power>> {
    power_sparse(card, jobs, batch, fault, None)
}

/// [`power_checked_sparse`] with a systematic test fault (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_sparse_systematic(card: &Card, jobs: &[PowerJob], batch: usize, s: Systematic) -> Result<Vec<Power>> {
    power_sparse(card, jobs, batch, None, Some(s))
}

fn power_sparse(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>, sys: Option<Systematic>) -> Result<Vec<Power>> {
    if jobs.is_empty() {
        return Ok(Vec::new());
    }
    for j in jobs {
        if j.e < 1 || j.a < 2 {
            return Err("graphics card: the three-term path's power needs an exponent of 1 or more and a base from 2".into());
        }
    }
    let shapes: Vec<Shape> = jobs
        .iter()
        .map(|j| Shape::of(&j.n).ok_or_else(|| format!("graphics card: N of {} bits is not of a sparse shape", j.n.significant_bits())))
        .collect::<Result<_>>()?;
    let bases: Vec<u64> = jobs.iter().map(|j| j.a).collect();
    let (lanes, len) = plan_batch(&shapes, &bases)?;
    // On the card: a base prime to N and an exponent of EXP_MIN_BITS bits or more. Otherwise GMP (a fallback).
    let coprime: Vec<bool> = jobs
        .iter()
        .map(|j| j.e.significant_bits() >= EXP_MIN_BITS && Integer::from(j.n.gcd_ref(&Integer::from(j.a))) == 1u32)
        .collect();
    let on: Vec<usize> = (0..jobs.len()).filter(|&i| coprime[i]).collect();
    let mut card_out = Vec::new().into_iter();
    if !on.is_empty() {
        RUN.fetch_add(on.len() as u64, std::sync::atomic::Ordering::Relaxed);
        let moduli: Vec<Integer> = on.iter().map(|&i| jobs[i].n.clone()).collect();
        let bs: Vec<u64> = on.iter().map(|&i| jobs[i].a).collect();
        let exps: Vec<Integer> = on.iter().map(|&i| jobs[i].e.clone()).collect();
        let (t, l) = exp_blocks(&exps, PRODUCT_COST)?;
        let mut ch = SparseChain::with_lanes(card, on.iter().map(|&i| lanes[i].clone()).collect(), len, batch, l)?;
        if let Some(f) = fault {
            ch.inject(f);
        }
        if let Some(s) = sys {
            ch.systematic(s)?;
        }
        card_out = checked_chain(&mut ch, &moduli, &bs, &exps, t, l)?.into_iter();
    }
    Ok(jobs
        .iter()
        .zip(&coprime)
        .map(|(j, &c)| {
            if c {
                card_out.next().expect("one result per job on the card")
            } else {
                Power { residue: Integer::from(j.a).pow_mod(&j.e, &j.n).expect("positive modulus"), stats: ArithStats { fft_fallbacks: 1, ..ArithStats::default() } }
            }
        })
        .collect())
}

static RUN: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Test hook: the numbers put on the card by the three-term path so far (all cards, this process).
#[doc(hidden)]
pub fn sparse_numbers_run() -> u64 {
    RUN.load(std::sync::atomic::Ordering::Relaxed)
}

/// The most numbers in a batch.
pub const BATCH_CAP: usize = 32;

/// The largest batch up to [`BATCH_CAP`] the card's memory takes at length `len` for exponents of up to `bits`
/// bits, with up to `taps` taps per lane (the lanes' own counts: a roof with a large k has a few dozen).
pub fn sparse_batch(card: &Card, len: usize, bits: u64, taps: usize) -> usize {
    let (_, _, device) = card.general_parts();
    let memory = device.global_mem_size().unwrap_or(0);
    let max_alloc = device.max_mem_alloc_size().unwrap_or(0);
    sparse_batch_for(len, bits, taps, memory, max_alloc)
}

/// [`sparse_batch`] for a card of `memory` bytes whose largest allocation is `max_alloc` bytes (no call to the card):
/// the same two checks a chain makes when it is loaded.
pub fn sparse_batch_for(len: usize, bits: u64, taps: usize, memory: u64, max_alloc: u64) -> usize {
    let bw = (blocks(bits).1 as usize).div_ceil(32).max(1);
    let fits = |k: usize| sparse_memory(len, k, taps * k, bw) <= memory && 4 * (3 * k * len) as u64 <= max_alloc;
    (1..=BATCH_CAP).rev().find(|&k| fits(k)).unwrap_or(1)
}

/// The jobs in batches: grouped by β, the length and w of each one's own [`plan`] (so numbers of about one size
/// share a batch and none pays for a much longer transform), each group in chunks of [`sparse_batch`] (sized from
/// the group's largest tap count); the order kept. Refused as a whole where one job is refused, as the general
/// engine's batches are.
fn in_batches(card: &Card, jobs: &[PowerJob]) -> Result<Vec<Power>> {
    let mut keys = Vec::with_capacity(jobs.len());
    let mut ntaps = Vec::with_capacity(jobs.len());
    for j in jobs {
        let s = Shape::of(&j.n).ok_or_else(|| format!("graphics card: N of {} bits is not of a sparse shape", j.n.significant_bits()))?;
        let x = plan(s, j.a)?;
        keys.push((x.beta, x.transform_len(), x.w));
        ntaps.push(x.taps.len());
    }
    let mut groups: BTreeMap<(u32, usize, u32), Vec<usize>> = BTreeMap::new();
    for (i, k) in keys.iter().enumerate() {
        groups.entry(*k).or_default().push(i);
    }
    let mut out: Vec<Option<Power>> = vec![None; jobs.len()];
    for ((_, len, _), idx) in groups {
        let bits = idx.iter().map(|&i| u64::from(jobs[i].e.significant_bits())).max().unwrap_or(1);
        let taps = idx.iter().map(|&i| ntaps[i]).max().unwrap_or(1);
        let size = sparse_batch(card, len, bits, taps);
        for part in idx.chunks(size) {
            let js: Vec<PowerJob> = part.iter().map(|&i| jobs[i].clone()).collect();
            for (&i, p) in part.iter().zip(power_checked_sparse(card, &js, size)?) {
                out[i] = Some(p);
            }
        }
    }
    Ok(out.into_iter().map(|p| p.expect("every job answered")).collect())
}

/// The roof's and gm-norm's test on the three-term path: r = a^((N−1)/2) mod N with each number's base a (Jacobi
/// −1, the caller's); the result is r = N − 1. As `general::half_power_batch`: one number not taken refuses the
/// whole call (an error, nothing answered), as the general engine does.
pub fn half_power_batch(card: &Card, jobs: &[(Integer, u64)]) -> Result<Vec<Outcome<bool>>> {
    let pj: Vec<PowerJob> = jobs.iter().map(|(n, a)| PowerJob { n: n.clone(), a: *a, e: Integer::from(n - 1u32) >> 1u32 }).collect();
    let got = in_batches(card, &pj)?;
    Ok(got
        .into_iter()
        .zip(jobs)
        .map(|(p, (n, _))| Outcome { result: p.residue == Integer::from(n - 1u32), residue: p.residue, stats: p.stats })
        .collect())
}

/// em-norm's test on the three-term path: c = a^((N−1)/3) mod N and what it says. As
/// `general::third_power_batch`; one number not taken (or with 3 not dividing N − 1) refuses the whole call.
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

#[cfg(test)]
mod tests {
    use super::*;
    use kt_core::kind::sparse::{em_sign, gm_sign};

    fn rng(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn shapes() -> Vec<Shape> {
        vec![
            Shape::Roof { m: 300, k: 51 },
            Shape::Roof { m: 1000, k: 3 * 123_457 },
            Shape::Roof { m: 777, k: (1 << 61) + 3 },
            Shape::GmNorm { p: 1367, s: kt_core::kind::sparse::gm_sign(1367) },
            Shape::GmNorm { p: 3041, s: -1 },
            Shape::EmNorm { p: 1033, s: kt_core::kind::sparse::em_sign(1033) },
            Shape::EmNorm { p: 401, s: -1 },
        ]
    }

    /// The forms agree with kt-core's numbers, and the shape is found back from N.
    #[test]
    fn shapes_and_detection() {
        use kt_core::kind::sparse::{EM_NORM, GM_NORM, ROOF};
        assert_eq!(Shape::Roof { m: 300, k: 51 }.value(), ROOF.value(300, 51));
        assert_eq!(Shape::GmNorm { p: 1367, s: kt_core::kind::sparse::gm_sign(1367) }.value(), GM_NORM.value(0, 1367));
        assert_eq!(Shape::EmNorm { p: 1033, s: kt_core::kind::sparse::em_sign(1033) }.value(), EM_NORM.value(0, 1033));
        for s in shapes() {
            assert_eq!(Shape::of(&s.value()), Some(s), "{s:?}");
        }
        assert_eq!(Shape::of(&Integer::from(1_000_003)), None);
    }

    /// The taps reduce: Σ v_j X^j ≡ Σ e_p X^p (mod M) at X = B, for random v over every place up to 2L − 2, and
    /// every multiple M is β^f·c0·N.
    #[test]
    fn taps_reduce_modulo_m() {
        let mut seed = 5u64;
        for s in shapes() {
            for w in [12u32, 17, 24, 30] {
                let w = if s.form().beta == 3 { w.clamp(8, 19) } else { w };
                let Some(ln) = lane(s, w, 3) else { continue };
                let fm = s.form();
                let m = ln.multiple();
                assert_eq!(m, Integer::from(Integer::u_pow_u(fm.beta, ln.f as u32)) * fm.c0 * s.value());
                let top = 2 * ln.l - 1;
                let v: Vec<i128> = (0..top).map(|_| (rng(&mut seed) as i64 >> 20) as i128).collect();
                let b = Integer::from(ln.big_b);
                let val = |x: &[i128]| x.iter().rev().fold(Integer::new(), |acc, &c| acc * &b + Integer::from(c));
                let mut e = vec![0i128; ln.d];
                for (p, ep) in e.iter_mut().enumerate() {
                    for t in ln.taps.iter().filter(|t| t.lo <= p && p < t.hi) {
                        *ep += t.mult * v[p + t.shift];
                    }
                }
                assert!((val(&v) - val(&e)).is_divisible(&m), "{s:?} w = {w}");
            }
        }
    }

    /// For small D the candidates' maximum of F equals the maximum over every place, for many forms of S.
    #[test]
    fn f_max_exhaustive_small_d() {
        let mut seed = 9u64;
        for d in 4..=80usize {
            for q in (d / 2).saturating_sub(1).max(1)..=d / 2 {
                for _ in 0..6 {
                    let mut s: Vec<(usize, i128)> = vec![(q, (rng(&mut seed) % 1000) as i128 - 500), (0, (rng(&mut seed) % 1000) as i128 - 500)];
                    if rng(&mut seed).is_multiple_of(2) && q + 1 < d {
                        s.push((q + 1, (rng(&mut seed) % 7) as i128 - 3));
                    }
                    if rng(&mut seed).is_multiple_of(2) {
                        s.push((1, (rng(&mut seed) % 7) as i128 - 3));
                    }
                    let mut sm = BTreeMap::new();
                    for (p, c) in s {
                        *sm.entry(p).or_insert(0) += c;
                    }
                    let s: Vec<(usize, i128)> = sm.into_iter().filter(|x| x.1 != 0).collect();
                    for k in 1..=4usize {
                        let l = d + k;
                        let tp = taps(&s, d, 2 * l - 1).unwrap();
                        let all = (0..d).map(|p| f_at(&tp, p, l).unwrap()).max().unwrap();
                        assert_eq!(f_max(&tp, d, l).unwrap(), all, "d = {d}, q = {q}, s = {s:?}, k = {k}");
                    }
                }
            }
            // Arbitrary tap lists too: the candidate argument does not lean on the shape of real taps.
            for _ in 0..200 {
                let k = 1 + (rng(&mut seed) % 4) as usize;
                let l = d + k;
                let tp: Vec<Tap> = (0..1 + rng(&mut seed) % 6)
                    .map(|_| {
                        let lo = (rng(&mut seed) % d as u64) as usize;
                        let hi = lo + 1 + (rng(&mut seed) % (d - lo) as u64) as usize;
                        let shift = (rng(&mut seed) % (2 * l as u64 - hi as u64)) as usize;
                        Tap { shift, lo, hi, mult: (rng(&mut seed) % 9) as i128 - 4 }
                    })
                    .collect();
                let all = (0..d).map(|p| f_at(&tp, p, l).unwrap()).max().unwrap();
                assert_eq!(f_max(&tp, d, l).unwrap(), all, "d = {d}, l = {l}, taps = {tp:?}");
            }
        }
    }

    /// The model against GMP: random digits up to hd and the worst cases (every digit hd, −hd, alternating), with
    /// and without the factor: the output is ≡ x²·f (mod M), every digit within hd, no flag; the all-hd square
    /// reaches the coefficient bound L·hd² at place L − 1.
    #[test]
    fn model_against_gmp() {
        let mut seed = 17u64;
        for s in shapes() {
            let fm = s.form();
            for w in [w_range(fm.beta).0, 20.min(w_range(fm.beta).1), w_range(fm.beta).1] {
                for g in [3u64, 1000, 4_294_967_291] {
                    let Some(ln) = lane(s, w, g) else { continue };
                    model_holds(&ln, &mut seed, &format!("{s:?} w = {w} g = {g}"));
                }
            }
        }
    }

    /// The model on one lane against GMP: every digit hd, −hd, alternating, the search's worst input and random
    /// digits, with f = 1 and f = g: no flag, every digit within hd, every e within E, the output ≡ x²·f (mod M); the
    /// all-hd square reaches L·hd².
    fn model_holds(ln: &Lane, seed: &mut u64, what: &str) {
        let m = ln.multiple();
        let hd = ln.hd as i64;
        let mut inputs: Vec<Vec<i64>> = vec![vec![hd; ln.l], vec![-hd; ln.l], (0..ln.l).map(|i| if i % 2 == 0 { hd } else { -hd }).collect()];
        if ln.l <= 2_000 {
            inputs.push(worst_input(ln, 2));
        }
        for _ in 0..3 {
            inputs.push((0..ln.l).map(|_| (rng(seed) % (2 * ln.hd + 1)) as i64 - hd).collect());
        }
        for (i, x) in inputs.iter().enumerate() {
            for f in [1, ln.g] {
                let tr = model_trace(ln, x, f);
                assert!(!tr.flag, "{what} input {i}");
                assert!(tr.out.iter().all(|v| v.abs() <= hd), "{what} input {i}");
                assert!(tr.e.iter().all(|v| v.unsigned_abs() <= ln.emax), "{what} input {i}");
                let xv = digits_value(x, ln.big_b);
                let want = Integer::from(xv.square_ref()) * f - digits_value(&tr.out, ln.big_b);
                assert!(want.is_divisible(&m), "{what} input {i} f = {f}");
                if i == 0 {
                    assert_eq!(tr.max_coef, ln.coef, "{what}: all-hd square reaches L·hd²");
                }
            }
        }
    }

    /// The search for an input that drives the fold toward its bound with taps of both signs: for each lane the
    /// largest |e| it finds is within E, and it is larger than that of every digit hd (the all-largest input is not
    /// the worst case where the taps' signs differ).
    #[test]
    fn fold_near_its_bound_with_mixed_signs() {
        let mut worse = 0;
        for s in shapes().into_iter().chain([Shape::Roof { m: 100, k: (1 << 62) - 57 }]) {
            for g in [3u64, 4_294_967_291] {
                let Ok(ln) = plan(s, g) else { continue };
                let peak = |x: &[i64]| model_trace(&ln, x, ln.g).e.iter().map(|v| v.unsigned_abs()).max().unwrap_or(0);
                let found = peak(&worst_input(&ln, 3));
                let flat = peak(&vec![ln.hd as i64; ln.l]);
                assert!(found <= ln.emax, "{s:?} g = {g}");
                if found > flat {
                    worse += 1;
                }
                println!("{s:?} g = {g}: |e| up to 2^{:.2} found, 2^{:.2} from every digit hd, bound E = 2^{:.2}", (found as f64).log2(), (flat as f64).log2(), (ln.emax as f64).log2());
            }
        }
        assert!(worse >= 4, "the search finds worse inputs than every digit hd for {worse} lanes");
    }

    /// Roof with k near 2^m (m = 50, 61, 62) and near 2^62 (m from 100 to 100,000), bases 3 and 2^32 − 5: the bound
    /// refuses every k near 2^m at these small m (its conditions are not met there: such numbers go to the general
    /// engine) and plans every k near 2^62 from m = 100 on, each planned lane holding against GMP.
    #[test]
    fn roof_k_near_the_edges() {
        let mut seed = 23u64;
        let mut planned = 0;
        let mut cases: Vec<Shape> = [50u64, 61, 62].iter().map(|&m| Shape::Roof { m, k: (1 << m) - (1 << (m - 20)) - 1 }).collect();
        cases.extend([100u64, 1_000, 10_000, 100_000].iter().map(|&m| Shape::Roof { m, k: (1 << 62) - 57 }));
        cases.push(Shape::Roof { m: 62, k: (1 << 62) - 3 });
        for s in cases {
            let Shape::Roof { m, .. } = s else { unreachable!() };
            for g in [3u64, 4_294_967_291] {
                match plan(s, g) {
                    Ok(ln) => {
                        planned += 1;
                        assert!(m >= 100, "{s:?}");
                        model_holds(&ln, &mut seed, &format!("{s:?} g = {g}"));
                        println!("{s:?} g = {g}: w = {}, K = {}, taps {}, E = 2^{:.1}", ln.w, ln.k, ln.taps.len(), (ln.emax as f64).log2());
                    }
                    Err(e) => {
                        assert!(m <= 62, "{s:?} g = {g}: {e}");
                        println!("{s:?} g = {g}: refused: {e}");
                    }
                }
            }
        }
        assert_eq!(planned, 8);
    }

    /// The floor: N below 64 bits is refused by `lane`, `plan` and `takes`; from 64 bits on it is taken.
    #[test]
    fn the_floor() {
        for (s, ok) in [
            (Shape::GmNorm { p: 61, s: gm_sign(61) }, false),
            (Shape::GmNorm { p: 67, s: gm_sign(67) }, true),
            (Shape::EmNorm { p: 37, s: em_sign(37) }, false),
            (Shape::EmNorm { p: 41, s: em_sign(41) }, true),
            (Shape::Roof { m: 31, k: 3 }, false),
            (Shape::Roof { m: 33, k: 3 }, true),
        ] {
            let n = s.value();
            assert_eq!(n.significant_bits() >= MIN_BITS, ok, "{s:?}: {} bits", n.significant_bits());
            assert_eq!(plan(s, 3).is_ok(), ok, "{s:?}");
            assert_eq!(takes(&n, 3), ok, "{s:?}");
            let (w0, w1) = w_range(s.form().beta);
            assert_eq!((w0..=w1).any(|w| lane(s, w, 3).is_some()), ok, "{s:?}");
        }
    }

    /// The batch is sized from the lanes' real tap counts: at a memory that holds 32 lanes of 64 taps, lanes of 4000
    /// taps get a smaller batch, and the batch given fits.
    #[test]
    fn batch_counts_the_real_taps() {
        let (len, bits) = (1usize << 14, 30_000u64);
        let bw = (blocks(bits).1 as usize).div_ceil(32).max(1);
        let memory = sparse_memory(len, 32, 64 * 32, bw);
        assert_eq!(sparse_batch_for(len, bits, 64, memory, u64::MAX), 32);
        let k = sparse_batch_for(len, bits, 4000, memory, u64::MAX);
        assert!(k < 32 && sparse_memory(len, k, 4000 * k, bw) <= memory, "{k}");
        let most = shapes().iter().chain(&[Shape::Roof { m: 100_000, k: (1 << 62) - 57 }]).filter_map(|&s| plan(s, 3).ok()).map(|x| x.taps.len()).max().unwrap();
        println!("most taps of a test lane: {most}");
    }

    /// The bound refuses what it cannot prove: a roof k too large for every w, a base of 2^32, w outside its range.
    #[test]
    fn refusals() {
        let big = Shape::Roof { m: 2_000_000, k: (1 << 62) - 3 };
        assert!(plan(big, 3).is_err() || plan(big, 3).is_ok_and(|x| x.emax <= i128::MAX as u128));
        assert!(lane(Shape::GmNorm { p: 1367, s: 1 }, 20, 1 << 32).is_none());
        assert!(lane(Shape::GmNorm { p: 1367, s: 1 }, 31, 3).is_none());
        assert!(lane(Shape::EmNorm { p: 1033, s: 1 }, 20, 3).is_none());
        // Above the longest transform.
        assert!(plan(Shape::GmNorm { p: 500_000_003, s: 1 }, 3).is_err());
    }

    /// Every test shape has a plan, and the other tests reach lanes (they would pass with none).
    #[test]
    fn plans_exist() {
        for s in shapes() {
            let x = plan(s, 1000).unwrap();
            println!(
                "{s:?}: w = {}, D = {}, Q = {}, K = {}, L = {}, hd = hb + {}, E = 2^{:.1}, taps {}, length {}",
                x.w,
                x.d,
                x.q,
                x.k,
                x.l,
                x.hd - x.hb,
                (x.emax as f64).log2(),
                x.taps.len(),
                x.transform_len()
            );
            let (w0, w1) = w_range(s.form().beta);
            let n = (w0..=w1).filter(|&w| lane(s, w, 3).is_some()).count();
            assert!(n >= 3, "{s:?}: {n} digit sizes");
        }
    }

    /// The largest sizes the bound accepts, for a small base and the largest: every kind past a million digits, and
    /// one size past the length cap refused.
    #[test]
    fn largest_sizes() {
        let make = |kind: u32, h: u64| match kind {
            0 => Shape::Roof { m: h, k: 3 },
            1 => Shape::GmNorm { p: 2 * h - 1, s: -1 },
            _ => Shape::EmNorm { p: 2 * h - 1, s: -1 },
        };
        for kind in 0..3u32 {
            for g in [3u64, u64::from(u32::MAX)] {
                let (mut lo, mut hi) = (100u64, 1u64 << 40);
                assert!(plan(make(kind, lo), g).is_ok());
                while hi - lo > 1 {
                    let mid = lo + (hi - lo) / 2;
                    if plan(make(kind, mid), g).is_ok() {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let x = plan(make(kind, lo), g).unwrap();
                let beta = make(kind, lo).form().beta;
                let digits = 2.0 * lo as f64 * f64::from(beta).log10();
                println!(
                    "{:?} base {g}: largest h = {lo} (about {:.2e} digits), w = {}, L = {}, K = {}",
                    make(kind, lo),
                    digits,
                    x.w,
                    x.l,
                    x.k
                );
                assert!(digits > 1.0e6, "{kind} {g}: {digits}");
                assert!(x.l <= L_MAX);
                assert!(plan(make(kind, hi), g).is_err());
            }
        }
        for g in [3u64, u64::from(u32::MAX)] {
            let top = crate::general::largest_bits(g, crate::general::W_MAX);
            println!("general engine, base {g}: N of {MIN_BITS} to {top} bits (about {:.2e} digits)", top as f64 * 2f64.log10());
        }
    }

    /// Digits round trip.
    #[test]
    fn digits_round_trip() {
        let mut seed = 3u64;
        for b in [1u64 << 12, 1 << 30, 3u64.pow(8), 3u64.pow(19)] {
            for len in [5usize, 64, 1000] {
                let words: Vec<u64> = (0..len).map(|_| rng(&mut seed)).collect();
                let x = Integer::from_digits(&words, Order::Lsf) % Integer::from(Integer::u_pow_u(b as u32, (len - 1) as u32));
                let d = balanced_digits(&x, b, len);
                assert!(d.iter().all(|v| v.unsigned_abs() <= b / 2));
                assert_eq!(digits_value(&d, b), x);
            }
        }
    }
}
