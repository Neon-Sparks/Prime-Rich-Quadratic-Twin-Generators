//! The base-z path on the card (step 5 of `research/card_all_kinds_design.md`): the checked power x ← x²·g^bit modulo
//! the numbers of `gspiral`, `gspiral-mirror` and `espiral`, one transform squaring per step. The design as built,
//! the bound and its proof, and what the tests show: `research/card_all_kinds_design.md`, "Base-z path (step 5)".
//!
//! **The ring.** N = Norm(π') with π' = z^L − i (gspiral), z^L + i (mirror) or z^L + ω (espiral), π' primitive (its
//! two coordinates prime to each other), so Z[i]/(π') ≅ Z/N (Z[ω] for espiral). With β = z^m (m dividing L) and
//! L' = L/m, a residue is a polynomial in T = β of L' Gaussian (Eisenstein) digits modulo T^L' − u, u = i, −i or −ω.
//! As a ring Z[i][T]/(T^L' ∓ i) ≅ Z[T]/(T^(2L') + 1) (i = ±T^L') and Z[ω][T]/(T^L' + ω) ≅ Z[T]/(T^(2L') − T^L' + 1)
//! (ω = −T^L'): the card holds n = 2L' signed real digits x_k, and the digit g_k of place k < L' is
//! x_k + σ·x_(k+L')·(i or ω), σ = +1 for gspiral, −1 for the mirror and espiral.
//!
//! **One step.** The card's three-prime transform (zero-padded, length a power of two from 2n) squares the n digits;
//! `zpiece` rebuilds the coefficients (centred Garner), folds them (T^n ≡ −1, or T^(2L') ≡ T^L' − 1 with at most two
//! levels), multiplies by g where the bit is 1, forms each place's Gaussian value G_p and cuts it into K pieces by
//! rounded division by β (the last piece what is left); `zcarry` sums the pieces landing on each place (a piece past
//! place L' − 1 comes back times u), divides each sum once more by β and adds the quotient of the place below.
//!
//! **The quotient** of each rounded division is exact: x·conj(β) divided by Norm β with one step of the
//! Möller–Granlund division by a precomputed reciprocal (exact floor; [`div_round`]), so the rounding error of each
//! coordinate is at most 1/2. **The bound** ([`bound`]), a proof in integer arithmetic: every coefficient |c| ≤ n·h²
//! ≤ (P − 1)/2, every quotient below 2^63 and every product below 2^127, K pieces hold the value, and the digits after
//! the carries are at most h again. A number, base or size outside it is refused; it goes to the general engine.

use crate::arith::{prime_product, J2, LB, NK, PRIMES};
use crate::card::{cl_err, general_twiddles, Card};
use crate::general::{checked_chain, exp_blocks, general_arith, inv32, kern, powmod, run, to_mont, Arg, DigitFault, Kn, Outcome, Power, PowerChain, PowerJob, Systematic, EXP_MIN_BITS, MIN_BITS};
use crate::sparse::square_coefs;
use kt_core::kind::spiral::{factor_u64, l_is_eisenstein, SpiralKind, SpiralParams, ESPIRAL, GSPIRAL, GSPIRAL_MIRROR};
use kt_core::modp::sqrt_mod;
use kt_core::proof::ArithStats;
use opencl3::context::Context;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_long, cl_uint, CL_BLOCKING};
use rayon::prelude::*;
use rug::ops::{DivRounding, Pow, RemRounding};
use rug::{Complete, Integer};
use std::collections::BTreeMap;
use std::ptr;
use std::sync::{Arc, Mutex};
use Arg::{Mem, U};

pub type Result<T> = std::result::Result<T, String>;

/// The most pieces a value is cut into.
pub const K_MAX: u32 = 8;
/// The most real digits n of a residue: the transform length 2^24 is the longest the card builds.
pub const N_MAX: usize = 1 << 23;
/// The shortest transform the path takes.
pub const LEN_MIN: usize = 32;

/// The kinds the path takes. (`gmult` is not among them: its leading factor (1 + i)^j makes the ring element
/// c·z^L − i not monic in z, see the research note.)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    /// |z^L − i|², T^L' = i.
    Spiral,
    /// |z^L + i|², T^L' = −i.
    Mirror,
    /// Norm(z^L + ω), T^L' = −ω.
    Eisenstein,
}

impl Kind {
    pub fn spiral_kind(self) -> &'static SpiralKind {
        match self {
            Kind::Spiral => &GSPIRAL,
            Kind::Mirror => &GSPIRAL_MIRROR,
            Kind::Eisenstein => &ESPIRAL,
        }
    }
    pub fn eis(self) -> bool {
        self == Kind::Eisenstein
    }
    /// σ: the sign of x_(k+L') in the digit's second coordinate.
    pub fn sigma(self) -> i64 {
        if self == Kind::Spiral {
            1
        } else {
            -1
        }
    }
    fn code(self) -> u32 {
        match self {
            Kind::Spiral => 0,
            Kind::Mirror => 1,
            Kind::Eisenstein => 2,
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The card's integer arithmetic, word for word (the kernels do the same operations).

/// The constants of the exact division by M = Norm β: s = the leading zeros of M (M below 2^63, so s ≥ 1),
/// dn = M·2^s (top bit set) and v = ⌊(2^128 − 1)/dn⌋ − 2^64 (Möller–Granlund's reciprocal).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Div {
    pub m: u64,
    pub s: u32,
    pub dn: u64,
    pub v: u64,
}

impl Div {
    /// None where M is below 2 or from 2^63.
    pub fn new(m: u64) -> Option<Div> {
        if !(2..1 << 63).contains(&m) {
            return None;
        }
        let s = m.leading_zeros();
        let dn = m << s;
        let v = (u128::MAX / u128::from(dn) - (1u128 << 64)) as u64;
        Some(Div { m, s, dn, v })
    }
}

/// Möller–Granlund's division of the two words (u1, u0) by dn (top bit set) with u1 < dn: the exact quotient and
/// remainder ("Improved division by invariant integers", 2011, Algorithm 4; at most two corrections).
pub fn mg_div(u1: u64, u0: u64, dn: u64, v: u64) -> (u64, u64) {
    let p = u128::from(v) * u128::from(u1);
    let (q0, c) = (p as u64).overflowing_add(u0);
    let mut q1 = ((p >> 64) as u64).wrapping_add(u1).wrapping_add(1).wrapping_add(u64::from(c));
    let mut r = u0.wrapping_sub(q1.wrapping_mul(dn));
    if r > q0 {
        q1 = q1.wrapping_sub(1);
        r = r.wrapping_add(dn);
    }
    if r >= dn {
        q1 = q1.wrapping_add(1);
        r = r.wrapping_sub(dn);
    }
    (q1, r)
}

/// The rounded quotient of x by M, as the kernel's `dround`: q = sign(x)·⌊(|x| + ⌊M/2⌋)/M⌋, so x − q·M is at most
/// M/2 in size. None (the kernel's flag, quotient 0) where the quotient would reach 2^63.
pub fn div_round(x: i128, d: &Div) -> Option<i64> {
    let neg = x < 0;
    let u = x.unsigned_abs() + u128::from(d.m >> 1);
    if u >> (128 - d.s) != 0 {
        return None;
    }
    let us = u << d.s;
    let (u1, u0) = ((us >> 64) as u64, us as u64);
    if u1 >= d.dn >> 1 {
        return None;
    }
    let (q, _) = mg_div(u1, u0, d.dn, d.v);
    Some(if neg { (q as i64).wrapping_neg() } else { q as i64 })
}

/// An element a + b·i (or a + b·ω) in 128-bit two's complement, every operation modulo 2^128.
pub type Z2 = (i128, i128);

/// x·y in Z[i] (eis false) or Z[ω] (ω² = −1 − ω), modulo 2^128.
pub fn rmul(eis: bool, x: Z2, y: Z2) -> Z2 {
    if eis {
        let bd = x.1.wrapping_mul(y.1);
        (x.0.wrapping_mul(y.0).wrapping_sub(bd), x.0.wrapping_mul(y.1).wrapping_add(x.1.wrapping_mul(y.0)).wrapping_sub(bd))
    } else {
        (x.0.wrapping_mul(y.0).wrapping_sub(x.1.wrapping_mul(y.1)), x.0.wrapping_mul(y.1).wrapping_add(x.1.wrapping_mul(y.0)))
    }
}

/// The conjugate: a − b·i, or (a − b) − b·ω.
pub fn rconj(eis: bool, x: Z2) -> Z2 {
    if eis {
        (x.0.wrapping_sub(x.1), x.1.wrapping_neg())
    } else {
        (x.0, x.1.wrapping_neg())
    }
}

/// u·x for the kind's unit u = T^L': i, −i or −ω (−ω·(a + bω) = b + (b − a)ω). In 64 bits as the kernel's sums.
pub fn unit(kind: Kind, x: (i64, i64)) -> (i64, i64) {
    match kind {
        Kind::Spiral => (x.1.wrapping_neg(), x.0),
        Kind::Mirror => (x.1, x.0.wrapping_neg()),
        Kind::Eisenstein => (x.1, x.1.wrapping_sub(x.0)),
    }
}

/// The lane's numbers the step needs (from [`bound`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Step {
    pub kind: Kind,
    pub beta: (i64, i64),
    pub div: Div,
    pub lp: usize,
    pub k: u32,
    /// The pieces' Euclidean bound R and its square, their coordinates' bound.
    pub r: u64,
    pub r2: u64,
    pub rc: u64,
    /// The digits' Euclidean bound H and its square, the real digits' bound h.
    pub hh: u64,
    pub hh2: u64,
    pub h: u64,
}

/// round(x/β) and the remainder x − q·β (as `gdiv` in the kernel); the flag where a quotient would reach 2^63.
fn gdiv(st: &Step, x: Z2, bad: &mut bool) -> (Z2, Z2) {
    let eis = st.kind.eis();
    let b = (i128::from(st.beta.0), i128::from(st.beta.1));
    let xx = rmul(eis, x, rconj(eis, b));
    let qa = div_round(xx.0, &st.div).unwrap_or_else(|| {
        *bad = true;
        0
    });
    let qb = div_round(xx.1, &st.div).unwrap_or_else(|| {
        *bad = true;
        0
    });
    let q = (i128::from(qa), i128::from(qb));
    let qb_ = rmul(eis, q, b);
    (q, (x.0.wrapping_sub(qb_.0), x.1.wrapping_sub(qb_.1)))
}

/// The squared norm of a digit in 64 bits (modulo 2^64; exact where the coordinates are within the bound).
fn norm64(eis: bool, x: (i64, i64)) -> u64 {
    let (a, b) = (x.0 as u64, x.1 as u64);
    let s = a.wrapping_mul(a).wrapping_add(b.wrapping_mul(b));
    if eis {
        s.wrapping_sub(a.wrapping_mul(b))
    } else {
        s
    }
}

/// The K pieces of one place's value G (as `zpiece`): K − 1 remainders of rounded division by β, then the last
/// quotient; the flag where a quotient would reach 2^63 or the last piece is outside the bound.
pub fn pieces(st: &Step, g: Z2, bad: &mut bool) -> Vec<(i64, i64)> {
    let k = st.k as usize;
    let mut out = Vec::with_capacity(k);
    let mut cur = g;
    for _ in 0..k - 1 {
        let (q, r) = gdiv(st, cur, bad);
        out.push((r.0 as i64, r.1 as i64));
        cur = q;
    }
    let fits = |v: i128| v == i128::from(v as i64) && (v as i64).unsigned_abs() <= st.rc;
    if !fits(cur.0) || !fits(cur.1) || norm64(st.kind.eis(), (cur.0 as i64, cur.1 as i64)) > st.r2 {
        *bad = true;
    }
    out.push((cur.0 as i64, cur.1 as i64));
    out
}

/// s_J: the sum of the pieces landing on place J (as the kernel's `ssum`, in 64 bits): piece t of place p lands on
/// p + t, coming back to (p + t) − c·L' times u^c.
fn ssum(st: &Step, pc: &[Vec<(i64, i64)>], j: usize) -> (i64, i64) {
    let lp = st.lp as i64;
    let mut s = (0i64, 0i64);
    for t in 0..st.k as i64 {
        let mut p = j as i64 - t;
        let mut c = 0;
        while p < 0 {
            p += lp;
            c += 1;
        }
        let mut v = pc[p as usize][t as usize];
        for _ in 0..c {
            v = unit(st.kind, v);
        }
        s = (s.0.wrapping_add(v.0), s.1.wrapping_add(v.1));
    }
    s
}

/// The digit of place j after the second round (as `zcarry`): r(s_j) + u^[j = 0]·q(s_(j−1)), and the flag.
pub fn digit(st: &Step, pc: &[Vec<(i64, i64)>], j: usize, bad: &mut bool) -> (i64, i64) {
    let below = if j == 0 { st.lp - 1 } else { j - 1 };
    let s1 = ssum(st, pc, below);
    let s0 = ssum(st, pc, j);
    let (q1, _) = gdiv(st, (i128::from(s1.0), i128::from(s1.1)), bad);
    let (_, r0) = gdiv(st, (i128::from(s0.0), i128::from(s0.1)), bad);
    let mut q = (q1.0 as i64, q1.1 as i64);
    if j == 0 {
        q = unit(st.kind, q);
    }
    let d = ((r0.0 as i64).wrapping_add(q.0), (r0.1 as i64).wrapping_add(q.1));
    let xb = d.1.wrapping_mul(st.kind.sigma());
    if d.0.unsigned_abs() > st.h || xb.unsigned_abs() > st.h || norm64(st.kind.eis(), d) > st.hh2 {
        *bad = true;
    }
    d
}

// ---------------------------------------------------------------------------------------------------------------
// The bound.

fn ceil_div(a: &Integer, b: &Integer) -> Integer {
    let (q, r) = a.div_rem_ref(b).complete();
    if r > 0 {
        q + 1u32
    } else {
        q
    }
}

fn ceil_sqrt(a: &Integer) -> Integer {
    let r = Integer::from(a.sqrt_ref());
    if Integer::from(r.square_ref()) < *a {
        r + 1u32
    } else {
        r
    }
}

/// The proved numbers of one lane: the step's numbers, the largest coefficient n·h², the largest folded value E
/// (with the factor) and the bound V0 of a place's value |G|, and the largest coordinate of every product x·conj β
/// the divisions see.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bound {
    pub step: Step,
    pub n: usize,
    pub g: u64,
    pub coef: u128,
    pub emax: u128,
    pub v0: u128,
    pub xmax: u128,
}

/// The bound for the kind, β (Norm β from 2 to 2^63 − 1), n = 2L' real digits and the base g (2 to 2^32 − 1): Some
/// where every step is exact for digits within it, None where it is not proved. Integer arithmetic with GMP; every
/// rounding is upward. In Euclidean norms |·|, with ρ² = 1/2 (Z[i]) or 3/4 (Z[ω]) the largest |δ|² of a rounding
/// error δ whose two coordinates are at most 1/2, and c = 1 (Z[i]) or 4/3 (Z[ω]) the largest coordinate² of an
/// element of norm 1:
///
/// 1. a remainder r = x − round(x/β)·β = δ·β has |r| ≤ R = ⌈√⌈ρ²·Norm β⌉⌉ (the division is exact: [`div_round`]);
/// 2. a sum of K pieces each within R is within K·R; its quotient by β within Qm = ⌈K·R/⌊√Norm β⌋⌉ + 1; so an output
///    digit r(s_j) + u·q(s_(j−1)) is within H = R + Qm (u a unit), and each real digit within h = ⌈√⌈c·H²⌉⌉;
/// 3. a coefficient of the square of n digits within h is at most n·h² ≤ (P − 1)/2 (Garner's centred value is the
///    coefficient), and every digit is below P3 (it enters the transform as p + d);
/// 4. a folded value is at most E = g·n·h² (Z[i]: e_p = c_p − c_(p+n), n terms) or ⌈3·g·n·h²/2⌉ (Z[ω]: at most 3L'
///    terms), so |G| ≤ V0 = ⌈√(2E²)⌉ or ⌈√(3E²)⌉;
/// 5. pieces: V_(t+1) = ⌈V_t/⌊√Norm β⌋⌉ + 1 bounds the quotient of a value within V_t; K is the least count with
///    V_(K−1) ≤ R (every piece then within R); each division sees x·conj β with coordinates at most ⌈√⌈c·V_t²·Norm β⌉⌉,
///    which must be below 2^126 and keep the quotient below 2^63 (one Möller–Granlund step); likewise the second
///    round's sums (within K·R);
/// 6. K, H and h are raised together until K holds (K ≤ [`K_MAX`]); the processor's digits are within H too.
pub fn bound(kind: Kind, beta: (i64, i64), n: usize, g: u64) -> Option<Bound> {
    let eis = kind.eis();
    if n < 2 || !n.is_multiple_of(2) || n > N_MAX || !(2..=u64::from(u32::MAX)).contains(&g) {
        return None;
    }
    let (ba, bb) = (i128::from(beta.0), i128::from(beta.1));
    let nb = if eis { ba * ba - ba * bb + bb * bb } else { ba * ba + bb * bb };
    let div = Div::new(u64::try_from(nb).ok()?)?;
    let nbi = Integer::from(nb);
    let (rn, rd) = if eis { (3u32, 4u32) } else { (1, 2) };
    let (cn, cd) = if eis { (4u32, 3u32) } else { (1, 1) };
    let r = ceil_sqrt(&ceil_div(&(nbi.clone() * rn), &Integer::from(rd)));
    let sqf = Integer::from(nbi.sqrt_ref());
    // Step 6 of the proof: a value within R divided by β has a quotient within ⌈R/⌊√Norm β⌋⌉ + 1 ≤ R when R ≥ 2 and
    // ⌊√Norm β⌋ ≥ 2, so divisions past the count a lane needs (K raised for H) keep every piece within R.
    if r < 2 || sqf < 2 {
        return None;
    }
    let half_p = Integer::from((prime_product(3) - 1) / 2);
    let p3 = Integer::from(PRIMES[2]);
    let two126 = Integer::from(1) << 126;
    let lim63 = (Integer::from(1) << 63) * &nbi;
    let half_m = Integer::from(&nbi >> 1);
    let coord = |v: &Integer| ceil_sqrt(&ceil_div(&(Integer::from(v.square_ref()) * &nbi * cn), &Integer::from(cd)));
    let nn = Integer::from(n);
    let gg = Integer::from(g);
    let mut k = 1u32;
    for _ in 0..16 {
        let qm = ceil_div(&(r.clone() * k), &sqf) + 1u32;
        let hh = r.clone() + &qm;
        let h = ceil_sqrt(&ceil_div(&(Integer::from(hh.square_ref()) * cn), &Integer::from(cd)));
        if h >= p3 {
            return None;
        }
        let h2 = Integer::from(h.square_ref());
        let coef = Integer::from(&nn * &h2);
        if coef > half_p {
            return None;
        }
        let e = if eis { ceil_div(&(Integer::from(3) * &gg * &coef), &Integer::from(2)) } else { Integer::from(&gg * &coef) };
        let v0 = ceil_sqrt(&(Integer::from(e.square_ref()) * if eis { 3u32 } else { 2 }));
        if e >= two126 {
            return None;
        }
        let mut v = v0.clone();
        let mut kk = 1u32;
        let mut xmax = Integer::new();
        while v > r {
            let xc = coord(&v);
            if xc >= two126 || Integer::from(&xc + &half_m) >= lim63 {
                return None;
            }
            xmax = xmax.max(xc);
            v = ceil_div(&v, &sqf) + 1u32;
            kk += 1;
            if kk > K_MAX {
                return None;
            }
        }
        if kk > k {
            k = kk;
            continue;
        }
        // The second round: sums within K·R.
        let xc = coord(&(r.clone() * k));
        if xc >= two126 || Integer::from(&xc + &half_m) >= lim63 {
            return None;
        }
        xmax = xmax.max(xc);
        let rc = ceil_sqrt(&ceil_div(&(Integer::from(r.square_ref()) * cn), &Integer::from(cd)));
        // The kernels' norm checks in 64 bits: 3·coordinate² below 2^64.
        let two64 = Integer::from(1) << 64;
        if Integer::from(rc.square_ref()) * 3u32 >= two64 || h2.clone() * 3u32 >= two64 {
            return None;
        }
        let to = |x: &Integer| x.to_u64().expect("checked above");
        let step = Step {
            kind,
            beta,
            div,
            lp: n / 2,
            k,
            r: to(&r),
            r2: to(&Integer::from(r.square_ref())),
            rc: to(&rc),
            hh: to(&hh),
            hh2: to(&Integer::from(hh.square_ref())),
            h: to(&h),
        };
        return Some(Bound { step, n, g, coef: coef.to_u128()?, emax: e.to_u128()?, v0: v0.to_u128()?, xmax: xmax.to_u128()? });
    }
    None
}

// ---------------------------------------------------------------------------------------------------------------
// Numbers of the kinds, and their shape from N alone.

/// One number of a kind the path takes: N = Norm(z^L ∓ i) or Norm(z^L + ω), z = a + b·i (or ω).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SpiralShape {
    pub kind: Kind,
    pub l: u32,
    pub a: i64,
    pub b: i64,
}

/// An element with GMP coordinates.
pub type Big = (Integer, Integer);

fn bmul(eis: bool, x: &Big, y: &Big) -> Big {
    if eis {
        let bd = Integer::from(&x.1 * &y.1);
        (Integer::from(&x.0 * &y.0) - &bd, Integer::from(&x.0 * &y.1) + Integer::from(&x.1 * &y.0) - bd)
    } else {
        (Integer::from(&x.0 * &y.0) - Integer::from(&x.1 * &y.1), Integer::from(&x.0 * &y.1) + Integer::from(&x.1 * &y.0))
    }
}

fn bnorm(eis: bool, x: &Big) -> Integer {
    let s = Integer::from(x.0.square_ref()) + Integer::from(x.1.square_ref());
    if eis {
        s - Integer::from(&x.0 * &x.1)
    } else {
        s
    }
}

fn bconj(eis: bool, x: &Big) -> Big {
    if eis {
        (Integer::from(&x.0 - &x.1), Integer::from(-&x.1))
    } else {
        (x.0.clone(), Integer::from(-&x.1))
    }
}

/// ⌊(2x + m)/(2m)⌋ for m > 0: x/m rounded (halves up).
fn round_q(x: &Integer, m: &Integer) -> Integer {
    let num = Integer::from(x << 1u32) + m;
    num.div_floor(Integer::from(m << 1u32))
}

/// round(x/d) coordinate by coordinate, and the remainder x − q·d.
fn bdivrem(eis: bool, x: &Big, d: &Big) -> (Big, Big) {
    let nd = bnorm(eis, d);
    let p = bmul(eis, x, &bconj(eis, d));
    let q = (round_q(&p.0, &nd), round_q(&p.1, &nd));
    let qd = bmul(eis, &q, d);
    let r = (Integer::from(&x.0 - &qd.0), Integer::from(&x.1 - &qd.1));
    (q, r)
}

fn bpow(eis: bool, x: &Big, mut e: u64) -> Big {
    let mut r: Big = (Integer::from(1), Integer::new());
    let mut b = x.clone();
    while e > 0 {
        if e & 1 == 1 {
            r = bmul(eis, &r, &b);
        }
        e >>= 1;
        if e > 0 {
            b = bmul(eis, &b, &b);
        }
    }
    r
}

impl SpiralShape {
    pub fn params(&self) -> SpiralParams {
        SpiralParams { l: self.l, a: self.a, b: self.b, j: 0 }
    }

    /// N.
    pub fn value(&self) -> Integer {
        self.kind.spiral_kind().value(&self.params())
    }

    /// π' = z^L − i, z^L + i or z^L + ω, whose norm is N.
    pub fn generator(&self) -> Big {
        let (x, y) = self.kind.spiral_kind().element(&self.params());
        match self.kind {
            Kind::Spiral => (x, y - 1u32),
            Kind::Mirror | Kind::Eisenstein => (x, y + 1u32),
        }
    }

    /// Norm z.
    pub fn norm_z(&self) -> u128 {
        let (a, b) = (i128::from(self.a), i128::from(self.b));
        (if self.kind.eis() { a * a - a * b + b * b } else { a * a + b * b }) as u128
    }

    /// The shape of N where N is a number of gspiral, gspiral-mirror or espiral whose π' is primitive, else None
    /// (see [`SpiralShape::find`]).
    pub fn of(n: &Integer) -> Option<SpiralShape> {
        match Self::find(n) {
            Found::Shape(s) => Some(s),
            _ => None,
        }
    }

    /// What N is: a number of gspiral, gspiral-mirror or espiral with a primitive π' (its shape), one whose π' is not
    /// primitive, or none of them. Canonical: the shape of the largest L (the smallest z; the same N is (z^k)^(L/k)
    /// for each k dividing L, and the largest L leaves every m to the plan), then the kinds in the order gspiral,
    /// mirror, espiral and the z in their order; it does not depend on earlier calls.
    ///
    /// Cheap exact tests first, no factoring for a number of no shape: for each allowed L from 2 (2^k up to 2^24, and
    /// 3·2^k for espiral) with N of at most 63·L + 2 bits, the norm P = Norm z^L lies within 2√P of N − 1 (N = P ∓
    /// 2y + 1 for gspiral and mirror, N = P + 2y − x + 1 for espiral, z^L = x + y·i or x + y·ω), so Norm z is ⌊N^(1/L)⌋
    /// or one more; d = N − 1 − P must have d² ≤ 4P, and x² = P − (d/2)² (Gaussian) or (4P − d²)/3 (Eisenstein) must
    /// be a square. Only then is Norm z factored and each z of that norm tried: z^L modulo 2^61 − 1 against x + y·i
    /// (or ω), then N made from the shape exactly and compared.
    pub fn find(n: &Integer) -> Found {
        if n.is_even() || *n < 5 {
            return Found::None;
        }
        let bits = u64::from(n.significant_bits());
        let mut ls: Vec<u32> = Vec::new();
        for k in 1..=24u32 {
            ls.push(1 << k);
        }
        for k in 0..=23u32 {
            ls.push(3 << k);
        }
        ls.retain(|&l| u64::from(l) <= bits && u64::from(l) * 63 + 2 >= bits);
        ls.sort_unstable_by(|a, b| b.cmp(a));
        let n1 = Integer::from(n - 1u32);
        let mut not_primitive = None;
        for l in ls {
            let mut kinds = Vec::new();
            if l.is_power_of_two() {
                kinds.extend([Kind::Spiral, Kind::Mirror]);
            }
            if l_is_eisenstein(l) {
                kinds.push(Kind::Eisenstein);
            }
            if kinds.is_empty() {
                continue;
            }
            let r = Integer::from(n.root_ref(l));
            for dz in [-1i32, 0, 1] {
                let nz = Integer::from(&r + dz);
                if nz < 2 || nz.significant_bits() > 63 {
                    continue;
                }
                let p = nz.clone().pow(l);
                let d = Integer::from(&n1 - &p);
                let p4 = Integer::from(&p << 2u32);
                let d2 = Integer::from(d.square_ref());
                if d2 > p4 {
                    continue;
                }
                let z = nz.to_u64().expect("below 2^63");
                for &kind in &kinds {
                    // z^L = (x, y) with x = ±s.
                    let (s2, y) = match kind {
                        Kind::Spiral | Kind::Mirror => {
                            if d.is_odd() {
                                continue;
                            }
                            let half = Integer::from(&d >> 1u32);
                            let y = if kind == Kind::Spiral { -half } else { half };
                            (Integer::from(&p - y.square_ref()), Some(y))
                        }
                        Kind::Eisenstein => {
                            let t = Integer::from(&p4 - &d2);
                            if !t.is_divisible_u(3) {
                                continue;
                            }
                            (t / 3u32, None)
                        }
                    };
                    if s2 < 0 || !s2.is_perfect_square() {
                        continue;
                    }
                    let s = s2.sqrt();
                    let mut targets: Vec<(Integer, Integer)> = Vec::new();
                    for x in [s.clone(), Integer::from(-&s)] {
                        match &y {
                            Some(y) => targets.push((x, y.clone())),
                            None => {
                                // 2y = d + x.
                                let t = Integer::from(&d + &x);
                                if t.is_even() {
                                    targets.push((x, t >> 1u32));
                                }
                            }
                        }
                    }
                    targets.dedup();
                    for (a, b) in reps(kind.eis(), z) {
                        let zq = zpow_q(kind.eis(), (a, b), l);
                        for (x, y) in &targets {
                            if zq != (mod_q(x), mod_q(y)) {
                                continue;
                            }
                            let sh = SpiralShape { kind, l, a, b };
                            if sh.value() != *n {
                                continue;
                            }
                            let g = sh.generator();
                            if Integer::from(g.0.gcd_ref(&g.1)) == 1u32 {
                                return Found::Shape(sh);
                            }
                            not_primitive.get_or_insert(sh);
                        }
                    }
                }
            }
        }
        not_primitive.map_or(Found::None, Found::NotPrimitive)
    }
}

/// What [`SpiralShape::find`] finds of N.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Found {
    /// A number of a kind with a primitive π' (the canonical shape).
    Shape(SpiralShape),
    /// A number of a kind whose π' is not primitive (N is then a multiple of a square): not taken.
    NotPrimitive(SpiralShape),
    /// A number of none of the three kinds.
    None,
}

const QM: u64 = (1 << 61) - 1;

fn mod_q(x: &Integer) -> u64 {
    let r = Integer::from(x % QM);
    let r = if r < 0 { r + QM } else { r };
    r.to_u64().expect("below Q")
}

/// z^L modulo 2^61 − 1 in Z[i] or Z[ω], as (x, y).
fn zpow_q(eis: bool, z: (i64, i64), mut l: u32) -> (u64, u64) {
    let mm = |a: u64, b: u64| ((u128::from(a) * u128::from(b)) % u128::from(QM)) as u64;
    let mul = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
        let bd = mm(x.1, y.1);
        let re = (mm(x.0, y.0) + QM - bd) % QM;
        let im = (mm(x.0, y.1) + mm(x.1, y.0)) % QM;
        if eis {
            (re, (im + QM - bd) % QM)
        } else {
            (re, im)
        }
    };
    let mut b = (z.0.rem_euclid(QM as i64) as u64, z.1.rem_euclid(QM as i64) as u64);
    let mut r = (1u64, 0u64);
    while l > 0 {
        if l & 1 == 1 {
            r = mul(r, b);
        }
        l >>= 1;
        if l > 0 {
            b = mul(b, b);
        }
    }
    r
}

/// x, y with x² + d·y² = p (p prime, d = 1 or 3), by Cornacchia's algorithm from a square root of −d.
fn cornacchia(p: u64, d: u64) -> Option<(u64, u64)> {
    let t = sqrt_mod((p - d % p) % p, p)?;
    for t0 in [t, p - t] {
        let (mut a, mut b) = (p, t0);
        while u128::from(b) * u128::from(b) >= u128::from(p) {
            (a, b) = (b, a % b);
        }
        let rest = p - b * b;
        if rest.is_multiple_of(d) {
            let y2 = rest / d;
            let y = (y2 as f64).sqrt() as u64;
            for yy in y.saturating_sub(2)..=y + 2 {
                if yy * yy == y2 {
                    return Some((b, yy));
                }
            }
        }
    }
    None
}

/// Every z (all associates) of norm nz in Z[i] or Z[ω], as (a, b); empty where there is none.
pub fn reps(eis: bool, nz: u64) -> Vec<(i64, i64)> {
    let mul = |x: (i128, i128), y: (i128, i128)| rmul(eis, x, y);
    let mut acc: Vec<(i128, i128)> = vec![(1, 0)];
    for (p, e) in factor_u64(nz) {
        let mut opts: Vec<(i128, i128)> = Vec::new();
        let ramified = if eis { p == 3 } else { p == 2 };
        let inert = if eis { p % 3 == 2 } else { p % 4 == 3 };
        if ramified {
            let pi = if eis { (1, -1) } else { (1, 1) };
            let mut x = (1i128, 0i128);
            for _ in 0..e {
                x = mul(x, pi);
            }
            opts.push(x);
        } else if inert {
            if e % 2 == 1 {
                return Vec::new();
            }
            opts.push(((p as i128).pow(e / 2), 0));
        } else {
            let pi = if eis {
                let Some((x, y)) = cornacchia(p, 3) else { return Vec::new() };
                ((x + y) as i128, 2 * y as i128)
            } else {
                let Some((x, y)) = cornacchia(p, 1) else { return Vec::new() };
                (x as i128, y as i128)
            };
            let pc = rconj(eis, pi);
            for k in 0..=e {
                let mut x = (1i128, 0i128);
                for _ in 0..k {
                    x = mul(x, pi);
                }
                for _ in k..e {
                    x = mul(x, pc);
                }
                opts.push(x);
            }
        }
        acc = acc.iter().flat_map(|&a| opts.iter().map(move |&o| (a, o))).map(|(a, o)| mul(a, o)).collect();
    }
    let units: Vec<(i128, i128)> = if eis { vec![(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)] } else { vec![(1, 0), (0, 1), (-1, 0), (0, -1)] };
    let mut out: Vec<(i64, i64)> = acc.iter().flat_map(|&a| units.iter().map(move |&u| mul(a, u))).map(|x| (x.0 as i64, x.1 as i64)).collect();
    out.sort_unstable();
    out.dedup();
    out
}

// ---------------------------------------------------------------------------------------------------------------
// Lanes.

/// One number planned at one m: its shape, β = z^m, L' = L/m, n = 2L' and the bound for base g.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Lane {
    pub shape: SpiralShape,
    pub m: u32,
    pub bound: Bound,
}

impl Lane {
    pub fn step(&self) -> &Step {
        &self.bound.step
    }
    pub fn n(&self) -> usize {
        self.bound.n
    }
    pub fn lp(&self) -> usize {
        self.bound.step.lp
    }
    pub fn g(&self) -> u64 {
        self.bound.g
    }
    /// The transform length: the least power of two from 2n (and from [`LEN_MIN`]).
    pub fn transform_len(&self) -> usize {
        (2 * self.n()).next_power_of_two().max(LEN_MIN)
    }
}

/// z^m with each coordinate below 2^62 in size, else None.
fn beta_of(shape: SpiralShape, m: u32) -> Option<(i64, i64)> {
    let eis = shape.kind.eis();
    let mut x: (i128, i128) = (1, 0);
    for _ in 0..m {
        let a = x.0.checked_mul(i128::from(shape.a))?;
        let b = x.1.checked_mul(i128::from(shape.b))?;
        let c = x.0.checked_mul(i128::from(shape.b))?;
        let d = x.1.checked_mul(i128::from(shape.a))?;
        x = if eis { (a.checked_sub(b)?, c.checked_add(d)?.checked_sub(b)?) } else { (a.checked_sub(b)?, c.checked_add(d)?) };
        if x.0.unsigned_abs() >= 1 << 62 || x.1.unsigned_abs() >= 1 << 62 {
            return None;
        }
    }
    Some((x.0 as i64, x.1 as i64))
}

/// Whether N is below the card's floor (`general::MIN_BITS`): such a number goes to the processor.
fn below_floor(shape: SpiralShape) -> bool {
    let est = f64::from(shape.l) * (shape.norm_z() as f64).log2();
    est < f64::from(MIN_BITS) + 16.0 && shape.value().significant_bits() < MIN_BITS
}

/// The lane of the shape at m (m dividing L; a power of two, or for espiral also 3 times one) for base g, inside the
/// bound; None where it is not proved, N is below `general::MIN_BITS` bits or π' is not primitive. (Primitivity and
/// N are the caller's to know for a shape from [`SpiralShape::of`]; here only the cheap conditions are checked.)
pub fn lane(shape: SpiralShape, m: u32, g: u64) -> Option<Lane> {
    if m == 0 || !shape.l.is_multiple_of(m) || !(m.is_power_of_two() || (shape.kind.eis() && m.is_multiple_of(3) && (m / 3).is_power_of_two())) {
        return None;
    }
    if (!shape.kind.eis() && !shape.l.is_power_of_two()) || (shape.kind.eis() && !l_is_eisenstein(shape.l)) {
        return None;
    }
    if shape.norm_z() < 2 || below_floor(shape) {
        return None;
    }
    let beta = beta_of(shape, m)?;
    let n = 2 * (shape.l / m) as usize;
    let b = bound(shape.kind, beta, n, g)?;
    let ln = Lane { shape, m, bound: b };
    (ln.transform_len() <= 2 * N_MAX).then_some(ln)
}

/// The lane of the shortest transform for the shape and base g (ties: the largest m, the fewest digits); an error in
/// plain words where no m is proved.
pub fn plan(shape: SpiralShape, g: u64) -> Result<Lane> {
    let mut best: Option<Lane> = None;
    let mut ms: Vec<u32> = (0..=24).map(|k| 1u32 << k).collect();
    if shape.kind.eis() {
        ms.extend((0..=23).map(|k| 3u32 << k));
    }
    ms.retain(|&m| m <= shape.l);
    ms.sort_unstable_by(|a, b| b.cmp(a));
    for m in ms {
        if let Some(x) = lane(shape, m, g) {
            if best.as_ref().is_none_or(|b| (x.transform_len(), x.n()) < (b.transform_len(), b.n())) {
                best = Some(x);
            }
        }
    }
    best.ok_or_else(|| format!("the base-z path has no proved bound for {shape:?} with base {g} (it goes to the general engine)"))
}

// ---------------------------------------------------------------------------------------------------------------
// The plain model of the card's step.

/// What the model's step makes: the folded values e (n of them, after the factor), the pieces of each place, the
/// output's n real digits, the flag and the largest |coefficient| of the square.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trace {
    pub e: Vec<i128>,
    pub pieces: Vec<Vec<(i64, i64)>>,
    pub out: Vec<i64>,
    pub flag: bool,
    pub max_coef: u128,
}

/// The fold of the square's coefficients c (2n of them, the last 0) to n values: T^n ≡ −1 (Z[i]); T^(2L') ≡ T^L' − 1,
/// so T^j ≡ T^(j−L') − T^(j−2L') for 2L' ≤ j < 3L' and T^j ≡ −T^(j−3L') from 3L' on (Z[ω]).
pub fn fold(eis: bool, c: &[i128], n: usize) -> Vec<i128> {
    let lp = n / 2;
    let at = |j: usize| c.get(j).copied().unwrap_or(0);
    (0..n)
        .map(|p| {
            if !eis {
                at(p).wrapping_sub(at(p + n))
            } else if p < lp {
                at(p).wrapping_sub(at(p + 2 * lp)).wrapping_sub(at(p + 3 * lp))
            } else {
                at(p).wrapping_add(at(p + lp))
            }
        })
        .collect()
}

/// The pieces of each place (K of them, the last the quotient left), as (real, i or ω) coordinates.
pub type Pieces = Vec<Vec<(i64, i64)>>;

/// The carries of the folded values e (n of them, with the factor): the pieces of each place and the output digits
/// (real, n of them) and the flag. Word for word what the card does.
pub fn carry(st: &Step, e: &[i128]) -> (Pieces, Vec<i64>, bool) {
    let lp = st.lp;
    let sg = i128::from(st.kind.sigma());
    let mut bad = false;
    let pc: Vec<Vec<(i64, i64)>> = (0..lp).map(|p| pieces(st, (e[p], e[p + lp].wrapping_mul(sg)), &mut bad)).collect();
    let mut out = vec![0i64; 2 * lp];
    for j in 0..lp {
        let d = digit(st, &pc, j, &mut bad);
        // The card keeps the low 32 bits of each digit (exact within h; a flagged digit is void but the same).
        out[j] = i64::from(d.0 as i32);
        out[j + lp] = i64::from(d.1.wrapping_mul(st.kind.sigma()) as i32);
    }
    (pc, out, bad)
}

/// The model of the card's step for one lane: the input's n real digits, f = 1 or g.
pub fn model_trace(ln: &Lane, x: &[i64], f: u64) -> Trace {
    let n = ln.n();
    let c = square_coefs(x, 2 * n);
    let max_coef = c.iter().map(|v| v.unsigned_abs()).max().unwrap_or(0);
    let e: Vec<i128> = fold(ln.shape.kind.eis(), &c, n).into_iter().map(|v| v.wrapping_mul(i128::from(f))).collect();
    let (pieces, out, flag) = carry(ln.step(), &e);
    Trace { e, pieces, out, flag, max_coef }
}

/// The model's output digits and flag.
pub fn model_step(ln: &Lane, x: &[i64], f: u64) -> (Vec<i64>, bool) {
    let t = model_trace(ln, x, f);
    (t.out, t.flag)
}

// ---------------------------------------------------------------------------------------------------------------
// Into and out of the digits (the processor, GMP).

/// A test fault of the processor's conversions (`get` and `set`) in one lane: ι one more than its value (get), or β
/// with its first coordinate one more (get and set).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConvFault {
    Iota,
    Beta,
}

/// The processor's side of a lane: N, π', the image ι of i (or ω) modulo N, and the powers of β.
pub struct Conv {
    pub n: Integer,
    pub gen: Big,
    pub iota: Integer,
    eis: bool,
    sigma: i64,
    beta: Big,
    lp: usize,
    hh2: u64,
    h: u64,
    pows: Mutex<BTreeMap<usize, Arc<Big>>>,
}

impl Conv {
    /// For the lane (N given or made); an error where π' is not primitive or N is not its norm.
    pub fn new(ln: &Lane, n: Option<&Integer>) -> Result<Conv> {
        let eis = ln.shape.kind.eis();
        let n = n.cloned().unwrap_or_else(|| ln.shape.value());
        let gen = ln.shape.generator();
        if bnorm(eis, &gen) != n {
            return Err("the base-z path: N is not the norm of its generator (a fault of the program)".into());
        }
        let inv = gen.1.clone().invert(&n).map_err(|_| "the base-z path: the generator is not primitive (the number goes to the general engine)".to_string())?;
        let iota = (Integer::from(-&gen.0) * inv).rem_euc(&n);
        let st = ln.step();
        Ok(Conv {
            n,
            gen,
            iota,
            eis,
            sigma: st.kind.sigma(),
            beta: (Integer::from(st.beta.0), Integer::from(st.beta.1)),
            lp: st.lp,
            hh2: st.hh2,
            h: st.h,
            pows: Mutex::new(BTreeMap::new()),
        })
    }

    fn pow(&self, h: usize) -> Arc<Big> {
        if let Some(p) = self.pows.lock().unwrap_or_else(|e| e.into_inner()).get(&h) {
            return Arc::clone(p);
        }
        let p = Arc::new(bpow(self.eis, &self.beta, h as u64));
        self.pows.lock().unwrap_or_else(|e| e.into_inner()).insert(h, Arc::clone(&p));
        p
    }

    fn value_rec(&self, d: &[(i64, i64)]) -> Big {
        if d.len() == 1 {
            return (Integer::from(d[0].0), Integer::from(d[0].1));
        }
        let h = d.len() / 2;
        let lo = self.value_rec(&d[..h]);
        let hi = self.value_rec(&d[h..]);
        let mut x = bmul(self.eis, &hi, &self.pow(h));
        x.0 += lo.0;
        x.1 += lo.1;
        x
    }

    /// Σ g_k β^k in Z[i] (Z[ω]) of the n real digits.
    pub fn element(&self, x: &[i64]) -> Big {
        let g: Vec<(i64, i64)> = (0..self.lp).map(|k| (x[k], x[k + self.lp] * self.sigma)).collect();
        self.value_rec(&g)
    }

    /// The residue modulo N of the n real digits.
    pub fn get(&self, x: &[i64]) -> Integer {
        let g = self.element(x);
        (g.0 + g.1 * &self.iota).rem_euc(&self.n)
    }

    fn split_rec(&self, x: Big, out: &mut [(i64, i64)]) -> Result<()> {
        if out.len() == 1 {
            let (Some(a), Some(b)) = (x.0.to_i64(), x.1.to_i64()) else { return Err("the base-z path: a digit does not fit".into()) };
            out[0] = (a, b);
            return Ok(());
        }
        let h = out.len() / 2;
        let (q, r) = bdivrem(self.eis, &x, &self.pow(h));
        let (lo, hi) = out.split_at_mut(h);
        self.split_rec(r, lo)?;
        self.split_rec(q, hi)
    }

    /// The n real digits of 0 ≤ x < N: x − round(x/π')·π' (norm at most ρ²·N), then split by rounded division by β^h;
    /// every digit within the bound (checked: an error otherwise, which the proof says cannot happen).
    pub fn set(&self, x: &Integer) -> Result<Vec<i64>> {
        let (_, g) = bdivrem(self.eis, &(x.clone(), Integer::new()), &self.gen);
        let mut d = vec![(0i64, 0i64); self.lp];
        self.split_rec(g, &mut d)?;
        let mut out = vec![0i64; 2 * self.lp];
        for (k, &(a, b)) in d.iter().enumerate() {
            let bb = b * self.sigma;
            if a.unsigned_abs() > self.h || bb.unsigned_abs() > self.h || norm64(self.eis, (a, b)) > self.hh2 {
                return Err("the base-z path: a digit of a residue is outside the bound (a fault of the program)".into());
            }
            out[k] = a;
            out[k + self.lp] = bb;
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The card.

const SRC: &str = concat!(include_str!("kernels.cl"), "\n", include_str!("spiral.cl"));

/// Words per lane of the parameters (`spiral.cl`).
const ZPW: usize = 24;

/// The card memory of a batch of `b` lanes at length `len` with up to `k` pieces per place and `bw` words of bits
/// each, in bytes: digits (len/2), the transform (3·len), the pieces (len/4 places, k pieces of four words),
/// twiddles, parameters, bits, flags.
pub fn spiral_memory(len: usize, b: usize, k: usize, bw: usize) -> u64 {
    let words = b * len / 2 + 3 * b * len + b * (len / 4) * k * 4 + 6 * len + b * ZPW + b * bw + b;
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

/// Test hook: the base-z path's programs built so far (all cards).
#[doc(hidden)]
pub fn spiral_compiles() -> u64 {
    *BUILT.lock().unwrap_or_else(|e| e.into_inner())
}

/// The parameter words of a lane (`spiral.cl`): L', K, kind, g, β (two longs), M, s, 0, dn, v, R², rc, h, H², 0, 0.
fn lane_words(ln: &Lane) -> Vec<u32> {
    let st = ln.step();
    let w = |x: u64| [x as u32, (x >> 32) as u32];
    let mut v = vec![st.lp as u32, st.k, st.kind.code(), ln.g() as u32];
    v.extend(w(st.beta.0 as u64));
    v.extend(w(st.beta.1 as u64));
    v.extend(w(st.div.m));
    v.extend([st.div.s, 0]);
    v.extend(w(st.div.dn));
    v.extend(w(st.div.v));
    v.extend(w(st.r2));
    v.extend([st.rc as u32, st.h as u32]);
    v.extend(w(st.hh2));
    v.extend([0, 0]);
    assert_eq!(v.len(), ZPW);
    v
}

struct Setup {
    _progs: Vec<Arc<Program>>,
    zx: Buffer<cl_uint>,
    bits: Buffer<cl_uint>,
    flags: Buffer<cl_uint>,
    lp: Buffer<cl_uint>,
    square: Vec<Kn>,
    zpiece: Kn,
    zcarry: Kn,
    _bufs: Vec<Buffer<cl_uint>>,
    _pc: Buffer<cl_long>,
}

/// A batch of residues on the card, one lane per number, all at one transform length: the chain x ← x²·g^bit modulo
/// each lane's N, with the processor's copy of the digits and values.
pub struct SpiralChain<'c> {
    card: &'c Card,
    lanes: Vec<Lane>,
    conv: Vec<Conv>,
    len: usize,
    batch: usize,
    used: usize,
    bw: usize,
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

impl<'c> SpiralChain<'c> {
    /// A chain for these lanes (from [`lane`] or [`plan`]) at transform length `len`, its kernels built for `batch`
    /// lanes and calls of up to `block` steps. Each lane is made again from its shape, m and base (a lane changed by
    /// hand is refused), and its N and generator are checked.
    pub fn with_lanes(card: &'c Card, lanes: Vec<Lane>, len: usize, batch: usize, block: u64) -> Result<SpiralChain<'c>> {
        if lanes.is_empty() || lanes.len() > batch {
            return Err(format!("graphics card: {} numbers in a batch of {batch}", lanes.len()));
        }
        if lanes.iter().any(|x| lane(x.shape, x.m, x.g()).as_ref() != Some(x)) {
            return Err("graphics card: a lane that is not the bound's own (made by `lane` or `plan`) is refused".into());
        }
        if lanes.iter().any(|x| x.transform_len() > len) || !len.is_power_of_two() || len > 2 * N_MAX {
            return Err("graphics card: the lanes of a batch need a length that holds them".into());
        }
        let conv: Vec<Conv> = lanes.par_iter().map(|x| Conv::new(x, None)).collect::<Result<_>>()?;
        let bw = (block as usize).div_ceil(32).max(1);
        let padded: Vec<Lane> = (0..batch).map(|i| lanes[if i < lanes.len() { i } else { 0 }].clone()).collect();
        let set = Self::load(card, &padded, len, batch, bw)?;
        let half = len / 2;
        let used = lanes.len();
        let mut ch = SpiralChain {
            card,
            lanes,
            conv,
            len,
            batch,
            used,
            bw,
            host: vec![vec![0i32; half]; batch],
            host_fresh: true,
            card_fresh: false,
            values: vec![None; used],
            failed: vec![false; used],
            stats: vec![ArithStats::default(); used],
            steps_done: 0,
            fault: None,
            every: None,
            set,
        };
        for l in 0..used {
            PowerChain::set(&mut ch, l, &Integer::from(1))?;
        }
        Ok(ch)
    }

    fn load(card: &Card, lanes: &[Lane], len: usize, batch: usize, bw: usize) -> Result<Setup> {
        let (ctx, queue, device) = card.general_parts();
        let a = general_arith(len).ok_or("graphics card: no transform of this length")?;
        let (half, npr) = (len / 2, 3usize);
        let len_log = len.trailing_zeros();
        let lfirst = a.outer.is_empty();
        let ks = lanes.iter().map(|x| x.step().k as usize).max().unwrap_or(1);
        let memory = memory_capped(device.global_mem_size().map_err(cl_err("asking the memory"))?);
        let need = spiral_memory(len, batch, ks, bw);
        if need > memory {
            return Err(format!("graphics card: a batch of {batch} numbers at length {len} needs {} MB of card memory; the card has {} MB", need >> 20, memory >> 20));
        }
        let max_alloc = device.max_mem_alloc_size().map_err(cl_err("asking the largest allocation"))?;
        if 4 * (npr * batch * len) as u64 > max_alloc || 16 * (batch * (len / 4) * ks) as u64 > max_alloc {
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
             -DBASE=1 -DSPIRAL",
            (half / 21).max(1),
            inv32(p1 as u32),
            inv32(p2 as u32),
            sc(p1),
            sc(p2),
            inv32(p3 as u32),
            sc(p3),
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
        let pc = unsafe { Buffer::<cl_long>::create(ctx, CL_MEM_READ_WRITE, 2 * batch * (len / 4) * ks, ptr::null_mut()) }.map_err(cl_err("making a buffer"))?;
        let bits = mk(batch * bw)?;
        let mut flags = mk(batch)?;
        let mut lp = mk(batch * ZPW)?;
        let (twf, twi) = general_twiddles(len, 3);
        let mut twfb = mk(twf.len())?;
        let mut twib = mk(twi.len())?;
        let lpw: Vec<u32> = lanes.iter().flat_map(lane_words).collect();
        unsafe {
            queue.enqueue_write_buffer(&mut flags, CL_BLOCKING, 0, &vec![0u32; batch], &[]).map_err(cl_err("writing flags"))?;
            queue.enqueue_write_buffer(&mut lp, CL_BLOCKING, 0, &lpw, &[]).map_err(cl_err("writing the lanes"))?;
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).map_err(cl_err("writing twiddles"))?;
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).map_err(cl_err("writing twiddles"))?;
        }
        let (zxm, amm, pcm, bm, fm, lpm, tfm, tim) = (zx.get(), am.get(), pc.get(), bits.get(), flags.get(), lp.get(), twfb.get(), twib.get());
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
        let places = batch * (len / 4);
        let zpiece = kern(main, "zpiece", &[Mem(amm), Mem(pcm), Mem(lpm), Mem(bm), U(bw as cl_uint), U(0), U(ks as cl_uint), Mem(fm)], places, None)?;
        let zcarry = kern(main, "zcarry", &[Mem(pcm), Mem(zxm), Mem(lpm), U(ks as cl_uint), Mem(fm)], places, None)?;
        Ok(Setup { _progs: progs, zx, bits, flags, lp, square, zpiece, zcarry, _bufs: vec![am, twfb, twib], _pc: pc })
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
        &self.conv[lane].n
    }

    /// Test hook: a wrong conversion in one lane from now on (see [`ConvFault`]).
    #[doc(hidden)]
    pub fn conv_fault(&mut self, lane: usize, f: ConvFault) {
        let c = &mut self.conv[lane];
        match f {
            ConvFault::Iota => c.iota = (Integer::from(&c.iota + 1u32)) % &c.n,
            ConvFault::Beta => {
                c.beta.0 += 1u32;
                c.pows.lock().unwrap_or_else(|e| e.into_inner()).clear();
            }
        }
        self.values.iter_mut().for_each(|v| *v = None);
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
            let mut lpw = vec![0u32; self.batch * ZPW];
            unsafe { queue.enqueue_read_buffer(&self.set.lp, CL_BLOCKING, 0, &mut lpw, &[]) }.map_err(cl_err("reading the lanes"))?;
            lpw[lane * ZPW + 3] = base as u32;
            unsafe { queue.enqueue_write_buffer(&mut self.set.lp, CL_BLOCKING, 0, &lpw, &[]) }.map_err(cl_err("writing the lanes"))?;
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

    /// Test hook: the lane holds these n digits (each within h) as they are.
    #[doc(hidden)]
    pub fn set_digits(&mut self, lane: usize, z: &[i64]) -> Result<()> {
        let x = &self.lanes[lane];
        if z.len() != x.n() || z.iter().any(|v| v.unsigned_abs() > x.step().h) {
            return Err(format!("graphics card: a start of {} digits outside ±{}", z.len(), x.step().h));
        }
        self.set_digits_unchecked(lane, &z.iter().map(|&v| v as i32).collect::<Vec<i32>>())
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

    /// Test hook: the lane's n digits as the card holds them.
    #[doc(hidden)]
    pub fn digits(&mut self, lane: usize) -> Result<Vec<i64>> {
        self.sync_host()?;
        Ok(self.host[lane][..self.lanes[lane].n()].iter().map(|&v| i64::from(v)).collect())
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
            unsafe { s.zpiece.0.set_arg(5, &i) }.map_err(cl_err("setting a kernel argument"))?;
            run(queue, &s.zpiece)?;
            run(queue, &s.zcarry)?;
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
        PowerChain::steps(self, 0..count, &no)?;
        queue.finish().map_err(cl_err("waiting"))?;
        Ok(t.elapsed().as_secs_f64())
    }

    /// Probe: seconds for reading every lane's residue back (the conversion the check makes at every block).
    #[doc(hidden)]
    pub fn time_get(&mut self) -> Result<f64> {
        self.values.iter_mut().for_each(|v| *v = None);
        let t = std::time::Instant::now();
        PowerChain::get(self, 0)?;
        Ok(t.elapsed().as_secs_f64())
    }
}

impl PowerChain for SpiralChain<'_> {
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
        let (host, conv, lanes) = (&self.host, &self.conv, &self.lanes);
        let got: Vec<Integer> = (0..self.used)
            .into_par_iter()
            .map(|l| {
                let d: Vec<i64> = host[l][..lanes[l].n()].iter().map(|&v| i64::from(v)).collect();
                conv[l].get(&d)
            })
            .collect();
        for (slot, v) in self.values.iter_mut().zip(got) {
            *slot = Some(v);
        }
        Ok(self.values[lane].clone().expect("just made"))
    }

    fn set(&mut self, lane: usize, x: &Integer) -> Result<()> {
        if *x < 0 || *x >= self.conv[lane].n {
            return Err("graphics card: residue out of range".into());
        }
        self.sync_host()?;
        let d = self.conv[lane].set(x)?;
        let mut v = vec![0i32; self.len / 2];
        for (o, &dg) in v.iter_mut().zip(&d) {
            *o = dg as i32;
        }
        self.host[lane] = v;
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

impl SpiralChain<'_> {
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
// The checked power and the spiral hunts' test.

/// What one checkpoint (reading the batch back, the conversions by binary splitting and the GMP products) costs in
/// steps: sets the blocks. An estimate; it does not touch the check's soundness.
pub const PRODUCT_COST: f64 = 150.0;

/// The plan of N for base a where the path takes it: N odd, of `general::MIN_BITS` bits or more, a number of
/// gspiral, gspiral-mirror or espiral with a primitive generator, inside the bound.
pub fn plan_for(n: &Integer, a: u64) -> Option<Lane> {
    match route(n, a) {
        Route::Lane(l) => Some(*l),
        _ => None,
    }
}

/// Where N goes for base a: the base-z path (its lane), elsewhere though it is a number of a spiral kind (below the
/// floor, π' not primitive, outside the bound), or elsewhere as a number of none of the kinds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Route {
    Lane(Box<Lane>),
    Shaped,
    NoShape,
}

/// [`Route`] of N for base a (one search, [`SpiralShape::find`]).
pub fn route(n: &Integer, a: u64) -> Route {
    SEARCHED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    match SpiralShape::find(n) {
        Found::None => Route::NoShape,
        Found::NotPrimitive(_) => Route::Shaped,
        Found::Shape(s) => {
            if n.significant_bits() < MIN_BITS {
                return Route::Shaped;
            }
            plan(s, a).map_or(Route::Shaped, |l| Route::Lane(Box::new(l)))
        }
    }
}

static SEARCHED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Test hook: the numbers searched for a shape by [`route`] so far (this process).
#[doc(hidden)]
pub fn spiral_numbers_searched() -> u64 {
    SEARCHED.load(std::sync::atomic::Ordering::Relaxed)
}

/// After this many numbers in a row with no spiral shape at all, a call through the card's device stops searching
/// (the rest go to the general engine unsearched): a hunt of another kind pays for a few searches only.
pub const STOP_AFTER: usize = 8;

/// The routes of a call's numbers for base a, searched in the caller's order a few at a time (in parallel) until
/// [`STOP_AFTER`] numbers in a row have no shape; the rest are `NoShape` unsearched. A number with a shape (taken or
/// not) restarts the count: the call is then a spiral hunt's.
pub fn routes(ns: &[Integer], a: u64) -> Vec<Route> {
    let mut out = Vec::with_capacity(ns.len());
    let mut miss = 0usize;
    for chunk in ns.chunks(STOP_AFTER) {
        if miss >= STOP_AFTER {
            out.extend(chunk.iter().map(|_| Route::NoShape));
            continue;
        }
        let rs: Vec<Route> = chunk.par_iter().map(|n| route(n, a)).collect();
        for r in &rs {
            if *r == Route::NoShape {
                miss += 1;
            } else {
                miss = 0;
            }
        }
        out.extend(rs);
    }
    out
}

/// Whether the base-z path takes N with base a (see [`plan_for`]).
pub fn takes(n: &Integer, a: u64) -> bool {
    plan_for(n, a).is_some()
}

/// The checked power a^E mod N of each job on the card, at most `batch` of them, each N's shape found from N and
/// planned alone, the batch at the longest transform among them; under the Gerbicz–Li check of the general engine
/// (`general::checked_chain`). Refused (an error, nothing run): E = 0, a base below 2, an N the path does not take
/// ([`takes`]). A job with gcd(a, N) > 1 or an exponent shorter than `general::EXP_MIN_BITS` bits is computed with
/// GMP and counted as a fallback. An empty call gives an empty result.
pub fn power_checked_spiral(card: &Card, jobs: &[PowerJob], batch: usize) -> Result<Vec<Power>> {
    power_spiral(card, jobs, None, batch, None, None, None)
}

/// [`power_checked_spiral`] with a test fault (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_spiral_with(card: &Card, jobs: &[PowerJob], batch: usize, fault: Option<DigitFault>) -> Result<Vec<Power>> {
    power_spiral(card, jobs, None, batch, fault, None, None)
}

/// [`power_checked_spiral`] with a systematic test fault (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_spiral_systematic(card: &Card, jobs: &[PowerJob], batch: usize, s: Systematic) -> Result<Vec<Power>> {
    power_spiral(card, jobs, None, batch, None, Some(s), None)
}

/// [`power_checked_spiral`] with a wrong conversion in one lane (its lane counts the jobs put on the card).
#[doc(hidden)]
pub fn power_checked_spiral_conv(card: &Card, jobs: &[PowerJob], batch: usize, lane: usize, f: ConvFault) -> Result<Vec<Power>> {
    power_spiral(card, jobs, None, batch, None, None, Some((lane, f)))
}

#[allow(clippy::too_many_arguments)]
fn power_spiral(card: &Card, jobs: &[PowerJob], lanes: Option<Vec<Lane>>, batch: usize, fault: Option<DigitFault>, sys: Option<Systematic>, conv: Option<(usize, ConvFault)>) -> Result<Vec<Power>> {
    if jobs.is_empty() {
        return Ok(Vec::new());
    }
    for j in jobs {
        if j.e < 1 || j.a < 2 {
            return Err("graphics card: the base-z path's power needs an exponent of 1 or more and a base from 2".into());
        }
    }
    let lanes: Vec<Lane> = match lanes {
        Some(l) => l,
        None => jobs
            .par_iter()
            .map(|j| plan_for(&j.n, j.a).ok_or_else(|| format!("graphics card: N of {} bits is not taken by the base-z path", j.n.significant_bits())))
            .collect::<Result<_>>()?,
    };
    if lanes.len() != jobs.len() || lanes.iter().zip(jobs).any(|(l, j)| l.g() != j.a) {
        return Err("graphics card: the base-z path's lanes do not match its jobs".into());
    }
    let len = lanes.iter().map(Lane::transform_len).max().expect("not empty");
    let on_card: Vec<bool> = jobs.iter().map(|j| j.e.significant_bits() >= EXP_MIN_BITS && Integer::from(j.n.gcd_ref(&Integer::from(j.a))) == 1u32).collect();
    let on: Vec<usize> = (0..jobs.len()).filter(|&i| on_card[i]).collect();
    let mut card_out = Vec::new().into_iter();
    if !on.is_empty() {
        let moduli: Vec<Integer> = on.iter().map(|&i| jobs[i].n.clone()).collect();
        let bs: Vec<u64> = on.iter().map(|&i| jobs[i].a).collect();
        let exps: Vec<Integer> = on.iter().map(|&i| jobs[i].e.clone()).collect();
        let (t, l) = exp_blocks(&exps, PRODUCT_COST)?;
        let mut ch = SpiralChain::with_lanes(card, on.iter().map(|&i| lanes[i].clone()).collect(), len, batch, l)?;
        RUN.fetch_add(on.len() as u64, std::sync::atomic::Ordering::Relaxed);
        if ch.conv.iter().zip(&moduli).any(|(c, n)| c.n != *n) {
            return Err("graphics card: a lane's N is not its job's (a fault of the program)".into());
        }
        if let Some(f) = fault {
            ch.inject(f);
        }
        if let Some(s) = sys {
            ch.systematic(s)?;
        }
        if let Some((lane, f)) = conv {
            ch.conv_fault(lane, f);
        }
        card_out = checked_chain(&mut ch, &moduli, &bs, &exps, t, l)?.into_iter();
    }
    Ok(jobs
        .iter()
        .zip(&on_card)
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

/// Test hook: the numbers put on the card by the base-z path so far (all cards, this process).
#[doc(hidden)]
pub fn spiral_numbers_run() -> u64 {
    RUN.load(std::sync::atomic::Ordering::Relaxed)
}

/// The most numbers in a batch.
pub const BATCH_CAP: usize = 32;

/// The largest batch up to [`BATCH_CAP`] a card of `memory` bytes whose largest allocation is `max_alloc` takes at
/// length `len`, with up to `k` pieces per place, for exponents of up to `bits` bits.
pub fn spiral_batch_for(len: usize, bits: u64, k: usize, memory: u64, max_alloc: u64) -> usize {
    let bw = (crate::general::chain_blocks(bits.max(2), bits.max(2), PRODUCT_COST).1 as usize).div_ceil(32).max(1);
    let fits = |b: usize| spiral_memory(len, b, k, bw) <= memory && 4 * (3 * b * len) as u64 <= max_alloc && 16 * (b * (len / 4) * k) as u64 <= max_alloc;
    (1..=BATCH_CAP).rev().find(|&b| fits(b)).unwrap_or(0)
}

/// [`spiral_batch_for`] on the card.
pub fn spiral_batch(card: &Card, len: usize, bits: u64, k: usize) -> usize {
    let (_, _, device) = card.general_parts();
    spiral_batch_for(len, bits, k, memory_capped(device.global_mem_size().unwrap_or(0)), device.max_mem_alloc_size().unwrap_or(0))
}

static MEMORY_CAP: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Test hook: the card's memory as the base-z path sees it is at most `bytes` (0: the card's own), to reach the
/// fallback of numbers that do not fit.
#[doc(hidden)]
pub fn cap_memory_for_tests(bytes: u64) {
    MEMORY_CAP.store(bytes, std::sync::atomic::Ordering::Relaxed);
}

fn memory_capped(m: u64) -> u64 {
    match MEMORY_CAP.load(std::sync::atomic::Ordering::Relaxed) {
        0 => m,
        c => m.min(c),
    }
}

/// The spiral kinds' test on the base-z path for numbers already planned for base 3 ([`plan_for`]): Fermat's test to
/// base 3 (true for a probable prime), grouped by transform length and run in batches of [`spiral_batch`]; the order
/// kept.
pub fn fermat_planned(card: &Card, ns: &[Integer], lanes: Vec<Lane>) -> Result<Vec<Outcome<bool>>> {
    fermat_planned_or(card, ns, lanes, &|_| Err("graphics card: the base-z path could not hold a batch".into()))
}

/// Where the numbers go that the base-z path cannot hold.
pub type Fallback<'a> = dyn Fn(&[Integer]) -> Result<Vec<Outcome<bool>>> + 'a;

/// [`fermat_planned`] with a fallback for the numbers the path cannot hold (a length whose batch of one does not fit
/// the card's memory, or a batch whose chain fails): only those numbers go to `fallback`, the rest stay here.
pub fn fermat_planned_or(card: &Card, ns: &[Integer], lanes: Vec<Lane>, fallback: &Fallback) -> Result<Vec<Outcome<bool>>> {
    if ns.len() != lanes.len() || lanes.iter().any(|l| l.g() != 3) {
        return Err("graphics card: the base-z path's test needs one lane of base 3 per number".into());
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, l) in lanes.iter().enumerate() {
        groups.entry(l.transform_len()).or_default().push(i);
    }
    let mut out: Vec<Option<Outcome<bool>>> = vec![None; ns.len()];
    let mut elsewhere: Vec<usize> = Vec::new();
    for (len, idx) in groups {
        let bits = idx.iter().map(|&i| u64::from(ns[i].significant_bits())).max().unwrap_or(2);
        let k = idx.iter().map(|&i| lanes[i].step().k as usize).max().unwrap_or(1);
        let size = spiral_batch(card, len, bits, k);
        if size == 0 {
            elsewhere.extend(&idx);
            continue;
        }
        for part in idx.chunks(size) {
            let jobs: Vec<PowerJob> = part.iter().map(|&i| PowerJob { n: ns[i].clone(), a: 3, e: Integer::from(&ns[i] - 1u32) }).collect();
            let ls: Vec<Lane> = part.iter().map(|&i| lanes[i].clone()).collect();
            match power_spiral(card, &jobs, Some(ls), size, None, None, None) {
                Ok(got) => {
                    for (&i, p) in part.iter().zip(got) {
                        out[i] = Some(Outcome { result: p.residue == 1u32, residue: p.residue, stats: p.stats });
                    }
                }
                Err(_) => elsewhere.extend(part),
            }
        }
    }
    if !elsewhere.is_empty() {
        let rest: Vec<Integer> = elsewhere.iter().map(|&i| ns[i].clone()).collect();
        let got = fallback(&rest)?;
        if got.len() != rest.len() {
            return Err("graphics card: the fallback answered a different count (a fault of the program)".into());
        }
        for (&i, o) in elsewhere.iter().zip(got) {
            out[i] = Some(o);
        }
    }
    Ok(out.into_iter().map(|o| o.expect("every number answered")).collect())
}

/// The spiral kinds' test on the base-z path: Fermat's test to base 3 of each N. One number the path does not take
/// refuses the whole call (an error, nothing answered), as on the other paths.
pub fn fermat_batch(card: &Card, ns: &[Integer]) -> Result<Vec<Outcome<bool>>> {
    let lanes: Vec<Lane> = ns
        .par_iter()
        .map(|n| plan_for(n, 3).ok_or_else(|| format!("graphics card: N of {} bits is not taken by the base-z path", n.significant_bits())))
        .collect::<Result<_>>()?;
    fermat_planned(card, ns, lanes)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A random i128 below `top` in size (uniform over sizes too: the low and high ends both get hits).
    fn rnd_below(seed: &mut u64, top: u128) -> i128 {
        let bits = 128 - top.leading_zeros();
        let take = 1 + (rng(seed) % u64::from(bits.max(1))) as u32;
        let raw = (u128::from(rng(seed)) << 64 | u128::from(rng(seed))) & (if take >= 128 { u128::MAX } else { (1u128 << take) - 1 });
        let v = (raw % (top + 1)) as i128;
        if rng(seed).is_multiple_of(2) {
            v
        } else {
            -v
        }
    }

    /// The exact division: div_round against u128 arithmetic, for divisors from 2 to 2^63 − 1 (the smallest, powers
    /// of two and their neighbours, random), dividends at the edges (q·M ± M/2, the largest quotient 2^63 − 1 and
    /// one past it) and random; None exactly where the quotient reaches 2^63.
    #[test]
    fn exact_division() {
        let mut seed = 1u64;
        let mut ms: Vec<u64> = vec![2, 3, 4, 5, 7, (1 << 62) - 1, 1 << 62, (1 << 62) + 1, (1u64 << 63) - 1, (1u64 << 63) - 2];
        for k in 1..63 {
            ms.extend([1u64 << k, (1u64 << k) + 1, (1u64 << k) - 1].into_iter().filter(|&m| m >= 2));
        }
        for _ in 0..300 {
            ms.push(2 + rng(&mut seed) % ((1u64 << 63) - 2));
            ms.push(2 + rng(&mut seed) % (1u64 << (1 + rng(&mut seed) % 62)));
        }
        let mut count = 0u64;
        for &m in &ms {
            let d = Div::new(m).unwrap();
            let want = |x: i128| -> Option<i64> {
                let q = (x.unsigned_abs() + u128::from(m / 2)) / u128::from(m);
                (q < 1 << 63).then(|| if x < 0 { -(q as i64) } else { q as i64 })
            };
            let mm = i128::from(m);
            let top = (1i128 << 63) * mm;
            let mut xs: Vec<i128> = vec![0, 1, -1, mm / 2, mm / 2 + 1, -(mm / 2), -(mm / 2) - 1, mm, -mm, top - mm / 2 - 1, top - mm / 2, top, -(top - mm / 2 - 1), i128::MAX, i128::MIN + 1];
            for _ in 0..2000 {
                let q = rnd_below(&mut seed, (1u128 << 63) - 1);
                let r = rnd_below(&mut seed, u128::from(m / 2) + 1);
                xs.push(q.wrapping_mul(mm).wrapping_add(r));
                xs.push(rnd_below(&mut seed, i128::MAX as u128));
            }
            for x in xs {
                assert_eq!(div_round(x, &d), want(x), "x = {x}, M = {m}");
                count += 1;
            }
        }
        println!("{count} divisions exact");
    }

    fn big(x: Z2) -> Big {
        (Integer::from(x.0), Integer::from(x.1))
    }

    /// Whether x is a multiple of y in Z[i] (Z[ω]).
    fn divides(eis: bool, y: &Big, x: &Big) -> bool {
        let n = bnorm(eis, y);
        let p = bmul(eis, x, &bconj(eis, y));
        p.0.is_divisible(&n) && p.1.is_divisible(&n)
    }

    /// The carry keeps the value: Σ G_p T^p ≡ Σ d_j T^j modulo T^L' − u at T = β, exactly (in Z[i] or Z[ω]).
    fn carry_keeps_value(st: &Step, e: &[i128], out: &[i64]) -> bool {
        let eis = st.kind.eis();
        let lp = st.lp;
        let sg = i128::from(st.kind.sigma());
        let b = (Integer::from(st.beta.0), Integer::from(st.beta.1));
        let horner = |vals: &dyn Fn(usize) -> Big| -> Big {
            let mut acc: Big = (Integer::new(), Integer::new());
            for p in (0..lp).rev() {
                acc = bmul(eis, &acc, &b);
                let v = vals(p);
                acc.0 += v.0;
                acc.1 += v.1;
            }
            acc
        };
        let lhs = horner(&|p| big((e[p], e[p + lp] * sg)));
        let rhs = horner(&|j| (Integer::from(out[j]), Integer::from(out[j + lp] * st.kind.sigma())));
        let u: Big = match st.kind {
            Kind::Spiral => (Integer::new(), Integer::from(1)),
            Kind::Mirror => (Integer::new(), Integer::from(-1)),
            Kind::Eisenstein => (Integer::new(), Integer::from(-1)),
        };
        let mut m = bpow(eis, &b, lp as u64);
        m.0 -= u.0;
        m.1 -= u.1;
        let diff = (lhs.0 - rhs.0, lhs.1 - rhs.1);
        divides(eis, &m, &diff)
    }

    /// One carry checked: no flag, pieces within R, digits within h and H, the value kept. Returns the largest
    /// squared norm of a digit and of a last piece.
    fn check_carry(st: &Step, e: &[i128], what: &str) -> (u64, u64) {
        let (pc, out, flag) = carry(st, e);
        assert!(!flag, "{what}: flagged");
        let eis = st.kind.eis();
        let mut last = 0;
        for p in &pc {
            for (t, &x) in p.iter().enumerate() {
                assert!(norm64(eis, x) <= st.r2, "{what}: piece {t} {x:?} past R");
            }
            last = last.max(norm64(eis, p[st.k as usize - 1]));
        }
        let mut dmax = 0;
        for j in 0..st.lp {
            let d = (out[j], out[j + st.lp] * st.kind.sigma());
            assert!(out[j].unsigned_abs() <= st.h && out[j + st.lp].unsigned_abs() <= st.h, "{what}: digit past h");
            dmax = dmax.max(norm64(eis, d));
            assert!(norm64(eis, d) <= st.hh2, "{what}: digit past H");
        }
        assert!(carry_keeps_value(st, e, &out), "{what}: the value changed");
        (dmax, last)
    }

    /// β of norm about 2^bits in Z[i] or Z[ω] (coordinates chosen near the circle, a few angles).
    fn betas(eis: bool, seed: &mut u64) -> Vec<(i64, i64)> {
        let mut out = vec![(1i64, 1i64), (2, 1), (3, 5)];
        for bits in [4u32, 8, 12, 16, 20, 24, 28, 30, 31] {
            for _ in 0..3 {
                let r = (2f64).powf(f64::from(bits) / 2.0 + if bits == 31 { 0.0 } else { 0.5 });
                let ang = (rng(seed) % 10_000) as f64 / 10_000.0 * std::f64::consts::FRAC_PI_2;
                let (x, y) = (r * ang.cos(), r * ang.sin());
                // Gaussian (x, y); Eisenstein a + bω with b = 2y/√3, a = x + b/2.
                let (a, b) = if eis {
                    let b = 2.0 * y / 3f64.sqrt();
                    (x + b / 2.0, b)
                } else {
                    (x, y)
                };
                out.push((a.round() as i64, b.round().max(1.0) as i64));
            }
        }
        out.push(if eis { (1_800_000_000, 900_000_000) } else { (1_500_000_000, 1_500_000_000) });
        out
    }

    /// The experiment of the risk (step 1): the bound over β from Norm 2 to the 2^62 class, n from 4 to 2^23 and bases
    /// 3, 1000 and 2^32 − 1, both rings; every bound that holds is run through the carry with the step's own integer
    /// operations on the values at its limit (every value ±E in a few sign patterns, a place's value at each corner
    /// and on the axes) and random values within E, on a few places (the carry does not see n but through E): no
    /// flag, every piece within R, every digit within h and H, the value kept exactly. Prints how near the bounds
    /// the largest seen come and which K were reached.
    #[test]
    fn carry_bound_experiment() {
        let mut seed = 77u64;
        let mut ks: BTreeMap<u32, usize> = BTreeMap::new();
        let mut held = 0;
        let mut refused = 0;
        for kind in [Kind::Spiral, Kind::Mirror, Kind::Eisenstein] {
            let eis = kind.eis();
            for beta in betas(eis, &mut seed) {
                for n in [4usize, 64, 1 << 10, 1 << 16, 1 << 20, 1 << 23] {
                    for g in [3u64, 1000, u64::from(u32::MAX)] {
                        let Some(b) = bound(kind, beta, n, g) else {
                            refused += 1;
                            continue;
                        };
                        held += 1;
                        *ks.entry(b.step.k).or_insert(0) += 1;
                        let mut st = b.step;
                        let e = b.emax as i128;
                        let mut worst = (0u64, 0u64);
                        for lp in [1usize, 2, 5] {
                            st.lp = lp;
                            let mut patterns: Vec<Vec<i128>> = vec![vec![e; 2 * lp], vec![-e; 2 * lp], (0..2 * lp).map(|i| if i % 2 == 0 { e } else { -e }).collect()];
                            patterns.push((0..2 * lp).map(|i| if i < lp { e } else { -e }).collect());
                            patterns.push((0..2 * lp).map(|i| if i < lp { e } else { 0 }).collect());
                            patterns.push((0..2 * lp).map(|i| if i < lp { 0 } else { -e }).collect());
                            for _ in 0..8 {
                                patterns.push((0..2 * lp).map(|_| rnd_below(&mut seed, e as u128)).collect());
                                patterns.push((0..2 * lp).map(|_| if rng(&mut seed).is_multiple_of(2) { e } else { -e }).collect());
                            }
                            for (i, pat) in patterns.iter().enumerate() {
                                let got = check_carry(&st, pat, &format!("{kind:?} β = {beta:?} n = {n} g = {g} L' = {lp} pattern {i}"));
                                worst = (worst.0.max(got.0), worst.1.max(got.1));
                            }
                        }
                        if n == 1 << 20 && g == 3 {
                            println!(
                                "{kind:?} Norm β = 2^{:.1}: K = {}, R = {}, H = {}, h = {}; largest digit norm {:.4} of H², last piece {:.4} of R²; E = 2^{:.1}, x·conj β up to 2^{:.1}",
                                (st.div.m as f64).log2(),
                                st.k,
                                st.r,
                                st.hh,
                                st.h,
                                worst.0 as f64 / st.hh2 as f64,
                                worst.1 as f64 / st.r2 as f64,
                                (b.emax as f64).log2(),
                                (b.xmax as f64).log2()
                            );
                        }
                    }
                }
            }
        }
        println!("bounds held {held}, refused {refused}; K reached: {ks:?}");
        assert!(ks.len() >= 4 && held > 300, "{ks:?}");
    }

    /// A worst-case search on the carry: from the patterns at E, single values moved to ±E, 0 or ±E/|β|^t, kept where
    /// the largest digit or last piece grows. Never past the bounds.
    #[test]
    fn carry_worst_case_search() {
        let mut seed = 5u64;
        for kind in [Kind::Spiral, Kind::Eisenstein] {
            for beta in [if kind.eis() { (1_800_000_000i64, 900_000_000i64) } else { (1_500_000_000, 1_500_000_000) }, (40_000, 30_001), (3, 5), (7, 1)] {
                for g in [3u64, u64::from(u32::MAX)] {
                    let Some(b) = bound(kind, beta, 1 << 16, g) else { continue };
                    let mut st = b.step;
                    st.lp = 3;
                    let e = b.emax as i128;
                    let sb = (st.div.m as f64).sqrt();
                    let moves: Vec<i128> = vec![e, -e, 0, (e as f64 / sb) as i128, -(e as f64 / sb) as i128, (e as f64 / sb / sb) as i128, 1, -1];
                    let score = |x: &[i128]| {
                        let (d, l) = check_carry(&st, x, &format!("{kind:?} β = {beta:?} g = {g}"));
                        (d as f64 / st.hh2 as f64).max(l as f64 / st.r2 as f64)
                    };
                    let mut cur: Vec<i128> = (0..6).map(|_| rnd_below(&mut seed, e as u128)).collect();
                    let mut top = score(&cur);
                    for _ in 0..4 {
                        for i in 0..6 {
                            for &mv in &moves {
                                let old = cur[i];
                                cur[i] = mv;
                                let s = score(&cur);
                                if s > top {
                                    top = s;
                                } else {
                                    cur[i] = old;
                                }
                            }
                        }
                    }
                    println!("{kind:?} β = {beta:?} g = {g}: K = {}, worst found {:.4} of the bound", st.k, top);
                    assert!(top <= 1.0);
                }
            }
        }
    }

    fn shapes() -> Vec<SpiralShape> {
        vec![
            SpiralShape { kind: Kind::Spiral, l: 4, a: 250, b: 118 },
            SpiralShape { kind: Kind::Spiral, l: 64, a: 3, b: 7 },
            SpiralShape { kind: Kind::Spiral, l: 512, a: 7777, b: 123 },
            SpiralShape { kind: Kind::Mirror, l: 8, a: 1001, b: 3 },
            SpiralShape { kind: Kind::Mirror, l: 256, a: 123_457, b: 98_765 },
            SpiralShape { kind: Kind::Eisenstein, l: 4, a: 320, b: 100 },
            SpiralShape { kind: Kind::Eisenstein, l: 96, a: 41, b: 17 },
            SpiralShape { kind: Kind::Eisenstein, l: 384, a: 300_001, b: 2 },
            SpiralShape { kind: Kind::Eisenstein, l: 256, a: 1_700_000_011, b: 900_000_000 },
            SpiralShape { kind: Kind::Spiral, l: 128, a: 2_000_000_001, b: 1_000_000_001 },
        ]
    }

    /// The model against GMP: for each test shape at every m the bound takes (and base 3, 1000 and 2^32 − 1), from
    /// every digit h, alternating ±h, random digits and residues set from random x: the output's residue is x²·f
    /// (mod N), no flag, every digit within h; the all-h square reaches n·h² (the coefficient bound is tight).
    #[test]
    fn model_against_gmp() {
        let mut seed = 17u64;
        let mut lanes_seen = 0;
        for s in shapes() {
            let n = s.value();
            let mut ms: Vec<u32> = (0..12).map(|k| 1u32 << k).collect();
            if s.kind.eis() {
                ms.extend((0..10).map(|k| 3u32 << k));
            }
            for m in ms {
                for g in [3u64, 1000, u64::from(u32::MAX)] {
                    let Some(ln) = lane(s, m, g) else { continue };
                    lanes_seen += 1;
                    let cv = Conv::new(&ln, Some(&n)).unwrap();
                    let h = ln.step().h as i64;
                    let mut inputs: Vec<Vec<i64>> = vec![vec![h; ln.n()], (0..ln.n()).map(|i| if i % 2 == 0 { h } else { -h }).collect()];
                    for _ in 0..2 {
                        inputs.push((0..ln.n()).map(|_| (rng(&mut seed) % (2 * h as u64 + 1)) as i64 - h).collect());
                        let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| rng(&mut seed)).collect();
                        let x = Integer::from_digits(&words, rug::integer::Order::Lsf) % &n;
                        inputs.push(cv.set(&x).unwrap());
                    }
                    for (i, x) in inputs.iter().enumerate() {
                        for f in [1, g] {
                            let tr = model_trace(&ln, x, f);
                            let what = format!("{s:?} m = {m} g = {g} input {i} f = {f}");
                            assert!(!tr.flag, "{what}");
                            assert!(tr.out.iter().all(|v| v.unsigned_abs() <= ln.step().h), "{what}");
                            assert!(tr.e.iter().all(|v| v.unsigned_abs() <= ln.bound.emax), "{what}");
                            let xv = cv.get(x);
                            assert_eq!(cv.get(&tr.out), Integer::from(xv.square_ref()) * f % &n, "{what}");
                            if i == 0 {
                                assert_eq!(tr.max_coef, ln.bound.coef, "{what}: the all-h square reaches n·h²");
                            }
                        }
                    }
                }
            }
        }
        assert!(lanes_seen >= 30, "{lanes_seen}");
    }

    /// Round trips: x → digits → x for random x, 0, 1, N − 1 and (N − 1)/2; the digits within the bound.
    #[test]
    fn digits_round_trip() {
        let mut seed = 3u64;
        for s in shapes() {
            let n = s.value();
            let ln = plan(s, 3).unwrap();
            let cv = Conv::new(&ln, None).unwrap();
            let mut xs = vec![Integer::new(), Integer::from(1), Integer::from(&n - 1u32), Integer::from(&n >> 1)];
            for _ in 0..20 {
                let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| rng(&mut seed)).collect();
                xs.push(Integer::from_digits(&words, rug::integer::Order::Lsf) % &n);
            }
            for x in xs {
                let d = cv.set(&x).unwrap();
                assert_eq!(cv.get(&d), x, "{s:?}");
            }
        }
    }

    /// Every z of a norm, against a search over every (a, b), for norms up to 3000 in both rings.
    #[test]
    fn reps_are_all_of_them() {
        for eis in [false, true] {
            for nz in 1..=3000u64 {
                let mut want = Vec::new();
                for a in -80i64..=80 {
                    for b in -80i64..=80 {
                        let v = if eis { a * a - a * b + b * b } else { a * a + b * b };
                        if v == nz as i64 {
                            want.push((a, b));
                        }
                    }
                }
                want.sort_unstable();
                assert_eq!(reps(eis, nz), want, "eis {eis} nz {nz}");
            }
        }
    }

    /// The shape found from N alone: for numbers of each kind (several L, 3·2^k for espiral), the shape found makes
    /// the same N; gmult numbers, random odd numbers, a non-primitive generator: None.
    #[test]
    fn shapes_from_n() {
        for s in shapes() {
            let n = s.value();
            let got = SpiralShape::of(&n).unwrap_or_else(|| panic!("{s:?} not found"));
            assert_eq!(got.value(), n, "{s:?}");
            let g = got.generator();
            assert_eq!(Integer::from(g.0.gcd_ref(&g.1)), 1u32);
        }
        // z = 3 + 5i, L = 64: π' has 257 in both coordinates (N is a multiple of 257²): not taken.
        let np = SpiralShape { kind: Kind::Spiral, l: 64, a: 3, b: 5 };
        let g = np.generator();
        assert_eq!(Integer::from(g.0.gcd_ref(&g.1)), 257u32);
        let n = np.value();
        assert!(SpiralShape::of(&n).is_none_or(|f| f.value() == n && Integer::from(f.generator().0.gcd_ref(&f.generator().1)) == 1u32));
        assert!(matches!(SpiralShape::find(&n), Found::NotPrimitive(f) if f.value() == n));
        assert_eq!(route(&n, 3), Route::Shaped);
        assert!(!takes(&n, 3));
        let gm = kt_core::kind::spiral::GMULT.value(&SpiralParams { l: 64, a: 3, b: 5, j: 4 });
        assert!(SpiralShape::of(&gm).is_none());
        let mut seed = 9u64;
        for bits in [64u32, 200, 1000] {
            let words: Vec<u64> = (0..bits / 64 + 1).map(|_| rng(&mut seed)).collect();
            let x = Integer::from_digits(&words, rug::integer::Order::Lsf).keep_bits(bits) | 1u32;
            assert!(SpiralShape::of(&x).is_none());
        }
        // A non-primitive generator: z = 3 + 3i (gspiral, L = 2): z^2 = 18i, π' = 17i, coordinates (0, 17).
        let s = SpiralShape { kind: Kind::Spiral, l: 2, a: 3, b: 3 };
        let g = s.generator();
        assert!(Integer::from(g.0.gcd_ref(&g.1)) > 1u32);
        let n = s.value();
        let found = SpiralShape::of(&n);
        assert!(found.is_none_or(|f| f.value() == n && Integer::from(f.generator().0.gcd_ref(&f.generator().1)) == 1u32));
    }

    /// The floor: N below 64 bits refused by `lane`, `plan`; from 64 bits on taken. A non-primitive generator is
    /// refused by `Conv` (and so by every chain).
    #[test]
    fn the_floor_and_primitivity() {
        let small = SpiralShape { kind: Kind::Spiral, l: 2, a: 1000, b: 2 };
        assert!(small.value().significant_bits() < MIN_BITS);
        assert!(plan(small, 3).is_err());
        let ok = SpiralShape { kind: Kind::Spiral, l: 4, a: 250_000, b: 2 };
        assert!(ok.value().significant_bits() >= MIN_BITS);
        assert!(plan(ok, 3).is_ok());
        // z = 2^16·(1 + i): z² = 2^33·i, π' = (2^33 − 1)·i, of 66 bits, not primitive.
        let np = SpiralShape { kind: Kind::Spiral, l: 2, a: 65_536, b: 65_536 };
        assert!(np.value().significant_bits() >= MIN_BITS);
        let g = np.generator();
        assert!(Integer::from(g.0.gcd_ref(&g.1)) > 1u32);
        let ln = plan(np, 3).unwrap();
        assert!(Conv::new(&ln, None).is_err());
        assert!(!takes(&np.value(), 3));
    }

    /// The largest sizes the bound accepts per kind for base 3 and 2^32 − 1: for Norm z near 2^20, 2^40 and 2^60,
    /// the largest L planned (a transform of at most 2^24) and its digits; the next L refused.
    #[test]
    fn largest_sizes() {
        for kind in [Kind::Spiral, Kind::Mirror, Kind::Eisenstein] {
            for g in [3u64, u64::from(u32::MAX)] {
                let mut best = (0f64, 0u32, (0i64, 0i64));
                for (a, b) in [(1023i64, 2i64), (1_048_575, 4), (1_073_741_823, 8)] {
                    let mut ls: Vec<u32> = (1..=24).map(|k| 1u32 << k).collect();
                    if kind.eis() {
                        ls.extend((1..=23).map(|k| 3u32 << k));
                    }
                    ls.sort_unstable();
                    let mut top = None;
                    for &l in &ls {
                        let s = SpiralShape { kind, l, a, b };
                        if plan(s, g).is_ok() {
                            top = Some(l);
                        }
                    }
                    let Some(l) = top else { continue };
                    let s = SpiralShape { kind, l, a, b };
                    let x = plan(s, g).unwrap();
                    let digits = f64::from(l) * (s.norm_z() as f64).log10();
                    println!("{kind:?} base {g}: z = {a}+{b}·, largest L = {l} (about {digits:.3e} digits), m = {}, n = {}, K = {}, length {}", x.m, x.n(), x.step().k, x.transform_len());
                    if digits > best.0 {
                        best = (digits, l, (a, b));
                    }
                    if let Some(&next) = ls.iter().find(|&&x| x > l) {
                        assert!(plan(SpiralShape { kind, l: next, a, b }, g).is_err());
                    }
                }
                println!("{kind:?} base {g}: largest about {:.3e} digits (L = {}, z = {:?})", best.0, best.1, best.2);
                // Base 2^32 − 1: the first quotient must stay below 2^63, which holds n down for a large β.
                assert!(best.0 > if g == 3 { 5.0e7 } else { 1.0e6 }, "{kind:?} {g}");
            }
        }
    }

    /// A lane changed by hand is not its bound's own (the chain refuses it); refusals of the bound: a base of 2^32,
    /// Norm β from 2^63, n odd or past N_MAX.
    #[test]
    fn refusals() {
        assert!(bound(Kind::Spiral, (3, 5), 64, 1 << 32).is_none());
        assert!(bound(Kind::Spiral, (3, 5), 64, 1).is_none());
        assert!(bound(Kind::Spiral, (3_037_000_500, 3_037_000_500), 64, 3).is_none());
        assert!(bound(Kind::Spiral, (3, 5), 63, 3).is_none());
        assert!(bound(Kind::Spiral, (3, 5), 2 * N_MAX, 3).is_none());
        let s = SpiralShape { kind: Kind::Spiral, l: 64, a: 3, b: 5 };
        let mut ln = plan(s, 3).unwrap();
        ln.bound.step.h += 1;
        assert_ne!(lane(ln.shape, ln.m, ln.g()).as_ref(), Some(&ln));
        // m not dividing L, m of the wrong form.
        assert!(lane(s, 3, 3).is_none() && lane(s, 128, 3).is_none());
    }
}
