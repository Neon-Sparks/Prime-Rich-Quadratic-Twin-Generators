//! Proth and LLR tests for the pair K·2^m ∓ 1, certificates and their re-check.
//!
//! These two tests are the only place in the program where primality is decided.
//!
//! **Proth** (Q = K·2^m + 1, K odd, 1 <= K < 2^m, m >= 1). Q is prime if and only if a^((Q−1)/2) ≡ −1 (mod Q)
//! for some a with Jacobi (a/Q) = −1 (Proth 1878; if Q is prime, Euler's criterion gives −1 for every such a).
//! The base used is the smallest integer a >= 3 with (a/Q) = −1. A perfect square Q has no such a and is
//! composite; it is reported composite with base 0 instead of searching for ever.
//!
//! **LLR** (P = K·2^m − 1, K odd, 1 <= K < 2^m, m >= 2). Take x = the smallest integer >= 3 with
//! Jacobi ((x−2)/P) = 1 and ((x+2)/P) = −1, u₀ = V_K(x, 1) mod P (Lucas V with V₀ = 2, V₁ = x, Q = 1), and
//! u_{i+1} = u_i² − 2 mod P. Then P is prime if and only if u_{m−2} ≡ 0 (mod P).
//!
//! Source check (6 Dec 2026). The original papers (Ö. J. Rödseth, "A note on primality tests for N = h·2^n − 1",
//! BIT 34 (1994) 451–454; H. Riesel, Math. Comp. 23 (1969) 869–875) were not reachable (publisher paywall,
//! HTTP 403). The statement was checked against Ö. Küçüksakallı, "Another proof of the Lucas–Lehmer test and
//! choosing a starting term for the LLR test", J. Integer Sequences 21 (2018), Article 18.6.2, Theorem 4 (which
//! follows Rödseth 1994 and cites it): for N = h·2^n − 1, n > 1, h odd, 0 < h < 2^(n+1) − 1, and D with
//! Jacobi (D/N) = −1 and ((D−1)/N) = 1, put S₀ = D_h(2(D+1)/(D−1)) (D_h the Dickson polynomial, which equals
//! V_h(·, 1)) and S_k = S_{k−1}² − 2; then N is prime if and only if N | S_{n−2}. With x = 2(D+1)/(D−1) one has
//! x − 2 = 4/(D−1) and x + 2 = 4D/(D−1), so the conditions on D are exactly ((x−2)/N) = 1 and ((x+2)/N) = −1;
//! conversely every integer x with these two conditions gives D = (x+2)/(x−2) mod N. Our range (K < 2^m, m >= 2)
//! lies inside that theorem's. The proof's composite direction holds for every N, so no extra condition on 3 | K
//! is needed (the brute-force tests against BPSW, including 3 | K, are the safety net).
//!
//! Small cases. 3 | N or 5 | N with N > 5 is reported composite at once (base / x = 0; for even m, 3 divides
//! one of K·2^m ± 1 whenever 3 ∤ K). This also matters for LLR: no x with both Jacobi conditions need exist
//! when 3 or 5 divides P (mod 5 the pair (1, 1) of Legendre symbols never occurs, and 3 forces x ≡ 0 mod 3),
//! and the search would end in an error; every prime p >= 7 allows all four sign pairs (checked for p < 20,000;
//! beyond, the count (p + O(√p))/4 of each pair is positive by the Weil bound), so for P free of 3
//! and 5 an x exists whenever P is not a square, and P ≡ 3 (mod 4) for m >= 2 is never a square. `proth` is
//! valid for every form with K < 2^m (so m >= 1, Q >= 3); `llr` needs m >= 2 (so P >= 3) and returns an error
//! for m = 1. Both functions return an error if K is not odd, positive and below 2^m, and never answer for
//! such a form.

use crate::family::{Form, Result};
use crate::fftsq::{self, FftSquarer};
use rug::{Assign, Integer};
use std::cmp::Ordering;
use std::time::{SystemTime, UNIX_EPOCH};

/// Upper bound on the Proth base and the LLR x searched for. For a prime, about half (Proth) or a quarter
/// (LLR) of small integers qualify, so the smallest one is tiny; reaching the bound returns an error.
const SEARCH_LIMIT: u32 = 1_000_000;

/// Outcome of the Proth test on K·2^m + 1 = Q. `base` is the a used: the smallest integer a >= 3 with
/// (a/Q) = −1. It is often 3 or 5 but can be larger (5 to 53 in the 810 calibration certificates, 5 most often). For a twin with
/// m >= 2 and Q > 5, 3 | K, so Q ≡ 1 (mod 12), (3/Q) = 1 and a >= 5. `base` is 0 when Q was found composite
/// without a test: divisible by 3 or 5, or a perfect square.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProthResult {
    pub prime: bool,
    pub base: u32,
}

/// Outcome of the LLR test on K·2^m − 1. `x` is the start value used (0 when found composite without a test).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LlrResult {
    pub prime: bool,
    pub x: u32,
}

/// How each squaring is done and reduced mod N in `proth_with` / `llr_with`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Reduce {
    /// GMP squaring, then shifts, one division by K and additions, using K·2^m ≡ ∓1 (mod K·2^m ± 1); see
    /// [`SpecialMod`].
    #[default]
    Special,
    /// GMP's general `%` (and `pow_mod` for Proth).
    Generic,
    /// Squaring with our own floating-point FFT ([`FftSquarer`]) in an `FftChain`, then Montgomery reduction with
    /// R = 2^m (`MontMod`) for K < 2^64, or [`SpecialMod`] for larger K. A square whose error is above
    /// [`FFT_MAX_ERROR`] (or that fails a guard, carry or zero check, reported as 0.5) is thrown away and redone with
    /// GMP (a fallback).
    Fft,
    /// Special or Fft, whichever is faster at the size; the caller must resolve it with [`resolve_auto`] first
    /// (the tests refuse `Auto`).
    Auto,
}

impl Reduce {
    pub fn name(self) -> &'static str {
        match self {
            Reduce::Special => "special",
            Reduce::Generic => "generic",
            Reduce::Fft => "fft",
            Reduce::Auto => "auto",
        }
    }

    pub fn parse(s: &str) -> Result<Reduce> {
        match s {
            "special" => Ok(Reduce::Special),
            "generic" => Ok(Reduce::Generic),
            "fft" => Ok(Reduce::Fft),
            "auto" => Ok(Reduce::Auto),
            _ => Err(format!("unknown reduction {s:?} (special, generic, fft or auto)")),
        }
    }
}

/// Counts of the FFT squarings of one or more tests. `max_error` is the largest round-off error among the
/// accepted FFT squares (those at most [`FFT_MAX_ERROR`]); a square above it, including the 0.5 that `FftSquarer`
/// reports when its output-size guard or carry check fires, is not a round-off measurement: it is redone with GMP
/// and only counted in `fft_fallbacks`. All zero for the other reductions.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ArithStats {
    pub fft_squarings: u64,
    pub fft_fallbacks: u64,
    pub max_error: f64,
}

impl ArithStats {
    pub fn add(&mut self, o: &ArithStats) {
        self.fft_squarings += o.fft_squarings;
        self.fft_fallbacks += o.fft_fallbacks;
        self.max_error = self.max_error.max(o.max_error);
    }
}

/// An FFT square with an error above this is thrown away and redone with GMP. Exact rounding needs every output
/// coefficient within 0.5 of its integer; T15 measured at most 0.1 on random inputs at the table digit sizes.
pub const FFT_MAX_ERROR: f64 = 0.25;

#[cfg(test)]
thread_local! {
    /// Test-only override of [`FFT_MAX_ERROR`] for the calling thread (`fallback_path_is_exact` sets 0.0 to force
    /// every FFT square to fall back to GMP).
    static FFT_THRESHOLD: std::cell::Cell<f64> = const { std::cell::Cell::new(FFT_MAX_ERROR) };
}

/// Reduction modulo N = K·2^m − 1 (`minus`) or N = K·2^m + 1, K odd, 1 <= K < 2^m, without a general division.
///
/// Write σ = −1 for N = K·2^m − 1 and σ = +1 for N = K·2^m + 1, so K·2^m = N − σ ≡ −σ (mod N). For x >= 0 put
/// hi = ⌊x / 2^m⌋, lo = x mod 2^m and hi = q·K + s (0 <= s < K). Then x = q·K·2^m + s·2^m + lo, and
///
///   x' = lo + s·2^m − σ·q = x − q·N ≡ x (mod N),
///
/// that is lo + s·2^m + q for the −1 side and lo + s·2^m − q for the +1 side. Only a shift, a mask, one division of
/// hi by the small K and additions are needed: linear time instead of a full division by N.
///
/// Termination and range. A pass is made while x >= K·2^m + 1 (hi > K, or hi = K with lo > 0); then q >= 1 and
/// x' = x − q·N. On the −1 side x' >= 0, so x' < x. On the +1 side x' >= −q may be negative; then N is added until
/// x' >= 0, which leaves x' in [0, N) = [0, K·2^m + 1), below x >= K·2^m + 1 = N; if no addition is needed x' < x
/// anyway. So the non-negative integer x strictly decreases and the loop ends, with 0 <= x <= K·2^m: x <= N + 1 on
/// the −1 side (N = K·2^m − 1) and x < N on the +1 side. A conditional subtraction of N, done twice at most, leaves
/// the least non-negative residue in [0, N). (x = K·2^m = N − 1 on the +1 side is already reduced; a pass on it
/// would give −1 + N = x again, which is why the loop condition excludes it.) For x < N² the first pass gives
/// x' < N + q <= N + x/(K·2^m) on the −1 side, so two or three passes suffice; on the +1 side q <= N + 1 and at
/// most two additions of N are made.
///
/// Speed: the temporaries `hi`, `q`, `t` are kept between calls, so after the first call no step allocates. For
/// K < 2^64 the division hi / K is by one limb, which GMP does with its single-limb routine (mpn_divrem_1); for
/// K = 1 the division is skipped. A negative x (never passed by the tests' hot loops) is reduced with GMP `%`.
pub struct SpecialMod {
    n: Integer,
    k: Integer,
    k_is_one: bool,
    m: u32,
    minus: bool,
    hi: Integer,
    q: Integer,
    t: Integer,
}

impl SpecialMod {
    /// Reducer for K·2^m − 1 (`minus`) or K·2^m + 1. The form must satisfy `check_proth_range`.
    pub fn new(form: &Form, minus: bool) -> SpecialMod {
        let n = if minus { minus_of(form) } else { plus_of(form) };
        let bits = (n.significant_bits() + 64) as usize;
        SpecialMod {
            n,
            k: form.k.clone(),
            k_is_one: form.k == 1,
            m: form.m,
            minus,
            hi: Integer::with_capacity(bits),
            q: Integer::with_capacity(bits),
            t: Integer::with_capacity(bits),
        }
    }

    pub fn modulus(&self) -> &Integer {
        &self.n
    }

    /// x ← x mod N, the least non-negative residue in [0, N).
    ///
    /// Precondition: x < N² (every caller reduces a product of two residues). A larger x is still reduced
    /// correctly, but on the +1 side the loop may then add N many times (O(x / N²) steps). Debug builds check the
    /// bit length, which x < N² implies. A negative x is reduced with GMP `%`.
    pub fn reduce(&mut self, x: &mut Integer) {
        debug_assert!(x.significant_bits() <= 2 * self.n.significant_bits(), "SpecialMod::reduce needs x < N^2");
        if x.cmp0() == Ordering::Less {
            *x %= &self.n;
            if x.cmp0() == Ordering::Less {
                *x += &self.n;
            }
            return;
        }
        loop {
            self.hi.assign(&*x >> self.m);
            match self.hi.cmp(&self.k) {
                Ordering::Less => break,
                // hi = K: x >= K·2^m + 1 exactly when lo > 0 (lowest set bit of x below bit m).
                Ordering::Equal if x.find_one(0).is_none_or(|b| b >= self.m) => break,
                _ => {}
            }
            x.keep_bits_mut(self.m);
            if self.k_is_one {
                std::mem::swap(&mut self.q, &mut self.hi); // q = hi, s = 0
            } else {
                (&mut self.q, &mut self.t).assign(self.hi.div_rem_ref(&self.k));
                self.t <<= self.m;
                *x += &self.t;
            }
            if self.minus {
                *x += &self.q;
            } else {
                *x -= &self.q;
                while x.cmp0() == Ordering::Less {
                    *x += &self.n;
                }
            }
        }
        while *x >= self.n {
            *x -= &self.n;
        }
    }
}

fn plus_of(form: &Form) -> Integer {
    Integer::from(&form.k << form.m) + 1u32
}

fn minus_of(form: &Form) -> Integer {
    Integer::from(&form.k << form.m) - 1u32
}

/// N > 5 with 3 | N or 5 | N: composite.
fn has_3_or_5(n: &Integer) -> bool {
    *n > 5 && (n.is_divisible_u(3) || n.is_divisible_u(5))
}

fn proth_base_ok(a: u32, q: &Integer) -> bool {
    a >= 3 && Integer::from(a).jacobi(q) == -1
}

fn llr_x_ok(x: u32, p: &Integer) -> bool {
    x >= 3 && (Integer::from(x) - 2u32).jacobi(p) == 1 && (Integer::from(x) + 2u32).jacobi(p) == -1
}

/// a^((Q−1)/2) ≡ −1 (mod Q) by GMP `pow_mod`. Q odd, so (Q−1)/2 = Q >> 1. Used by `Reduce::Generic` and by
/// `verify_certificate`.
fn proth_power(q: &Integer, a: u32) -> bool {
    let e = Integer::from(q >> 1u32);
    let r = Integer::from(a).pow_mod(&e, q).expect("positive exponent");
    r == Integer::from(q - 1u32)
}

/// The same power with the special reduction: (Q−1)/2 = K·2^(m−1), so r = a^K mod Q (GMP `pow_mod`, a short
/// exponent), then m − 1 squarings reduced by [`SpecialMod`].
fn proth_power_special(form: &Form, a: u32) -> bool {
    let mut red = SpecialMod::new(form, false);
    let mut r = Integer::from(a).pow_mod(&form.k, red.modulus()).expect("positive exponent");
    for _ in 0..form.m - 1 {
        r.square_mut();
        red.reduce(&mut r);
    }
    r == Integer::from(red.modulus() - 1u32)
}

/// Proth test of Q = K·2^m + 1 with the default (special) reduction. Error if K is not odd, positive and below 2^m.
pub fn proth(form: &Form) -> Result<ProthResult> {
    proth_with(form, Reduce::Special)
}

/// Proth test of Q = K·2^m + 1 with the given reduction. Error if K is not odd, positive and below 2^m, if
/// `reduce` is `Auto` (resolve it first) or if `Fft` cannot be built for this size.
pub fn proth_with(form: &Form, reduce: Reduce) -> Result<ProthResult> {
    proth_with_stats(form, reduce).map(|(r, _)| r)
}

/// `proth_with`, also returning the FFT squaring counts.
pub fn proth_with_stats(form: &Form, reduce: Reduce) -> Result<(ProthResult, ArithStats)> {
    form.check_proth_range()?;
    refuse_auto(reduce)?;
    let q = plus_of(form);
    let mut stats = ArithStats::default();
    if has_3_or_5(&q) {
        return Ok((ProthResult { prime: false, base: 0 }, stats));
    }
    if q.is_perfect_square() {
        return Ok((ProthResult { prime: false, base: 0 }, stats));
    }
    let a = (3..SEARCH_LIMIT)
        .find(|&a| proth_base_ok(a, &q))
        .ok_or_else(|| format!("no Proth base below {SEARCH_LIMIT} for K={} m={}", form.k, form.m))?;
    let prime = match reduce {
        Reduce::Special => proth_power_special(form, a),
        Reduce::Generic => proth_power(&q, a),
        Reduce::Fft => proth_power_fft(form, a, &mut stats)?,
        Reduce::Auto => unreachable!("refused above"),
    };
    Ok((ProthResult { prime, base: a }, stats))
}

fn refuse_auto(reduce: Reduce) -> Result<()> {
    if reduce == Reduce::Auto {
        return Err("reduce auto must be resolved by the caller (resolve_auto) before a test".into());
    }
    Ok(())
}

/// V_K(x, 1) mod p by the Lucas ladder on (V_j, V_{j+1}): V_{2j} = V_j² − 2, V_{2j+1} = V_j·V_{j+1} − x.
fn lucas_v(k: &Integer, x: u32, p: &Integer) -> Integer {
    let reduce = |v: &mut Integer| {
        *v %= p;
        if v.cmp0() == Ordering::Less {
            *v += p;
        }
    };
    let mut lo = Integer::from(2u32);
    let mut hi = Integer::from(x);
    reduce(&mut lo);
    reduce(&mut hi);
    for i in (0..k.significant_bits()).rev() {
        if k.get_bit(i) {
            lo *= &hi;
            lo -= x;
            hi.square_mut();
            hi -= 2u32;
        } else {
            hi *= &lo;
            hi -= x;
            lo.square_mut();
            lo -= 2u32;
        }
        reduce(&mut lo);
        reduce(&mut hi);
    }
    lo
}

/// The LLR squaring chain with GMP `%`: u₀ = V_K(x, 1), m − 2 steps of u ← u² − 2 mod P, prime iff the end is 0.
/// Used by `Reduce::Generic` and by `verify_certificate`.
fn llr_chain(k: &Integer, m: u32, p: &Integer, x: u32) -> bool {
    let mut u = lucas_v(k, x, p);
    for _ in 0..m - 2 {
        u.square_mut();
        u -= 2u32;
        if u.cmp0() == Ordering::Less {
            u += p; // only when u was 0 or 1
        }
        u %= p;
    }
    u.cmp0() == Ordering::Equal
}

/// `n` LLR steps u ← u² − 2 mod P from 0 <= u < P: `square` sets u ← u² (unreduced), then −2, the fix-up for
/// u = 0 or 1, and the special reduction. Shared by the Special chain and [`resolve_auto`]'s timing, so the timed
/// loop is the real one (the Fft chain's loop is `FftChain::llr_steps`, timed the same way).
fn llr_steps(u: &mut Integer, n: u32, red: &mut SpecialMod, mut square: impl FnMut(&mut Integer)) {
    for _ in 0..n {
        square(u);
        *u -= 2u32;
        if u.cmp0() == Ordering::Less {
            *u += red.modulus(); // only when u was 0 or 1; then u is in [0, P)
        }
        red.reduce(u);
    }
}

/// The same chain with [`SpecialMod`] (the start value V_K(x, 1), O(log K) steps, keeps GMP `%`).
fn llr_chain_special(form: &Form, x: u32) -> bool {
    let mut red = SpecialMod::new(form, true);
    let mut u = lucas_v(&form.k, x, red.modulus());
    llr_steps(&mut u, form.m - 2, &mut red, |u| u.square_mut());
    u.cmp0() == Ordering::Equal
}

/// The FFT threshold in force: [`FFT_MAX_ERROR`], or the test-only override of the calling thread.
pub(crate) fn fft_threshold() -> f64 {
    #[cfg(test)]
    {
        FFT_THRESHOLD.with(|t| t.get())
    }
    #[cfg(not(test))]
    {
        FFT_MAX_ERROR
    }
}

/// Division of a limb vector by one fixed u64 d ≥ 1 with a precomputed inverse (N. Möller and T. Granlund,
/// "Improved division by invariant integers", IEEE Trans. Computers 60 (2011), Algorithm 4): two multiplications per
/// limb instead of a hardware 128/64 division. Checked against u128 division in `divk_matches_u128`.
struct DivK {
    /// d shifted left so its top bit is set, the shift, and v = ⌊(2^128 − 1) / d_norm⌋ − 2^64.
    d: u64,
    shift: u32,
    v: u64,
}

impl DivK {
    fn new(d: u64) -> DivK {
        assert!(d != 0);
        let shift = d.leading_zeros();
        let dn = d << shift;
        let v = (u128::MAX / u128::from(dn) - (1u128 << 64)) as u64;
        DivK { d: dn, shift, v }
    }

    /// (q, r) with u1·2^64 + u0 = q·d_norm + r, 0 ≤ r < d_norm; requires u1 < d_norm.
    #[inline(always)]
    fn div2by1(&self, u1: u64, u0: u64) -> (u64, u64) {
        let p = u128::from(self.v) * u128::from(u1);
        let p = p.wrapping_add((u128::from(u1) << 64) | u128::from(u0));
        let mut q1 = ((p >> 64) as u64).wrapping_add(1);
        let q0 = p as u64;
        let mut r = u0.wrapping_sub(q1.wrapping_mul(self.d));
        if r > q0 {
            q1 = q1.wrapping_sub(1);
            r = r.wrapping_add(self.d);
        }
        if r >= self.d {
            q1 += 1;
            r -= self.d;
        }
        (q1, r)
    }

    /// a ← ⌊a / d⌋ in place; returns a mod d.
    fn divrem(&self, a: &mut [u64]) -> u64 {
        let n = a.len();
        if n == 0 {
            return 0;
        }
        if self.shift == 0 {
            let mut r = 0u64;
            for x in a.iter_mut().rev() {
                let (q, rr) = self.div2by1(r, *x);
                *x = q;
                r = rr;
            }
            return r;
        }
        // Divide a·2^shift by d·2^shift: same quotient, remainder times 2^shift. The top limb of a·2^shift is
        // below 2^shift <= 2^63 <= d_norm, so it starts the remainder.
        let s = self.shift;
        let mut r = a[n - 1] >> (64 - s);
        for i in (0..n).rev() {
            let lo = if i > 0 { a[i - 1] >> (64 - s) } else { 0 };
            let (q, rr) = self.div2by1(r, (a[i] << s) | lo);
            a[i] = q;
            r = rr;
        }
        r >> s
    }
}

/// Length of `a[..len]` without its top zero limbs.
fn trim(a: &[u64], mut len: usize) -> usize {
    while len > 0 && a[len - 1] == 0 {
        len -= 1;
    }
    len
}

/// Compares two trimmed limb vectors.
fn cmp_limbs(a: &[u64], b: &[u64]) -> Ordering {
    a.len().cmp(&b.len()).then_with(|| a.iter().rev().cmp(b.iter().rev()))
}

/// a[..] += b, where a.len() > b.len() leaves room for the carry; returns the carry out of a (0 here when the sum
/// fits).
fn add_limbs(a: &mut [u64], b: &[u64]) -> u64 {
    let mut c = 0u64;
    for (x, &y) in a.iter_mut().zip(b) {
        let (s1, o1) = x.overflowing_add(y);
        let (s2, o2) = s1.overflowing_add(c);
        *x = s2;
        c = u64::from(o1 | o2);
    }
    for x in a[b.len()..].iter_mut() {
        if c == 0 {
            break;
        }
        let (s, o) = x.overflowing_add(c);
        *x = s;
        c = u64::from(o);
    }
    c
}

/// a[..] −= b with a ≥ b (as numbers, a.len() >= b.len()); returns the final borrow (0 when a ≥ b).
fn sub_limbs(a: &mut [u64], b: &[u64]) -> u64 {
    let mut c = 0u64;
    for (x, &y) in a.iter_mut().zip(b) {
        let (s1, o1) = x.overflowing_sub(y);
        let (s2, o2) = s1.overflowing_sub(c);
        *x = s2;
        c = u64::from(o1 | o2);
    }
    for x in a[b.len()..].iter_mut() {
        if c == 0 {
            break;
        }
        let (s, o) = x.overflowing_sub(c);
        *x = s;
        c = u64::from(o);
    }
    c
}

/// z[i] ← limb i of l·k + h + carry (h = the limbs `h`, aligned with l); `carry` in and out.
#[inline(always)]
fn mul_add(z: &mut [u64], l: &[u64], h: &[u64], k: u64, carry: &mut u64) {
    let mut c = *carry;
    for ((zi, &li), &hi) in z.iter_mut().zip(l).zip(h) {
        let p = u128::from(li) * u128::from(k) + u128::from(hi) + u128::from(c);
        *zi = p as u64;
        c = (p >> 64) as u64;
    }
    *carry = c;
}

/// `mul_add` with h read shifted right by sh (1..=63) bits from the limbs `h` (one more limb than z).
#[inline(always)]
fn mul_add_sh(z: &mut [u64], l: &[u64], h: &[u64], sh: u32, k: u64, carry: &mut u64) {
    let mut c = *carry;
    for ((zi, &li), hw) in z.iter_mut().zip(l).zip(h.windows(2)) {
        let hi = (hw[0] >> sh) | (hw[1] << (64 - sh));
        let p = u128::from(li) * u128::from(k) + u128::from(hi) + u128::from(c);
        *zi = p as u64;
        c = (p >> 64) as u64;
    }
    *carry = c;
}

/// `mul_add` with l replaced by the limbs of −l (two's complement: !l plus the running carry `neg`).
#[inline(always)]
fn mul_add_neg(z: &mut [u64], l: &[u64], h: &[u64], k: u64, carry: &mut u64, neg: &mut u64) {
    let (mut c, mut g) = (*carry, *neg);
    for ((zi, &li), &hi) in z.iter_mut().zip(l).zip(h) {
        let (ln, o) = (!li).overflowing_add(g);
        g = u64::from(o);
        let p = u128::from(ln) * u128::from(k) + u128::from(hi) + u128::from(c);
        *zi = p as u64;
        c = (p >> 64) as u64;
    }
    (*carry, *neg) = (c, g);
}

/// `mul_add_neg` with h read shifted as in `mul_add_sh`.
#[inline(always)]
fn mul_add_neg_sh(z: &mut [u64], l: &[u64], h: &[u64], sh: u32, k: u64, carry: &mut u64, neg: &mut u64) {
    let (mut c, mut g) = (*carry, *neg);
    for ((zi, &li), hw) in z.iter_mut().zip(l).zip(h.windows(2)) {
        let (ln, o) = (!li).overflowing_add(g);
        g = u64::from(o);
        let hi = (hw[0] >> sh) | (hw[1] << (64 - sh));
        let p = u128::from(ln) * u128::from(k) + u128::from(hi) + u128::from(c);
        *zi = p as u64;
        c = (p >> 64) as u64;
    }
    (*carry, *neg) = (c, g);
}

/// Montgomery reduction modulo N = K·2^m ∓ 1 with R = 2^m, on raw little-endian u64 limbs, for K < 2^64 (T19).
///
/// REDC(T) = T·2^(−m) mod N. Write T = H·2^m + L with L < 2^m. On the −1 side N ≡ −1 (mod 2^m), so the Montgomery
/// factor is L itself and (T + L·N) / 2^m = H + K·L; on the +1 side N ≡ 1 (mod 2^m), the factor is L' = (−L) mod
/// 2^m and (T + L'·N) / 2^m = H + K·L' + [L ≠ 0] (= H − K·L + N when L ≠ 0). Either is one pass multiplying the
/// limbs of L (or L') by the one-limb K and adding H, read shifted from T: no division by K. For T < N² the sum V
/// is below N·(K + 2); it is brought into [0, N) with one quotient from its top limbs: V = Vh·2^m + Vl,
/// Vh = q·K + r (a division of at most three limbs), and q·N = q·K·2^m ∓ q, so V − q·N = r·2^m + Vl ± q, which
/// is at most N + q (−1 side: one subtraction of N at most) or at least −q (+1 side: N added once at most).
/// The result is fully reduced, so the squarer is built for bits(N) as before.
///
/// The chain then runs on z = x·2^m mod N: z² reduced by REDC is x²·2^m, so one Proth step is z ← REDC(z²) and one
/// LLR step z ← REDC(z²) − c with c = 2·2^m mod N. z = 0 exactly when x = 0. Checked against GMP in
/// `mont_redc_matches_gmp` and step by step against [`SpecialMod`] in `mont_chain_matches_special_each_step`.
struct MontMod {
    /// N as limbs (nl of them).
    n: Vec<u64>,
    n_int: Integer,
    k: u64,
    m: u32,
    plus: bool,
    div: DivK,
    /// 2^(−m) mod N, for `from_mont`.
    rinv: Integer,
    /// c = 2·2^m mod N (nl limbs) and its lowest non-zero limb (nl when c = 0).
    c: Vec<u64>,
    c_lo: usize,
    /// z of x = N − 1: N − (2^m mod N) (nl limbs).
    minus_one: Vec<u64>,
}

impl MontMod {
    /// For N = K·2^m + 1 (`plus`) or K·2^m − 1; None when K >= 2^64. The form must satisfy `check_proth_range`.
    fn new(form: &Form, plus: bool) -> Option<MontMod> {
        let k = form.k.to_u64()?;
        let n_int = if plus { plus_of(form) } else { minus_of(form) };
        let nl = n_int.significant_digits::<u64>();
        let limbs = |x: &Integer| {
            let mut v = vec![0u64; nl];
            x.write_digits(&mut v, rug::integer::Order::Lsf);
            v
        };
        let r = Integer::from(Integer::u_pow_u(2, form.m)) % &n_int;
        let rinv = r.clone().invert(&n_int).expect("N odd");
        let c = limbs(&(Integer::from(&r << 1u32) % &n_int));
        let c_lo = c.iter().position(|&l| l != 0).unwrap_or(nl);
        let minus_one = limbs(&(Integer::from(&n_int - &r) % &n_int));
        Some(MontMod {
            n: limbs(&n_int),
            n_int,
            k,
            m: form.m,
            plus,
            div: DivK::new(k),
            rinv,
            c,
            c_lo,
            minus_one,
        })
    }

    /// z = x·2^m mod N as nl limbs, for 0 <= x < N.
    fn to_mont(&self, x: &Integer) -> Vec<u64> {
        let z = Integer::from(x << self.m) % &self.n_int;
        let mut v = vec![0u64; self.n.len()];
        z.write_digits(&mut v, rug::integer::Order::Lsf);
        v
    }

    /// x = z·2^(−m) mod N (GMP, once per test).
    #[allow(clippy::wrong_self_convention)] // the plan's name; it needs N and 2^(−m) from self
    fn from_mont(&self, z: &[u64]) -> Integer {
        (Integer::from_digits(z, rug::integer::Order::Lsf) * &self.rinv) % &self.n_int
    }

    /// x ← REDC(x) in place (the tests' form; the chain uses `redc_to`). Requires x < N² and x.len() >= 2·nl + 2,
    /// zero from limb 2·nl up. Afterwards x[..nl] holds the residue in [0, N) and every limb above it is zero.
    #[cfg(test)]
    fn redc(&mut self, x: &mut [u64]) {
        let nl = self.n.len();
        let mut z = vec![0u64; nl + 4];
        self.redc_to(x, &mut z);
        x.fill(0);
        x[..nl].copy_from_slice(&z[..nl]);
    }

    /// z ← REDC(t) in [0, N). Requires t < N², t.len() >= 2·nl + 2 with every limb from 2·nl up zero, and
    /// z.len() >= nl + 4 with every limb from nl + 2 up zero. Writes z[..nl + 2] only (z[nl..] ends zero).
    fn redc_to(&self, t: &[u64], z: &mut [u64]) {
        let nl = self.n.len();
        debug_assert!(t.len() >= 2 * nl + 2 && t[2 * nl..].iter().all(|&l| l == 0), "redc needs t < N^2");
        // `finish` reads z up to limb w + 3 <= nl + 2, hence z.len() >= nl + 4. The chain's residue has
        // `FftSquarer::input_limbs()` = nl + INPUT_SPARE limbs (INPUT_SPARE = 10 in fftsq/mod.rs): lowering
        // INPUT_SPARE below 4 would break this bound, which is checked here only in debug builds. The squarer's
        // output (t) has at least 2·nl + 2 limbs by construction (`FftSquarer::with_layout`).
        debug_assert!(z.len() >= nl + 4 && z[nl + 2..].iter().all(|&l| l == 0));
        let w = (self.m / 64) as usize;
        let sh = self.m % 64;
        let lo_mask = if sh == 0 { 0 } else { (1u64 << sh) - 1 };
        let k = self.k;
        // Limbs 0..w: H's limb i (bits m + 64·i .. of t) plus K times limb i of L (of L' on the +1 side), into z[i],
        // in one pass written with iterators so that the loop has no bounds checks.
        let mut carry: u64 = 0;
        let mut neg = 1u64;
        if self.plus {
            // V = H + K·L' + [L ≠ 0], L' = (−L) mod 2^m = (!L + 1) mod 2^m.
            let l_nonzero = t[..w].iter().any(|&l| l != 0) || t[w] & lo_mask != 0;
            carry = u64::from(l_nonzero);
            if sh == 0 {
                mul_add_neg(&mut z[..w], &t[..w], &t[w..2 * w], k, &mut carry, &mut neg);
            } else {
                mul_add_neg_sh(&mut z[..w], &t[..w], &t[w..2 * w + 1], sh, k, &mut carry, &mut neg);
            }
        } else if sh == 0 {
            // V = H + K·L.
            mul_add(&mut z[..w], &t[..w], &t[w..2 * w], k, &mut carry);
        } else {
            mul_add_sh(&mut z[..w], &t[..w], &t[w..2 * w + 1], sh, k, &mut carry);
        }
        self.redc_tail(t, z, carry, neg);
    }

    /// The end of `redc_to` once z[..w] holds limbs 0..w of V: limb w (the top, partial limb of L; none when
    /// sh = 0, where lo_mask = 0), then H's top limbs, then `finish`. `carry` and `neg` as left by the pass.
    #[inline]
    fn redc_tail(&self, t: &[u64], z: &mut [u64], mut carry: u64, neg: u64) {
        let nl = self.n.len();
        let vl = nl + 2;
        let w = (self.m / 64) as usize;
        let sh = self.m % 64;
        let lo_mask = if sh == 0 { 0 } else { (1u64 << sh) - 1 };
        let k = self.k;
        let hi = |i: usize| if sh == 0 { t[w + i] } else { (t[w + i] >> sh) | (t[w + i + 1] << (64 - sh)) };
        let lw = t[w] & lo_mask;
        let l = if self.plus { (!lw).wrapping_add(neg) & lo_mask } else { lw };
        let p = u128::from(l) * u128::from(k) + u128::from(hi(w)) + u128::from(carry);
        z[w] = p as u64;
        carry = (p >> 64) as u64;
        for (i, zi) in z[..vl].iter_mut().enumerate().skip(w + 1) {
            let (s, o) = hi(i).overflowing_add(carry);
            *zi = s;
            carry = u64::from(o);
        }
        debug_assert_eq!(carry, 0, "V fits nl + 2 limbs");
        self.finish(z);
    }

    /// V (in z[..nl + 2], zero above) ← V mod N, by one quotient from the top: see the type's comment.
    #[inline]
    fn finish(&self, z: &mut [u64]) {
        let nl = self.n.len();
        let vl = nl + 2;
        let w = (self.m / 64) as usize;
        let sh = self.m % 64;
        let lo_mask = if sh == 0 { 0 } else { (1u64 << sh) - 1 };
        // Vh = V >> m, at most three limbs (V < 2^(m + 130)).
        let mut q: [u64; 3] =
            std::array::from_fn(|j| if sh == 0 { z[w + j] } else { (z[w + j] >> sh) | (z[w + j + 1] << (64 - sh)) });
        let r = self.div.divrem(&mut q);
        // z ← r·2^m + Vl.
        z[w] &= lo_mask;
        z[w + 1..vl].fill(0);
        z[w] |= r << sh;
        if sh != 0 {
            z[w + 1] = r >> (64 - sh);
        }
        let ql = trim(&q, 3);
        let q = &q[..ql];
        if !self.plus {
            // V − q·N = r·2^m + Vl + q <= N + q.
            add_limbs(&mut z[..vl], q);
            let zl = trim(z, vl);
            if cmp_limbs(&z[..zl], &self.n) != Ordering::Less {
                sub_limbs(&mut z[..zl], &self.n);
            }
        } else {
            // V − q·N = r·2^m + Vl − q >= −q; N added once if negative.
            let zl = trim(z, vl);
            if cmp_limbs(&z[..zl], q) != Ordering::Less {
                sub_limbs(&mut z[..zl], q);
            } else {
                let mut d = [0u64; 3];
                d[..ql].copy_from_slice(q);
                sub_limbs(&mut d[..ql], &z[..zl]);
                let dl = trim(&d, ql);
                z[..zl].fill(0);
                z[..nl].copy_from_slice(&self.n);
                sub_limbs(&mut z[..nl], &d[..dl]);
            }
        }
    }

    /// u ← u − c mod N (c = 2·2^m mod N: one LLR step's −2 in Montgomery form), for 0 <= u < N; u.len() > nl, zero
    /// from nl up.
    fn sub_c(&self, u: &mut [u64]) {
        let nl = self.n.len();
        let lo = self.c_lo;
        // u >= c? c is zero below limb c_lo, so the limbs from the top down to c_lo decide.
        let ge = (lo..nl).rev().find(|&i| u[i] != self.c[i]).is_none_or(|i| u[i] > self.c[i]);
        if ge {
            sub_limbs(&mut u[lo..nl], &self.c[lo..]);
        } else {
            add_limbs(&mut u[..nl + 1], &self.n);
            sub_limbs(&mut u[..nl + 1], &self.c);
        }
    }

    /// Whether z is the Montgomery form of N − 1 (u zero from nl up).
    fn is_minus_one(&self, z: &[u64]) -> bool {
        z[..self.n.len()] == self.minus_one[..]
    }
}

/// The reduction an [`FftChain`] uses: Montgomery on limbs for K < 2^64, else [`SpecialMod`] through an `Integer`
/// (slow, kept so that Fft works for every K; the hunts use K far below 2^64).
enum ChainMod {
    Mont(MontMod),
    Wide(SpecialMod, Integer),
}

/// Residues mod N = K·2^m ∓ 1 kept as raw u64 limbs between steps, squared with [`FftSquarer`] (falling back to GMP)
/// and reduced on the limbs; no `Integer` per step. For K < 2^64 the residue is kept in Montgomery form
/// z = x·2^m mod N ([`MontMod`]); `set` and `get` convert, so callers see x. The squarer comes from the thread's
/// cache (`fftsq::cached_squarer`) and goes back to it when the chain is dropped, so a thread plans each transform
/// length once.
struct FftChain {
    sq: Option<FftSquarer>,
    red: ChainMod,
    n: Integer,
    /// The residue (z for `Mont`, x for `Wide`), `input_limbs()` limbs, in [0, N), zero above N's length.
    u: Vec<u64>,
    threshold: f64,
    stats: ArithStats,
}

impl Drop for FftChain {
    fn drop(&mut self) {
        if let Some(sq) = self.sq.take() {
            fftsq::return_squarer(sq);
        }
    }
}

impl FftChain {
    /// For residues mod K·2^m − 1 (`minus`) or K·2^m + 1. Error if N is above the FFT layout table.
    fn new(form: &Form, minus: bool) -> Result<FftChain> {
        let n = if minus { minus_of(form) } else { plus_of(form) };
        let bits = n.significant_bits() as u64;
        let sq = fftsq::cached_squarer(bits)?;
        let red = match MontMod::new(form, !minus) {
            Some(mm) => ChainMod::Mont(mm),
            None => ChainMod::Wide(SpecialMod::new(form, minus), Integer::new()),
        };
        let u = vec![0; sq.input_limbs()];
        Ok(FftChain { sq: Some(sq), red, n, u, threshold: fft_threshold(), stats: ArithStats::default() })
    }

    fn modulus(&self) -> &Integer {
        &self.n
    }

    /// The residue becomes x (stored as x·2^m mod N for `Mont`), for 0 <= x < N.
    fn set(&mut self, x: &Integer) {
        assert!(x.cmp0() != Ordering::Less && *x < self.n);
        self.u.fill(0);
        match &self.red {
            ChainMod::Mont(mm) => {
                let z = mm.to_mont(x);
                self.u[..z.len()].copy_from_slice(&z);
            }
            ChainMod::Wide(..) => x.write_digits(&mut self.u, rug::integer::Order::Lsf),
        }
    }

    /// The residue x as an `Integer` (for the end of a test and for checks).
    fn get(&self) -> Integer {
        match &self.red {
            ChainMod::Mont(mm) => mm.from_mont(&self.u),
            ChainMod::Wide(..) => Integer::from_digits(&self.u, rug::integer::Order::Lsf),
        }
    }

    /// x = 0 (z = 0 exactly when x = 0).
    fn is_zero(&self) -> bool {
        self.u.iter().all(|&l| l == 0)
    }

    /// x = N − 1.
    fn is_minus_one(&self) -> bool {
        match &self.red {
            ChainMod::Mont(mm) => mm.is_minus_one(&self.u),
            ChainMod::Wide(..) => self.get() == Integer::from(&self.n - 1u32),
        }
    }

    /// x ← x² mod N (for `Mont`: z ← REDC(z²)).
    fn square(&mut self) {
        let sq = self.sq.as_mut().expect("squarer present until drop");
        let e = sq.square_limbs(&self.u).error();
        self.stats.fft_squarings += 1;
        let out = sq.out_limbs_mut();
        if e > self.threshold {
            // Error too large (or the output-size guard or carry check fired): discard and redo with GMP from the
            // same input.
            self.stats.fft_fallbacks += 1;
            let s = Integer::from_digits(&self.u, rug::integer::Order::Lsf).square();
            s.write_digits(out, rug::integer::Order::Lsf);
        } else {
            self.stats.max_error = self.stats.max_error.max(e);
        }
        // `out` holds the exact square (FFT, or GMP after a fallback): below N², zero from limb 2·nl up.
        match &mut self.red {
            ChainMod::Mont(mm) => mm.redc_to(out, &mut self.u),
            ChainMod::Wide(s, t) => {
                t.assign_digits(&out[..], rug::integer::Order::Lsf);
                s.reduce(t);
                self.u.fill(0);
                t.write_digits(&mut self.u, rug::integer::Order::Lsf);
            }
        }
    }

    /// x ← x − 2 mod N (for `Mont`: z ← z − 2·2^m mod N).
    fn sub2(&mut self) {
        match &self.red {
            ChainMod::Mont(mm) => mm.sub_c(&mut self.u),
            ChainMod::Wide(..) => {
                let mut v = self.get();
                v -= 2u32;
                if v.cmp0() == Ordering::Less {
                    v += &self.n;
                }
                self.set(&v);
            }
        }
    }

    /// `n` LLR steps x ← x² − 2 mod P: the loop of `llr_chain_fft`, also timed by [`resolve_auto`].
    fn llr_steps(&mut self, n: u32) {
        for _ in 0..n {
            self.square();
            self.sub2();
        }
    }
}

/// The Proth power with FFT squaring: r = a^K mod Q (GMP `pow_mod`, then into Montgomery form), then m − 1 FFT
/// squarings, each reduced mod Q on the limbs; prime iff the end is −1.
fn proth_power_fft(form: &Form, a: u32, stats: &mut ArithStats) -> Result<bool> {
    let mut ch = FftChain::new(form, false)?;
    let r = Integer::from(a).pow_mod(&form.k, ch.modulus()).expect("positive exponent");
    ch.set(&r);
    for _ in 0..form.m - 1 {
        ch.square();
    }
    stats.add(&ch.stats);
    Ok(ch.is_minus_one())
}

/// The LLR chain with FFT squaring (the start value V_K(x, 1) stays on GMP).
fn llr_chain_fft(form: &Form, x: u32, stats: &mut ArithStats) -> Result<bool> {
    let mut ch = FftChain::new(form, true)?;
    let u = lucas_v(&form.k, x, ch.modulus());
    ch.set(&u);
    ch.llr_steps(form.m - 2);
    stats.add(&ch.stats);
    Ok(ch.is_zero())
}

/// Iterations of u ← u² − 2 mod P timed per method by [`resolve_auto`], in each of 3 rounds.
const AUTO_ITERS: u32 = 256;

/// Special or Fft, whichever should test `form` faster; Special when Fft cannot be built for this size.
///
/// Rather than a whole LLR (minutes at the largest sizes), each method runs `min(AUTO_ITERS, m − 2)` LLR
/// squaring-and-reduce steps from the start value, in 3 alternating rounds, and its fastest round gives a time
/// per step s; Fft is chosen when s_fft < s_special. Building the squarer (planning the transform) is left out:
/// each thread builds one per transform length and reuses it from its cache for every later test, so over a hunt
/// or a timing run its cost is spread over many tests (until 7 Dec 2026, Task 3, every test built its own and
/// the rule added that cost). The start value, Jacobi searches and Proth's a^K are the same for both methods and
/// are left out too.
pub fn resolve_auto(form: &Form) -> Reduce {
    use std::time::Instant;
    if form.check_proth_range().is_err() || form.m < 3 {
        return Reduce::Special;
    }
    let mut red = SpecialMod::new(form, true);
    let Ok(mut ch) = FftChain::new(form, true) else {
        return Reduce::Special;
    };
    let u0 = lucas_v(&form.k, 3, red.modulus());
    let iters = AUTO_ITERS.min(form.m - 2);
    let (mut best_s, mut best_f) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..3 {
        let mut u = u0.clone();
        let t = Instant::now();
        llr_steps(&mut u, iters, &mut red, |u| u.square_mut());
        best_s = best_s.min(t.elapsed().as_secs_f64());
        let t = Instant::now();
        ch.set(&u0);
        ch.llr_steps(iters);
        best_f = best_f.min(t.elapsed().as_secs_f64());
    }
    if best_f < best_s {
        Reduce::Fft
    } else {
        Reduce::Special
    }
}

/// LLR test (Rödseth start value) of P = K·2^m − 1 with the default (special) reduction. Error if K is not odd,
/// positive and below 2^m, or m < 2.
pub fn llr(form: &Form) -> Result<LlrResult> {
    llr_with(form, Reduce::Special)
}

/// LLR test of P = K·2^m − 1 with the given reduction. Error if K is not odd, positive and below 2^m, m < 2, if
/// `reduce` is `Auto` (resolve it first) or if `Fft` cannot be built for this size.
pub fn llr_with(form: &Form, reduce: Reduce) -> Result<LlrResult> {
    llr_with_stats(form, reduce).map(|(r, _)| r)
}

/// `llr_with`, also returning the FFT squaring counts.
pub fn llr_with_stats(form: &Form, reduce: Reduce) -> Result<(LlrResult, ArithStats)> {
    form.check_proth_range()?;
    if form.m < 2 {
        return Err(format!("LLR needs m >= 2 (m = {})", form.m));
    }
    refuse_auto(reduce)?;
    let p = minus_of(form);
    let mut stats = ArithStats::default();
    if has_3_or_5(&p) {
        return Ok((LlrResult { prime: false, x: 0 }, stats));
    }
    let x = (3..SEARCH_LIMIT)
        .find(|&x| llr_x_ok(x, &p))
        .ok_or_else(|| format!("no LLR start value below {SEARCH_LIMIT} for K={} m={}", form.k, form.m))?;
    let prime = match reduce {
        Reduce::Special => llr_chain_special(form, x),
        Reduce::Generic => llr_chain(&form.k, form.m, &p, x),
        Reduce::Fft => llr_chain_fft(form, x, &mut stats)?,
        Reduce::Auto => unreachable!("refused above"),
    };
    Ok((LlrResult { prime, x }, stats))
}

/// A proof that K·2^m − 1 (LLR) and K·2^m + 1 (Proth) are both prime. Text format `kt-cert-1`.
#[derive(Clone, Debug, PartialEq)]
pub struct Certificate {
    pub k: Integer,
    pub m: u32,
    /// Decimal digits of K·2^m + 1.
    pub digits: u64,
    pub proth_base: u32,
    pub llr_x: u32,
    /// UTC time, ISO 8601 (YYYY-MM-DDThh:mm:ssZ).
    pub found_utc: String,
    /// Seconds spent on the two tests.
    pub seconds: f64,
    /// "kt <version>".
    pub program: String,
}

const MINUS_PREFIX: &str = "K*2^m-1 prime by LLR (Rodseth), x = ";
const PLUS_PREFIX: &str = "K*2^m+1 prime by Proth, a = ";
const KEYS: [&str; 9] = ["format", "K", "m", "minus", "plus", "digits", "found", "seconds", "program"];

/// (year, month, day) of a day count since 1970-01-01 (H. Hinnant's civil_from_days).
fn civil_from_days(z: i64) -> (i64, u32, u32) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

fn iso_utc(secs: u64) -> String {
    let (y, mo, d) = civil_from_days((secs / 86_400) as i64);
    let r = secs % 86_400;
    format!("{y:04}-{mo:02}-{d:02}T{:02}:{:02}:{:02}Z", r / 3600, r % 3600 / 60, r % 60)
}

pub(crate) fn utc_now() -> String {
    iso_utc(SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0))
}

impl Certificate {
    /// Certificate for `form` with the base and start value used, stamped with the current UTC time.
    pub fn new(form: &Form, proth_base: u32, llr_x: u32, seconds: f64) -> Certificate {
        Certificate {
            k: form.k.clone(),
            m: form.m,
            digits: form.digits(),
            proth_base,
            llr_x,
            found_utc: utc_now(),
            seconds,
            program: format!("kt {}", env!("CARGO_PKG_VERSION")),
        }
    }

    pub fn to_text(&self) -> String {
        format!(
            "format = kt-cert-1\nK = {}\nm = {}\nminus = {MINUS_PREFIX}{}\nplus = {PLUS_PREFIX}{}\ndigits = {}\n\
             found = {}\nseconds = {}\nprogram = {}\n",
            self.k, self.m, self.llr_x, self.proth_base, self.digits, self.found_utc, self.seconds, self.program
        )
    }

    /// Parse the text format. Every key must appear exactly once; blank lines are ignored.
    pub fn from_text(s: &str) -> Result<Certificate> {
        let mut vals: [Option<&str>; 9] = [None; 9];
        for line in s.lines().map(str::trim).filter(|l| !l.is_empty()) {
            let (key, val) = line.split_once(" = ").ok_or_else(|| format!("bad line: {line}"))?;
            let i = KEYS.iter().position(|&k| k == key).ok_or_else(|| format!("unknown key: {key}"))?;
            if vals[i].replace(val).is_some() {
                return Err(format!("repeated key: {key}"));
            }
        }
        let get = |i: usize| vals[i].ok_or_else(|| format!("missing key: {}", KEYS[i]));
        if get(0)? != "kt-cert-1" {
            return Err(format!("unknown format: {}", get(0)?));
        }
        let num = |i: usize, prefix: &str| -> Result<u64> {
            let v = get(i)?;
            let v = v.strip_prefix(prefix).ok_or_else(|| format!("bad {}: {v}", KEYS[i]))?;
            v.parse::<u64>().map_err(|e| format!("bad {}: {e}", KEYS[i]))
        };
        let small = |i: usize, prefix: &str| -> Result<u32> {
            u32::try_from(num(i, prefix)?).map_err(|e| format!("bad {}: {e}", KEYS[i]))
        };
        let k: Integer = get(1)?.parse().map_err(|e| format!("bad K: {e}"))?;
        Ok(Certificate {
            k,
            m: small(2, "")?,
            llr_x: small(3, MINUS_PREFIX)?,
            proth_base: small(4, PLUS_PREFIX)?,
            digits: num(5, "")?,
            found_utc: get(6)?.to_string(),
            seconds: get(7)?.parse().map_err(|e| format!("bad seconds: {e}"))?,
            program: get(8)?.to_string(),
        })
    }
}

/// Re-check a certificate from its K, m, a and x: K odd, 1 <= K < 2^m, m >= 2, the digit count, the Jacobi
/// conditions on a and x, and both tests run again. False on any mismatch. It always uses the generic GMP
/// reduction (`pow_mod`, `%`), so a fault in the special reduction cannot also pass the re-check.
pub fn verify_certificate(c: &Certificate) -> bool {
    let form = Form { k: c.k.clone(), m: c.m };
    if form.check_proth_range().is_err() || c.m < 2 || c.digits != form.digits() {
        return false;
    }
    let q = plus_of(&form);
    let p = minus_of(&form);
    proth_base_ok(c.proth_base, &q)
        && llr_x_ok(c.llr_x, &p)
        && proth_power(&q, c.proth_base)
        && llr_chain(&form.k, form.m, &p, c.llr_x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::integer::IsPrime;
    use std::time::Instant;

    fn form(k: u64, m: u32) -> Form {
        Form { k: Integer::from(k), m }
    }
    fn bpsw(n: &Integer) -> bool {
        n.is_probably_prime(30) != IsPrime::No
    }
    fn plus(f: &Form) -> Integer {
        Integer::from(&f.k << f.m) + 1u32
    }
    fn minus(f: &Form) -> Integer {
        Integer::from(&f.k << f.m) - 1u32
    }
    fn odd_ks(limit: u64) -> impl Iterator<Item = u64> {
        (1..limit).step_by(2)
    }
    /// Jacobi conditions of a reported prime, written again here: (a/Q) = −1; ((x−2)/P) = 1, ((x+2)/P) = −1.
    fn base_ok(a: u32, q: &Integer) -> bool {
        a >= 3 && Integer::from(a).jacobi(q) == -1
    }
    fn x_ok(x: u32, p: &Integer) -> bool {
        x >= 3 && (Integer::from(x) - 2u32).jacobi(p) == 1 && (Integer::from(x) + 2u32).jacobi(p) == -1
    }

    #[test]
    fn utc_dates() {
        assert_eq!(iso_utc(0), "1970-01-01T00:00:00Z");
        assert_eq!(iso_utc(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(iso_utc(1_796_601_599), "2026-12-06T23:59:59Z");
        assert_eq!(iso_utc(4_107_542_400), "2100-03-01T00:00:00Z");
    }

    const BOTH: [Reduce; 2] = [Reduce::Special, Reduce::Generic];
    /// The BPSW tests run on every reduction.
    const ALL: [Reduce; 3] = [Reduce::Special, Reduce::Generic, Reduce::Fft];

    fn check_proth(f: &Form, red: Reduce) {
        let q = plus(f);
        let r = proth_with(f, red).unwrap();
        assert_eq!(r.prime, bpsw(&q), "proth {red:?} K={} m={}", f.k, f.m);
        if r.prime {
            assert!(base_ok(r.base, &q));
        }
    }
    fn check_llr(f: &Form, red: Reduce) {
        let p = minus(f);
        let r = llr_with(f, red).unwrap();
        assert_eq!(r.prime, bpsw(&p), "llr {red:?} K={} m={}", f.k, f.m);
        if r.prime {
            assert!(x_ok(r.x, &p));
        }
    }

    #[test]
    fn proth_matches_bpsw() {
        for red in ALL {
            for m in [12u32, 14, 16] {
                for k in odd_ks(1 << 12) {
                    check_proth(&form(k, m), red);
                }
            }
        }
    }

    #[test]
    fn llr_matches_bpsw() {
        for red in ALL {
            for m in [12u32, 14, 16] {
                for k in odd_ks(1 << 12) {
                    check_llr(&form(k, m), red);
                }
            }
        }
    }

    #[test]
    fn llr_matches_bpsw_3_divides_k() {
        for red in ALL {
            for m in [16u32, 18, 20] {
                for k in (3..1u64 << 16).step_by(6) {
                    check_llr(&form(k, m), red);
                }
            }
        }
    }

    #[test]
    fn small_m_matches_bpsw() {
        for red in ALL {
            for m in 1u32..=11 {
                for k in odd_ks(1 << m) {
                    let f = form(k, m);
                    check_proth(&f, red);
                    if m == 1 {
                        assert!(llr_with(&f, red).is_err(), "llr must refuse m = 1");
                    } else {
                        check_llr(&f, red);
                    }
                }
            }
        }
    }

    /// Seeded generator for the reduction test (SplitMix64).
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// Uniform-ish integer of at most `bits` bits.
        fn bits(&mut self, bits: u32) -> Integer {
            let mut x = Integer::new();
            for _ in 0..bits.div_ceil(64) {
                x <<= 64u32;
                x += self.next();
            }
            x.keep_bits_mut(bits);
            x
        }
    }

    #[test]
    fn special_reduction_matches_generic() {
        let k40 = Integer::from(0xB5_1234_5677u64); // odd, 40 bits
        let k64 = Integer::from(0xF123_4567_89AB_CDEFu64); // odd, 64 bits
        let k150 = (Integer::from(1u32) << 149u32) + Integer::from(0x1234_5678_9ABC_DEF1u64); // odd, 150 bits
        assert_eq!((k40.significant_bits(), k64.significant_bits(), k150.significant_bits()), (40, 64, 150));
        let ks = [Integer::from(1u32), Integer::from(3u32), Integer::from(5u32), k40, k64, k150];
        let mut rng = Rng(20261206);
        let mut cases = 0;
        for k in &ks {
            for m in [2u32, 3, 5, 64, 200, 1000, 1500] {
                let f = Form { k: k.clone(), m };
                if f.check_proth_range().is_err() {
                    continue;
                }
                for minus_side in [true, false] {
                    let mut red = SpecialMod::new(&f, minus_side);
                    let n = red.modulus().clone();
                    assert_eq!(n, if minus_side { minus(&f) } else { plus(&f) });
                    let n2 = Integer::from(n.square_ref());
                    let nm1 = Integer::from(&n - 1u32);
                    let mut xs = vec![Integer::new(), nm1.clone(), Integer::from(nm1.square_ref())];
                    xs.extend([n.clone(), Integer::from(&n + 1u32), Integer::from(&n2 - 1u32)]);
                    let nb = n2.significant_bits();
                    for i in 0..300u32 {
                        // Full-size values mostly, some shorter ones.
                        let b = if i % 4 == 0 { 1 + (rng.next() % u64::from(nb)) as u32 } else { nb };
                        let mut x = rng.bits(b);
                        x %= &n2;
                        xs.push(x);
                    }
                    for x in xs {
                        let want = Integer::from(&x % &n);
                        let mut got = x.clone();
                        red.reduce(&mut got);
                        assert_eq!(got, want, "K={k} m={m} minus={minus_side} x={x}");
                        cases += 1;
                    }
                }
            }
        }
        assert!(cases > 10_000, "{cases}");
    }

    fn twins_in(ks: Vec<u64>, ms: &[u32], reds: &[Reduce]) -> usize {
        let mut n = 0;
        for &m in ms {
            for &k in &ks {
                let f = form(k, m);
                if bpsw(&minus(&f)) && bpsw(&plus(&f)) {
                    for &red in reds {
                        let l = llr_with(&f, red).unwrap();
                        let p = proth_with(&f, red).unwrap();
                        assert!(l.prime && p.prime, "twin K={k} m={m} not reported prime ({red:?})");
                    }
                    let l = llr(&f).unwrap();
                    let p = proth(&f).unwrap();
                    let c = Certificate::new(&f, p.base, l.x, 0.0);
                    assert!(verify_certificate(&c), "certificate of K={k} m={m} does not verify");
                    n += 1;
                }
            }
        }
        n
    }

    #[test]
    fn known_twins() {
        let a = twins_in(odd_ks(1 << 12).collect(), &[12, 14, 16], &BOTH);
        let b = twins_in((3..1u64 << 16).step_by(6).collect(), &[16, 18, 20], &BOTH);
        assert!(a > 20 && b > 100, "too few twins found: {a}, {b}");
    }

    /// T16: the known-twin cases of `known_twins` on the FFT squaring.
    #[test]
    fn fft_known_twins() {
        let a = twins_in(odd_ks(1 << 12).collect(), &[12, 14, 16], &[Reduce::Fft]);
        let b = twins_in((3..1u64 << 16).step_by(6).collect(), &[16, 18, 20], &[Reduce::Fft]);
        assert!(a > 20 && b > 100, "too few twins found: {a}, {b}");
    }

    /// Twin K at m = 954, from `results/stage2/checks/twinrate_m954.json` (field `twins`).
    const TWINS_M954: [u64; 36] = [
        592400117103, 592400407347, 592400940297, 592400987643, 592401025773, 592401068175, 592401813867,
        592402263117, 592402870257, 592403184915, 592404079173, 592404396495, 592406324955, 592407278895,
        592407826257, 592408013253, 592408105725, 592408654875, 592410381117, 592410388455, 592410582855,
        592410616473, 592410805695, 592410888615, 592411639713, 592411895457, 592412723805, 592413062733,
        592413506043, 592413789957, 592414108617, 592414136997, 592414932165, 592414964643, 592415291163,
        592415736243,
    ];
    /// Twin K at m = 3280, from `results/stage2/checks/twinrate_m3280.json` (field `twins`).
    const TWINS_M3280: [u64; 7] = [
        592401700203, 592401908343, 592402591935, 592404386967, 592410843975, 592413384183, 592425849447,
    ];
    /// Twin K at m = 6602, from `results/stage2/checks/twinrate_m6602.json` (field `twins`).
    const TWINS_M6602: [u64; 2] = [
        592401305385, 592402791147,
    ];
    /// Every row of `results/stage2/checks/proofs_m9924.json` (m = 9,924): (K, BPSW −1 side prime, BPSW +1 side prime).
    const ROWS_M9924: [(u64, bool, bool); 33] = [
        (592400004175, false, true),
        (592400006377, false, true),
        (592400007097, false, true),
        (592400008197, true, false),
        (592400010667, false, true),
        (592400012643, false, true),
        (592400018213, true, false),
        (592400021147, true, false),
        (592400027373, false, true),
        (592400027503, false, true),
        (592400032701, false, true),
        (592400034313, false, true),
        (592400034833, true, false),
        (592400011171, false, false),
        (592400012493, false, false),
        (592400029755, false, false),
        (592400039443, false, false),
        (592400029713, false, false),
        (592400034863, false, false),
        (592400036847, false, false),
        (592400038561, false, false),
        (592400008083, false, false),
        (592400028215, false, false),
        (592400009915, false, false),
        (592400028873, false, false),
        (592400006373, false, false),
        (592400037685, false, false),
        (592400009715, false, false),
        (592400027663, false, false),
        (592400031865, false, false),
        (592400008161, false, false),
        (592400005629, false, false),
        (592400002995, false, false),
    ];

    /// Both sides of `f` with Fft and Special: equal verdicts, equal x and a. Returns the verdicts (−1, +1) and the
    /// FFT counts of the two Fft tests.
    fn fft_against_special(f: &Form) -> ((bool, bool), ArithStats) {
        let (ls, _) = llr_with_stats(f, Reduce::Special).unwrap();
        let (lf, mut st) = llr_with_stats(f, Reduce::Fft).unwrap();
        assert_eq!(lf, ls, "LLR fft vs special, K={} m={}", f.k, f.m);
        let (ps, _) = proth_with_stats(f, Reduce::Special).unwrap();
        let (pf, sp) = proth_with_stats(f, Reduce::Fft).unwrap();
        assert_eq!(pf, ps, "Proth fft vs special, K={} m={}", f.k, f.m);
        st.add(&sp);
        ((ls.prime, ps.prime), st)
    }

    /// Whether the Fft chain of this side reduces with [`MontMod`].
    fn uses_mont(f: &Form, minus_side: bool) -> bool {
        matches!(FftChain::new(f, minus_side).unwrap().red, ChainMod::Mont(_))
    }

    /// T16: the BPSW-checked K lists of `results/stage2/checks/` and 200 seeded K per m, Fft against Special.
    /// cargo test -p kt-core --release fft_verdicts_match_special -- --nocapture
    #[test]
    fn fft_verdicts_match_special() {
        use rayon::prelude::*;
        // (m, K, expected verdicts (−1, +1) if known).
        type Case = (u32, u64, Option<(bool, bool)>);
        let mut cases: Vec<Case> = Vec::new();
        for (m, ks) in [(954u32, &TWINS_M954[..]), (3280, &TWINS_M3280[..]), (6602, &TWINS_M6602[..])] {
            cases.extend(ks.iter().map(|&k| (m, k, Some((true, true)))));
        }
        cases.extend(ROWS_M9924.iter().map(|&(k, mi, pl)| (9924, k, Some((mi, pl)))));
        let listed = cases.len();
        assert_eq!(listed, 36 + 7 + 2 + 33);
        // T19: these K are below 2^64, so both sides run the Montgomery chain.
        for &(m, k, _) in &cases {
            for minus_side in [true, false] {
                assert!(uses_mont(&form(k, m), minus_side), "K={k} m={m}: not the Montgomery chain");
            }
        }
        let mut rng = Rng(20261207);
        for m in [954u32, 3280, 6602, 9924] {
            let mut n = 0;
            while n < 200 {
                let k = (1u64 << 39) | (rng.next() >> 25) | 1; // odd, 40 bits
                let f = form(k, m);
                let free = |x: &Integer| !x.is_divisible_u(3) && !x.is_divisible_u(5);
                if free(&minus(&f)) && free(&plus(&f)) {
                    cases.push((m, k, None));
                    n += 1;
                }
            }
        }
        let out: Vec<((bool, bool), ArithStats)> =
            cases.par_iter().map(|&(m, k, _)| fft_against_special(&form(k, m))).collect();
        let mut stats = ArithStats::default();
        let (mut minus_primes, mut plus_primes) = (0, 0);
        for (&(m, k, want), (got, st)) in cases.iter().zip(&out) {
            if let Some(w) = want {
                assert_eq!(*got, w, "K={k} m={m}: verdicts differ from the BPSW-checked file");
            }
            minus_primes += got.0 as u32;
            plus_primes += got.1 as u32;
            stats.add(st);
        }
        println!(
            "fft_verdicts_match_special: {} forms ({listed} listed, {} seeded), {minus_primes} -1 primes, \
             {plus_primes} +1 primes, {} FFT squarings, {} fallbacks, largest error {:.4}",
            cases.len(),
            cases.len() - listed,
            stats.fft_squarings,
            stats.fft_fallbacks,
            stats.max_error
        );
        assert_eq!(stats.fft_fallbacks, 0, "fallbacks on random inputs at table sizes");
        assert!(stats.max_error > 0.0 && stats.max_error < FFT_MAX_ERROR);
    }

    /// T16: every FFT square forced to fall back (threshold 0.0) on a 1,000-digit twin and a 1,000-digit
    /// non-twin: the verdicts are unchanged and every FFT square was redone.
    #[test]
    fn fallback_path_is_exact() {
        let twin = form(TWINS_M3280[0], 3280);
        assert_eq!(twin.digits(), 1000);
        let other = (1u64..)
            .map(|j| form(TWINS_M3280[0] + 6 * j, 3280))
            .find(|f| !minus(f).is_divisible_u(5) && !plus(f).is_divisible_u(5) && !(bpsw(&minus(f)) && bpsw(&plus(f))))
            .unwrap();
        for f in [twin, other] {
            let want_l = llr_with(&f, Reduce::Special).unwrap();
            let want_p = proth_with(&f, Reduce::Special).unwrap();
            FFT_THRESHOLD.with(|t| t.set(0.0));
            let l = llr_with_stats(&f, Reduce::Fft);
            let p = proth_with_stats(&f, Reduce::Fft);
            FFT_THRESHOLD.with(|t| t.set(FFT_MAX_ERROR));
            let ((l, sl), (p, sp)) = (l.unwrap(), p.unwrap());
            assert_eq!((l, p), (want_l, want_p), "K={}", f.k);
            assert_eq!(sl.fft_squarings, u64::from(f.m - 2));
            assert_eq!(sp.fft_squarings, u64::from(f.m - 1));
            assert_eq!(sl.fft_fallbacks, sl.fft_squarings);
            assert_eq!(sp.fft_fallbacks, sp.fft_squarings);
            assert_eq!(sl.max_error, 0.0, "no square was accepted");
            // And with the normal threshold none falls back.
            let (_, s) = llr_with_stats(&f, Reduce::Fft).unwrap();
            assert_eq!((s.fft_squarings, s.fft_fallbacks), (u64::from(f.m - 2), 0));
        }
    }

    /// Fft above the layout table is refused with an error (never a panic), and `resolve_auto` picks Special
    /// there; `Auto` itself is refused by the tests.
    #[test]
    fn fft_refuses_above_table_and_auto_is_refused() {
        let top = crate::fftsq::LAYOUTS.last().unwrap().capacity_bits();
        let f = Form { k: Integer::from(3u32), m: u32::try_from(top).unwrap() + 64 };
        assert!(crate::fftsq::FftSquarer::new(f.k.significant_bits() as u64 + u64::from(f.m)).is_err());
        assert_eq!(resolve_auto(&f), Reduce::Special);
        let small = form(3, 2);
        assert!(llr_with(&small, Reduce::Auto).is_err());
        assert!(proth_with(&small, Reduce::Auto).is_err());
        // m chosen so that 3·2^m ∓ 1 are free of 3 and 5 and the test reaches the squarer: an error, not a panic.
        let big = (0..8).map(|d| Form { k: Integer::from(3u32), m: f.m + d }).find(|g| {
            let free = |x: &Integer| !x.is_divisible_u(3) && !x.is_divisible_u(5);
            free(&minus(g)) && free(&plus(g))
        });
        let g = big.unwrap();
        let e = llr_with(&g, Reduce::Fft).unwrap_err();
        assert!(e.contains("above the layout table"), "{e}");
        let e = proth_with(&g, Reduce::Fft).unwrap_err();
        assert!(e.contains("above the layout table"), "{e}");
    }

    /// T16: `resolve_auto` returns Special or Fft (never Auto or Generic).
    #[test]
    fn resolve_auto_picks_a_method() {
        for (k, m) in [(3u64, 2u32), (TWINS_M954[0], 954), (TWINS_M3280[0], 3280)] {
            let r = resolve_auto(&form(k, m));
            assert!(matches!(r, Reduce::Special | Reduce::Fft), "{r:?}");
        }
    }

    /// First twin K·2^m ± 1 with K odd, by brute force.
    fn first_twin(m: u32, k0: u64) -> Form {
        let mut k = k0;
        loop {
            let f = form(k, m);
            if bpsw(&minus(&f)) && bpsw(&plus(&f)) {
                return f;
            }
            k += 2;
        }
    }

    #[test]
    fn certificate_round_trip() {
        for (m, k0) in [(100u32, 1u64), (128, 3), (2, 1), (2, 3)] {
            let f = first_twin(m, k0);
            let l = llr(&f).unwrap();
            let p = proth(&f).unwrap();
            assert!(l.prime && p.prime);
            let c = Certificate::new(&f, p.base, l.x, 1.25);
            assert_eq!(c.digits, f.digits());
            let text = c.to_text();
            let lines: Vec<&str> = text.lines().collect();
            assert_eq!(lines[0], "format = kt-cert-1");
            assert_eq!(lines[1], format!("K = {}", f.k));
            assert_eq!(lines[2], format!("m = {}", f.m));
            assert_eq!(lines[3], format!("minus = K*2^m-1 prime by LLR (Rodseth), x = {}", l.x));
            assert_eq!(lines[4], format!("plus = K*2^m+1 prime by Proth, a = {}", p.base));
            assert_eq!(lines[5], format!("digits = {}", f.digits()));
            assert!(lines[6].starts_with("found = ") && lines[6].ends_with('Z') && lines[6].len() == 28, "{}", lines[6]);
            assert_eq!(lines[7], "seconds = 1.25");
            assert_eq!(lines[8], format!("program = kt {}", env!("CARGO_PKG_VERSION")));
            let back = Certificate::from_text(&text).unwrap();
            assert_eq!(back, c);
            assert!(verify_certificate(&back));

            // Any change must make it fail.
            let mut bad = c.clone();
            bad.k += 2u32;
            assert!(!verify_certificate(&bad), "changed K");
            let q = plus(&f);
            let pp = minus(&f);
            let mut bad = c.clone();
            bad.proth_base = (3u32..).find(|&a| !base_ok(a, &q)).unwrap();
            assert!(!verify_certificate(&bad), "wrong a");
            let mut bad = c.clone();
            bad.llr_x = (3u32..).find(|&x| !x_ok(x, &pp)).unwrap();
            assert!(!verify_certificate(&bad), "wrong x");
            let mut bad = c.clone();
            bad.k = (Integer::from(1u32) << f.m) + 1u32;
            assert!(!verify_certificate(&bad), "K >= 2^m");
            let mut bad = c.clone();
            bad.digits += 1;
            assert!(!verify_certificate(&bad), "wrong digits");
        }
        assert!(Certificate::from_text("K = 3\nm = 4\n").is_err());
        assert!(Certificate::from_text("format = kt-cert-2\n").is_err());
        assert!(Certificate::from_text("").is_err());
    }

    /// a and x meet their Jacobi conditions but one side is composite: only the power test or the chain can tell.
    #[test]
    fn verify_rejects_one_composite_side() {
        for m in [64u32, 100] {
            let find = |want_p: bool| {
                (1u64..).step_by(2).map(|k| form(k, m)).find(|f| {
                    let (p, q) = (minus(f), plus(f));
                    let small = |n: &Integer| n.is_divisible_u(3) || n.is_divisible_u(5) || n.is_perfect_square();
                    if want_p {
                        bpsw(&p) && !bpsw(&q) && !small(&q)
                    } else {
                        bpsw(&q) && !bpsw(&p) && !small(&p)
                    }
                })
            };
            for want_p in [true, false] {
                let f = find(want_p).unwrap();
                let (p, q) = (minus(&f), plus(&f));
                let a = (3u32..).find(|&a| base_ok(a, &q)).unwrap();
                let x = (3u32..).find(|&x| x_ok(x, &p)).unwrap();
                let c = Certificate::new(&f, a, x, 0.0);
                assert!(!verify_certificate(&c), "K={} m={m} verified with one side composite", f.k);
                assert_eq!(proth(&f).unwrap(), ProthResult { prime: !want_p, base: a });
                assert_eq!(llr(&f).unwrap(), LlrResult { prime: want_p, x });
            }
        }
    }

    #[test]
    fn refuses_k_not_below_2m() {
        let big = Form { k: (Integer::from(1u32) << 100u32) + 1u32, m: 100 };
        for f in [form(5, 2), form(4, 3), form(3, 1), form(1, 0), form(0, 5), form(4097, 12), big] {
            assert!(proth(&f).is_err(), "proth K={} m={}", f.k, f.m);
            assert!(llr(&f).is_err(), "llr K={} m={}", f.k, f.m);
        }
        let c = Certificate::new(&form(5, 2), 3, 3, 0.0);
        assert!(!verify_certificate(&c));
    }

    /// T17, T29: µs per LLR step, stage by stage, at 1,000 to 30,000 digits (K = 2^40 − 1, x = 3), with
    /// the scalar passes and with the detected vector level. Each stage is timed with its own `Instant` pair (about
    /// 20-40 ns of timer cost per stage, which matters only at 1,000 digits); `untimed` is the same number of real
    /// chain steps without timers. The residue stays in limbs, so there is no `Integer` conversion to time.
    /// cargo test -p kt-core --release step_breakdown -- --ignored --nocapture
    #[test]
    #[ignore]
    fn step_breakdown() {
        let k = (Integer::from(1u32) << 40u32) - 1u32;
        println!(
            "{:>6} {:>6} {:>6} {:>7} | {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} | {:>7} {:>7}",
            "digits", "len", "b", "simd", "load", "fwd", "spect", "inv", "round", "carry", "reduce", "-2fix", "sum",
            "untimed"
        );
        let sizes =
            [(1000u64, 20_000u32), (3000, 8_000), (5000, 5_000), (10_000, 3_000), (20_000, 1_500), (30_000, 800)];
        for (d, iters) in sizes {
            let m = crate::family::record_sizing(d, 40);
            let f = Form { k: k.clone(), m };
            let mut levels = vec![crate::fftsq::Simd::Scalar];
            levels.extend(crate::fftsq::simd_available());
            for level in levels {
                crate::fftsq::force_level(Some(level));
                let mut ch = FftChain::new(&f, true).unwrap();
                let u0 = lucas_v(&f.k, 3, ch.modulus());
                let mut best = [f64::INFINITY; 8];
                let mut best_untimed = f64::INFINITY;
                for _round in 0..3 {
                    let mut t = [0.0f64; 8];
                    ch.set(&u0);
                    for _ in 0..iters {
                        let FftChain { sq, red, u, .. } = &mut ch;
                        let ChainMod::Mont(red) = red else { panic!("K below 2^64") };
                        let sq = sq.as_mut().unwrap();
                        let s0 = Instant::now();
                        sq.stage_load(u);
                        let s1 = Instant::now();
                        sq.stage_forward();
                        let s2 = Instant::now();
                        sq.stage_spectrum();
                        let s3 = Instant::now();
                        sq.stage_inverse();
                        let s4 = Instant::now();
                        let (e, y) = sq.stage_round();
                        let s5 = Instant::now();
                        let ok = sq.stage_carry();
                        let s6 = Instant::now();
                        red.redc_to(sq.out_limbs(), u);
                        let s7 = Instant::now();
                        red.sub_c(u);
                        let s8 = Instant::now();
                        assert!(ok && e <= FFT_MAX_ERROR && y < crate::fftsq::Y_LIMIT);
                        for (i, w) in [s0, s1, s2, s3, s4, s5, s6, s7, s8].windows(2).enumerate() {
                            t[i] += (w[1] - w[0]).as_secs_f64();
                        }
                    }
                    for i in 0..8 {
                        best[i] = best[i].min(t[i]);
                    }
                    ch.set(&u0);
                    let s = Instant::now();
                    ch.llr_steps(iters);
                    best_untimed = best_untimed.min(s.elapsed().as_secs_f64());
                }
                let us: Vec<f64> = best.iter().map(|v| v / f64::from(iters) * 1e6).collect();
                let l = ch.sq.as_ref().unwrap().layout();
                let level = format!("{:?}", crate::fftsq::simd_in_use());
                println!(
                    "{d:6} {:6} {:6} {level:>7} | {} | {:7.2} {:7.2}",
                    l.len,
                    l.digit_bits,
                    us.iter().map(|v| format!("{v:7.2}")).collect::<Vec<_>>().join(" "),
                    us.iter().sum::<f64>(),
                    best_untimed / f64::from(iters) * 1e6
                );
            }
            crate::fftsq::force_level(None);
        }
    }

    #[test]
    fn divk_matches_u128() {
        let mut rng = Rng(77);
        let mut ds: Vec<u64> = vec![1, 2, 3, 5, 7, (1 << 45) - 1, 1 << 63, u64::MAX, u64::MAX - 1, 0x8000_0000_0000_0001];
        ds.extend((0..200).map(|i| rng.next() >> (i % 64)).filter(|&d| d != 0));
        for d in ds {
            let dk = DivK::new(d);
            for _ in 0..50 {
                let mut a: Vec<u64> = (0..1 + rng.next() % 6).map(|_| rng.next()).collect();
                let want = Integer::from_digits(&a, rug::integer::Order::Lsf);
                let r = dk.divrem(&mut a);
                let q = Integer::from_digits(&a, rug::integer::Order::Lsf);
                assert_eq!(Integer::from(&q * d) + r, want, "d = {d}");
                assert!(r < d);
            }
        }
    }

    /// x as limbs in a buffer of `len` limbs.
    fn limbs_of(x: &Integer, len: usize) -> Vec<u64> {
        let mut v = vec![0u64; len];
        x.write_digits(&mut v, rug::integer::Order::Lsf);
        v
    }

    /// T19: `MontMod::redc` against GMP's T·2^(−m) mod N, on edge T and at least 10,000 random T < N² per sign, for
    /// K = 1, 3, 5, 40-, 63- and 64-bit K and m around multiples of 64; and `to_mont` / `from_mont`.
    #[test]
    fn mont_redc_matches_gmp() {
        let ks: [u64; 6] = [1, 3, 5, 0xB5_1234_5677, 0x7123_4567_89AB_CDEF, 0xF123_4567_89AB_CDEF];
        assert_eq!(ks.map(|k| 64 - k.leading_zeros()), [1, 2, 3, 40, 63, 64]);
        let ms = [2u32, 3, 5, 63, 64, 65, 127, 128, 129, 191, 192, 193, 1000, 3000];
        let mut rng = Rng(20261208);
        let mut random = [0usize; 2];
        for &k in &ks {
            for &m in &ms {
                let f = form(k, m);
                if f.check_proth_range().is_err() {
                    continue;
                }
                for plus_side in [false, true] {
                    let n = if plus_side { plus(&f) } else { minus(&f) };
                    let mut mm = MontMod::new(&f, plus_side).expect("K below 2^64");
                    let nl = n.significant_digits::<u64>();
                    let n2 = Integer::from(n.square_ref());
                    let rinv = (Integer::from(1u32) << m).invert(&n).unwrap();
                    let nm1 = Integer::from(&n - 1u32);
                    let mut ts = vec![Integer::new(), Integer::from(&n2 - 1u32), Integer::from(nm1.square_ref())];
                    ts.extend([n.clone(), Integer::from(1u32), Integer::from(&nm1 << m) % &n2]);
                    ts.extend([Integer::from(1u32) << m, Integer::from(&f.k << m) * &f.k % &n2]);
                    let nb = n2.significant_bits();
                    for i in 0..150u32 {
                        let b = if i % 4 == 0 { 1 + (rng.next() % u64::from(nb)) as u32 } else { nb };
                        let mut t = rng.bits(b);
                        t %= &n2;
                        ts.push(t);
                    }
                    random[usize::from(plus_side)] += 150;
                    for t in ts {
                        let want = Integer::from(&t * &rinv) % &n;
                        let mut got = limbs_of(&t, 2 * nl + 2);
                        mm.redc(&mut got);
                        assert!(got[nl..].iter().all(|&l| l == 0), "K={k} m={m} plus={plus_side}: limbs above N");
                        let got = Integer::from_digits(&got, rug::integer::Order::Lsf);
                        assert_eq!(got, want, "redc K={k} m={m} plus={plus_side} T={t}");
                    }
                    if !plus_side {
                        // Review fix (T19): sub_c against GMP (u − 2^(m+1)) mod N, including its wrap branch
                        // (u < c), on 0, 1, c − 1, c, c + 1, N − 1 and random u in [0, N).
                        let c = (Integer::from(1u32) << (m + 1)) % &n;
                        let mut us = vec![Integer::new(), Integer::from(1u32), Integer::from(&c - 1u32)];
                        us.extend([c.clone(), Integer::from(&c + 1u32), nm1.clone()]);
                        us.extend((0..50).map(|_| rng.bits(n.significant_bits()) % &n));
                        let mut wrapped = 0;
                        for u in us {
                            if u.cmp0() == Ordering::Less || u >= n {
                                continue; // c − 1 or c + 1 outside [0, N) when N is tiny
                            }
                            wrapped += u32::from(u < c);
                            let want = (Integer::from(&u - &c) % &n + &n) % &n;
                            let mut got = limbs_of(&u, nl + 2);
                            mm.sub_c(&mut got);
                            assert!(got[nl..].iter().all(|&l| l == 0), "sub_c K={k} m={m}: limbs above N");
                            let got = Integer::from_digits(&got, rug::integer::Order::Lsf);
                            assert_eq!(got, want, "sub_c K={k} m={m} u={u}");
                        }
                        assert!(wrapped >= 2, "sub_c K={k} m={m}: wrap branch not reached");
                    }
                    for _ in 0..20 {
                        let x = rng.bits(nb / 2) % &n;
                        let z = mm.to_mont(&x);
                        let zi = Integer::from_digits(&z, rug::integer::Order::Lsf);
                        assert_eq!(zi, Integer::from(&x << m) % &n, "to_mont K={k} m={m}");
                        assert_eq!(mm.from_mont(&z), x, "from_mont K={k} m={m}");
                    }
                }
            }
        }
        assert!(random[0] >= 10_000 && random[1] >= 10_000, "{random:?}");
    }

    /// T19: the Montgomery chain step by step. A 1,000-digit LLR and Proth: from_mont(z) equals Special's x after
    /// every step. K = 1 (N = 2^m ∓ 1, m on and off multiples of 64): every step against GMP.
    #[test]
    fn mont_chain_matches_special_each_step() {
        let mont = |ch: &FftChain| match &ch.red {
            ChainMod::Mont(mm) => mm.from_mont(&ch.u),
            _ => panic!("the chain does not use MontMod for K below 2^64"),
        };
        let f = form(TWINS_M3280[0], 3280);
        let mut red = SpecialMod::new(&f, true);
        let mut ch = FftChain::new(&f, true).unwrap();
        let mut u = lucas_v(&f.k, 3, red.modulus());
        ch.set(&u);
        assert_eq!(mont(&ch), u);
        for step in 0..f.m - 2 {
            llr_steps(&mut u, 1, &mut red, |u| u.square_mut());
            ch.llr_steps(1);
            assert_eq!(mont(&ch), u, "LLR step {step}");
        }
        let mut red = SpecialMod::new(&f, false);
        let mut ch = FftChain::new(&f, false).unwrap();
        let mut r = Integer::from(5u32).pow_mod(&f.k, red.modulus()).unwrap();
        ch.set(&r);
        for step in 0..f.m - 1 {
            r.square_mut();
            red.reduce(&mut r);
            ch.square();
            assert_eq!(mont(&ch), r, "Proth step {step}");
        }
        assert_eq!(ch.stats.fft_fallbacks, 0);
        // K = 1.
        for m in [64u32, 127, 128, 521, 640] {
            let f = form(1, m);
            for minus_side in [true, false] {
                let n = if minus_side { minus(&f) } else { plus(&f) };
                let mut ch = FftChain::new(&f, minus_side).unwrap();
                let mut x = Integer::from(3u32).pow_mod(&Integer::from(12345u32), &n).unwrap();
                ch.set(&x);
                for step in 0..m {
                    x.square_mut();
                    if minus_side {
                        x -= 2u32;
                        if x.cmp0() == Ordering::Less {
                            x += &n;
                        }
                        ch.llr_steps(1);
                    } else {
                        ch.square();
                    }
                    x %= &n;
                    assert_eq!(mont(&ch), x, "K=1 m={m} minus={minus_side} step {step}");
                }
            }
        }
    }

    /// T17 review fix (7 Dec 2026): faults injected into the FFT output of chosen squarings (a wrong rounding in a
    /// carried coefficient, and an error in an unused one) travel through `FftChain::square` and the limb
    /// reduction: each is caught and redone with GMP, the LLR and Proth verdicts equal Special's, and
    /// `fft_fallbacks` equals the number of faults.
    #[test]
    fn injected_faults_fall_back_in_chain() {
        let twin = form(TWINS_M3280[0], 3280);
        let other = form(TWINS_M3280[0] + 6, 3280);
        for f in [twin, other] {
            let l = llr_with(&f, Reduce::Special).unwrap();
            let p = proth_with(&f, Reduce::Special).unwrap();
            for minus_side in [true, false] {
                if (minus_side && l.x == 0) || (!minus_side && p.base == 0) {
                    continue; // decided without a test (3 or 5 divides it)
                }
                let mut ch = FftChain::new(&f, minus_side).unwrap();
                assert!(matches!(ch.red, ChainMod::Mont(_)), "T19: the faults must pass through MontMod");
                let len = ch.sq.as_ref().unwrap().layout().len;
                let steps = if minus_side { f.m - 2 } else { f.m - 1 };
                let start = if minus_side {
                    lucas_v(&f.k, l.x, ch.modulus())
                } else {
                    Integer::from(p.base).pow_mod(&f.k, ch.modulus()).unwrap()
                };
                ch.set(&start);
                let mut faults = 0;
                for step in 0..steps {
                    let fault = match step % 400 {
                        3 => Some((101, 0.6)), // carried coefficient rounds to a wrong integer
                        203 => Some((2 * len - 1, 0.3)), // unused coefficient, square still exact
                        _ => None,
                    };
                    faults += u64::from(fault.is_some());
                    ch.sq.as_mut().unwrap().set_perturb(fault);
                    ch.square();
                    if minus_side {
                        ch.sub2();
                    }
                }
                ch.sq.as_mut().unwrap().set_perturb(None);
                let prime = if minus_side {
                    ch.u.iter().all(|&v| v == 0)
                } else {
                    ch.get() == Integer::from(ch.modulus() - 1u32)
                };
                let want = if minus_side { l.prime } else { p.prime };
                assert_eq!(prime, want, "K={} minus={minus_side}", f.k);
                assert!(faults >= 16);
                assert_eq!(ch.stats.fft_fallbacks, faults, "K={} minus={minus_side}", f.k);
                assert_eq!(ch.stats.fft_squarings, u64::from(steps));
            }
        }
    }

    /// T17: with the scalar passes forced, the Fft chain gives Special's verdicts, x and a.
    #[test]
    fn chain_without_simd_matches() {
        crate::fftsq::force_scalar(true);
        assert_eq!(crate::fftsq::simd_in_use(), crate::fftsq::Simd::Scalar);
        let mut forms: Vec<Form> = TWINS_M954[..6].iter().map(|&k| form(k, 954)).collect();
        forms.extend(TWINS_M3280[..2].iter().map(|&k| form(k, 3280)));
        forms.extend(ROWS_M9924[..4].iter().map(|&(k, _, _)| form(k, 9924)));
        let mut st = ArithStats::default();
        for f in &forms {
            let (_, s) = fft_against_special(f);
            st.add(&s);
        }
        crate::fftsq::force_scalar(false);
        assert!(st.fft_squarings > 0 && st.fft_fallbacks == 0, "{st:?}");
        println!("chain_without_simd_matches: {} forms, detected level {:?}, {st:?}", forms.len(), crate::fftsq::simd_detected());
    }

    /// T17: a second test at the same layout on the same thread builds no new squarer.
    #[test]
    fn squarer_cache_reuses_per_thread() {
        std::thread::spawn(|| {
            let b0 = crate::fftsq::squarer_builds();
            let f = form(TWINS_M954[0], 954);
            assert!(llr_with(&f, Reduce::Fft).unwrap().prime);
            let b1 = crate::fftsq::squarer_builds();
            assert_eq!(b1, b0 + 1, "first test builds one squarer");
            assert!(llr_with(&f, Reduce::Fft).unwrap().prime);
            assert!(proth_with(&form(TWINS_M954[1], 954), Reduce::Fft).unwrap().prime);
            assert_eq!(crate::fftsq::squarer_builds(), b1, "same layout: no new squarer");
            assert!(llr_with(&form(TWINS_M3280[0], 3280), Reduce::Fft).unwrap().prime);
            assert_eq!(crate::fftsq::squarer_builds(), b1 + 1, "another layout: one more");
            assert!(llr_with(&f, Reduce::Fft).unwrap().prime);
            assert_eq!(crate::fftsq::squarer_builds(), b1 + 1, "both layouts kept");
        })
        .join()
        .unwrap();
    }

    /// Fft with K above 2^64 takes the `Integer` reduction path and still matches Special.
    #[test]
    fn fft_wide_k_matches_special() {
        let k = (Integer::from(1u32) << 70u32) + 0x1234_5677u32; // odd, 71 bits
        let mut n = 0;
        for m in [200u32, 400] {
            for j in 0..40u32 {
                let f = Form { k: Integer::from(&k + 2 * j), m };
                if minus(&f).is_divisible_u(3) || minus(&f).is_divisible_u(5) {
                    continue;
                }
                assert_eq!(llr_with(&f, Reduce::Fft).unwrap(), llr_with(&f, Reduce::Special).unwrap(), "K={} m={m}", f.k);
                assert_eq!(proth_with(&f, Reduce::Fft).unwrap(), proth_with(&f, Reduce::Special).unwrap(), "K={} m={m}", f.k);
                n += 1;
            }
        }
        assert!(n > 20);
    }

    /// Timing of one test of each kind with each reduction (release):
    /// cargo test -p kt-core --release -- --ignored timing --nocapture
    #[test]
    #[ignore]
    fn timing_gmp() {
        // K = 2^40 − 1 is divisible by 3; with m even neither K·2^m ± 1 is, so both tests run in full.
        let k = (Integer::from(1u32) << 40u32) - 1u32;
        println!("digits      m   LLR generic  LLR special  Proth generic  Proth special   (seconds)");
        for d in [300u64, 1000, 2000, 3000, 5000, 10000] {
            let m = crate::family::record_sizing(d, 40);
            let f = Form { k: k.clone(), m };
            assert_eq!(f.digits(), d);
            let mut t = [0.0f64; 4];
            let mut out = Vec::new();
            for (i, red) in BOTH.iter().rev().enumerate() {
                let s = Instant::now();
                let l = llr_with(&f, *red).unwrap();
                t[i] = s.elapsed().as_secs_f64();
                let s = Instant::now();
                let p = proth_with(&f, *red).unwrap();
                t[2 + i] = s.elapsed().as_secs_f64();
                assert!(l.x >= 3 && p.base >= 3);
                out.push((l, p));
            }
            assert_eq!(out[0], out[1], "verdicts differ at {d} digits");
            println!("{d:6} {m:6} {:12.4} {:12.4} {:14.4} {:14.4}", t[0], t[1], t[2], t[3]);
        }
    }
}
