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
use crate::fftsq::FftSquarer;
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
    /// Squaring with our own floating-point FFT ([`FftSquarer`]), then [`SpecialMod`]. A square whose error is
    /// above [`FFT_MAX_ERROR`] is thrown away and redone with GMP (a fallback).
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

/// The same chain with [`SpecialMod`] (the start value V_K(x, 1), O(log K) steps, keeps GMP `%`).
fn llr_chain_special(form: &Form, x: u32) -> bool {
    let mut red = SpecialMod::new(form, true);
    let mut u = lucas_v(&form.k, x, red.modulus());
    for _ in 0..form.m - 2 {
        u.square_mut();
        u -= 2u32;
        if u.cmp0() == Ordering::Less {
            u += red.modulus(); // only when u was 0 or 1; then u is in [0, P)
        }
        red.reduce(&mut u);
    }
    u.cmp0() == Ordering::Equal
}

/// The FFT threshold in force: [`FFT_MAX_ERROR`], or the test-only override of the calling thread.
fn fft_threshold() -> f64 {
    #[cfg(test)]
    {
        FFT_THRESHOLD.with(|t| t.get())
    }
    #[cfg(not(test))]
    {
        FFT_MAX_ERROR
    }
}

/// Squaring of residues mod N with [`FftSquarer`], falling back to GMP, followed by the special reduction. One per
/// test (each test builds its own, so threads share nothing).
struct FftChain {
    red: SpecialMod,
    sq: FftSquarer,
    out: Integer,
    threshold: f64,
    stats: ArithStats,
}

impl FftChain {
    /// Error if N is above the FFT layout table.
    fn new(form: &Form, minus: bool) -> Result<FftChain> {
        let red = SpecialMod::new(form, minus);
        let sq = FftSquarer::new(red.modulus().significant_bits() as u64)?;
        let cap = (2 * red.modulus().significant_bits() + 64) as usize;
        let out = Integer::with_capacity(cap);
        Ok(FftChain { red, sq, out, threshold: fft_threshold(), stats: ArithStats::default() })
    }

    /// u ← u² (not reduced). Requires 0 <= u < N, so u < 2^bits(N) as `FftSquarer` needs.
    fn square(&mut self, u: &mut Integer) {
        let e = self.sq.square(u, &mut self.out);
        self.stats.fft_squarings += 1;
        if e > self.threshold {
            // Error too large (or the output-size guard or carry check fired): discard and redo with GMP.
            self.stats.fft_fallbacks += 1;
            u.square_mut();
        } else {
            self.stats.max_error = self.stats.max_error.max(e);
            std::mem::swap(u, &mut self.out);
        }
    }
}

/// The Proth power with FFT squaring: r = a^K mod Q (GMP `pow_mod`), then m − 1 FFT squarings, each reduced by
/// [`SpecialMod`].
fn proth_power_fft(form: &Form, a: u32, stats: &mut ArithStats) -> Result<bool> {
    let mut ch = FftChain::new(form, false)?;
    let mut r = Integer::from(a).pow_mod(&form.k, ch.red.modulus()).expect("positive exponent");
    for _ in 0..form.m - 1 {
        ch.square(&mut r);
        ch.red.reduce(&mut r);
    }
    stats.add(&ch.stats);
    Ok(r == Integer::from(ch.red.modulus() - 1u32))
}

/// The LLR chain with FFT squaring (the start value V_K(x, 1) stays on GMP).
fn llr_chain_fft(form: &Form, x: u32, stats: &mut ArithStats) -> Result<bool> {
    let mut ch = FftChain::new(form, true)?;
    let mut u = lucas_v(&form.k, x, ch.red.modulus());
    for _ in 0..form.m - 2 {
        ch.square(&mut u);
        u -= 2u32;
        if u.cmp0() == Ordering::Less {
            u += ch.red.modulus(); // only when u was 0 or 1; then u is in [0, P)
        }
        ch.red.reduce(&mut u);
    }
    stats.add(&ch.stats);
    Ok(u.cmp0() == Ordering::Equal)
}

/// Iterations of u ← u² − 2 mod P timed per method by [`resolve_auto`], in each of 3 rounds.
const AUTO_ITERS: u32 = 256;

/// Special or Fft, whichever should test `form` faster; Special when Fft cannot be built for this size.
///
/// Rather than a whole LLR (minutes at the largest sizes), each method runs `min(AUTO_ITERS, m − 2)` LLR
/// squaring-and-reduce steps from the start value, in 3 alternating rounds, and its fastest round gives a time
/// per step s. The Fft estimate also pays for building its squarer (planning the transform), which every test does
/// once: Fft is chosen when build + m·s_fft < m·s_special. The start value, Jacobi searches and Proth's a^K are
/// the same for both methods and are left out.
pub fn resolve_auto(form: &Form) -> Reduce {
    use std::time::Instant;
    if form.check_proth_range().is_err() || form.m < 3 {
        return Reduce::Special;
    }
    let t = Instant::now();
    let Ok(mut ch) = FftChain::new(form, true) else {
        return Reduce::Special;
    };
    let build = t.elapsed().as_secs_f64();
    let mut red = SpecialMod::new(form, true);
    let u0 = lucas_v(&form.k, 3, red.modulus());
    let iters = AUTO_ITERS.min(form.m - 2);
    let (mut best_s, mut best_f) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..3 {
        let mut u = u0.clone();
        let t = Instant::now();
        for _ in 0..iters {
            u.square_mut();
            u -= 2u32;
            if u.cmp0() == Ordering::Less {
                u += red.modulus();
            }
            red.reduce(&mut u);
        }
        best_s = best_s.min(t.elapsed().as_secs_f64());
        let mut u = u0.clone();
        let t = Instant::now();
        for _ in 0..iters {
            ch.square(&mut u);
            u -= 2u32;
            if u.cmp0() == Ordering::Less {
                u += ch.red.modulus();
            }
            ch.red.reduce(&mut u);
        }
        best_f = best_f.min(t.elapsed().as_secs_f64());
    }
    let steps = f64::from(form.m) / f64::from(iters);
    if build + best_f * steps < best_s * steps {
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
