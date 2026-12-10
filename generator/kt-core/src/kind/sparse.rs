//! The kinds of the *sparse family* (see the notes of [`crate::kind`]): numbers N = K·2^h + 1 whose K is about as
//! large as 2^h and is two or three signed powers of 2, so that N − 1 has the factored part 2^h above √N and Proth's
//! theorem proves a prime with one exponentiation.
//!
//! * `roof`: **N = 2^(2m) − k·2^m + 1**, m >= 2, k a multiple of 3 with 3 <= k < 2^m (and k < 2^62). The candidate
//!   is k at a fixed level m. N − 1 = 2^m·(2^m − k): a Proth number with K = 2^m − k < 2^m, so N < 2^(2m).
//!   *Why 3 | k:* then N ≡ 1 + 1 = 2 (mod 3) (2^(2m) ≡ 1), and N ≡ 1 (mod 4), so the Jacobi symbol (3/N) = (N/3) =
//!   (2/3) = −1 for every candidate: 3 never divides N, and base 3 serves every prime.
//! * `gm-norm`: the **Gaussian Mersenne norm** N = Norm((1 + i)^p − 1) = **2^p − s·2^((p+1)/2) + 1** for an odd
//!   prime p, with s = +1 when p ≡ ±1 (mod 8) and s = −1 when p ≡ ±3 (mod 8) (Re (1 + i)^p = s·2^((p−1)/2)). The
//!   candidate is p; with m = (p − 1)/2, N − 1 = 2^(m+1)·(2^m − s): a Proth number with K = 2^m − s < 2^(m+1).
//!   *Necessary conditions:* p prime, since for d | p, (1 + i)^d − 1 divides (1 + i)^p − 1 and its norm is above 1
//!   for d > 1; and of the two signs only this one: the other, 2^p + s·2^((p+1)/2) + 1, is divisible by 5, because
//!   the two multiply to 4^p + 1 (Aurifeuille) and 4^p + 1 ≡ 4 + 1 ≡ 0 (mod 5) for odd p, while this one is not
//!   (checked below for p < 400). p = 2 (the norm 5) is outside the formula and the kind.
//!
//! **Factor laws** (checked against trial division in the tests):
//!
//! * roof: for a prime q >= 5, q | N exactly when k ≡ 2^m + 2^(−m) (mod q) (multiply N ≡ 0 by 2^(−m)): one class
//!   of k per prime, as for K·2^m ± 1; q = 2 and q = 3 never divide N.
//! * gm-norm: a prime q | N divides 4^p + 1, so 2^(2p) ≡ −1 and 2 has order 4 or 4p mod q; order 4 means q = 5,
//!   which does not divide N; so **q ≡ 1 (mod 4p)**. The sieve trial-divides by q = 4jp + 1 only.
//!
//! **Proof** (Proth's theorem, the case of Pocklington's with F = 2^e, e = v₂(N − 1)): if F² > N and some a has
//! a^((N−1)/2) ≡ −1 (mod N), then for every prime r | N the order of a mod r divides N − 1 but not (N − 1)/2, so it
//! holds 2^e, and r ≡ 1 (mod 2^e): r > F > √N, and N is prime. The bound is met with room: roof F >= 2^m and
//! N < 2^(2m); gm-norm F = 2^(m+1) and N < 2^(2m+1) + 2^(m+1) + 1 < 2^(2m+2). So F² > N always and the
//! Brillhart–Lehmer–Selfridge refinement for F² <= N is never needed (the re-check asserts F² > N exactly).
//! Conversely, for a prime N and a with Jacobi (a/N) = −1, Euler's criterion gives a^((N−1)/2) ≡ −1: so with such an
//! a the test decides, and "not −1" is a proof of compositeness. The roof takes a = 3 (above); gm-norm the least
//! a >= 3 with (a/N) = −1.
//!
//! **Heuristic** (`kt estimate`, the depth rule's tests per find; [`SparseKind::prime_chance`]): a survivor of a sieve
//! to B is taken to be prime with chance (c/ln N)·∏_(q<B, q not excluded) (1 − 1/q)^(−1):
//!
//! * roof: N is odd and never divisible by 3, so before a sieve the chance is 3/ln N, and each prime q >= 5 below B
//!   removes its one class of k: chance (3/ln N)·∏_(5<=q<B) (1 − 1/q)^(−1) ≈ e^γ ln B / ln N.
//! * gm-norm: Wagstaff's heuristic for Mersenne numbers (S. S. Wagstaff, Math. Comp. 40 (1983)), with 4p in place of
//!   2p: the allowed q ≡ 1 (mod 4p) each divide with chance about 2p/q·½ (2 has order 4p for about 4p/q of them, and
//!   one of the two signs takes q), which over a range sums to Σ 1/q, as for numbers at random; so N is as likely
//!   prime as a number with no factor below 4p: chance ∏_(q<y) (1 − 1/q)^(−1) / ln N, y = max(B, 4p + 1),
//!   ≈ e^γ ln(4p) / (p ln 2) before a sieve (e^γ ≈ 1.78 primes per doubling of p). Checked against the 23 primes
//!   with p < 3000 (22.9 expected); a weak check, as so few primes allow.

use crate::family::Result;
use crate::kind::base::{digits_of, is_prime_u64};
use crate::modp::powmod;
use rug::Integer;

/// k of a roof candidate stays below this (63-bit arithmetic of the sieve).
pub const ROOF_K_LIMIT: u64 = 1 << 62;
/// The largest level m of the roof (N has 2m bits).
pub const ROOF_M_MAX: u32 = 1 << 30;
/// p of a Gaussian Mersenne norm stays below this.
pub const P_MAX: u64 = 1 << 31;

/// Which form a kind of the sparse family searches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SparseForm {
    /// 2^(2m) − k·2^m + 1.
    Roof,
    /// 2^p − s·2^((p+1)/2) + 1.
    GmNorm,
}

/// A kind of the sparse family; see the module notes. Every kind here has one member.
#[derive(Debug)]
pub struct SparseKind {
    name: &'static str,
    plain_name: &'static str,
    description: &'static str,
    plain_line: &'static str,
    form: SparseForm,
}

pub static ROOF: SparseKind = SparseKind {
    name: "roof",
    plain_name: "Roof primes",
    description: "roof primes 2^(2m)-k*2^m+1 (k a multiple of 3 below 2^m)",
    plain_line: "One prime of the form 2^(2m) − k·2^m + 1, with k a multiple of 3.",
    form: SparseForm::Roof,
};

pub static GM_NORM: SparseKind = SparseKind {
    name: "gm-norm",
    plain_name: "Gaussian Mersenne norms",
    description: "Gaussian Mersenne norms 2^p+/-2^((p+1)/2)+1 (p prime), the norm of (1+i)^p-1",
    plain_line: "One prime of the form 2^p ± 2^((p+1)/2) + 1, the norm of (1 + i)^p − 1, p prime.",
    form: SparseForm::GmNorm,
};

/// Every kind of the sparse family, in the order `kt kinds` lists them (after the kinds of a base b).
pub static SPARSE_KINDS: &[&SparseKind] = &[&ROOF, &GM_NORM];

/// The sparse kind of this name.
pub fn sparse_by_name(name: &str) -> Option<&'static SparseKind> {
    SPARSE_KINDS.iter().copied().find(|k| k.name == name)
}

/// The sign s of the Gaussian Mersenne norm 2^p − s·2^((p+1)/2) + 1 for odd p: +1 when p ≡ ±1 (mod 8), else −1.
pub fn gm_sign(p: u64) -> i32 {
    if matches!(p % 8, 1 | 7) {
        1
    } else {
        -1
    }
}

impl SparseKind {
    pub fn name(&self) -> &'static str {
        self.name
    }
    pub fn plain_name(&self) -> &'static str {
        self.plain_name
    }
    pub fn description(&self) -> &'static str {
        self.description
    }
    pub fn plain_line(&self) -> &'static str {
        self.plain_line
    }
    pub fn form(&self) -> SparseForm {
        self.form
    }
    /// What a find is called: a prime.
    pub fn words(&self) -> (&'static str, &'static str) {
        ("prime", "primes")
    }

    /// The member as `kt kinds` and the help write it.
    pub fn label(&self) -> &'static str {
        match self.form {
            SparseForm::Roof => "2^(2m)-k*2^m+1",
            SparseForm::GmNorm => "2^p+/-2^((p+1)/2)+1",
        }
    }

    /// The member in plain text for people.
    pub fn equation(&self) -> &'static str {
        match self.form {
            SparseForm::Roof => "2^(2m) − k·2^m + 1",
            SparseForm::GmNorm => "2^p ± 2^((p+1)/2) + 1",
        }
    }

    /// The member's label with the sign of this p filled in, as the certificate writes it.
    pub fn member_label(&self, c: u64) -> &'static str {
        match self.form {
            SparseForm::Roof => "2^(2m)-k*2^m+1",
            SparseForm::GmNorm if gm_sign(c) > 0 => "2^p-2^((p+1)/2)+1",
            SparseForm::GmNorm => "2^p+2^((p+1)/2)+1",
        }
    }

    /// The candidate's parameter in words: "k" or "p".
    pub fn param(&self) -> &'static str {
        match self.form {
            SparseForm::Roof => "k",
            SparseForm::GmNorm => "p",
        }
    }

    /// The number with level and candidate filled in, in the syntax of PFGW: "2^200-9*2^100+1", "2^113-2^57+1".
    pub fn text(&self, level: u32, c: u64) -> String {
        match self.form {
            SparseForm::Roof => format!("2^{}-{c}*2^{level}+1", 2 * u64::from(level)),
            SparseForm::GmNorm => format!("2^{c}{}2^{}+1", if gm_sign(c) > 0 { '-' } else { '+' }, c.div_ceil(2)),
        }
    }

    /// The proof in words.
    pub fn proof_name(&self) -> &'static str {
        "Proth's test"
    }

    /// The factor law in words.
    pub fn factor_law(&self, c: u64) -> String {
        match self.form {
            SparseForm::Roof => "a prime q >= 5 divides it exactly when k = 2^m + 2^(-m) mod q; 2 and 3 never".into(),
            SparseForm::GmNorm => format!("every prime factor is 1 mod 4p = {}", 4 * c),
        }
    }

    /// The distance between two candidates of a window: 3 for the roof (k a multiple of 3), 2 for gm-norm (odd p;
    /// the sieve removes the p that are not prime).
    pub fn step(&self) -> u64 {
        match self.form {
            SparseForm::Roof => 3,
            SparseForm::GmNorm => 2,
        }
    }

    /// The necessary conditions of a candidate (see the module notes); `level` is m for the roof and unused (0) for
    /// gm-norm.
    pub fn check(&self, level: u32, c: u64) -> Result<()> {
        match self.form {
            SparseForm::Roof => {
                let m = level;
                if !(2..=ROOF_M_MAX).contains(&m) {
                    return Err(format!("kind roof: m must be 2 to 2^30, got {m}"));
                }
                if c < 3 || !c.is_multiple_of(3) || c >= ROOF_K_LIMIT || (m < 64 && c >= 1u64 << m) {
                    return Err(format!("kind roof: k must be a multiple of 3 with 3 <= k < 2^m and k < 2^62, got k = {c} at m = {m}"));
                }
                Ok(())
            }
            SparseForm::GmNorm => {
                if !(3..P_MAX).contains(&c) || !is_prime_u64(c) {
                    return Err(format!("kind gm-norm: p must be an odd prime below 2^31, got {c}"));
                }
                Ok(())
            }
        }
    }

    /// The number of a candidate (no check of its conditions).
    pub fn value(&self, level: u32, c: u64) -> Integer {
        match self.form {
            SparseForm::Roof => {
                let m = level;
                (Integer::from(1) << (2 * m)) - (Integer::from(c) << m) + 1u32
            }
            SparseForm::GmNorm => {
                let h = c.div_ceil(2) as u32;
                let top = Integer::from(1) << c as u32;
                let mid = Integer::from(1) << h;
                if gm_sign(c) > 0 {
                    top - mid + 1u32
                } else {
                    top + mid + 1u32
                }
            }
        }
    }

    /// (t, c₀, s) with (N − 1)/2 = 2^s·(2^t + c₀): roof (m, −k, m − 1); gm-norm (m, −s, m), m = (p − 1)/2. So
    /// a^((N−1)/2) is t squarings from a, one multiplication by a^c₀, and s squarings.
    pub fn shape(&self, level: u32, c: u64) -> (u32, i64, u32) {
        match self.form {
            SparseForm::Roof => (level, -(c as i64), level - 1),
            SparseForm::GmNorm => {
                let m = ((c - 1) / 2) as u32;
                (m, -i64::from(gm_sign(c)), m)
            }
        }
    }

    /// The exponent e of F = 2^e = the power of 2 in N − 1.
    pub fn f_exponent(&self, level: u32, c: u64) -> u32 {
        match self.form {
            SparseForm::Roof => level + c.trailing_zeros().min(level),
            SparseForm::GmNorm => (c.div_ceil(2)) as u32,
        }
    }

    /// The roof's class of k mod the prime q (q | N exactly when k ≡ it): 2^m + 2^(−m) mod q; None for q = 2 and 3,
    /// which never divide N, and for gm-norm, whose sieve is by trial division.
    pub fn root(&self, q: u64, level: u32) -> Option<u64> {
        if self.form != SparseForm::Roof || q < 5 {
            return None;
        }
        let e = u64::from(level) % (q - 1);
        let up = powmod(2, e, q);
        let down = powmod(2, (q - 1 - e) % (q - 1), q);
        Some((up + down) % q)
    }

    /// Whether the prime q may divide the number of candidate c (the factor law): roof every q >= 5; gm-norm
    /// q ≡ 1 (mod 4p).
    pub fn admits(&self, q: u64, c: u64) -> bool {
        match self.form {
            SparseForm::Roof => q >= 5,
            SparseForm::GmNorm => q > 1 && (q - 1).is_multiple_of(4 * c),
        }
    }

    /// ln N of a candidate, in floating point.
    pub fn ln_value(&self, level: u32, c: u64) -> f64 {
        let ln2 = std::f64::consts::LN_2;
        match self.form {
            SparseForm::Roof => {
                let m = f64::from(level);
                // N = 2^(2m)·(1 − k·2^(−m) + 2^(−2m)).
                2.0 * m * ln2 + (-(c as f64) * (-m * ln2).exp() + (-2.0 * m * ln2).exp()).ln_1p()
            }
            SparseForm::GmNorm => c as f64 * ln2,
        }
    }

    /// Decimal digits of a candidate's number, exactly: from the logarithm where it is far from a whole number, else
    /// from the number itself.
    pub fn digits(&self, level: u32, c: u64) -> u64 {
        let bits = match self.form {
            SparseForm::Roof => 2 * u64::from(level),
            SparseForm::GmNorm => c,
        };
        if bits > 200 {
            let t = self.ln_value(level, c) / std::f64::consts::LN_10;
            if (t - t.round()).abs() > 1e-6 {
                return t.floor() as u64 + 1;
            }
        }
        digits_of(&self.value(level, c))
    }

    /// The chance that a candidate that survived a sieve to `depth` (every prime below it applied; 3 for none) is
    /// prime, by the heuristic of the module notes.
    pub fn prime_chance(&self, level: u32, c: u64, depth: u64) -> f64 {
        let ln_n = self.ln_value(level, c);
        match self.form {
            // (3/ln N)·∏_(5<=q<B) (1 − 1/q)^(−1), and ∏_(q<5) (1 − 1/q)^(−1) = 3.
            SparseForm::Roof if depth <= 5 => 3.0 / ln_n,
            SparseForm::Roof => inverse_product(depth) / ln_n,
            SparseForm::GmNorm => inverse_product(depth.max(4 * c + 1)) / ln_n,
        }
    }

    /// Expected tests per find of candidates like this one after a sieve to `depth`.
    pub fn tests_per_find(&self, level: u32, c: u64, depth: u64) -> f64 {
        1.0 / self.prime_chance(level, c, depth)
    }
}

/// ∏_(q<B) (1 − 1/q)^(−1) over every prime q below B: exactly for B up to 2^26 (worked out once per B in a process),
/// else e^γ ln B (Mertens's theorem).
pub fn inverse_product(b: u64) -> f64 {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    if b <= 2 {
        return 1.0;
    }
    if b > 1 << 26 {
        return crate::search::EULER_GAMMA.exp() * (b as f64).ln();
    }
    static CACHE: OnceLock<Mutex<HashMap<u64, f64>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(&v) = cache.lock().unwrap().get(&b) {
        return v;
    }
    let v = 2.0 * crate::primes_in(3, b).iter().map(|&q| -(-1.0 / q as f64).ln_1p()).sum::<f64>().exp();
    cache.lock().unwrap().insert(b, v);
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kind::base::is_prime_u64;
    use rug::integer::IsPrime;
    use rug::ops::Pow;

    /// (1 + i)^p − 1 in the Gaussian integers, by p multiplications, and its norm a² + b².
    fn gaussian_norm(p: u32) -> Integer {
        let (mut a, mut b) = (Integer::from(1), Integer::from(0));
        for _ in 0..p {
            let na = Integer::from(&a - &b);
            b += &a;
            a = na;
        }
        a -= 1u32;
        Integer::from(a.square_ref()) + Integer::from(b.square_ref())
    }

    /// The Gaussian Mersenne norm is the norm of (1 + i)^p − 1 with the sign rule of [`gm_sign`]; the other sign is
    /// divisible by 5, and the two multiply to 4^p + 1; a composite odd p gives a composite norm.
    #[test]
    fn gm_norm_definition() {
        for p in (3..400u64).step_by(2) {
            let v = GM_NORM.value(0, p);
            assert_eq!(v, gaussian_norm(p as u32), "p = {p}");
            let h = p.div_ceil(2);
            let other = (Integer::from(1) << p as u32) + Integer::from(gm_sign(p)) * (Integer::from(1) << h as u32) + 1u32;
            assert!(other.is_divisible_u(5), "p = {p}");
            assert_eq!(Integer::from(&v * &other), (Integer::from(1) << (2 * p) as u32) + 1u32);
            if !is_prime_u64(p) {
                assert_eq!(v.is_probably_prime(30), IsPrime::No, "p = {p}");
                assert!(GM_NORM.check(0, p).is_err());
            }
        }
        assert_eq!(GM_NORM.value(0, 3), 13);
        assert_eq!(GM_NORM.value(0, 7), 113);
        assert!(GM_NORM.check(0, 1).is_err() && GM_NORM.check(0, 2).is_err() && GM_NORM.check(0, 113).is_ok());
    }

    /// The exponents p < 1500 whose norm is prime, found here with GMP, against the published start of the list
    /// (p = 2, whose norm is 5, is outside the formula and the kind).
    #[test]
    fn gm_norm_primes_below_1500() {
        let got: Vec<u64> = (3..1500u64)
            .filter(|&p| is_prime_u64(p) && GM_NORM.value(0, p).is_probably_prime(30) != IsPrime::No)
            .collect();
        assert_eq!(
            got,
            [3, 5, 7, 11, 19, 29, 47, 73, 79, 113, 151, 157, 163, 167, 239, 241, 283, 353, 367, 379, 457, 997, 1367]
        );
    }

    /// The roof's value, its conditions and the shape (N − 1)/2 = 2^s·(2^t + c₀) of both kinds.
    #[test]
    fn values_conditions_and_shape() {
        assert_eq!(ROOF.value(2, 3), 5);
        assert_eq!(ROOF.value(10, 9), Integer::from(1u64 << 20) - 9 * 1024 + 1u32);
        assert!(ROOF.check(10, 9).is_ok());
        for (m, k) in [(1u32, 3u64), (10, 10), (10, 0), (10, 1027), (10, 1026), (2, 6)] {
            assert!(ROOF.check(m, k).is_err(), "m = {m}, k = {k}");
        }
        for (kind, level, c) in [(&ROOF, 10u32, 9u64), (&ROOF, 12, 12), (&ROOF, 3, 6), (&GM_NORM, 0, 113), (&GM_NORM, 0, 3), (&GM_NORM, 0, 5)] {
            let (t, c0, s) = kind.shape(level, c);
            let half = (kind.value(level, c) - 1u32) >> 1;
            let want = (Integer::from(1) << t) + c0;
            assert!(want > 0);
            assert_eq!(half, want << s, "{} {level} {c}", kind.name());
        }
    }

    /// The roof: N ≡ 2 (mod 3) and Jacobi (3/N) = −1 for every k of the kind, and Proth's test to base 3 decides
    /// primality exactly (against GMP) for every k of the kind below 3000 at m = 2 to 30.
    #[test]
    fn roof_base_three_decides() {
        let mut primes = 0;
        for m in 2..=30u32 {
            for k in (3..3000u64.min(1 << m)).step_by(3) {
                let v = ROOF.value(m, k);
                assert!(v.mod_u(3) == 2 && Integer::from(3).jacobi(&v) == -1, "m = {m}, k = {k}");
                let e = Integer::from(&v - 1u32) >> 1;
                let proth = Integer::from(3).pow_mod(&e, &v).unwrap() == Integer::from(&v - 1u32);
                assert_eq!(proth, v.is_probably_prime(30) != IsPrime::No, "m = {m}, k = {k}");
                primes += u32::from(proth);
            }
        }
        assert!(primes > 1000, "{primes}");
    }

    /// The factor laws against trial division: a prime q >= 5 divides the roof exactly when k ≡ root (mod q) (3 never
    /// does), and every prime factor q below 10^6 of a Gaussian Mersenne norm with p < 700 is 1 mod 4p.
    #[test]
    fn factor_laws() {
        let qs = crate::primes_in(3, 2000);
        for m in [5u32, 12, 31, 40, 63, 64, 100] {
            for k in (3..1500u64).step_by(3) {
                let v = ROOF.value(m, k);
                for &q in &qs {
                    let divides = v.is_divisible_u(q as u32);
                    match ROOF.root(q, m) {
                        Some(r) => assert_eq!(divides, k % q == r, "m = {m}, k = {k}, q = {q}"),
                        None => assert!(q == 3 && !divides),
                    }
                }
            }
        }
        let qs = crate::primes_in(3, 1_000_000);
        let mut seen = 0;
        for p in (3..700u64).filter(|&p| is_prime_u64(p)) {
            let v = GM_NORM.value(0, p);
            for &q in &qs {
                if v.is_divisible_u(q as u32) && v != q {
                    assert!(GM_NORM.admits(q, p), "p = {p}: factor {q}");
                    seen += 1;
                }
            }
        }
        assert!(seen > 50, "{seen} factors is too few a sample");
        assert!(GM_NORM.admits(4 * 113 + 1, 113) && !GM_NORM.admits(4 * 113 + 3, 113));
    }

    /// Digits exactly against the decimal text.
    #[test]
    fn digits_exact() {
        for (kind, level, c) in [(&ROOF, 2u32, 3u64), (&ROOF, 100, 9), (&ROOF, 100, 3 << 60), (&ROOF, 1000, 999), (&GM_NORM, 0, 3), (&GM_NORM, 0, 1367)] {
            assert_eq!(kind.digits(level, c), kind.value(level, c).to_string().len() as u64, "{} {level} {c}", kind.name());
        }
        // 2^(2m) just above a power of 10: 2^10 = 1024 (m = 5): k = 3 gives 1024 − 96 + 1 = 929, three digits.
        assert_eq!(ROOF.digits(5, 3), 3);
        let _ = Integer::from(10).pow(3u32);
    }

    /// The heuristic against a direct count for the roof: every k of the kind in [3, 3 + 3·60000) at m = 64 and
    /// m = 100 (numbers of 39 and 61 digits), sieved here by trial division to B = 2^10, survivors tested with GMP.
    /// The primes are compared with the sum over the survivors of the chance and with the sum over all k of the
    /// chance before the sieve, within four standard deviations plus 5 %.
    #[test]
    fn roof_heuristic_against_a_direct_count() {
        use rayon::prelude::*;
        let depth = 1u64 << 10;
        let qs = crate::primes_in(3, depth);
        for m in [64u32, 100] {
            let rows: Vec<(bool, bool, u64)> = (1..=60_000u64)
                .into_par_iter()
                .map(|j| {
                    let k = 3 * j;
                    let v = ROOF.value(m, k);
                    let survivor = qs.iter().all(|&q| !v.is_divisible_u(q as u32));
                    (survivor, v.is_probably_prime(25) != IsPrime::No, k)
                })
                .collect();
            let primes = rows.iter().filter(|r| r.1).count() as f64;
            assert!(rows.iter().all(|r| !r.1 || r.0), "the sieve removed a prime");
            let sieved: f64 = rows.iter().filter(|r| r.0).map(|r| ROOF.prime_chance(m, r.2, depth)).sum();
            let all: f64 = rows.iter().map(|r| ROOF.prime_chance(m, r.2, 3)).sum();
            for (what, want) in [("sieved", sieved), ("all k", all)] {
                let tol = 4.0 * want.sqrt() + 0.05 * want;
                assert!((primes - want).abs() < tol, "m = {m} ({what}): {primes} primes, {want:.1} expected");
            }
            assert!(primes >= 1000.0, "{primes}");
        }
    }

    /// The heuristic for the Gaussian Mersenne norms (Wagstaff's for Mersenne numbers, with 4p in place of 2p)
    /// against the count of primes with p < 3000 (23), before any sieve and after a sieve to 2^16; a weak check, as
    /// so few primes allow.
    #[test]
    fn gm_norm_heuristic_against_the_count() {
        let ps: Vec<u64> = (3..3000u64).filter(|&p| is_prime_u64(p)).collect();
        let found = 23.0;
        let all: f64 = ps.iter().map(|&p| GM_NORM.prime_chance(0, p, 3)).sum();
        assert!((found - all).abs() < 4.0 * all.sqrt(), "{all:.1} expected before a sieve");
        let depth = 1u64 << 16;
        let sieved: f64 = ps
            .iter()
            .filter(|&&p| {
                let v = GM_NORM.value(0, p);
                (1..).map(|j| 4 * j * p + 1).take_while(|&q| q < depth).all(|q| !v.is_divisible_u(q as u32) || v == q)
            })
            .map(|&p| GM_NORM.prime_chance(0, p, depth))
            .sum();
        assert!((found - sieved).abs() < 4.0 * sieved.sqrt(), "{sieved:.1} expected after a sieve");
        // After a sieve the chance is that of the other single kinds, e^γ ln B / ln N, once B passes 4p.
        let c = GM_NORM.prime_chance(0, 1009, 1 << 40);
        let want = crate::search::EULER_GAMMA.exp() * (2f64.powi(40)).ln() / (1009.0 * std::f64::consts::LN_2);
        assert!((c / want - 1.0).abs() < 0.01, "{c} {want}");
    }
}
