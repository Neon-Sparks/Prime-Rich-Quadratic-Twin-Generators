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
use rug::Integer;
use std::cmp::Ordering;
use std::time::{SystemTime, UNIX_EPOCH};

/// Upper bound on the Proth base and the LLR x searched for. For a prime, about half (Proth) or a quarter
/// (LLR) of small integers qualify, so the smallest one is tiny; reaching the bound returns an error.
const SEARCH_LIMIT: u32 = 1_000_000;

/// Outcome of the Proth test on K·2^m + 1. `base` is the a used (0 when the number was found composite
/// without a test: divisible by 3 or a perfect square).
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

/// a^((Q−1)/2) ≡ −1 (mod Q). Q odd, so (Q−1)/2 = Q >> 1.
fn proth_power(q: &Integer, a: u32) -> bool {
    let e = Integer::from(q >> 1u32);
    let r = Integer::from(a).pow_mod(&e, q).expect("positive exponent");
    r == Integer::from(q - 1u32)
}

/// Proth test of Q = K·2^m + 1. Error if K is not odd, positive and below 2^m.
pub fn proth(form: &Form) -> Result<ProthResult> {
    form.check_proth_range()?;
    let q = plus_of(form);
    if has_3_or_5(&q) {
        return Ok(ProthResult { prime: false, base: 0 });
    }
    if q.is_perfect_square() {
        return Ok(ProthResult { prime: false, base: 0 });
    }
    let a = (3..SEARCH_LIMIT)
        .find(|&a| proth_base_ok(a, &q))
        .ok_or_else(|| format!("no Proth base below {SEARCH_LIMIT} for K={} m={}", form.k, form.m))?;
    Ok(ProthResult { prime: proth_power(&q, a), base: a })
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

/// The LLR squaring chain: u₀ = V_K(x, 1), m − 2 steps of u ← u² − 2 mod P, prime iff the end is 0.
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

/// LLR test (Rödseth start value) of P = K·2^m − 1. Error if K is not odd, positive and below 2^m, or m < 2.
pub fn llr(form: &Form) -> Result<LlrResult> {
    form.check_proth_range()?;
    if form.m < 2 {
        return Err(format!("LLR needs m >= 2 (m = {})", form.m));
    }
    let p = minus_of(form);
    if has_3_or_5(&p) {
        return Ok(LlrResult { prime: false, x: 0 });
    }
    let x = (3..SEARCH_LIMIT)
        .find(|&x| llr_x_ok(x, &p))
        .ok_or_else(|| format!("no LLR start value below {SEARCH_LIMIT} for K={} m={}", form.k, form.m))?;
    Ok(LlrResult { prime: llr_chain(&form.k, form.m, &p, x), x })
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
/// conditions on a and x, and both tests run again. False on any mismatch.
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

    fn check_proth(f: &Form) {
        let q = plus(f);
        let r = proth(f).unwrap();
        assert_eq!(r.prime, bpsw(&q), "proth K={} m={}", f.k, f.m);
        if r.prime {
            assert!(base_ok(r.base, &q));
        }
    }
    fn check_llr(f: &Form) {
        let p = minus(f);
        let r = llr(f).unwrap();
        assert_eq!(r.prime, bpsw(&p), "llr K={} m={}", f.k, f.m);
        if r.prime {
            assert!(x_ok(r.x, &p));
        }
    }

    #[test]
    fn proth_matches_bpsw() {
        for m in [12u32, 14, 16] {
            for k in odd_ks(1 << 12) {
                check_proth(&form(k, m));
            }
        }
    }

    #[test]
    fn llr_matches_bpsw() {
        for m in [12u32, 14, 16] {
            for k in odd_ks(1 << 12) {
                check_llr(&form(k, m));
            }
        }
    }

    #[test]
    fn llr_matches_bpsw_3_divides_k() {
        for m in [16u32, 18, 20] {
            for k in (3..1u64 << 16).step_by(6) {
                check_llr(&form(k, m));
            }
        }
    }

    #[test]
    fn small_m_matches_bpsw() {
        for m in 1u32..=11 {
            for k in odd_ks(1 << m) {
                let f = form(k, m);
                check_proth(&f);
                if m == 1 {
                    assert!(llr(&f).is_err(), "llr must refuse m = 1");
                } else {
                    check_llr(&f);
                }
            }
        }
    }

    fn twins_in(ks: Vec<u64>, ms: &[u32]) -> usize {
        let mut n = 0;
        for &m in ms {
            for &k in &ks {
                let f = form(k, m);
                if bpsw(&minus(&f)) && bpsw(&plus(&f)) {
                    let l = llr(&f).unwrap();
                    let p = proth(&f).unwrap();
                    assert!(l.prime && p.prime, "twin K={k} m={m} not reported prime");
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
        let a = twins_in(odd_ks(1 << 12).collect(), &[12, 14, 16]);
        let b = twins_in((3..1u64 << 16).step_by(6).collect(), &[16, 18, 20]);
        assert!(a > 20 && b > 100, "too few twins found: {a}, {b}");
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

    /// GMP timing of one test of each kind (release): cargo test -p kt-core --release -- --ignored timing --nocapture
    #[test]
    #[ignore]
    fn timing_gmp() {
        // K = 2^40 − 1 is divisible by 3; with m even neither K·2^m ± 1 is, so both tests run in full.
        let k = (Integer::from(1u32) << 40u32) - 1u32;
        println!("digits      m   LLR s   Proth s");
        for d in [300u64, 1000, 2000, 3000, 5000, 10000] {
            let m = crate::family::record_sizing(d, 40);
            let f = Form { k: k.clone(), m };
            assert_eq!(f.digits(), d);
            let t = Instant::now();
            let l = llr(&f).unwrap();
            let tl = t.elapsed().as_secs_f64();
            let t = Instant::now();
            let p = proth(&f).unwrap();
            let tp = t.elapsed().as_secs_f64();
            assert!(l.x >= 3 && p.base >= 3);
            println!("{d:6} {m:6} {tl:7.4} {tp:9.4}");
        }
    }
}
