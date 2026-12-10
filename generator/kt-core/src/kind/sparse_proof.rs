//! The test, proof and certificate of the sparse family's numbers ([`crate::kind::sparse`]), with GMP on the
//! processor.
//!
//! **One computation is test and proof.** With a the base of [`proth_base`] (Jacobi (a/N) = −1), r = a^((N−1)/2)
//! mod N decides: r ≡ −1 proves N prime (Proth's theorem; F = 2^e > √N, see [`crate::kind::sparse`]), and anything
//! else proves N composite (Euler's criterion: a prime N would give (a/N) = −1). So there is no probable-prime step
//! and no pseudoprime: the only way to a wrong verdict is a wrong computation.
//!
//! **The computation and its error check.** (N − 1)/2 = 2^s·(2^t + c₀) ([`SparseKind::shape`]), so r is t squarings
//! from a, one multiplication by a^c₀ (c₀ = −k for the roof, ∓1 for gm-norm; a negative power by the inverse), and s
//! squarings. Every squaring is covered by the **Gerbicz check** ([`squarings_checked`]): the chain is cut into
//! segments of L blocks of L squarings (L = ⌊√(squarings left)⌋), the product d of the values at the block ends is
//! kept, and at the segment's end d_L = u·d_(L−1)^(2^L) (u the segment's start) is checked with L more squarings; a
//! failed check runs the segment again from u (counted; three failures of one segment are an error). The
//! multiplication z = y·w (w = a^c₀ or its inverse) is checked by the other route back: z·w⁻¹ ≡ y. So:
//!
//! * **a "composite" verdict** is guarded by those checks: every step of the one computation was verified;
//! * **a find** is guarded twice more: its certificate ([`SparseCertificate`]) is written, read back and re-checked
//!   by [`verify_sparse_certificate`], which computes a^((N−1)/2) mod N again by GMP's `pow_mod` over the whole
//!   exponent (a sliding-window exponentiation, not the two chains and the multiplication), and the separate Python
//!   checker (software/recheck_cert.py) does it a third time with its own code.
//!
//! **Certificate** `kt-sparse-cert-1`:
//!
//! ```text
//! format = kt-sparse-cert-1
//! kind = roof
//! m = 100
//! k = 9
//! member = 2^(2m)-k*2^m+1 prime by Proth, F = 2^100, a = 3
//! digits = 61
//! found = 2026-12-10T12:00:00Z
//! seconds = 0.01
//! program = kt 0.3.0
//! ```
//!
//! For gm-norm the parameter line is `p = 113` and the member `2^p-2^((p+1)/2)+1` or `2^p+2^((p+1)/2)+1` (the sign of
//! that p). The checker derives N, the sign, F = 2^e with e = v₂(N − 1) and every condition from the parameters.

use crate::family::Result;
use crate::kind::sparse::{sparse_by_name, SparseForm, SparseKind};
use rug::Integer;
use std::path::Path;

/// The largest base a tried before a proof gives up (for a prime, a base with Jacobi −1 is found far below this).
pub const MAX_BASE: u32 = 1000;
/// Failed checks of one segment before the test gives up with an error.
const MAX_RETRIES: u32 = 3;

/// The counts of the Gerbicz check over one test or a hunt: checks made and checks that failed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CheckStats {
    pub checks: u64,
    pub failures: u64,
}

impl CheckStats {
    pub fn add(&mut self, o: CheckStats) {
        self.checks += o.checks;
        self.failures += o.failures;
    }
}

/// A fault injected into a test, to show that the check catches it: one squaring (by its index over both chains)
/// or the multiplication by a^c₀ gets 1 added to its result, once.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fault {
    Square(u64),
    Multiply,
}

/// The outcome of a test: prime (proved, with the base a) or composite (proved).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Prime { a: u32 },
    Composite,
}

/// ⌊√v⌋ for a u64.
fn isqrt(v: u64) -> u64 {
    let mut r = (v as f64).sqrt() as u64;
    while r * r > v {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= v {
        r += 1;
    }
    r
}

/// x^(2^count) mod n with the Gerbicz check over every squaring (see the module notes). `done` counts the squarings
/// of the test so far (the index a [`Fault::Square`] names); `fault` is taken when it is injected.
pub fn squarings_checked(x: Integer, count: u64, n: &Integer, fault: &mut Option<Fault>, done: &mut u64, st: &mut CheckStats) -> Result<Integer> {
    let mut x = x;
    let mut left = count;
    while left > 0 {
        let l = isqrt(left).max(1);
        let mut tries = 0;
        loop {
            let u = x.clone();
            let (mut y, mut d, mut d_prev) = (u.clone(), u.clone(), u.clone());
            for j in 0..l {
                for i in 0..l {
                    y.square_mut();
                    y %= n;
                    if *fault == Some(Fault::Square(*done + j * l + i)) {
                        *fault = None;
                        y += 1u32;
                        y %= n;
                    }
                }
                d_prev.clone_from(&d);
                d *= &y;
                d %= n;
            }
            let mut z = d_prev;
            for _ in 0..l {
                z.square_mut();
                z %= n;
            }
            z *= &u;
            z %= n;
            st.checks += 1;
            if z == d {
                x = y;
                break;
            }
            st.failures += 1;
            tries += 1;
            if tries >= MAX_RETRIES {
                return Err(format!("the Gerbicz check failed {tries} times in a row on the same squarings"));
            }
        }
        *done += l * l;
        left -= l * l;
    }
    Ok(x)
}

/// The base of the test: 3 for the roof (Jacobi (3/N) = −1 for every candidate, see [`crate::kind::sparse`]); for
/// gm-norm the least a >= 3 with (a/N) = −1. Ok(None) when the search shows N composite (a proper common factor, or
/// N a square); an error when no base up to [`MAX_BASE`] serves.
pub fn proth_base(kind: &SparseKind, n: &Integer) -> Result<Option<u32>> {
    for a in 3..=MAX_BASE {
        let ai = Integer::from(a);
        match ai.jacobi(n) {
            -1 => return Ok(Some(a)),
            0 if ai < *n => return Ok(None),
            _ if kind.form() == SparseForm::Roof => return Err(format!("Jacobi (3/N) is not -1 for a roof number {n}")),
            _ => {}
        }
        if a == 3 && n.is_perfect_square() {
            return Ok(None);
        }
    }
    Err(format!("no base below {MAX_BASE} has Jacobi symbol -1"))
}

/// The test of one candidate with GMP and the checks of the module notes.
pub fn test_member(kind: &SparseKind, level: u32, c: u64) -> Result<(Verdict, CheckStats)> {
    test_member_with(kind, level, c, None)
}

/// [`test_member`], with a fault injected (tests of the check).
pub fn test_member_with(kind: &SparseKind, level: u32, c: u64, fault: Option<Fault>) -> Result<(Verdict, CheckStats)> {
    kind.check(level, c)?;
    let n = kind.value(level, c);
    let mut st = CheckStats::default();
    let Some(a) = proth_base(kind, &n)? else { return Ok((Verdict::Composite, st)) };
    let (t, c0, s) = kind.shape(level, c);
    let mut fault = fault;
    let mut done = 0u64;
    let y = squarings_checked(Integer::from(a) % &n, u64::from(t), &n, &mut fault, &mut done, &mut st)?;
    // w = a^|c₀| and its inverse; z = y·a^c₀, checked by z·(a^c₀)^(−1) ≡ y.
    let w = Integer::from(a).pow_mod(&Integer::from(c0.unsigned_abs()), &n).map_err(|_| "pow_mod")?;
    let Ok(w_inv) = w.clone().invert(&n) else { return Ok((Verdict::Composite, st)) };
    let (by, back) = if c0 < 0 { (&w_inv, &w) } else { (&w, &w_inv) };
    let mut tries = 0;
    let z = loop {
        let mut z = Integer::from(&y * by) % &n;
        if fault == Some(Fault::Multiply) {
            fault = None;
            z += 1u32;
            z %= &n;
        }
        st.checks += 1;
        if Integer::from(&z * back) % &n == y {
            break z;
        }
        st.failures += 1;
        tries += 1;
        if tries >= MAX_RETRIES {
            return Err("the check of the multiplication by a^c0 failed three times".into());
        }
    };
    let r = squarings_checked(z, u64::from(s), &n, &mut fault, &mut done, &mut st)?;
    let verdict = if r == Integer::from(&n - 1u32) { Verdict::Prime { a } } else { Verdict::Composite };
    Ok((verdict, st))
}

// ---------------------------------------------------------------------------------------------------------
// The certificate.

const FORMAT: &str = "kt-sparse-cert-1";
const PROTH: &str = " prime by Proth, F = 2^";

/// A proof that a number of the sparse family is prime; see the module notes for the text.
#[derive(Clone, Debug, PartialEq)]
pub struct SparseCertificate {
    pub kind: String,
    /// m for the roof; 0 for gm-norm.
    pub level: u32,
    /// k for the roof, p for gm-norm.
    pub c: u64,
    /// e of F = 2^e.
    pub f_exp: u32,
    pub a: u32,
    pub digits: u64,
    pub found_utc: String,
    pub seconds: f64,
    pub program: String,
}

impl SparseCertificate {
    /// The certificate of the prime of `kind` at level and c, with base a, stamped now.
    pub fn new(kind: &SparseKind, level: u32, c: u64, a: u32, seconds: f64) -> SparseCertificate {
        let ok = kind.check(level, c).is_ok();
        SparseCertificate {
            kind: kind.name().to_string(),
            level,
            c,
            f_exp: if ok { kind.f_exponent(level, c) } else { 0 },
            a,
            digits: if ok { kind.digits(level, c) } else { 0 },
            found_utc: crate::proof::utc_now(),
            seconds,
            program: format!("kt {}", env!("CARGO_PKG_VERSION")),
        }
    }

    pub fn to_text(&self) -> String {
        let (params, label) = match sparse_by_name(&self.kind) {
            Some(k) if k.form() == SparseForm::Roof => (format!("m = {}\nk = {}\n", self.level, self.c), k.member_label(self.c)),
            Some(k) => (format!("p = {}\n", self.c), k.member_label(self.c)),
            None => (String::new(), "?"),
        };
        format!(
            "format = {FORMAT}\nkind = {}\n{params}member = {label}{PROTH}{}, a = {}\ndigits = {}\nfound = {}\nseconds = {}\nprogram = {}\n",
            self.kind, self.f_exp, self.a, self.digits, self.found_utc, self.seconds, self.program
        )
    }

    /// Parse the text: every key once; `m` and `k` for the roof and `p` for gm-norm, and no other.
    pub fn from_text(s: &str) -> Result<SparseCertificate> {
        const KEYS: [&str; 10] = ["format", "kind", "m", "k", "p", "member", "digits", "found", "seconds", "program"];
        let mut vals: [Option<&str>; 10] = [None; 10];
        for line in s.lines().map(str::trim).filter(|l| !l.is_empty()) {
            let (key, val) = line.split_once(" = ").ok_or_else(|| format!("bad line: {line}"))?;
            let i = KEYS.iter().position(|&k| k == key).ok_or_else(|| format!("unknown key: {key}"))?;
            if vals[i].replace(val).is_some() {
                return Err(format!("repeated key: {key}"));
            }
        }
        let get = |i: usize| vals[i].ok_or_else(|| format!("missing key: {}", KEYS[i]));
        if get(0)? != FORMAT {
            return Err(format!("unknown format: {}", get(0)?));
        }
        let name = get(1)?;
        let kind = sparse_by_name(name).ok_or_else(|| format!("unknown kind: {name}"))?;
        let (level, c) = match kind.form() {
            SparseForm::Roof => {
                if vals[4].is_some() {
                    return Err("a roof certificate has no key p".into());
                }
                (plain_number(get(2)?, "m")?, plain_number(get(3)?, "k")?)
            }
            SparseForm::GmNorm => {
                if vals[2].is_some() || vals[3].is_some() {
                    return Err("a gm-norm certificate has no keys m and k".into());
                }
                (0, plain_number(get(4)?, "p")?)
            }
        };
        let member = get(5)?;
        let bad = || format!("bad member: {member}");
        let rest = member.strip_prefix(kind.member_label(c)).and_then(|r| r.strip_prefix(PROTH)).ok_or_else(bad)?;
        let (e, a) = rest.split_once(", a = ").ok_or_else(bad)?;
        Ok(SparseCertificate {
            kind: kind.name().to_string(),
            level,
            c,
            f_exp: plain_number(e, "e")?,
            a: plain_number(a, "a")?,
            digits: plain_number(get(6)?, "digits")?,
            found_utc: get(7)?.to_string(),
            seconds: get(8)?.parse().map_err(|e| format!("bad seconds: {e}"))?,
            program: get(9)?.to_string(),
        })
    }
}

/// A whole number written in ASCII digits only.
fn plain_number<T: std::str::FromStr>(s: &str, what: &str) -> Result<T> {
    if s.is_empty() || !s.bytes().all(|c| c.is_ascii_digit()) {
        return Err(format!("bad {what}: {s}"));
    }
    s.parse().map_err(|_| format!("bad {what}: {s}"))
}

/// Re-checks a certificate from its parameters alone with GMP: the kind and the candidate's conditions, the digits,
/// N; e = v₂(N − 1) found from N itself, F² > N; a >= 3 with Jacobi (a/N) = −1; and a^((N−1)/2) ≡ −1 (mod N) by
/// `pow_mod` over the whole exponent. False on any failure.
pub fn verify_sparse_certificate(c: &SparseCertificate) -> bool {
    let Some(kind) = sparse_by_name(&c.kind) else { return false };
    if kind.check(c.level, c.c).is_err() || c.digits != kind.digits(c.level, c.c) {
        return false;
    }
    let n = kind.value(c.level, c.c);
    let n1 = Integer::from(&n - 1u32);
    if n1.find_one(0) != Some(c.f_exp) {
        return false;
    }
    let f = Integer::from(1) << c.f_exp;
    if Integer::from(f.square_ref()) <= n || c.a < 3 || Integer::from(c.a).jacobi(&n) != -1 {
        return false;
    }
    Integer::from(c.a).pow_mod(&(n1.clone() >> 1), &n).is_ok_and(|r| r == n1)
}

/// Writes the certificate of a find to `path`, reads it back and re-checks it: Ok only then; otherwise the file is
/// renamed `<path>.failed` (if it was written) and an error is returned.
pub fn prove_find(kind: &SparseKind, level: u32, c: u64, a: u32, seconds: f64, path: &Path) -> Result<()> {
    let cert = SparseCertificate::new(kind, level, c, a, seconds);
    crate::search::write_atomic(path, cert.to_text().as_bytes())?;
    let back = std::fs::read_to_string(path).map_err(|e| e.to_string()).and_then(|s| SparseCertificate::from_text(&s));
    match back {
        Ok(b) if b.c == c && b.level == level && b.kind == kind.name() && verify_sparse_certificate(&b) => Ok(()),
        other => {
            let mut failed = path.as_os_str().to_owned();
            failed.push(".failed");
            let _ = crate::search::rename_retry(path, Path::new(&failed));
            Err(match other {
                Err(e) => format!("certificate {} unreadable: {e}", path.display()),
                Ok(_) => format!("certificate {} does not verify", path.display()),
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kind::base::is_prime_u64;
    use crate::kind::sparse::{GM_NORM, ROOF};
    use rug::integer::IsPrime;
    use rug::ops::Pow;

    /// The checked chain of squarings gives x^(2^count) mod N for every count, a fault injected into any one squaring
    /// is caught by the Gerbicz check (and the segment run again, so the result is still right), and the same fault
    /// left unchecked changes the result (so the check had something to catch).
    #[test]
    fn checked_squarings_catch_an_injected_fault() {
        let n = Integer::from(10u32).pow(60) + 7u32;
        let x0 = Integer::from(123_456_789u32);
        for count in [0u64, 1, 2, 3, 4, 5, 10, 17, 100, 1000, 4097] {
            let want = x0.clone().pow_mod(&(Integer::from(1) << count as u32), &n).unwrap();
            let mut st = CheckStats::default();
            let got = squarings_checked(x0.clone(), count, &n, &mut None, &mut 0, &mut st).unwrap();
            assert_eq!(got, want, "count {count}");
            assert_eq!(st.failures, 0);
            assert_eq!(st.checks > 0, count > 0, "count {count}");
            for at in [0, count / 2, count.saturating_sub(1)].into_iter().filter(|&i| i < count) {
                let mut st = CheckStats::default();
                let mut fault = Some(Fault::Square(at));
                let got = squarings_checked(x0.clone(), count, &n, &mut fault, &mut 0, &mut st).unwrap();
                assert_eq!(got, want, "count {count}, fault at {at}");
                assert!(st.failures >= 1, "count {count}: the fault at {at} was not caught");
                assert!(fault.is_none(), "the fault was injected");
            }
        }
    }

    /// The whole test with a fault in a squaring of either chain or in the multiplication by a^c₀: the verdict is
    /// still GMP's and the failed check is counted.
    #[test]
    fn whole_test_catches_injected_faults() {
        // 2^200 − 9·2^100 + 1: its verdict, and a prime of each kind.
        for (kind, level, c) in [(&ROOF, 100u32, 9u64), (&ROOF, 64, 15), (&GM_NORM, 0, 113), (&GM_NORM, 0, 167), (&GM_NORM, 0, 109)] {
            let truth = kind.value(level, c).is_probably_prime(30) != IsPrime::No;
            let (t, _, s) = kind.shape(level, c);
            for fault in [Fault::Square(0), Fault::Square(u64::from(t) / 2), Fault::Square(u64::from(t + s) - 1), Fault::Multiply] {
                let (v, st) = test_member_with(kind, level, c, Some(fault)).unwrap();
                assert_eq!(matches!(v, Verdict::Prime { .. }), truth, "{} {c} {fault:?}", kind.name());
                assert!(st.failures >= 1, "{} {c}: {fault:?} not caught", kind.name());
            }
            let (v, st) = test_member(kind, level, c).unwrap();
            assert_eq!(matches!(v, Verdict::Prime { .. }), truth);
            assert_eq!(st.failures, 0);
        }
    }

    /// The test's verdict against GMP for every roof candidate with k < 600 at m = 2 to 24, and every prime p < 700
    /// of gm-norm; every prime is proved with a certificate that round-trips and verifies.
    #[test]
    fn verdicts_against_gmp_and_certificates() {
        let mut cases: Vec<(&SparseKind, u32, u64)> = Vec::new();
        for m in 2..=24u32 {
            cases.extend((3..600u64.min(1 << m)).step_by(3).map(|k| (&ROOF, m, k)));
        }
        cases.extend((3..700u64).filter(|&p| is_prime_u64(p)).map(|p| (&GM_NORM, 0, p)));
        let mut primes = 0;
        for (kind, level, c) in cases {
            let truth = kind.value(level, c).is_probably_prime(30) != IsPrime::No;
            let (v, _) = test_member(kind, level, c).unwrap();
            match v {
                Verdict::Prime { a } => {
                    assert!(truth, "{} {level} {c} called prime", kind.name());
                    let cert = SparseCertificate::new(kind, level, c, a, 0.5);
                    assert!(verify_sparse_certificate(&cert), "{} {level} {c}", kind.name());
                    assert_eq!(SparseCertificate::from_text(&cert.to_text()).unwrap(), cert);
                    primes += 1;
                }
                Verdict::Composite => assert!(!truth, "{} {level} {c} called composite", kind.name()),
            }
        }
        assert!(primes > 500, "{primes}");
    }

    /// A certificate changed in any field is refused; one made up for a composite is refused for every base.
    #[test]
    fn spoiled_certificates_are_refused() {
        let (v, _) = test_member(&GM_NORM, 0, 113).unwrap();
        let Verdict::Prime { a } = v else { panic!("p = 113 gives a prime") };
        let c = SparseCertificate::new(&GM_NORM, 0, 113, a, 0.0);
        assert!(verify_sparse_certificate(&c));
        let text = c.to_text();
        assert!(text.contains("p = 113\n") && text.contains("member = 2^p-2^((p+1)/2)+1 prime by Proth, F = 2^57, a = "), "{text}");
        let spoil = |f: &dyn Fn(&mut SparseCertificate)| {
            let mut b = c.clone();
            f(&mut b);
            assert!(!verify_sparse_certificate(&b), "{b:?}");
        };
        spoil(&|b| b.c = 127);
        spoil(&|b| b.c = 115);
        spoil(&|b| b.digits += 1);
        spoil(&|b| b.f_exp += 1);
        spoil(&|b| b.f_exp -= 1);
        spoil(&|b| b.a = 1);
        spoil(&|b| b.kind = "roof".into());
        spoil(&|b| b.kind = "nothing".into());
        // A composite: 2^109 + 2^55 + 1 is not prime, and no base proves it.
        assert_eq!(GM_NORM.value(0, 109).is_probably_prime(30), IsPrime::No);
        for a in 3..60 {
            assert!(!verify_sparse_certificate(&SparseCertificate::new(&GM_NORM, 0, 109, a, 0.0)));
        }
        // The roof: k = 3 at m = 2 is 5, prime; k = 6 at m = 4 is 161 = 7·23.
        let r = SparseCertificate::new(&ROOF, 2, 3, 3, 0.0);
        assert!(verify_sparse_certificate(&r));
        assert!(r.to_text().contains("m = 2\nk = 3\n"));
        for a in 3..40 {
            assert!(!verify_sparse_certificate(&SparseCertificate::new(&ROOF, 4, 6, a, 0.0)));
        }
        let mut b = r.clone();
        b.c = 4; // not a multiple of 3
        assert!(!verify_sparse_certificate(&b));
        // The text: damaged or mixed keys are refused.
        let rt = r.to_text();
        assert!(SparseCertificate::from_text(&rt.replace("kt-sparse-cert-1", "kt-sparse-cert-0")).is_err());
        assert!(SparseCertificate::from_text(&rt.replace("m = 2\n", "")).is_err());
        assert!(SparseCertificate::from_text(&format!("{rt}p = 7\n")).is_err());
        assert!(SparseCertificate::from_text(&rt.replace("prime by Proth", "prime by Pocklington")).is_err());
        assert!(SparseCertificate::from_text(&text.replace("2^p-2^((p+1)/2)+1", "2^p+2^((p+1)/2)+1")).is_err());
    }
}
