//! The proof of the spiral family's numbers ([`crate::kind::spiral`]) by an elliptic curve with complex
//! multiplication, its certificate `kt-cm-cert-1` and its checker; and the probable-prime test that comes first.
//! The mathematics is research/spiral_cm_proof.md (sections 2 to 4); this module follows it step by step.
//!
//! **The theorem** (Theorem A there; Goldwasser–Kilian, in the form commonly stated after Atkin–Morain). N > 1 with
//! gcd(N, 6) = 1, a curve y² = x³ + Ax + B with gcd(4A³ + 27B², N) = 1, a point P on it mod N, and a whole number s
//! with s > (N^(1/4) + 1)². If for every prime p | N [s](P mod p) = O and [s/q](P mod p) ≠ O for every prime q | s,
//! then N is prime: the order n of P mod p is a multiple of s, n <= #E(F_p) <= (√p + 1)² by Hasse's bound, so
//! p > √N for every prime factor p. (The certificate takes the theorem's M equal to s.)
//!
//! **The checker** ([`verify_cm_certificate`]) trusts nothing but the form's parameters: it computes N itself and
//! checks every hypothesis. The bound in integers: r = ⌊√s⌋ >= 2 and (r − 1)⁴ > N; since r <= √s this gives
//! √s − 1 > N^(1/4), strictly (it may refuse an s that only just meets the bound, never accept one that does not).
//! Each q is proved prime: by trial division below 10^12, else by the strong probable-prime test to the 13 prime bases
//! 2 to 41, a proof below ψ₁₃ = 3,317,044,064,679,887,385,961,981 (Sorenson and Webster, 2017; cited); q at or above
//! ψ₁₃ is refused. [s]P = O and [s/q]P ≠ O are checked in the safe order of section 3.1: T = [s/r]P in Jacobian
//! coordinates (r = ∏ q), then gcd(Z_T, N) = 1 required — a unit Z_T mod every p means no step met an exceptional
//! case or the zero point, so every step was the group law and T mod p = [s/r](P mod p) is affine — then T to affine
//! with one inversion, and [r/q]T (affine for every q) and [r]T (= O) by the checked affine arithmetic of Lemma B:
//! every denominator a unit mod N (else a proper factor shows N composite), equal x with unequal, non-opposite y a
//! proof of compositeness; then each computed point reduces mod every p to the true sum, O to O and affine to affine.
//! A projective Z ≡ 0 is never taken for O.
//!
//! **Strict reading** (correction 1 of the review): [`check_text`] turns every malformed input, error or panic into
//! a refusal: lines `key = value`, every key of the kind exactly once and no other; whole numbers in ASCII digits with
//! no leading zero (a and b may have one leading minus sign, −0 refused); the form's parameters range-checked by
//! [`SpiralKind::check`] (so a certificate cannot prove a number under a wrong form label); A, B, x, y in [0, N); the
//! factors `q^e` in increasing order of q, none repeated, e >= 1; s <= 4N, judged from the sizes before s is built (no
//! valid certificate has more: s <= (√p + 1)² <= (√N + 1)² <= 4N), so no exponent can exhaust memory.
//!
//! **The prover** ([`prove`]): the exponent e(Λ) of the group is computed exactly from Norm(z) and gcd(a, b)
//! ([`SpiralKind::exponent`]); when e(Λ) fails the checker's bound no curve can give a certificate and the prover says
//! "not proved by this method" at once. Otherwise the twist is chosen by the residue rule (section 4.2: with u₀ the
//! unit that makes u₀π primary, D with D^((N−1)/4) ≡ the image of u₀ for y² = x³ − Dx, (4D)^((N−1)/6) ≡ the image of
//! −ω·u₀ for y² = x³ + D, where i or ω maps to −Re π / Im π mod N), with the other twists as a fallback; a point by
//! x = 1, 2, … and Cipolla's square root; T = [e/C]P in Jacobian coordinates with C = ∏ q^min(a_q, 6), then the exact
//! order of P read from T with small affine multiplications; a certificate only when that order passes the checker's
//! bound, and it is then checked by [`verify_cm_certificate`] before it is returned. The prover never says
//! "composite" of a number it could not prove except when the arithmetic itself exhibits compositeness (a proper
//! factor, a square root that does not square back, roots of unity that a field cannot have); when Cipolla's search
//! for a non-residue gives up (t up to 10,000), the number is "not proved".
//!
//! **The probable-prime test** ([`prp_checked`]): Fermat's test 3^(N−1) ≡ 1 (mod N), computed block by block with the
//! Gerbicz–Li check: with E = N − 1 cut into blocks c_k of B bits from the top, r_(k+1) = r_k^(2^B)·3^(c_k); over a
//! segment of K blocks from u = r_(k0), the product D of the r at the block ends (u included) and the product D' of
//! all but the last satisfy D = u·D'^(2^B)·3^(Σ c_k), checked with B more squarings and one short power; a failed check
//! runs the segment again (three failures are an error). So a "composite" verdict — a missed prime if wrong — is
//! guarded by the check of every squaring and multiplication; a "probable prime" goes on to the proof, which guards
//! every find (and its certificate is checked again, and by the separate Python checker in the tests).
//!
//! **Certificate** `kt-cm-cert-1`:
//!
//! ```text
//! format = kt-cm-cert-1
//! kind = gspiral
//! L = 8
//! a = 12
//! b = 34
//! A = 4087
//! B = 0
//! x = 1
//! y = 3917
//! s = 2^4 5^8 37^8
//! digits = 26
//! found = 2026-12-11T12:00:00Z
//! seconds = 0.01
//! program = kt 0.3.0
//! ```
//!
//! Kind `gmult` has the line `j = 3` after `b`. `s` lists the prime factors of s with their exponents.

use crate::family::Result;
use crate::kind::sparse_proof::CheckStats;
use crate::kind::spiral::{spiral_by_name, SpiralForm, SpiralKind, SpiralParams};
use rug::ops::Pow;
use rug::Integer;
use std::path::Path;

/// The text format's name.
pub const FORMAT: &str = "kt-cm-cert-1";
/// ψ₁₃: below it a strong probable prime to the 13 prime bases 2 to 41 is prime (Sorenson and Webster 2017).
pub const PSI13: &str = "3317044064679887385961981";
/// Below this, a q of the certificate is proved prime by trial division.
pub const TRIAL_LIMIT: u64 = 1_000_000_000_000;
/// The largest exponent kept back from the big multiplication of the prover (C = ∏ q^min(a_q, CAP)).
const CAP: u64 = 6;
/// Points tried on the twist of the residue rule before the prover gives up; points tried on each other twist.
const POINTS: usize = 32;
const FALLBACK_POINTS: usize = 2;
/// Failed checks of one segment before the probable-prime test gives up with an error.
const MAX_RETRIES: u32 = 3;

// ---------------------------------------------------------------------------------------------------------
// Small helpers.

fn red(x: &mut Integer, n: &Integer) {
    *x %= n;
    if *x < 0 {
        *x += n;
    }
}

fn md(mut x: Integer, n: &Integer) -> Integer {
    red(&mut x, n);
    x
}

/// Whether q is proved prime by the certificate's rule: trial division below 10^12; else the strong test to the 13
/// prime bases 2 to 41 below ψ₁₃; refused at or above ψ₁₃.
pub fn proved_small_prime(q: &Integer) -> bool {
    if *q < 2 {
        return false;
    }
    if *q < TRIAL_LIMIT {
        let q = q.to_u64().expect("below 10^12");
        if q.is_multiple_of(2) {
            return q == 2;
        }
        let mut f = 3u64;
        while f * f <= q {
            if q.is_multiple_of(f) {
                return false;
            }
            f += 2;
        }
        return true;
    }
    let psi: Integer = PSI13.parse().expect("ψ₁₃");
    if *q >= psi {
        return false;
    }
    let q1 = Integer::from(q - 1u32);
    let s = q1.find_one(0).expect("q − 1 > 0");
    let d = Integer::from(&q1 >> s);
    'base: for a in [2u32, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41] {
        let mut x = Integer::from(a).pow_mod(&d, q).expect("q > 0");
        if x == 1 || x == q1 {
            continue;
        }
        for _ in 1..s {
            x.square_mut();
            x %= q;
            if x == q1 {
                continue 'base;
            }
        }
        return false;
    }
    true
}

/// s > (N^(1/4) + 1)², tested by r = ⌊√s⌋ >= 2 and (r − 1)⁴ > N (see the module notes).
pub fn bound_ok(s: &Integer, n: &Integer) -> bool {
    if *s < 4 {
        return false;
    }
    let r = Integer::from(s.sqrt_ref()) - 1u32;
    Integer::from(r.square_ref()).square() > *n
}

// ---------------------------------------------------------------------------------------------------------
// Arithmetic on y² = x³ + Ax + B modulo N.

/// A point mod N: None is the zero point O.
pub type Point = Option<(Integer, Integer)>;

/// A proof that N is composite turned up in the arithmetic (Lemma B's stops).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Composite(pub String);

/// P₁ + P₂ by the checked affine arithmetic of Lemma B (coordinates in [0, N)).
pub fn ec_add(p1: &Point, p2: &Point, a: &Integer, n: &Integer) -> std::result::Result<Point, Composite> {
    let (Some((x1, y1)), Some((x2, y2))) = (p1, p2) else {
        return Ok(if p1.is_none() { p2.clone() } else { p1.clone() });
    };
    let (num, den) = if x1 == x2 {
        if Integer::from(y1 + y2).is_divisible(n) {
            return Ok(None);
        }
        if y1 != y2 {
            return Err(Composite("two points with equal x and y neither equal nor opposite".into()));
        }
        (md(Integer::from(x1.square_ref()) * 3u32 + a, n), md(Integer::from(y1 * 2u32), n))
    } else {
        (md(Integer::from(y2 - y1), n), md(Integer::from(x2 - x1), n))
    };
    let g = Integer::from(den.gcd_ref(n));
    if g != 1 {
        return Err(Composite(format!("a denominator shares the factor {g} with N")));
    }
    let inv = den.invert(n).map_err(|_| Composite("no inverse".into()))?;
    let lam = md(num * inv, n);
    let x3 = md(Integer::from(lam.square_ref()) - x1 - x2, n);
    let y3 = md(lam * Integer::from(x1 - &x3) - y1, n);
    Ok(Some((x3, y3)))
}

/// [k]P by the checked affine arithmetic (k >= 0), double and add from the top bit.
pub fn ec_mul(k: &Integer, p: &Point, a: &Integer, n: &Integer) -> std::result::Result<Point, Composite> {
    if *k <= 0 || p.is_none() {
        return Ok(None);
    }
    let mut r: Point = None;
    for i in (0..k.significant_bits()).rev() {
        r = ec_add(&r, &r, a, n)?;
        if k.get_bit(i) {
            r = ec_add(&r, p, a, n)?;
        }
    }
    Ok(r)
}

/// [k]P in Jacobian coordinates (X, Y, Z) ↦ (X/Z², Y/Z³), k >= 1, P affine: doubling and mixed addition with no
/// inversion (research/spiral_cm_proof.md, section 3.1: a unit Z at the end means every step was the group law mod
/// every p; a Z that is not a unit proves nothing).
pub fn jac_mul(k: &Integer, x: &Integer, y: &Integer, a: &Integer, n: &Integer) -> (Integer, Integer, Integer) {
    let (mut xx, mut yy, mut zz) = (x.clone(), y.clone(), Integer::from(1));
    let bits = k.significant_bits();
    if bits == 0 {
        return (Integer::new(), Integer::from(1), Integer::new());
    }
    let a_zero = *a == 0;
    for i in (0..bits - 1).rev() {
        // Doubling: YY = Y², S = 4X·YY, M = 3X² + A·Z⁴, X₃ = M² − 2S, Y₃ = M(S − X₃) − 8YY², Z₃ = 2YZ.
        let mut y2 = Integer::from(yy.square_ref());
        red(&mut y2, n);
        let mut s = Integer::from(&xx * &y2) << 2u32;
        red(&mut s, n);
        let mut m = Integer::from(xx.square_ref()) * 3u32;
        if !a_zero {
            let mut z2 = Integer::from(zz.square_ref());
            red(&mut z2, n);
            z2.square_mut();
            red(&mut z2, n);
            m += z2 * a;
        }
        red(&mut m, n);
        let mut x3 = Integer::from(m.square_ref()) - Integer::from(&s << 1u32);
        red(&mut x3, n);
        let mut y4 = y2;
        y4.square_mut();
        y4 <<= 3u32;
        let mut y3 = m * (s - &x3) - y4;
        red(&mut y3, n);
        zz *= &yy;
        zz <<= 1u32;
        red(&mut zz, n);
        xx = x3;
        yy = y3;
        if k.get_bit(i) {
            // Mixed addition of (x, y): H = x·Z² − X, R = y·Z³ − Y, X₃ = R² − H³ − 2X·H², Y₃ = R(X·H² − X₃) − Y·H³,
            // Z₃ = Z·H.
            let mut z2 = Integer::from(zz.square_ref());
            red(&mut z2, n);
            let mut h = Integer::from(x * &z2) - &xx;
            red(&mut h, n);
            let mut z3 = z2 * &zz;
            red(&mut z3, n);
            let mut r = z3 * y - &yy;
            red(&mut r, n);
            let mut hh = Integer::from(h.square_ref());
            red(&mut hh, n);
            let mut hhh = Integer::from(&hh * &h);
            red(&mut hhh, n);
            let mut v = hh * &xx;
            red(&mut v, n);
            let mut x3 = Integer::from(r.square_ref()) - &hhh - Integer::from(&v << 1u32);
            red(&mut x3, n);
            let mut y3 = r * (v - &x3) - hhh * &yy;
            red(&mut y3, n);
            zz *= h;
            red(&mut zz, n);
            xx = x3;
            yy = y3;
        }
    }
    (xx, yy, zz)
}

/// The affine point of (X, Y, Z) when Z is a unit mod N; Err(gcd(Z, N)) otherwise.
fn to_affine(p: (Integer, Integer, Integer), n: &Integer) -> std::result::Result<(Integer, Integer), Integer> {
    let (x, y, z) = p;
    let g = Integer::from(z.gcd_ref(n));
    if g != 1 {
        return Err(g);
    }
    let zi = z.invert(n).map_err(|_| Integer::from(0))?;
    let zi2 = md(Integer::from(zi.square_ref()), n);
    let ax = md(x * &zi2, n);
    let ay = md(y * zi2 * zi, n);
    Ok((ax, ay))
}

// ---------------------------------------------------------------------------------------------------------
// The certificate.

/// A proof that a number of the spiral family is prime; see the module notes for the text.
#[derive(Clone, Debug, PartialEq)]
pub struct CmCertificate {
    pub kind: String,
    pub params: SpiralParams,
    pub a_coef: Integer,
    pub b_coef: Integer,
    pub x: Integer,
    pub y: Integer,
    /// The prime factors of s with their exponents, q increasing.
    pub factors: Vec<(Integer, u64)>,
    pub digits: u64,
    pub found_utc: String,
    pub seconds: f64,
    pub program: String,
}

impl CmCertificate {
    pub fn to_text(&self) -> String {
        let j = if spiral_by_name(&self.kind).is_some_and(|k| k.has_j()) { format!("j = {}\n", self.params.j) } else { String::new() };
        let s: Vec<String> = self.factors.iter().map(|(q, e)| format!("{q}^{e}")).collect();
        format!(
            "format = {FORMAT}\nkind = {}\nL = {}\na = {}\nb = {}\n{j}A = {}\nB = {}\nx = {}\ny = {}\ns = {}\ndigits = {}\nfound = {}\nseconds = {}\nprogram = {}\n",
            self.kind,
            self.params.l,
            self.params.a,
            self.params.b,
            self.a_coef,
            self.b_coef,
            self.x,
            self.y,
            s.join(" "),
            self.digits,
            self.found_utc,
            self.seconds,
            self.program
        )
    }

    /// Parse the text strictly (see the module notes); any fault is an error.
    pub fn from_text(text: &str) -> Result<CmCertificate> {
        const ALL: [&str; 15] = ["format", "kind", "L", "a", "b", "j", "A", "B", "x", "y", "s", "digits", "found", "seconds", "program"];
        let mut vals: [Option<&str>; 15] = [None; 15];
        for line in text.lines().map(str::trim).filter(|l| !l.is_empty()) {
            let (key, val) = line.split_once(" = ").ok_or_else(|| format!("bad line: {line}"))?;
            let i = ALL.iter().position(|&k| k == key).ok_or_else(|| format!("unknown key: {key}"))?;
            if vals[i].replace(val).is_some() {
                return Err(format!("repeated key: {key}"));
            }
        }
        let get = |i: usize| vals[i].ok_or_else(|| format!("missing key: {}", ALL[i]));
        if get(0)? != FORMAT {
            return Err(format!("unknown format: {}", get(0)?));
        }
        let name = get(1)?;
        let kind = spiral_by_name(name).ok_or_else(|| format!("unknown kind: {name}"))?;
        let j = if kind.has_j() {
            u32::try_from(plain_u64(get(5)?, "j")?).map_err(|_| "bad j".to_string())?
        } else {
            if vals[5].is_some() {
                return Err(format!("a {name} certificate has no key j"));
            }
            0
        };
        let l = u32::try_from(plain_u64(get(2)?, "L")?).map_err(|_| "bad L".to_string())?;
        let params = SpiralParams { l, a: plain_i64(get(3)?, "a")?, b: plain_i64(get(4)?, "b")?, j };
        let mut factors = Vec::new();
        let s = get(10)?;
        if s.is_empty() {
            return Err("s has no factors".into());
        }
        for item in s.split(' ') {
            let (q, e) = item.split_once('^').ok_or_else(|| format!("bad factor: {item}"))?;
            factors.push((plain_integer(q, "q")?, plain_u64(e, "e")?));
        }
        let seconds: f64 = get(13)?.parse().map_err(|_| format!("bad seconds: {}", get(13).unwrap_or_default()))?;
        if !seconds.is_finite() || seconds < 0.0 {
            return Err("bad seconds".into());
        }
        Ok(CmCertificate {
            kind: kind.name().to_string(),
            params,
            a_coef: plain_integer(get(6)?, "A")?,
            b_coef: plain_integer(get(7)?, "B")?,
            x: plain_integer(get(8)?, "x")?,
            y: plain_integer(get(9)?, "y")?,
            factors,
            digits: plain_u64(get(11)?, "digits")?,
            found_utc: get(12)?.to_string(),
            seconds,
            program: get(14)?.to_string(),
        })
    }
}

/// ASCII digits, no leading zero but "0" itself.
fn plain_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()) && (s == "0" || !s.starts_with('0'))
}

fn plain_integer(s: &str, what: &str) -> Result<Integer> {
    if !plain_digits(s) {
        return Err(format!("bad {what}: {s}"));
    }
    s.parse().map_err(|_| format!("bad {what}: {s}"))
}

fn plain_u64(s: &str, what: &str) -> Result<u64> {
    if !plain_digits(s) {
        return Err(format!("bad {what}: {s}"));
    }
    s.parse().map_err(|_| format!("bad {what}: {s}"))
}

fn plain_i64(s: &str, what: &str) -> Result<i64> {
    let (neg, digits) = match s.strip_prefix('-') {
        Some(d) => (true, d),
        None => (false, s),
    };
    if !plain_digits(digits) || (neg && digits == "0") {
        return Err(format!("bad {what}: {s}"));
    }
    let v: i64 = digits.parse().map_err(|_| format!("bad {what}: {s}"))?;
    Ok(if neg { -v } else { v })
}

/// Checks a certificate (see the module notes): Ok(N) when every hypothesis of the theorem holds, else the reason.
pub fn verify_cm_certificate(c: &CmCertificate) -> std::result::Result<Integer, String> {
    let kind = spiral_by_name(&c.kind).ok_or("unknown kind")?;
    kind.check(&c.params)?;
    let n = kind.value(&c.params);
    if c.digits != kind.digits(&c.params) {
        return Err(format!("digits = {} but N has {}", c.digits, kind.digits(&c.params)));
    }
    verify_on(&n, &c.a_coef, &c.b_coef, &c.x, &c.y, &c.factors)?;
    Ok(n)
}

/// The theorem's hypotheses for a given N (see the module notes): Ok when every one holds, else the reason. The
/// certificate's check computes N from the form first; the tests also put forged data for any N to this function.
pub fn verify_on(n: &Integer, a: &Integer, b: &Integer, x: &Integer, y: &Integer, factors: &[(Integer, u64)]) -> std::result::Result<(), String> {
    if *n < 5 || n.is_even() || n.is_divisible_u(3) {
        return Err("N is below 5 or shares a factor with 6".into());
    }
    let n = n.clone();
    if [a, b, x, y].iter().any(|v| **v < 0 || **v >= n) {
        return Err("A, B, x and y must lie in [0, N)".into());
    }
    let rhs = Integer::from(x.square_ref()) * x + Integer::from(a * x) + b;
    if !(Integer::from(y.square_ref()) - rhs).is_divisible(&n) {
        return Err("the point is not on the curve".into());
    }
    let disc = Integer::from(a.square_ref()) * a * 4u32 + Integer::from(b.square_ref()) * 27u32;
    if Integer::from(disc.gcd_ref(&n)) != 1 {
        return Err("4A^3 + 27B^2 is not prime to N".into());
    }
    if factors.is_empty() {
        return Err("s has no factors".into());
    }
    // Sizes first: s >= ∏ 2^(e·(bits(q) − 1)), refused above 4N before s is built.
    let nbits = u64::from(n.significant_bits());
    let mut low_bits = 0u64;
    for (i, (q, e)) in factors.iter().enumerate() {
        if *e < 1 {
            return Err(format!("the exponent of {q} must be at least 1"));
        }
        if i > 0 && *q <= factors[i - 1].0 {
            return Err("the factors of s must be in increasing order, none repeated".into());
        }
        let qb = u64::from(q.significant_bits()).saturating_sub(1);
        low_bits = low_bits.saturating_add(e.saturating_mul(qb));
        if low_bits > nbits + 2 {
            return Err("s is larger than 4N".into());
        }
    }
    let mut s = Integer::from(1);
    let mut r = Integer::from(1);
    for (q, e) in factors {
        if !proved_small_prime(q) {
            return Err(format!("{q} is not proved prime (trial division below 10^12, the 13-base strong test below psi_13)"));
        }
        let e = u32::try_from(*e).map_err(|_| "s is larger than 4N".to_string())?;
        s *= Integer::from(q.pow(e));
        r *= q;
        if s > Integer::from(&n << 2u32) {
            return Err("s is larger than 4N".into());
        }
    }
    if !bound_ok(&s, &n) {
        return Err("s does not exceed (N^(1/4) + 1)^2".into());
    }
    let k = Integer::from(&s / &r);
    let t = if k == 1 {
        (x.clone(), y.clone())
    } else {
        to_affine(jac_mul(&k, x, y, a, &n), &n).map_err(|_| "[s/r]P has a Z that is not a unit mod N".to_string())?
    };
    let t: Point = Some(t);
    for (q, _) in factors {
        let m = Integer::from(&r / q);
        match ec_mul(&m, &t, a, &n) {
            Ok(Some(_)) => {}
            Ok(None) => return Err(format!("[s/{q}]P is the zero point")),
            Err(Composite(why)) => return Err(format!("N is composite: {why}")),
        }
    }
    match ec_mul(&r, &t, a, &n) {
        Ok(None) => Ok(()),
        Ok(Some(_)) => Err("[s]P is not the zero point".into()),
        Err(Composite(why)) => Err(format!("N is composite: {why}")),
    }
}

/// Parses and checks a certificate's text; every fault, error or panic is a refusal (Err with the reason).
pub fn check_text(text: &str) -> std::result::Result<CmCertificate, String> {
    let run = || -> std::result::Result<CmCertificate, String> {
        let c = CmCertificate::from_text(text)?;
        verify_cm_certificate(&c)?;
        Ok(c)
    };
    match std::panic::catch_unwind(run) {
        Ok(r) => r,
        Err(_) => Err("the check stopped on an internal error (refused)".into()),
    }
}

// ---------------------------------------------------------------------------------------------------------
// The probable-prime test.

/// Fermat's test 3^(N−1) ≡ 1 (mod N) with the Gerbicz–Li check (see the module notes): Ok(true) for a probable prime.
/// `fault`: a step index (one squaring or multiplication by 3 over the whole run) whose result gets 1 added, once, to
/// show that the check catches it.
pub fn prp_checked(n: &Integer, fault: Option<u64>) -> Result<(bool, CheckStats)> {
    let mut st = CheckStats::default();
    if *n < 5 {
        return Ok((*n == 2 || *n == 3, st));
    }
    let e = Integer::from(n - 1u32);
    let nb = u64::from(e.significant_bits());
    let bsz = (nb as f64).sqrt().ceil().max(1.0) as u64;
    let blocks = nb.div_ceil(bsz);
    let total = blocks * bsz;
    let block = |k: u64| -> Integer {
        let shift = (total - (k + 1) * bsz) as u32;
        Integer::from(&e >> shift).keep_bits(bsz as u32)
    };
    let mut fault = fault;
    let mut done = 0u64;
    let step = |y: &mut Integer, c: &Integer, done: &mut u64, fault: &mut Option<u64>| {
        for i in (0..bsz as u32).rev() {
            y.square_mut();
            *y %= n;
            if c.get_bit(i) {
                *y *= 3u32;
                *y %= n;
            }
            if *fault == Some(*done) {
                *fault = None;
                *y += 1u32;
                *y %= n;
            }
            *done += 1;
        }
    };
    let mut x = Integer::from(1);
    let mut k = 0u64;
    while k < blocks {
        let seg = bsz.min(blocks - k);
        let mut tries = 0;
        loop {
            let u = x.clone();
            let (mut y, mut d, mut d_prev) = (u.clone(), u.clone(), u.clone());
            let mut csum = Integer::new();
            for t in 0..seg {
                let c = block(k + t);
                step(&mut y, &c, &mut done, &mut fault);
                csum += &c;
                d_prev.clone_from(&d);
                d *= &y;
                d %= n;
            }
            let mut z = d_prev;
            for _ in 0..bsz {
                z.square_mut();
                z %= n;
            }
            z *= &u;
            z %= n;
            z *= Integer::from(3).pow_mod(&csum, n).map_err(|_| "pow_mod")?;
            z %= n;
            st.checks += 1;
            if z == d {
                x = y;
                break;
            }
            st.failures += 1;
            tries += 1;
            if tries >= MAX_RETRIES {
                return Err(format!("the Gerbicz-Li check failed {tries} times in a row on the same blocks"));
            }
        }
        k += seg;
    }
    Ok((x == 1, st))
}

// ---------------------------------------------------------------------------------------------------------
// The prover.

/// What the prover did: points tried, twists tried, and whether the twist of the residue rule gave the proof.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ProveStats {
    pub points: u32,
    pub twists: u32,
    pub rule_twist: bool,
}

/// The prover's outcome.
#[derive(Clone, Debug)]
pub enum CmOutcome {
    /// A certificate that [`verify_cm_certificate`] accepts.
    Proved { cert: Box<CmCertificate>, stats: ProveStats },
    /// No certificate: the reason, and whether the arithmetic showed N composite.
    NotProved { reason: String, composite: bool, stats: ProveStats },
}

fn product(f: &[(u64, u64)]) -> Integer {
    f.iter().map(|&(q, e)| Integer::from(q).pow(e as u32)).product()
}

/// What Cipolla's method gave.
#[derive(Debug, PartialEq)]
enum Root {
    /// A root (for a prime N and Jacobi (v/N) = 1 a true root; the caller squares it back).
    Found(Integer),
    /// A step showed N composite: a t whose t² − v has Jacobi symbol 0 mod N, so a common factor with N.
    Composite,
    /// No t up to 10,000 gave a non-residue t² − v. For a prime N each t does with chance about 1/2, so this is
    /// all but impossible for a prime, but it shows nothing: N is left undecided ("not proved").
    GaveUp,
}

/// The prover's reason and composite flag when [`cipolla`] gave no root.
fn no_root(r: Root) -> (String, bool) {
    match r {
        Root::Composite => ("N is composite: no square root".into(), true),
        _ => ("not proved: Cipolla's square root found no non-residue t^2 - v for t up to 10,000".into(), false),
    }
}

/// A square root of v mod N by Cipolla's method; see [`Root`].
fn cipolla(v: &Integer, n: &Integer) -> Root {
    let mut t = Integer::from(1);
    let w = loop {
        let w = md(Integer::from(t.square_ref()) - v, n);
        if w == 0 {
            return Root::Found(t);
        }
        match w.jacobi(n) {
            -1 => break w,
            0 => return Root::Composite,
            _ => t += 1u32,
        }
        if t > 10_000 {
            return Root::GaveUp;
        }
    };
    // (t + √w)^((N+1)/2) in F_N[√w].
    let e = Integer::from(n + 1u32) >> 1u32;
    let (mut ra, mut rb) = (Integer::from(1), Integer::new());
    let (mut ba, mut bb) = (t, Integer::from(1));
    for i in 0..e.significant_bits() {
        if e.get_bit(i) {
            let na = md(Integer::from(&ra * &ba) + Integer::from(&rb * &bb) * &w, n);
            let nb = md(Integer::from(&ra * &bb) + Integer::from(&rb * &ba), n);
            (ra, rb) = (na, nb);
        }
        let na = md(Integer::from(ba.square_ref()) + Integer::from(bb.square_ref()) * &w, n);
        let nb = md(Integer::from(&ba * &bb) << 1u32, n);
        (ba, bb) = (na, nb);
    }
    Root::Found(ra)
}

/// Proves N = the number of `kind` with these parameters prime, or says why not; see the module notes. Err only for
/// parameters outside the kind.
pub fn prove(kind: &SpiralKind, p: &SpiralParams, seconds: f64) -> Result<CmOutcome> {
    kind.check(p)?;
    let mut st = ProveStats::default();
    let n = kind.value(p);
    let not = |reason: String, composite: bool, st: ProveStats| Ok(CmOutcome::NotProved { reason, composite, stats: st });
    if n < 5 || n.is_even() || n.is_divisible_u(3) {
        return not("N is below 5 or shares a factor with 6".into(), n > 3, st);
    }
    let ex = kind.exponent(p);
    let e = product(&ex);
    if !bound_ok(&e, &n) {
        return not(
            format!(
                "not proved by this method: the largest order a point can have, e(Lambda) (about 10^{:.1}), does not \
                 exceed (N^(1/4) + 1)^2 (about 10^{:.1}); {}",
                e.significant_bits() as f64 * std::f64::consts::LOG10_2,
                n.significant_bits() as f64 * std::f64::consts::LOG10_2 / 2.0,
                kind.line_note()
            ),
            false,
            st,
        );
    }
    // The image r of i (or ω) mod N: π = p0 + p1·(i or ω) ≡ 0, so r = −p0/p1.
    let (p0, p1) = kind.pi(p);
    let twelve = Integer::from(12);
    let (pm0, pm1) = (md(p0.clone(), &twelve).to_i64().unwrap_or(0), md(p1.clone(), &twelve).to_i64().unwrap_or(0));
    let p1m = md(p1, &n);
    let Ok(p1i) = p1m.clone().invert(&n) else {
        return not("not proved: the imaginary part of pi is not prime to N".into(), p1m != 0, st);
    };
    let r = md(-(md(p0, &n) * p1i), &n);
    let image = |u: (i64, i64)| md(Integer::from(u.0) + Integer::from(u.1) * &r, &n);
    let n1 = Integer::from(&n - 1u32);
    let (order, target) = if kind.gaussian() {
        // u₀ with u₀·π primary: v0 + v1 ≡ 1 and v0 − v1 ≡ 1 (mod 4).
        let units = [(1i64, 0i64), (0, 1), (-1, 0), (0, -1)];
        let u0 = units.iter().copied().find(|&(ua, ub)| {
            let (v0, v1) = (ua * pm0 - ub * pm1, ua * pm1 + ub * pm0);
            (v0 + v1 - 1).rem_euclid(4) == 0 && (v0 - v1 - 1).rem_euclid(4) == 0
        });
        let Some(u0) = u0 else { return not("not proved: no unit makes pi primary".into(), false, st) };
        (4u32, image(u0))
    } else {
        // u₀ with u₀·π ≡ 2 (mod 3), target the image of −ω·u₀.
        let units = [(1i64, 0i64), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)];
        let u0 = units.iter().copied().find(|&(ua, ub)| {
            let (v0, v1) = (ua * pm0 - ub * pm1, ua * pm1 + ub * pm0 - ub * pm1);
            v0.rem_euclid(3) == 2 && v1.rem_euclid(3) == 0
        });
        let Some((ua, ub)) = u0 else { return not("not proved: no unit makes pi primary".into(), false, st) };
        // −ω·(ua + ub·ω) = −ua·ω − ub·ω² = ub + (ub − ua)·ω.
        (6u32, image((ub, ub - ua)))
    };
    // g with ψ(g) = g^((N−1)/order) of order exactly `order`.
    let ex_root = Integer::from(&n1 / order);
    let psi = |g: &Integer| g.clone().pow_mod(&ex_root, &n).unwrap_or_default();
    let mut found = None;
    for g in 2u32..400 {
        let gi = Integer::from(g);
        let v = psi(&gi);
        let half = md(v.clone().pow_mod(&Integer::from(order / 2), &n).unwrap_or_default(), &n);
        if half == n1 && (order == 4 || v != n1) {
            found = Some((gi, v));
            break;
        }
        if Integer::from(half.square_ref()) % &n != 1 {
            return not("N is composite: Fermat's test fails".into(), true, st);
        }
    }
    let Some((g, gv)) = found else { return not("not proved: no base of order 4 or 6 found".into(), false, st) };
    // The power t of g whose class is the rule's: ψ(g)^t ≡ target (Gaussian), ≡ target·ψ(4)^(−1) (Eisenstein).
    let want = if order == 4 {
        target
    } else {
        let p4 = psi(&Integer::from(4));
        match p4.invert(&n) {
            Ok(i) => md(target * i, &n),
            Err(_) => return not("N is composite".into(), true, st),
        }
    };
    let mut pw = Integer::from(1);
    let mut rule_t = None;
    for t in 0..order {
        if pw == want {
            rule_t = Some(t);
            break;
        }
        pw = md(pw * &gv, &n);
    }
    let Some(rule_t) = rule_t else { return not("N is composite: the roots of unity disagree".into(), true, st) };
    let caps: Vec<u64> = ex.iter().map(|&(_, a)| a.min(CAP)).collect();
    let c_all: Integer = ex.iter().zip(&caps).map(|(&(q, _), &c)| Integer::from(q).pow(c as u32)).product();
    let kk = Integer::from(&e / &c_all);
    for dt in 0..order {
        let t = (rule_t + dt) % order;
        st.twists += 1;
        let d = g.clone().pow_mod(&Integer::from(t), &n).unwrap_or_default();
        let (a_coef, b_coef) = if kind.gaussian() { (md(-d, &n), Integer::new()) } else { (Integer::new(), d) };
        let points = if dt == 0 { POINTS } else { FALLBACK_POINTS };
        let mut tried = 0;
        let mut xv = 0u32;
        'points: while tried < points && xv < 100_000 {
            xv += 1;
            let x = Integer::from(xv);
            let rhs = md(Integer::from(x.square_ref()) * &x + Integer::from(&a_coef * &x) + &b_coef, &n);
            if rhs == 0 {
                continue;
            }
            match rhs.jacobi(&n) {
                1 => {}
                0 => return not("N is composite: a common factor turned up".into(), true, st),
                _ => continue,
            }
            let y = match cipolla(&rhs, &n) {
                Root::Found(y) => y,
                other => {
                    let (reason, composite) = no_root(other);
                    return not(reason, composite, st);
                }
            };
            if md(Integer::from(y.square_ref()) - &rhs, &n) != 0 {
                return not("N is composite: a square root does not square back".into(), true, st);
            }
            tried += 1;
            st.points += 1;
            let tp = if kk == 1 { Ok((x.clone(), y.clone())) } else { to_affine(jac_mul(&kk, &x, &y, &a_coef, &n), &n) };
            let tp = match tp {
                Ok(t) => t,
                Err(gz) if gz == n => continue 'points,
                Err(_) => return not("N is composite: a factor turned up".into(), true, st),
            };
            let tpt: Point = Some(tp);
            match ec_mul(&c_all, &tpt, &a_coef, &n) {
                Ok(None) => {}
                Ok(Some(_)) => break 'points,
                Err(Composite(w)) => return not(format!("N is composite: {w}"), true, st),
            }
            // The exact order of P from T = [e/C]P.
            let mut fac: Vec<(Integer, u64)> = Vec::new();
            for (i, &(q, a_q)) in ex.iter().enumerate() {
                let qc = Integer::from(q).pow(caps[i] as u32);
                let mut u = match ec_mul(&Integer::from(&c_all / &qc), &tpt, &a_coef, &n) {
                    Ok(u) => u,
                    Err(Composite(w)) => return not(format!("N is composite: {w}"), true, st),
                };
                let mut f = 0u64;
                while u.is_some() && f <= caps[i] {
                    u = match ec_mul(&Integer::from(q), &u, &a_coef, &n) {
                        Ok(u) => u,
                        Err(Composite(w)) => return not(format!("N is composite: {w}"), true, st),
                    };
                    f += 1;
                }
                if f > caps[i] {
                    break 'points;
                }
                if f >= 1 {
                    fac.push((Integer::from(q), a_q - caps[i] + f));
                } else if caps[i] < a_q {
                    continue 'points;
                }
            }
            let s: Integer = fac.iter().map(|(q, e)| Integer::from(q.pow(*e as u32))).product();
            if !bound_ok(&s, &n) {
                continue 'points;
            }
            st.rule_twist = dt == 0;
            let cert = CmCertificate {
                kind: kind.name().to_string(),
                params: *p,
                a_coef: a_coef.clone(),
                b_coef: b_coef.clone(),
                x,
                y,
                factors: fac,
                digits: kind.digits(p),
                found_utc: crate::proof::utc_now(),
                seconds,
                program: format!("kt {}", env!("CARGO_PKG_VERSION")),
            };
            return match verify_cm_certificate(&cert) {
                Ok(_) => Ok(CmOutcome::Proved { cert: Box::new(cert), stats: st }),
                Err(why) => not(format!("not proved: the certificate found did not pass the check ({why})"), why.contains("composite"), st),
            };
        }
    }
    not("not proved by this method: no point of large enough order was found on any twist".into(), false, st)
}

/// Writes the certificate of a find to `path`, reads it back and checks it: Ok only then; otherwise the file is
/// renamed `<path>.failed` (if it was written) and an error is returned.
pub fn prove_find(cert: &CmCertificate, path: &Path) -> Result<()> {
    crate::search::write_atomic(path, cert.to_text().as_bytes())?;
    let back = std::fs::read_to_string(path).map_err(|e| e.to_string()).and_then(|s| check_text(&s));
    match back {
        Ok(b) if b.kind == cert.kind && b.params == cert.params => Ok(()),
        other => {
            let mut failed = path.as_os_str().to_owned();
            failed.push(".failed");
            let _ = crate::search::rename_retry(path, Path::new(&failed));
            Err(match other {
                Err(e) => format!("certificate {} does not check: {e}", path.display()),
                Ok(_) => format!("certificate {} is of another number", path.display()),
            })
        }
    }
}

/// The form of a kind as the prototype names it, for the agreement tests.
pub fn prototype_form(kind: &SpiralKind) -> &'static str {
    match kind.form() {
        SpiralForm::Spiral | SpiralForm::Mult => "spiral",
        SpiralForm::Mirror => "mirror",
        SpiralForm::Eisenstein => "eisenstein",
    }
}

#[cfg(test)]
mod tests;
