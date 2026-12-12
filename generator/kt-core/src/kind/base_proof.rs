//! Tests and proofs of the base family's members with GMP on the processor, and their certificate
//! `kt-base-cert-1` (see the notes of [`crate::kind::base`] for the numbers).
//!
//! **The probable-prime test** before a proof: Fermat to base 3, 3^(N−1) ≡ 1 (mod N) with GMP's `pow_mod`. No member
//! is divisible by 3 (b^(2^n) + 1 with b even is 2 mod 3 or 1 mod 3; N₊ ≡ 1; N₋ never 0 mod 3), so a prime always
//! passes.
//!
//! **The factored parts.** Every proof uses a part F of N − 1 or N + 1 whose prime factors are all known, found by
//! trial division of b, b − 1 and b + 1 (each at most 2^32):
//!
//! * b^(2^n) + 1: F = b^(2^n) = N − 1 itself;
//! * N₊ = x² − x + 1: F = x = b^(2^(n−1)), which divides N₊ − 1 = x(x − 1), and F² = x² > N₊;
//! * N₋ = x² − x − 1: F = x·(b² − 1), which divides N₋ + 1 = x(x − 1) since b² − 1 divides x − 1 = b^(2^(n−1)) − 1
//!   for n >= 2; then (F − 1)² >= (3x − 1)² > N₋ for every b >= 2. (The design's F = x(b − 1) falls short at
//!   b = 2, where b − 1 = 1; the factor b + 1 mends that.)
//!
//! **N − 1: Pocklington's theorem** (Brillhart, Lehmer and Selfridge 1975, Theorem 4 and its corollary; as in
//! Crandall and Pomerance, *Prime Numbers*, Theorem 4.1.4). Let N − 1 = F·R with every prime q dividing F known.
//! If for each such q there is an a_q with a_q^(N−1) ≡ 1 (mod N) and gcd(a_q^((N−1)/q) − 1, N) = 1, then every
//! prime factor p of N is ≡ 1 (mod F). If moreover F² > N, N is prime (a composite N has a prime factor p <= √N,
//! but p >= F + 1 > √N). Why, in short: for p | N the order of a_q mod p divides N − 1 and not (N − 1)/q, so it
//! holds the full power of q in N − 1, and it divides p − 1.
//!
//! **N + 1: Morrison's theorem** (Morrison 1975; BLS 1975, Theorem 16), as used here with one Lucas sequence for every
//! q: let N + 1 = F·R with every prime q dividing F known, N odd, Lucas parameters P, Q with D = P² − 4Q and
//! gcd(N, QD) = 1. If U_(N+1) ≡ 0 (mod N) and gcd(U_((N+1)/q), N) = 1 for every q, every prime factor p of N is
//! ≡ ±1 (mod F); if moreover (F − 1)² > N, N is prime (p >= F − 1 > √N). Why (my own derivation, checked against the
//! statement): for p | N let α, β be the roots of X² − PX + Q in GF(p²) and ω = α/β (Q ≢ 0 and D ≢ 0 mod p).
//! U_k ≡ 0 (mod p) exactly when ω^k = 1. So the order of ω divides N + 1 and not (N + 1)/q: it holds the full power
//! of each q of F. And ω^(p−(D/p)) = 1 (Frobenius: α^p = β when (D/p) = −1; α, β in GF(p) when (D/p) = 1), so F
//! divides p ∓ 1. One sequence for all q is the special case of the theorem's per-q sequences.
//!
//! **Choice of P and Q.** The program takes the first Q >= 2 with Jacobi (Q/N) = −1 and then the first P >= 1 with
//! (D/N) = −1. For a prime N, ω = α^(1−N) in GF(N²) has order (N + 1)/gcd(N + 1, t) where α = g^t for a generator
//! g, and Q = α^(N+1) is a square mod N exactly when t is even: so with Q a square (Q = 1, as first planned) the
//! order of ω never holds the full power of 2 and the condition for q = 2 always fails. (D/N) = −1 is what makes
//! U_(N+1) ≡ 0 for a prime N. The certificate states P and Q; the check requires (D/N) = −1 and gcd(N, QD) = 1.
//!
//! **Cost.** With L the product of the distinct q: N − 1: one full power H = a^((N−1)/L), then a^(N−1) = H^L and
//! a^((N−1)/q) = H^(L/q), small powers; a base that fails some q is replaced for that q by the next base. N + 1:
//! one Lucas chain to m = (N+1)/L, then U_(jm)(P, Q) = U_m · U_j(V_m, Q^m) for j = L and L/q (short chains). The
//! re-check ([`verify_base_certificate`]) does neither short cut: it runs each power and each chain in full.
//!
//! **Threads.** Those full-length calculations of the re-check are independent, and
//! [`verify_base_certificate_with`] runs them side by side on at most the threads it is given (the same list of
//! conditions as on one thread). The prover makes Q^m of its N + 1 proof beside the long chain when it runs on a
//! worker of the caller's rayon pool, and one after the other otherwise.

use crate::family::Result;
use crate::kind::base::{base_by_name, digits_of, BaseKind, BaseMember, N_MAX};
use rug::ops::Pow;
use rug::Integer;
use std::path::Path;

/// The largest base a or Lucas parameter P tried before a proof gives up.
pub const MAX_BASE: u32 = 1000;

/// Fermat probable-prime test to base 3 with GMP; exact for N <= 3.
pub fn prp(v: &Integer) -> bool {
    if *v <= 3u32 {
        return *v >= 2u32;
    }
    let e = Integer::from(v - 1u32);
    Integer::from(3u32).pow_mod(&e, v).is_ok_and(|r| r == 1u32)
}

/// The prime factorisation of v >= 1 by trial division, primes increasing.
pub fn trial_factor(mut v: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= v {
        if v.is_multiple_of(d) {
            let mut e = 0;
            while v.is_multiple_of(d) {
                v /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if v > 1 {
        out.push((v, 1));
    }
    out
}

/// The distinct primes of several numbers, increasing.
fn primes_of(values: &[u64]) -> Vec<u64> {
    let mut ps: Vec<u64> = values.iter().flat_map(|&v| trial_factor(v).into_iter().map(|(p, _)| p)).collect();
    ps.sort_unstable();
    ps.dedup();
    ps
}

/// The member's number, the number its proof factors (N − 1 or N + 1), and F with its primes.
fn proof_numbers(m: BaseMember, b: u64, n: u32) -> (Integer, Integer, FactoredPart) {
    let v = m.value(b, n);
    let around = if m.by_n_minus_1() { Integer::from(&v - 1u32) } else { Integer::from(&v + 1u32) };
    (v, around, factored_part(m, b, n))
}

/// Whether F divides N ∓ 1 and is large enough for the theorem: F² > N (N − 1), (F − 1)² > N (N + 1).
fn part_suffices(m: BaseMember, v: &Integer, around: &Integer, f: &Integer) -> bool {
    let big = if m.by_n_minus_1() { Integer::from(f * f) } else { Integer::from(f - 1u32).square() };
    *f > 0u32 && around.is_divisible(f) && big > *v
}

/// The fully factored part F of N − 1 (or of N + 1 for N₋) that a member's proof uses; see the module notes.
#[derive(Clone, Debug, PartialEq)]
pub struct FactoredPart {
    pub f: Integer,
    /// The distinct primes of F, increasing.
    pub primes: Vec<u64>,
    /// F as the certificate writes it: "b^(2^n)", "b^(2^(n-1))", "b^(2^(n-1))*(b^2-1)".
    pub text: &'static str,
}

/// The factored part of the member at b and n.
pub fn factored_part(m: BaseMember, b: u64, n: u32) -> FactoredPart {
    match m {
        BaseMember::GFermat => {
            FactoredPart { f: Integer::from(b).pow(1u32 << n), primes: primes_of(&[b]), text: "b^(2^n)" }
        }
        BaseMember::CycloPlus => {
            FactoredPart { f: Integer::from(b).pow(1u32 << (n - 1)), primes: primes_of(&[b]), text: "b^(2^(n-1))" }
        }
        BaseMember::CycloMinus => FactoredPart {
            f: Integer::from(b).pow(1u32 << (n - 1)) * (Integer::from(b).square() - 1u32),
            primes: primes_of(&[b, b - 1, b + 1]),
            text: "b^(2^(n-1))*(b^2-1)",
        },
    }
}

/// How a member was proved: the base a_q for each prime q of F (Pocklington), or the Lucas parameters P and Q
/// (Morrison).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MemberProof {
    Pocklington(Vec<(u64, u32)>),
    Morrison { p: u32, q: u32 },
}

/// The outcome of [`prove_member`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    Prime(MemberProof),
    Composite,
}

/// Proves the member at b and n prime, or finds it composite (an error only when no base or parameter below
/// [`MAX_BASE`] serves, which for a prime is not expected).
pub fn prove_member(m: BaseMember, b: u64, n: u32) -> Result<Verdict> {
    if b < 2 || n < m.min_n() || n > N_MAX || b >= 1 << 32 {
        return Err(format!("{}: b = {b}, n = {n} is outside 2 <= b < 2^32, {} <= n <= {N_MAX}", m.label(), m.min_n()));
    }
    let (v, around, fp) = proof_numbers(m, b, n);
    if v.is_even() {
        return Ok(Verdict::Composite);
    }
    if !part_suffices(m, &v, &around, &fp.f) {
        return Err(format!("{}: the factored part does not suffice at b = {b}, n = {n}", m.label()));
    }
    let l: Integer = fp.primes.iter().map(|&q| Integer::from(q)).product();
    let rest = Integer::from(&around / &l);
    if m.by_n_minus_1() {
        pocklington(&v, &rest, &l, &fp.primes)
    } else {
        morrison(&v, &rest, &l, &fp.primes)
    }
}

/// gcd(x, N) for the theorems: Some(true) when 1, Some(false) when N (try another base), None for a proper factor.
fn gcd_is_one(x: &Integer, v: &Integer) -> Option<bool> {
    let g = Integer::from(x.gcd_ref(v));
    if g == 1u32 {
        Some(true)
    } else if g == *v {
        Some(false)
    } else {
        None
    }
}

/// The N − 1 proof with N − 1 = rest·L (see the module notes).
fn pocklington(v: &Integer, rest: &Integer, l: &Integer, qs: &[u64]) -> Result<Verdict> {
    let mut wit: Vec<Option<u32>> = vec![None; qs.len()];
    for a in 2..=MAX_BASE {
        if wit.iter().all(Option::is_some) {
            break;
        }
        if Integer::from(a).is_divisible(v) {
            continue; // a ≡ 0 only for a tiny N
        }
        let h = Integer::from(a).pow_mod(rest, v).map_err(|_| "pow_mod".to_string())?;
        if Integer::from(h.pow_mod_ref(l, v).ok_or("pow_mod")?) != 1u32 {
            return Ok(Verdict::Composite);
        }
        for (i, &q) in qs.iter().enumerate() {
            if wit[i].is_some() {
                continue;
            }
            let t = Integer::from(h.pow_mod_ref(&Integer::from(l / q), v).ok_or("pow_mod")?) - 1u32;
            match gcd_is_one(&t, v) {
                Some(true) => wit[i] = Some(a),
                Some(false) => {}
                None => return Ok(Verdict::Composite),
            }
        }
    }
    let w: Option<Vec<(u64, u32)>> = qs.iter().zip(&wit).map(|(&q, a)| a.map(|a| (q, a))).collect();
    w.map(|w| Verdict::Prime(MemberProof::Pocklington(w)))
        .ok_or_else(|| format!("no base below {MAX_BASE} meets Pocklington's conditions for every prime of F"))
}

/// Jacobi (x/N) for the parameter search: Some(symbol), or None when x shares a proper factor with N (composite).
fn symbol(x: &Integer, v: &Integer) -> Option<i32> {
    match x.jacobi(v) {
        0 if !x.is_divisible(v) => None,
        j => Some(j),
    }
}

/// The N + 1 proof with N + 1 = rest·L (see the module notes): Q >= 2 with (Q/N) = −1, then P >= 1 with
/// (D/N) = −1; a pair that fails the gcd for some q is replaced by the next.
fn morrison(v: &Integer, rest: &Integer, l: &Integer, qs: &[u64]) -> Result<Verdict> {
    for q in 2..=MAX_BASE {
        let qi = Integer::from(q);
        match symbol(&qi, v) {
            None => return Ok(Verdict::Composite),
            Some(-1) => {}
            Some(_) => continue,
        }
        // Q^m, made beside the first long chain of this Q (see `beside`).
        let mut qm: Option<Integer> = None;
        'p: for p in 1..=MAX_BASE {
            let pi = Integer::from(p);
            let d = Integer::from(&pi * &pi) - Integer::from(&qi * 4u32);
            match symbol(&d, v) {
                None => return Ok(Verdict::Composite),
                Some(-1) => {}
                Some(_) => continue,
            }
            let (um, vm) = match &qm {
                Some(_) => lucas_uv(&pi, &qi, rest, v),
                None => {
                    let (power, chain) = beside(|| qi.pow_mod_ref(rest, v).map(Integer::from), || lucas_uv(&pi, &qi, rest, v));
                    qm = Some(power.ok_or("pow_mod")?);
                    chain
                }
            };
            let qm = qm.as_ref().expect("made above");
            // U_(N+1) = U_m · U_L(V_m, Q^m), U_((N+1)/q) = U_m · U_(L/q)(V_m, Q^m).
            let (ul, _) = lucas_uv(&vm, qm, l, v);
            if !Integer::from(&um * &ul).is_divisible(v) {
                return Ok(Verdict::Composite);
            }
            for &f in qs {
                let (uf, _) = lucas_uv(&vm, qm, &Integer::from(l / f), v);
                match gcd_is_one(&Integer::from(&um * &uf).modulo(v), v) {
                    Some(true) => {}
                    Some(false) => continue 'p,
                    None => return Ok(Verdict::Composite),
                }
            }
            return Ok(Verdict::Prime(MemberProof::Morrison { p, q }));
        }
    }
    Err(format!("no P and Q below {MAX_BASE} meet Morrison's conditions"))
}

/// Two independent calculations: side by side when called on a worker of a rayon pool (so within the threads the
/// caller's pool allows), else one after the other on this thread (no pool is started for them).
fn beside<A: Send, B: Send>(a: impl FnOnce() -> A + Send, b: impl FnOnce() -> B + Send) -> (A, B) {
    if rayon::current_thread_index().is_some() {
        rayon::join(a, b)
    } else {
        (a(), b())
    }
}

/// Runs `f` on a pool of its own of `threads` workers, so that the prover's side-by-side parts (see [`beside`]) use
/// at most that many; with `threads` <= 1 on this thread, where they run one after the other.
pub fn on_threads<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> Result<R> {
    if threads <= 1 {
        return Ok(f());
    }
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| format!("thread pool: {e}"))?;
    Ok(pool.install(f))
}

/// x/2 mod the odd n, for 0 <= x < n.
fn half(mut x: Integer, n: &Integer) -> Integer {
    if x.is_odd() {
        x += n;
    }
    x >> 1
}

/// (U_k, V_k) of the Lucas sequences with parameters P, Q, mod the odd modulus `n`, for k >= 0.
///
/// The binary chain from the top bit: U_(2j) = U_j V_j, V_(2j) = V_j² − 2Q^j, and for a set bit
/// U_(2j+1) = (P U_(2j) + V_(2j))/2, V_(2j+1) = (D U_(2j) + P V_(2j))/2 with D = P² − 4Q.
pub fn lucas_uv(p: &Integer, q: &Integer, k: &Integer, n: &Integer) -> (Integer, Integer) {
    if *k == 0u32 {
        return (Integer::new(), Integer::from(2u32).modulo(n));
    }
    let pm = Integer::from(p.modulo_ref(n));
    let qm = Integer::from(q.modulo_ref(n));
    let d = (Integer::from(p * p) - Integer::from(q * 4u32)).modulo(n);
    let (mut u, mut v, mut qk) = (Integer::from(1u32).modulo(n), pm.clone(), qm.clone());
    for i in (0..k.significant_bits() - 1).rev() {
        u = (u * &v).modulo(n);
        v = (Integer::from(v.square_ref()) - Integer::from(&qk * 2u32)).modulo(n);
        qk = qk.square().modulo(n);
        if k.get_bit(i) {
            let u2 = (Integer::from(&pm * &u) + &v).modulo(n);
            let v2 = (Integer::from(&d * &u) + Integer::from(&pm * &v)).modulo(n);
            u = half(u2, n);
            v = half(v2, n);
            qk = (qk * &qm).modulo(n);
        }
    }
    (u, v)
}

// ---------------------------------------------------------------------------------------------------------
// The certificate.

/// A proof that every member of a find of the base family is prime. Text format `kt-base-cert-1`:
///
/// ```text
/// format = kt-base-cert-1
/// kind = cyclo
/// b = 6
/// n = 3
/// member = b^(2^n)-b^(2^(n-1))+1 prime by N-1 (Pocklington), F = b^(2^(n-1)), a = 2:3 3:2
/// member = b^(2^n)-b^(2^(n-1))-1 prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = 1, Q = 2
/// digits = 7
/// found = 2026-12-10T12:00:00Z
/// seconds = 0.01
/// program = kt 0.3.0
/// ```
///
/// One `member` line per member in the kind's order. For an N − 1 proof the list `a = q:a ...` gives a base for each
/// distinct prime q of F, q increasing; the checker factors F itself and requires exactly those q. `digits` is the
/// decimal length of the largest member.
#[derive(Clone, Debug, PartialEq)]
pub struct BaseCertificate {
    pub kind: String,
    pub b: u64,
    pub n: u32,
    pub members: Vec<(BaseMember, MemberProof)>,
    pub digits: u64,
    pub found_utc: String,
    pub seconds: f64,
    pub program: String,
}

impl BaseCertificate {
    /// The certificate of a find of `kind` at b and n with these proofs (in member order), stamped now.
    pub fn new(kind: &BaseKind, b: u64, n: u32, proofs: &[MemberProof], seconds: f64) -> BaseCertificate {
        BaseCertificate {
            kind: kind.name().to_string(),
            b,
            n,
            members: kind.members().iter().copied().zip(proofs.iter().cloned()).collect(),
            digits: if n >= kind.min_n() && n <= N_MAX { kind.digits(b, n) } else { 0 },
            found_utc: crate::proof::utc_now(),
            seconds,
            program: format!("kt {}", env!("CARGO_PKG_VERSION")),
        }
    }

    pub fn to_text(&self) -> String {
        let mut s = format!("format = {FORMAT}\nkind = {}\nb = {}\nn = {}\n", self.kind, self.b, self.n);
        for (m, proof) in &self.members {
            s.push_str(&format!("member = {}\n", member_line(*m, proof)));
        }
        s.push_str(&format!(
            "digits = {}\nfound = {}\nseconds = {}\nprogram = {}\n",
            self.digits, self.found_utc, self.seconds, self.program
        ));
        s
    }

    /// Parse the text format: every key but `member` exactly once, `member` at least once; blank lines ignored.
    pub fn from_text(s: &str) -> Result<BaseCertificate> {
        let mut vals: [Option<&str>; 8] = [None; 8];
        let mut members = Vec::new();
        for line in s.lines().map(str::trim).filter(|l| !l.is_empty()) {
            let (key, val) = line.split_once(" = ").ok_or_else(|| format!("bad line: {line}"))?;
            if key == "member" {
                members.push(parse_member_line(val)?);
                continue;
            }
            let i = KEYS.iter().position(|&k| k == key).ok_or_else(|| format!("unknown key: {key}"))?;
            if vals[i].replace(val).is_some() {
                return Err(format!("repeated key: {key}"));
            }
        }
        let get = |i: usize| vals[i].ok_or_else(|| format!("missing key: {}", KEYS[i]));
        if get(0)? != FORMAT {
            return Err(format!("unknown format: {}", get(0)?));
        }
        if members.is_empty() {
            return Err("missing key: member".into());
        }
        Ok(BaseCertificate {
            kind: get(1)?.to_string(),
            b: plain_number(get(2)?, "b")?,
            n: plain_number(get(3)?, "n")?,
            members,
            digits: plain_number(get(4)?, "digits")?,
            found_utc: get(5)?.to_string(),
            seconds: get(6)?.parse().map_err(|e| format!("bad seconds: {e}"))?,
            program: get(7)?.to_string(),
        })
    }
}

const FORMAT: &str = "kt-base-cert-1";
const KEYS: [&str; 8] = ["format", "kind", "b", "n", "digits", "found", "seconds", "program"];
const BY_N_MINUS_1: &str = "prime by N-1 (Pocklington), F = ";
const BY_N_PLUS_1: &str = "prime by N+1 (Morrison), F = ";

/// A whole number written in ASCII digits only.
fn plain_number<T: std::str::FromStr>(s: &str, what: &str) -> Result<T> {
    if s.is_empty() || !s.bytes().all(|c| c.is_ascii_digit()) {
        return Err(format!("bad {what}: {s}"));
    }
    s.parse().map_err(|_| format!("bad {what}: {s}"))
}

/// The text of a `member` line after "member = ".
fn member_line(m: BaseMember, proof: &MemberProof) -> String {
    let f = factored_text(m);
    match proof {
        MemberProof::Pocklington(w) => {
            let list: Vec<String> = w.iter().map(|(q, a)| format!("{q}:{a}")).collect();
            format!("{} {BY_N_MINUS_1}{f}, a = {}", m.label(), list.join(" "))
        }
        MemberProof::Morrison { p, q } => format!("{} {BY_N_PLUS_1}{f}, P = {p}, Q = {q}", m.label()),
    }
}

/// F of the member as the certificate writes it.
fn factored_text(m: BaseMember) -> &'static str {
    match m {
        BaseMember::GFermat => "b^(2^n)",
        BaseMember::CycloPlus => "b^(2^(n-1))",
        BaseMember::CycloMinus => "b^(2^(n-1))*(b^2-1)",
    }
}

fn parse_member_line(val: &str) -> Result<(BaseMember, MemberProof)> {
    let bad = || format!("bad member: {val}");
    let m = [BaseMember::GFermat, BaseMember::CycloPlus, BaseMember::CycloMinus]
        .into_iter()
        .find(|m| val.starts_with(&format!("{} ", m.label())))
        .ok_or_else(bad)?;
    let rest = &val[m.label().len() + 1..];
    let proof = if m.by_n_minus_1() {
        let list = rest
            .strip_prefix(BY_N_MINUS_1)
            .and_then(|r| r.strip_prefix(factored_text(m)))
            .and_then(|r| r.strip_prefix(", a = "))
            .ok_or_else(bad)?;
        let w = list
            .split(' ')
            .map(|item| {
                let (q, a) = item.split_once(':').ok_or_else(bad)?;
                Ok((plain_number(q, "q")?, plain_number(a, "a")?))
            })
            .collect::<Result<Vec<(u64, u32)>>>()?;
        MemberProof::Pocklington(w)
    } else {
        let (p, q) = rest
            .strip_prefix(BY_N_PLUS_1)
            .and_then(|r| r.strip_prefix(factored_text(m)))
            .and_then(|r| r.strip_prefix(", P = "))
            .and_then(|r| r.split_once(", Q = "))
            .ok_or_else(bad)?;
        MemberProof::Morrison { p: plain_number(p, "P")?, q: plain_number(q, "Q")? }
    };
    Ok((m, proof))
}

/// Re-checks a `kt-base-cert-1` certificate from b, n and the witnesses alone, with GMP's generic `pow_mod`, `gcd`
/// and `%` and the plain Lucas chain (no short cut of [`prove_member`]): the kind and its members, the level, b, the
/// digits; for each member its F, F's primes by trial division (the certificate's q must be exactly those), F
/// dividing N ∓ 1, the bound (F² > N, or (F − 1)² > N), and every condition of the theorem. False on any failure.
/// On the calling thread only; [`verify_base_certificate_with`] runs the full-length parts on several threads.
pub fn verify_base_certificate(c: &BaseCertificate) -> bool {
    verify_base_certificate_with(c, 1)
}

/// [`verify_base_certificate`] with its full-length calculations (each power a^(N−1), a^((N−1)/q) and each Lucas
/// chain U_(N+1), U_((N+1)/q) of every member) run side by side on at most `threads` threads: a pool of its own
/// of min(threads, calculations) workers, or the calling thread alone when that is 1 (or `threads` is 0). The
/// calculations and conditions are the same list in both ways (see [`HeavyCheck`]), so the decision is the same.
pub fn verify_base_certificate_with(c: &BaseCertificate, threads: usize) -> bool {
    verify_probed(c, threads, None)
}

/// The re-check, with an optional probe that records the threads the full-length calculations ran on (tests).
fn verify_probed(c: &BaseCertificate, threads: usize, probe: Option<&std::sync::Mutex<Vec<std::thread::ThreadId>>>) -> bool {
    let Some(kind) = base_by_name(&c.kind) else { return false };
    let have: Vec<BaseMember> = c.members.iter().map(|(m, _)| *m).collect();
    if have != kind.members() || kind.check_n(c.n).is_err() || c.b < 2 || c.b >= 1 << 32 {
        return false;
    }
    if c.digits != digits_of(&kind.largest().value(c.b, c.n)) {
        return false;
    }
    let mut heavy = Vec::new();
    for (m, proof) in &c.members {
        match member_checks(*m, c.b, c.n, proof) {
            Some(h) => heavy.extend(h),
            None => return false,
        }
    }
    let run = |h: &HeavyCheck| {
        if let Some(p) = probe {
            p.lock().unwrap().push(std::thread::current().id());
        }
        h.holds()
    };
    let workers = threads.min(heavy.len());
    if workers <= 1 {
        return heavy.iter().all(run);
    }
    match rayon::ThreadPoolBuilder::new().num_threads(workers).build() {
        Ok(pool) => {
            use rayon::prelude::*;
            pool.install(|| heavy.par_iter().all(run))
        }
        // No pool to be had: the same list on this thread.
        Err(_) => heavy.iter().all(run),
    }
}

/// One full-length condition of the re-check, on the member's N.
enum HeavyCheck {
    /// a^e ≡ 1 (mod N), with e = N − 1.
    PowIsOne { v: Integer, a: Integer, e: Integer },
    /// gcd(a^e − 1, N) = 1, with e = (N − 1)/q.
    PowCoprime { v: Integer, a: Integer, e: Integer },
    /// U_k(P, Q) ≡ 0 (mod N), with k = N + 1.
    LucasZero { v: Integer, p: Integer, q: Integer, k: Integer },
    /// gcd(U_k(P, Q), N) = 1, with k = (N + 1)/q.
    LucasCoprime { v: Integer, p: Integer, q: Integer, k: Integer },
}

impl HeavyCheck {
    fn holds(&self) -> bool {
        match self {
            HeavyCheck::PowIsOne { v, a, e } => a.pow_mod_ref(e, v).map(Integer::from).is_some_and(|r| r == 1u32),
            HeavyCheck::PowCoprime { v, a, e } => {
                a.pow_mod_ref(e, v).map(Integer::from).is_some_and(|part| (part - 1u32).gcd(v) == 1u32)
            }
            HeavyCheck::LucasZero { v, p, q, k } => lucas_uv(p, q, k, v).0 == 0u32,
            HeavyCheck::LucasCoprime { v, p, q, k } => Integer::from(lucas_uv(p, q, k, v).0.gcd_ref(v)) == 1u32,
        }
    }
}

/// One member of a certificate (see [`verify_base_certificate`]): its cheap conditions checked here, and the list
/// of its full-length ones returned; None when a cheap one fails.
fn member_checks(m: BaseMember, b: u64, n: u32, proof: &MemberProof) -> Option<Vec<HeavyCheck>> {
    let v = m.value(b, n);
    let around = if m.by_n_minus_1() { Integer::from(&v - 1u32) } else { Integer::from(&v + 1u32) };
    // F and its primes again, here: b^(2^n) or b^(2^(n−1)), times b² − 1 for N₋.
    let x = Integer::from(b).pow(1u32 << (n - 1));
    let (f, mut qs) = match m {
        BaseMember::GFermat => (x.square(), trial_factor(b)),
        BaseMember::CycloPlus => (x, trial_factor(b)),
        BaseMember::CycloMinus => {
            let mut qs = trial_factor(b);
            qs.extend(trial_factor(b - 1));
            qs.extend(trial_factor(b + 1));
            (x * (Integer::from(b) * b - 1u32), qs)
        }
    };
    qs.sort_unstable();
    qs.dedup_by_key(|(q, _)| *q);
    let qs: Vec<u64> = qs.into_iter().map(|(q, _)| q).collect();
    if v.is_even() || !part_suffices(m, &v, &around, &f) {
        return None;
    }
    match (m.by_n_minus_1(), proof) {
        (true, MemberProof::Pocklington(w)) => {
            let listed: Vec<u64> = w.iter().map(|(q, _)| *q).collect();
            if listed != qs {
                return None;
            }
            // For each q: a_q^(N−1) ≡ 1 and gcd(a_q^((N−1)/q) − 1, N) = 1. A base named for several q needs its
            // a^(N−1) once: the same calculation of the same condition.
            let mut out = Vec::new();
            let mut full_done: Vec<u32> = Vec::new();
            for &(q, a) in w {
                if !full_done.contains(&a) {
                    full_done.push(a);
                    out.push(HeavyCheck::PowIsOne { v: v.clone(), a: Integer::from(a), e: around.clone() });
                }
                out.push(HeavyCheck::PowCoprime { v: v.clone(), a: Integer::from(a), e: Integer::from(&around / q) });
            }
            Some(out)
        }
        (false, &MemberProof::Morrison { p, q }) => {
            let (pi, qi) = (Integer::from(p), Integer::from(q));
            let d = Integer::from(&pi * &pi) - Integer::from(&qi * 4u32);
            if d.jacobi(&v) != -1 || Integer::from(Integer::from(&qi * &d).gcd_ref(&v)) != 1u32 {
                return None;
            }
            let mut out = vec![HeavyCheck::LucasZero { v: v.clone(), p: pi.clone(), q: qi.clone(), k: around.clone() }];
            for &f in &qs {
                out.push(HeavyCheck::LucasCoprime { v: v.clone(), p: pi.clone(), q: qi.clone(), k: Integer::from(&around / f) });
            }
            Some(out)
        }
        _ => None,
    }
}

/// Writes the certificate of a find to `path`, reads it back and re-checks it: Ok only then; otherwise the file is
/// renamed `<path>.failed` (if it was written) and an error is returned. The re-check runs on the calling thread;
/// [`prove_find_with`] gives it more.
pub fn prove_find(kind: &BaseKind, b: u64, n: u32, proofs: &[MemberProof], seconds: f64, path: &Path) -> Result<()> {
    prove_find_with(kind, b, n, proofs, seconds, path, 1)
}

/// [`prove_find`] with the re-check on at most `threads` threads ([`verify_base_certificate_with`]).
pub fn prove_find_with(
    kind: &BaseKind,
    b: u64,
    n: u32,
    proofs: &[MemberProof],
    seconds: f64,
    path: &Path,
    threads: usize,
) -> Result<()> {
    if proofs.len() != kind.members().len() {
        return Err(format!("{} proofs for {} members", proofs.len(), kind.members().len()));
    }
    let cert = BaseCertificate::new(kind, b, n, proofs, seconds);
    crate::search::write_atomic(path, cert.to_text().as_bytes())?;
    let back = std::fs::read_to_string(path).map_err(|e| e.to_string()).and_then(|s| BaseCertificate::from_text(&s));
    match back {
        Ok(c) if c.b == b && c.n == n && c.kind == kind.name() && verify_base_certificate_with(&c, threads) => Ok(()),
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
    use crate::kind::base::{CYCLO, CYCLO_MINUS, CYCLO_PLUS, GFERMAT};
    use rug::integer::IsPrime;

    fn proved(m: BaseMember, b: u64, n: u32) -> MemberProof {
        match prove_member(m, b, n).unwrap() {
            Verdict::Prime(p) => p,
            Verdict::Composite => panic!("{m:?} b={b} n={n} found composite"),
        }
    }

    fn cert_of(kind: &BaseKind, b: u64, n: u32) -> BaseCertificate {
        let proofs: Vec<MemberProof> = kind.members().iter().map(|&m| proved(m, b, n)).collect();
        BaseCertificate::new(kind, b, n, &proofs, 0.25)
    }

    /// The re-check's decision, the same on one thread and on several (else the test fails).
    fn both(c: &BaseCertificate) -> bool {
        let one = verify_base_certificate(c);
        for threads in [0, 2, 3, 8] {
            assert_eq!(verify_base_certificate_with(c, threads), one, "{threads} threads decide otherwise than one:\n{}", c.to_text());
        }
        one
    }

    /// With one thread allowed (or none named) every full-length calculation of the re-check runs on the calling
    /// thread; with t allowed, on at most t threads of a pool (and none on the caller), for a good certificate and
    /// for one that fails in a full-length condition.
    #[test]
    fn the_recheck_keeps_to_its_threads() {
        use std::collections::HashSet;
        use std::sync::Mutex;
        let twins: Vec<u64> = (2u64..)
            .filter(|&b| [BaseMember::CycloPlus, BaseMember::CycloMinus].iter().all(|m| m.value(b, 5).is_probably_prime(30) != IsPrime::No))
            .take(1)
            .collect();
        let c = cert_of(&CYCLO, twins[0], 5);
        // Base 1 for every q of N₊: 1^(N−1) = 1 passes, gcd(1 − 1, N) = N fails, both full-length conditions.
        let mut late = c.clone();
        late.members[0].1 = match &late.members[0].1 {
            MemberProof::Pocklington(w) => MemberProof::Pocklington(w.iter().map(|&(q, _)| (q, 1)).collect()),
            _ => panic!("N₊ is proved by N − 1"),
        };
        let me = std::thread::current().id();
        for (cert, want) in [(&c, true), (&late, false)] {
            for threads in [0usize, 1, 2, 3, 64] {
                let probe = Mutex::new(Vec::new());
                assert_eq!(verify_probed(cert, threads, Some(&probe)), want, "{threads} threads");
                let ids: HashSet<_> = probe.into_inner().unwrap().into_iter().collect();
                assert!(!ids.is_empty(), "no calculation ran");
                if threads <= 1 {
                    assert_eq!(ids, HashSet::from([me]), "{threads} thread(s): a calculation ran off the calling thread");
                } else {
                    assert!(ids.len() <= threads && !ids.contains(&me), "{threads} threads: ran on {} threads", ids.len());
                }
            }
        }
        // The prover's pair: one after the other on this thread outside a pool, side by side inside one.
        let (a, b) = beside(|| std::thread::current().id(), || std::thread::current().id());
        assert_eq!((a, b), (me, me));
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let (a, b) = pool.install(|| beside(|| std::thread::current().id(), || std::thread::current().id()));
        assert!(a != me && b != me);
    }

    /// The parallel re-check gives the sequential one's decision on good certificates of every kind and on each
    /// spoiled field (the cases of [`spoiled_certificates_are_refused`] and of `kind::spoiled_tests` run through
    /// [`both`] as well).
    #[test]
    fn the_parallel_recheck_decides_as_the_sequential_one() {
        let mut cases = vec![cert_of(&GFERMAT, 30, 5), cert_of(&GFERMAT, 2, 4)];
        for kind in [&CYCLO, &CYCLO_PLUS, &CYCLO_MINUS] {
            let b = (2u64..).find(|&b| kind.members().iter().all(|m| m.value(b, 6).is_probably_prime(30) != IsPrime::No)).unwrap();
            cases.push(cert_of(kind, b, 6));
        }
        for c in &cases {
            assert!(both(c), "{}", c.to_text());
            for i in 0..c.members.len() {
                let spoiled: Vec<MemberProof> = match &c.members[i].1 {
                    MemberProof::Pocklington(w) => (0..w.len())
                        .flat_map(|j| {
                            [1u32, w[j].1 + 1, 4].into_iter().filter(move |&a| a != w[j].1).map(move |a| {
                                let mut w = w.clone();
                                w[j].1 = a;
                                MemberProof::Pocklington(w)
                            })
                        })
                        .collect(),
                    &MemberProof::Morrison { p, q } => {
                        vec![MemberProof::Morrison { p: p + 1, q }, MemberProof::Morrison { p, q: q + 1 }, MemberProof::Morrison { p: 2, q: 1 }]
                    }
                };
                for proof in spoiled {
                    let mut bad = c.clone();
                    bad.members[i].1 = proof;
                    both(&bad);
                }
            }
        }
    }

    /// Lucas sequences against their recurrence U_(k+1) = P·U_k − Q·U_(k−1), V likewise, and the composition
    /// U_(jm)(P, Q) = U_m(P, Q) · U_j(V_m, Q^m) that the proof's short cut uses.
    #[test]
    fn lucas_sequences() {
        let n = Integer::from(1_000_000_007u64) * 998_244_353u64 + 2u32; // odd
        let n = if n.is_even() { n + 1u32 } else { n };
        for (p, q) in [(3i64, 1i64), (5, 1), (4, -3), (7, 2)] {
            let (pi, qi) = (Integer::from(p), Integer::from(q));
            let (mut u0, mut u1) = (Integer::from(0), Integer::from(1));
            let (mut v0, mut v1) = (Integer::from(2), Integer::from(p));
            for k in 0..200u32 {
                let (u, v) = lucas_uv(&pi, &qi, &Integer::from(k), &n);
                assert_eq!(u, Integer::from(u0.modulo_ref(&n)), "U_{k}({p},{q})");
                assert_eq!(v, Integer::from(v0.modulo_ref(&n)), "V_{k}({p},{q})");
                let u2 = Integer::from(&pi * &u1) - Integer::from(&qi * &u0);
                let v2 = Integer::from(&pi * &v1) - Integer::from(&qi * &v0);
                (u0, u1, v0, v1) = (u1, u2, v1, v2);
            }
            for (m, j) in [(17u32, 5u32), (100, 31), (7, 64)] {
                let (um, vm) = lucas_uv(&pi, &qi, &Integer::from(m), &n);
                let qm = qi.clone().pow_mod(&Integer::from(m), &n).unwrap();
                let (uj, _) = lucas_uv(&vm, &qm, &Integer::from(j), &n);
                let (ujm, _) = lucas_uv(&pi, &qi, &Integer::from(m * j), &n);
                assert_eq!(Integer::from(&um * &uj).modulo(&n), ujm, "P={p} Q={q} m={m} j={j}");
            }
        }
    }

    /// Generalised Fermat primes, each checked first with GMP here: 2^2 + 1, 4^2 + 1, 2^8 + 1, 2^16 + 1, 30^32 + 1.
    /// 2 is a square mod 2^16 + 1, so the base 2 fails for q = 2 and is replaced by 3. 6^8 + 1 = 17·98801 is
    /// composite and found so.
    #[test]
    fn generalised_fermat_primes_are_proved() {
        for (b, n) in [(2u64, 1u32), (4, 1), (2, 3), (2, 4), (30, 5)] {
            let v = BaseMember::GFermat.value(b, n);
            assert_ne!(v.is_probably_prime(40), IsPrime::No, "{v}");
            assert!(prp(&v));
            let c = cert_of(&GFERMAT, b, n);
            assert!(both(&c), "{b}^(2^{n})+1");
            assert_eq!(BaseCertificate::from_text(&c.to_text()).unwrap(), c);
        }
        assert_eq!(proved(BaseMember::GFermat, 2, 4), MemberProof::Pocklington(vec![(2, 3)]));
        assert_eq!(factored_part(BaseMember::GFermat, 30, 5).primes, [2, 3, 5]);
        assert!(!prp(&BaseMember::GFermat.value(6, 3)));
        assert_eq!(prove_member(BaseMember::GFermat, 6, 3).unwrap(), Verdict::Composite);
        assert_eq!(trial_factor(360), [(2, 3), (3, 2), (5, 1)]);
        assert_eq!(trial_factor(4_294_967_291), [(4_294_967_291, 1)]);
        assert_eq!(trial_factor(1), []);
    }

    /// Cyclotomic twins: (13, 11) at b = 2, n = 2, (241, 239) at b = 2, n = 3, and the first few twins at n = 5 and
    /// 6 found here with GMP; each member proved and the twin's certificate accepted, and each single kind's too.
    #[test]
    fn cyclotomic_twins_are_proved() {
        let mut cases = vec![(2u64, 2u32), (2, 3)];
        for n in [5u32, 6] {
            let twins: Vec<u64> = (2u64..)
                .filter(|&b| {
                    [BaseMember::CycloPlus, BaseMember::CycloMinus].iter().all(|m| m.value(b, n).is_probably_prime(30) != IsPrime::No)
                })
                .take(3)
                .collect();
            cases.extend(twins.into_iter().map(|b| (b, n)));
        }
        for (b, n) in cases {
            for kind in [&CYCLO, &CYCLO_PLUS, &CYCLO_MINUS] {
                let c = cert_of(kind, b, n);
                assert!(both(&c), "{} b={b} n={n}", kind.name());
                assert_eq!(BaseCertificate::from_text(&c.to_text()).unwrap(), c);
            }
        }
        // N₋'s F holds the primes of b, b − 1 and b + 1; at b = 2 that is 2 and 3.
        let f = factored_part(BaseMember::CycloMinus, 2, 3);
        assert_eq!((f.primes.clone(), f.f.clone()), (vec![2, 3], Integer::from(48)));
        assert_eq!(factored_part(BaseMember::CycloPlus, 12, 3).primes, [2, 3]);
        // A composite member: b = 3, n = 2 gives N₊ = 73 (prime) and N₋ = 71 (prime); b = 4: 241 and 239 again
        // (x = 16 as at b = 2, n = 3); b = 7: 2353 = 13·181 and 2351 (prime).
        assert_eq!(prove_member(BaseMember::CycloPlus, 7, 2).unwrap(), Verdict::Composite);
        assert!(matches!(prove_member(BaseMember::CycloMinus, 7, 2).unwrap(), Verdict::Prime(MemberProof::Morrison { .. })));
    }

    /// A certificate changed in any field fails the re-check, and so does one made up for a composite member.
    #[test]
    fn spoiled_certificates_are_refused() {
        let twins: Vec<u64> = (2u64..)
            .filter(|&b| [BaseMember::CycloPlus, BaseMember::CycloMinus].iter().all(|m| m.value(b, 5).is_probably_prime(30) != IsPrime::No))
            .take(1)
            .collect();
        let c = cert_of(&CYCLO, twins[0], 5);
        assert!(both(&c));
        let mut bad = c.clone();
        bad.b += 1;
        assert!(!both(&bad), "other b");
        let mut bad = c.clone();
        bad.n += 1;
        assert!(!both(&bad), "other n");
        let mut bad = c.clone();
        bad.digits += 1;
        assert!(!both(&bad), "digits");
        let mut bad = c.clone();
        bad.kind = "gfermat".into();
        assert!(!both(&bad), "other kind");
        let mut bad = c.clone();
        bad.members.swap(0, 1);
        assert!(!both(&bad), "members swapped");
        let mut bad = c.clone();
        bad.members.pop();
        assert!(!both(&bad), "a member left out");
        // A witness base 1 never meets the gcd condition; a prime of F left out or one added is refused.
        if let MemberProof::Pocklington(w) = &c.members[0].1 {
            let mut bad = c.clone();
            let mut w1 = w.clone();
            w1[0].1 = 1;
            bad.members[0].1 = MemberProof::Pocklington(w1);
            assert!(!both(&bad), "base 1");
            let mut bad = c.clone();
            bad.members[0].1 = MemberProof::Pocklington(w[1..].to_vec());
            assert!(!both(&bad), "a prime of F left out");
            let mut bad = c.clone();
            let mut w2 = w.clone();
            w2.push((999_983, 3));
            bad.members[0].1 = MemberProof::Pocklington(w2);
            assert!(!both(&bad), "a prime added");
        } else {
            panic!("N₊ is proved by N − 1");
        }
        // P = 2, Q = 1 gives D = 0; and no P and Q can make U vanish for a composite.
        let mut bad = c.clone();
        bad.members[1].1 = MemberProof::Morrison { p: 2, q: 1 };
        assert!(!both(&bad), "P = 2");
        // Made up for composites: 6^8 + 1 with every q given every base, 7^4 − 7^2 + 1 = 13·181 likewise.
        for (kind, b, n) in [(&GFERMAT, 6u64, 3u32), (&CYCLO_PLUS, 7, 2)] {
            let m = kind.members()[0];
            let qs = factored_part(m, b, n).primes;
            for a in 2..40u32 {
                let w: Vec<(u64, u32)> = qs.iter().map(|&q| (q, a)).collect();
                assert!(!both(&BaseCertificate::new(kind, b, n, &[MemberProof::Pocklington(w)], 0.0)));
            }
        }
        // 2353 − 2 = 2351 is prime, but 4^4 − 4^2 − 1 = 239 at n = 2 is not the member of b = 7: a proof of another
        // number does not pass, and a composite N₋ (b = 10, n = 2: 9899 = 19·521) fails every P.
        assert!(!prp(&BaseMember::CycloMinus.value(10, 2)));
        for p in 3..60u32 {
            assert!(!both(&BaseCertificate::new(&CYCLO_MINUS, 10, 2, &[MemberProof::Morrison { p, q: 2 }], 0.0)));
        }
        // The text: damaged lines are refused.
        let text = c.to_text();
        assert!(BaseCertificate::from_text(&text.replace("kt-base-cert-1", "kt-base-cert-0")).is_err());
        assert!(BaseCertificate::from_text(&text.replace("(Morrison)", "(Lucas)")).is_err());
        assert!(BaseCertificate::from_text(&text.replace(", Q = ", ", R = ")).is_err());
        assert!(BaseCertificate::from_text(&format!("{text}b = 7\n")).is_err());
        assert!(BaseCertificate::from_text(&text.replace("member = ", "members = ")).is_err());
    }
}
