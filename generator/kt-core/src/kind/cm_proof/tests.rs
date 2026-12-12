//! Tests of the elliptic-curve proof: the prover against the coverage rule, the checker against the prototype's whole
//! list of attacks (research/spiral_cm_proof.md, section 6), strict reading, and the probable-prime test.

use super::*;
use crate::kind::base::is_prime_u64;
use crate::kind::spiral::{SPIRAL_KINDS, ESPIRAL, GMULT, GSPIRAL, GSPIRAL_MIRROR, RULE_FROM};
use crate::modp::{jacobi_u64, powmod};
use rug::integer::IsPrime;
use std::time::{Duration, Instant};

/// A tiny deterministic generator (xorshift) for the tests.
pub(crate) struct Rng(pub u64);
impl Rng {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub(crate) fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn sp(l: u32, a: i64, b: i64, j: u32) -> SpiralParams {
    SpiralParams { l, a, b, j }
}

/// Parameters of each kind with N at least RULE_FROM and N a probable prime; `count` per kind.
pub(crate) fn sample_primes(kind: &SpiralKind, count: usize, seed: u64) -> Vec<SpiralParams> {
    let mut rng = Rng(seed | 1);
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let ls: &[u32] = if kind.gaussian() { &[1, 2, 4, 8] } else { &[1, 2, 3, 4, 6, 12] };
    let mut tries = 0;
    while out.len() < count && tries < 2_000_000 {
        tries += 1;
        let l = ls[rng.below(ls.len() as u64) as usize];
        let range = match l {
            1 => 3000,
            2 => 400,
            3 | 4 => 60,
            _ => 12,
        };
        let a = rng.below(2 * range) as i64 - range as i64;
        let b = rng.below(2 * range) as i64 - range as i64;
        let j = if kind.has_j() { 1 + rng.below(6) as u32 } else { 0 };
        let p = sp(l, a, b, j);
        if kind.check(&p).is_err() {
            continue;
        }
        let n = kind.value(&p);
        if n < RULE_FROM || n.is_probably_prime(30) == IsPrime::No || !seen.insert(n.clone()) {
            continue;
        }
        out.push(p);
    }
    out
}

/// Like [`sample_primes`], only those off the rule's lines (so the prover proves every one).
pub(crate) fn provable_primes(kind: &SpiralKind, count: usize, seed: u64) -> Vec<SpiralParams> {
    sample_primes(kind, 2 * count + 10, seed).into_iter().filter(|p| !kind.coverage_fails(p)).take(count).collect()
}

fn cert_of(kind: &SpiralKind, p: &SpiralParams) -> CmCertificate {
    match prove(kind, p, 0.0).unwrap() {
        CmOutcome::Proved { cert, .. } => *cert,
        CmOutcome::NotProved { reason, .. } => panic!("{} {p:?}: {reason}", kind.name()),
    }
}

/// Lines on which the rule fails, with primes: N = W² + 1 and the like (b = 0, a = ±b, ...), to show the prover
/// refuses there with "not proved by this method".
fn line_primes(kind: &SpiralKind) -> Vec<SpiralParams> {
    let mut out = Vec::new();
    for l in [1u32, 2, 4, 8, 3, 6] {
        for w in 1..400i64 {
            for (a, b) in [(w, 0), (0, w), (w, w), (w, -w)] {
                let p = sp(l, a, b, if kind.has_j() { 2 } else { 0 });
                if kind.check(&p).is_ok() && kind.coverage_fails(&p) {
                    let n = kind.value(&p);
                    if n >= RULE_FROM && n.is_probably_prime(30) != IsPrime::No {
                        out.push(p);
                    }
                }
            }
        }
    }
    out
}

/// The prover against the coverage rule: for primes N >= 20,000 it proves exactly those the rule allows, every
/// certificate passes the checker and the text survives writing and reading; on the rule's lines it says "not
/// proved by this method" and never "composite".
#[test]
fn proves_exactly_what_the_rule_allows() {
    for kind in SPIRAL_KINDS {
        let mut proved = 0;
        let mut rule_twist = 0;
        let mut refused = 0;
        let mut ps = sample_primes(kind, 250, 7 + kind.name().len() as u64);
        ps.extend(line_primes(kind));
        for p in &ps {
            match prove(kind, p, 0.0).unwrap() {
                CmOutcome::Proved { cert, stats } => {
                    assert!(!kind.coverage_fails(p), "{} {p:?} proved on a line of the rule", kind.name());
                    let text = cert.to_text();
                    let back = check_text(&text).unwrap_or_else(|e| panic!("{} {p:?}: {e}\n{text}", kind.name()));
                    assert_eq!(back, *cert);
                    proved += 1;
                    rule_twist += u32::from(stats.rule_twist);
                }
                CmOutcome::NotProved { reason, composite, .. } => {
                    assert!(!composite, "{} {p:?}: a prime called composite: {reason}", kind.name());
                    assert!(kind.coverage_fails(p), "{} {p:?} not proved but the rule allows it: {reason}", kind.name());
                    assert!(reason.starts_with("not proved by this method"), "{reason}");
                    refused += 1;
                }
            }
        }
        assert!(proved >= 200, "{}: {proved} proved", kind.name());
        assert!(refused >= 5, "{}: {refused} on the lines", kind.name());
        assert_eq!(rule_twist, proved, "{}: the residue rule's twist gave every proof", kind.name());
    }
}

/// Composite N of every kind: the prover never gives a certificate (it gives none, or shows N composite).
#[test]
fn composites_never_proved() {
    let mut count = 0;
    for kind in SPIRAL_KINDS {
        for l in [1u32, 2, 3, 4, 6] {
            for a in -30..30i64 {
                for b in [1i64, 2, 3, 5, 8, 13] {
                    let p = sp(l, a, b, if kind.has_j() { 1 + (a.unsigned_abs() % 4) as u32 } else { 0 });
                    if kind.check(&p).is_err() {
                        continue;
                    }
                    let n = kind.value(&p);
                    if n < 1000 || n.is_probably_prime(30) != IsPrime::No {
                        continue;
                    }
                    if let CmOutcome::Proved { .. } = prove(kind, &p, 0.0).unwrap() {
                        panic!("{} {p:?}: composite {n} proved", kind.name());
                    }
                    count += 1;
                }
            }
        }
    }
    assert!(count > 1000, "{count}");
}

/// Points of y² = x³ + Ax + B over F_p (p small), with the point at infinity.
fn count_points(p: u64, a: u64, b: u64) -> u64 {
    let mut n = p + 1;
    for x in 0..p {
        let v = (powmod(x, 3, p) + a * x + b) % p;
        let j = jacobi_u64(v, p);
        n = (n as i64 + i64::from(j)) as u64;
    }
    n
}

/// The order of P over F_p, given the group order.
fn order_mod_p(pt: (u64, u64), a: u64, p: u64, group: u64) -> u64 {
    let n = Integer::from(p);
    let ai = Integer::from(a);
    let pp: Point = Some((Integer::from(pt.0), Integer::from(pt.1)));
    let mut m = group;
    for (q, _) in crate::kind::spiral::factor_u64(group) {
        while m.is_multiple_of(q) && ec_mul(&Integer::from(m / q), &pp, &ai, &n).unwrap().is_none() {
            m /= q;
        }
    }
    m
}

fn factors_of(m: u64) -> Vec<(Integer, u64)> {
    crate::kind::spiral::factor_u64(m).into_iter().map(|(q, e)| (Integer::from(q), u64::from(e))).collect()
}

fn lcm(a: u64, b: u64) -> u64 {
    let (mut x, mut y) = (a, b);
    while y != 0 {
        (x, y) = (y, x % y);
    }
    a / x * b
}

/// One forged certificate as the tests put it to the checkers: N and the fields.
#[derive(Clone, Debug)]
pub(crate) struct Forgery {
    pub n: Integer,
    pub a: Integer,
    pub b: Integer,
    pub x: Integer,
    pub y: Integer,
    pub factors: Vec<(Integer, u64)>,
    pub kind: &'static str,
}

/// The prototype's forgeries (forge_attempts): composite N = p·r, p², p³, p·q·r, strong pseudoprimes to base 2 and
/// Carmichael numbers, with s chosen so that [s]P = O really holds mod N (the lcm of P's orders mod each prime
/// factor, times p^(k−1) for prime powers).
pub(crate) fn forgeries(count: usize, seed: u64) -> Vec<Forgery> {
    let primes: Vec<u64> = (7..2500).filter(|&p| is_prime_u64(p)).collect();
    let spsp = [
        2047u64, 3277, 4033, 4681, 8321, 15841, 29341, 42799, 49141, 52633, 65281, 74665, 80581, 85489, 88357, 90751, 104653, 130561, 196093,
        220729, 233017, 252601, 253241, 256999, 271951, 280601, 314821, 357761, 390937, 458989, 476971, 486737,
    ];
    let carmichael = [
        561u64, 1105, 1729, 2465, 2821, 6601, 8911, 10585, 15841, 29341, 41041, 46657, 52633, 62745, 63973, 75361, 101101, 115921, 126217,
        162401, 172081, 188461, 252601, 278545, 294409, 314821, 334153,
    ];
    let mut rng = Rng(seed | 1);
    let mut out = Vec::new();
    let one = |n: u64, ps: Vec<(u64, u32)>, kind: &'static str, rng: &mut Rng, out: &mut Vec<Forgery>| {
        if n.is_multiple_of(2) || n.is_multiple_of(3) {
            return;
        }
        for _ in 0..4 {
            let (x, y, a) = (1 + rng.below(n - 1), 1 + rng.below(n - 1), rng.below(n));
            let nn = i128::from(n);
            let (xi, yi, ai) = (i128::from(x), i128::from(y), i128::from(a));
            let b = (yi * yi - xi * xi % nn * xi - ai * xi).rem_euclid(nn) as u64;
            let (ai, bi) = (i128::from(a), i128::from(b));
            let disc = (4 * (ai * ai % nn) * ai + 27 * (bi * bi % nn)).rem_euclid(nn) as u128;
            if crate::kind::spiral::factor_u64(n).iter().any(|&(p, _)| disc.is_multiple_of(p as u128)) {
                continue;
            }
            let mut m = 1u64;
            let mut bad = false;
            for &(p, k) in &ps {
                let group = count_points(p, a % p, b % p);
                let (px, py) = (x % p, y % p);
                // y² = x³ + Ax + B holds mod p by construction; the order mod p.
                let o = order_mod_p((px, py), a % p, p, group);
                m = lcm(m, o);
                m = m.saturating_mul(p.pow(k - 1));
                if m > 1 << 60 {
                    bad = true;
                }
            }
            if bad || m < 2 {
                continue;
            }
            out.push(Forgery {
                n: Integer::from(n),
                a: Integer::from(a),
                b: Integer::from(b),
                x: Integer::from(x),
                y: Integer::from(y),
                factors: factors_of(m),
                kind,
            });
        }
    };
    for _ in 0..count {
        let (p, r) = (primes[rng.below(primes.len() as u64) as usize], primes[rng.below(primes.len() as u64) as usize]);
        if p != r {
            one(p * r, vec![(p.min(r), 1), (p.max(r), 1)], "p*r", &mut rng, &mut out);
        }
        let p = primes[rng.below(150) as usize];
        one(p * p, vec![(p, 2)], "p^2", &mut rng, &mut out);
        let p = primes[rng.below(40) as usize];
        one(p * p * p, vec![(p, 3)], "p^3", &mut rng, &mut out);
        let (p, q, r) = (primes[rng.below(300) as usize], primes[rng.below(60) as usize], primes[rng.below(primes.len() as u64) as usize]);
        if p != q && q != r && p != r {
            one(p * q * r, crate::kind::spiral::factor_u64(p * q * r), "p*q*r", &mut rng, &mut out);
        }
    }
    let mut special: Vec<u64> = spsp.iter().chain(carmichael.iter()).copied().collect();
    special.sort_unstable();
    special.dedup();
    for n in special {
        one(n, crate::kind::spiral::factor_u64(n), "pseudoprime", &mut rng, &mut out);
    }
    out
}

/// The strongest forgery (forge_equal_orders): N = p·r or p·q·r and, by the Chinese remainder theorem, a curve and a
/// point of the same order n modulo every prime factor; every hypothesis holds but the bound.
pub(crate) fn equal_order_forgeries(count: usize, seed: u64) -> Vec<Forgery> {
    let primes: Vec<u64> = (11..3000).filter(|&p| is_prime_u64(p)).collect();
    let mut rng = Rng(seed | 1);
    let mut out = Vec::new();
    for i in 0..count {
        let ps: Vec<u64> = if i % 3 == 2 {
            let p = primes[100 + rng.below(primes.len() as u64 - 100) as usize];
            let mut r = p + 1 + rng.below(40);
            while !is_prime_u64(r) {
                r += 1;
            }
            vec![p, r]
        } else if i % 3 == 1 {
            let mut v: Vec<u64> = (0..3).map(|_| primes[rng.below(120) as usize]).collect();
            v.sort_unstable();
            v.dedup();
            v
        } else {
            let mut v: Vec<u64> = (0..2).map(|_| primes[rng.below(primes.len() as u64) as usize]).collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        if ps.len() < 2 {
            continue;
        }
        let tables: Vec<std::collections::HashMap<u64, (u64, u64, u64, u64)>> = ps
            .iter()
            .map(|&p| {
                let mut t = std::collections::HashMap::new();
                for _ in 0..150 {
                    let (a, x, y) = (rng.below(p), rng.below(p), rng.below(p));
                    let b = (y * y % p + p * p - powmod(x, 3, p) - a * x % p) % p;
                    if (4 * powmod(a, 3, p) + 27 * b * b).is_multiple_of(p) {
                        continue;
                    }
                    let o = order_mod_p((x, y), a, p, count_points(p, a, b));
                    t.entry(o).or_insert((a, b, x, y));
                }
                t
            })
            .collect();
        let mut common: Vec<u64> = tables[0].keys().copied().filter(|o| *o > 1 && tables.iter().all(|t| t.contains_key(o))).collect();
        common.sort_unstable();
        let Some(&n_ord) = common.last() else { continue };
        let n: u64 = ps.iter().product();
        let crt = |j: usize| -> u64 {
            let (mut v, mut m) = (0u128, 1u128);
            for (k, &p) in ps.iter().enumerate() {
                let c = [tables[k][&n_ord].0, tables[k][&n_ord].1, tables[k][&n_ord].2, tables[k][&n_ord].3][j] as u128;
                let p128 = p as u128;
                let inv = crate::modp::inv((m % p128) as u64, p).unwrap() as u128;
                let t = ((c + p128 - v % p128) % p128) * inv % p128;
                v += m * t;
                m *= p128;
            }
            (v % n as u128) as u64
        };
        out.push(Forgery {
            n: Integer::from(n),
            a: Integer::from(crt(0)),
            b: Integer::from(crt(1)),
            x: Integer::from(crt(2)),
            y: Integer::from(crt(3)),
            factors: factors_of(n_ord),
            kind: "equal orders",
        });
    }
    out
}

/// Every forgery of the prototype's list is refused, none hangs; the equal-order ones only by the bound.
#[test]
fn forgeries_refused() {
    let t0 = Instant::now();
    let f = forgeries(300, 11);
    assert!(f.len() > 600, "{}", f.len());
    let mut by_kind = std::collections::BTreeMap::new();
    for g in &f {
        let r = verify_on(&g.n, &g.a, &g.b, &g.x, &g.y, &g.factors);
        assert!(r.is_err(), "forgery accepted: {g:?}");
        *by_kind.entry(g.kind).or_insert(0) += 1;
    }
    assert!(by_kind.len() == 5, "{by_kind:?}");
    let e = equal_order_forgeries(150, 13);
    assert!(e.len() > 60, "{}", e.len());
    let mut by_bound = 0;
    for g in &e {
        let r = verify_on(&g.n, &g.a, &g.b, &g.x, &g.y, &g.factors);
        let why = r.expect_err("equal-order forgery accepted");
        by_bound += usize::from(why.starts_with("s does not exceed"));
    }
    assert!(by_bound * 10 >= e.len() * 9, "{by_bound} of {}", e.len());
    assert!(t0.elapsed() < Duration::from_secs(120));
}

/// The rule for each q: trial division below 10^12, the 13-base test below ψ₁₃, refused above; 0, 1, 4, 9 and
/// composites refused; a strong pseudoprime to the first 9 prime bases refused.
#[test]
fn small_prime_rule() {
    for q in [0u64, 1, 4, 9, 15, 561, 999_999_999_999, 1_000_000_000_001] {
        assert!(!proved_small_prime(&Integer::from(q)), "{q}");
    }
    for q in [2u64, 3, 5, 65537, 999_999_999_989, 1_000_000_000_039, (1u64 << 61) - 1] {
        assert!(proved_small_prime(&Integer::from(q)), "{q}");
    }
    // 3825123056546413051 is a strong pseudoprime to the bases 2 to 23, not to 29 and 31.
    assert!(!proved_small_prime(&Integer::from(3_825_123_056_546_413_051u64)));
    let psi: Integer = PSI13.parse().unwrap();
    assert!(!proved_small_prime(&psi));
    let mut above = psi.clone();
    above.next_prime_mut();
    assert!(!proved_small_prime(&above), "a prime at or above psi_13 is refused");
    let mut below = Integer::from(&psi - 1000u32);
    below.next_prime_mut();
    assert!(below < psi && proved_small_prime(&below));
}

/// A valid certificate's text with one field changed in every way of the review's list: all refused, none hangs.
#[test]
fn malformed_and_spoiled_refused() {
    let kind = &GSPIRAL;
    let p = provable_primes(kind, 1, 99)[0];
    let cert = cert_of(kind, &p);
    let text = cert.to_text();
    assert!(check_text(&text).is_ok());
    let bad = malformed_texts(&cert);
    assert!(bad.len() > 60, "{}", bad.len());
    for (what, t) in &bad {
        let t0 = Instant::now();
        assert!(check_text(t).is_err(), "accepted: {what}\n{t}");
        assert!(t0.elapsed() < Duration::from_secs(20), "slow: {what}");
    }
    // Spoiled certificates of every kind: each changed field refused unless the changed one is a true proof.
    let mut changes = 0;
    for kind in SPIRAL_KINDS {
        for p in provable_primes(kind, 6, 5) {
            let c = cert_of(kind, &p);
            for d in spoiled(&c) {
                changes += 1;
                // The number the text names (the text of a kind without j carries no j).
                if let Ok(read) = check_text(&d.to_text()) {
                    let n = spiral_by_name(&read.kind).unwrap().value(&read.params);
                    assert_ne!(n.is_probably_prime(40), IsPrime::No, "spoiled certificate of a composite accepted: {d:?}");
                }
            }
        }
    }
    assert!(changes > 300, "{changes}");
}

/// The malformed variants of a certificate's text (the review's list), with a name each.
pub(crate) fn malformed_texts(cert: &CmCertificate) -> Vec<(String, String)> {
    let text = cert.to_text();
    let lines: Vec<&str> = text.lines().collect();
    let mut out: Vec<(String, String)> = Vec::new();
    let with = |key: &str, val: &str| -> String {
        lines.iter().map(|l| if l.split(" = ").next() == Some(key) { format!("{key} = {val}") } else { l.to_string() }).collect::<Vec<_>>().join("\n")
    };
    let without = |key: &str| -> String { lines.iter().filter(|l| l.split(" = ").next() != Some(key)).copied().collect::<Vec<_>>().join("\n") };
    let n = GSPIRAL.value(&cert.params);
    let n_str = n.to_string();
    let n_plus = Integer::from(&n + &cert.x).to_string();
    for key in ["format", "kind", "L", "a", "b", "A", "B", "x", "y", "s", "digits", "found", "seconds", "program"] {
        out.push((format!("missing {key}"), without(key)));
        let line = lines.iter().find(|l| l.starts_with(&format!("{key} = "))).unwrap();
        out.push((format!("repeated {key}"), format!("{text}{line}\n")));
    }
    for (key, vals) in [
        ("format", vec!["kt-cm-cert-2", "", "KT-CM-CERT-1"]),
        ("kind", vec!["gfermat", "spiral", "GSPIRAL", "gmult", "espiral", "gspiral-mirror"]),
        ("L", vec!["-8", "0", "3", "07", "8.0", "x", "", "33554432", "99999999999999999999"]),
        ("a", vec!["-0", "--3", "+3", "03", "3.5", "", "2147483648", "abc"]),
        ("b", vec!["-0", "0x10", "", "2147483648"]),
        ("A", vec!["-1", &n_str, &n_plus, "", "01"]),
        ("B", vec!["-1", &n_str, "1"]),
        ("x", vec!["-1", &n_str, &n_plus, " 1", "1 "]),
        ("y", vec!["-1", &n_str, "0"]),
        ("digits", vec!["0", "-1", "", "999"]),
        ("seconds", vec!["-1", "NaN", "inf", ""]),
        ("s", vec!["", "2^0", "2^-1", "0^1", "1^5", "4^3", "9^2", "2^1 2^1", "5^1 2^1", "2^99999999999999999999", "2", "^3", "2^", "2^1  3^1"]),
    ] {
        for v in vals {
            out.push((format!("{key} = {v:?}"), with(key, v)));
        }
    }
    // q = 0, 1, 4, 9; a composite q above the trial limit and one above ψ₁₃; s just below the bound; s far too big.
    let s_line = cert.factors.iter().map(|(q, e)| format!("{q}^{e}")).collect::<Vec<_>>().join(" ");
    for extra in ["0^1", "1^1", "4^1", "9^1", "1000000000001^1", "3825123056546413051^1", "3317044064679887385961981^1"] {
        out.push((format!("extra factor {extra}"), with("s", &format!("{s_line} {extra}"))));
    }
    // The same s with a q written twice (q^1 q^(e−1)), and with two factors swapped: refused by the strict rules
    // although s is unchanged.
    if let Some(i) = cert.factors.iter().position(|(_, e)| *e >= 2) {
        let t: Vec<String> = cert
            .factors
            .iter()
            .enumerate()
            .flat_map(|(k, (q, e))| if k == i { vec![format!("{q}^1"), format!("{q}^{}", e - 1)] } else { vec![format!("{q}^{e}")] })
            .collect();
        out.push(("repeated q, same s".into(), with("s", &t.join(" "))));
    }
    if cert.factors.len() >= 2 {
        let mut t: Vec<String> = cert.factors.iter().map(|(q, e)| format!("{q}^{e}")).collect();
        t.swap(0, 1);
        out.push(("unordered q, same s".into(), with("s", &t.join(" "))));
    }
    let last = cert.factors.last().unwrap();
    let below = cert.factors[..cert.factors.len() - 1].iter().map(|(q, e)| format!("{q}^{e}")).chain(std::iter::once(format!("{}^{}", last.0, last.1 - 1)));
    out.push(("one factor fewer".into(), with("s", &below.filter(|t| !t.ends_with("^0")).collect::<Vec<_>>().join(" "))));
    out.push(("s far too big".into(), with("s", &format!("{s_line} 1000003^400000"))));
    out.push(("unknown key".into(), format!("{text}colour = blue\n")));
    out.push(("text key".into(), format!("{text}A2 = 1\n")));
    out.push(("no equals".into(), format!("{text}garbage\n")));
    out.push(("j on gspiral".into(), format!("{text}j = 1\n")));
    out.push(("empty".into(), String::new()));
    out.push(("A = B = 0".into(), with("B", "0").replace(&format!("A = {}", cert.a_coef), "A = 0")));
    out
}

/// Every one-field change of a certificate (the prototype's check_spoiled): A, B, x, y by ±1, each parameter, each
/// exponent by ±1, each q to the next prime, an extra 9, the kind swapped.
pub(crate) fn spoiled(c: &CmCertificate) -> Vec<CmCertificate> {
    let mut out = Vec::new();
    let n = spiral_by_name(&c.kind).unwrap().value(&c.params);
    for which in 0..4 {
        for d in [1i32, -1] {
            let mut e = c.clone();
            let f = match which {
                0 => &mut e.a_coef,
                1 => &mut e.b_coef,
                2 => &mut e.x,
                _ => &mut e.y,
            };
            *f += d;
            red(f, &n);
            out.push(e);
        }
    }
    for which in 0..4 {
        let mut e = c.clone();
        match which {
            0 => e.params.l *= 2,
            1 => e.params.a += 2,
            2 => e.params.b += 2,
            _ => e.params.j += 1,
        }
        out.push(e);
    }
    for i in 0..c.factors.len() {
        for d in [1i64, -1] {
            let mut e = c.clone();
            let v = e.factors[i].1 as i64 + d;
            if v == 0 {
                e.factors.remove(i);
            } else {
                e.factors[i].1 = v as u64;
            }
            out.push(e);
        }
        let mut e = c.clone();
        let next = Integer::from(e.factors[i].0.next_prime_ref());
        if e.factors.iter().all(|(q, _)| *q != next) {
            e.factors[i].0 = next;
            e.factors.sort();
            out.push(e);
        }
    }
    let mut e = c.clone();
    e.factors.push((Integer::from(9), 1));
    e.factors.sort();
    out.push(e);
    let mut e = c.clone();
    e.kind = match c.kind.as_str() {
        "gspiral" => "gspiral-mirror",
        "gspiral-mirror" => "gspiral",
        "gmult" => "gspiral",
        _ => "gspiral",
    }
    .to_string();
    e.params.j = 0;
    out.push(e);
    out
}

/// Fermat's test with the check: agrees with GMP's test on many numbers, and a fault put into any step is caught
/// (the verdict stays right, the failure is counted).
#[test]
fn prp_with_check() {
    let mut rng = Rng(3);
    for _ in 0..300 {
        let bits = 20 + rng.below(400) as u32;
        let mut n = Integer::from(rng.next()) << (bits.saturating_sub(64));
        n += rng.next() | 1;
        let (prp, st) = prp_checked(&n, None).unwrap();
        let want = Integer::from(3).pow_mod(&Integer::from(&n - 1u32), &n).unwrap() == 1;
        assert_eq!(prp, want, "{n}");
        assert_eq!(st.failures, 0);
    }
    for p in provable_primes(&GSPIRAL, 20, 17) {
        let n = GSPIRAL.value(&p);
        let total = u64::from(n.significant_bits());
        for f in [0, total / 3, total - 2] {
            let (prp, st) = prp_checked(&n, Some(f)).unwrap();
            assert!(prp, "{n} fault at {f}");
            assert!(st.failures >= 1, "{n}: fault at {f} not seen");
        }
    }
    // Carmichael numbers prime to 3 pass Fermat base 3; the proof is what stops them (the prover never proves a
    // composite, above).
    assert!(prp_checked(&Integer::from(1105), None).unwrap().0);
}

/// The kinds named in the summary: one proof of each at a fixed point, written out, so a change shows.
#[test]
fn examples_of_each_kind() {
    for (kind, p) in [(&GSPIRAL, sp(4, 3, 5, 0)), (&GSPIRAL_MIRROR, sp(8, 7, 3, 0)), (&GMULT, sp(4, 3, 4, 1)), (&ESPIRAL, sp(6, 2, 7, 0))] {
        let n = kind.value(&p);
        if n.is_probably_prime(30) == IsPrime::No {
            continue;
        }
        let c = cert_of(kind, &p);
        assert_eq!(verify_cm_certificate(&c).unwrap(), n);
    }
}

fn repo_root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

fn temp_dir(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("kt_cm_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Runs the Python checker on these files; returns its stdout lines, one per file ("OK ..." or "FAIL ...").
pub(crate) fn python_check_lines(files: &[std::path::PathBuf]) -> Vec<String> {
    let mut lines = Vec::new();
    for chunk in files.chunks(200) {
        let out = std::process::Command::new("python")
            .arg("software/recheck_cert.py")
            .args(chunk)
            .current_dir(repo_root())
            .output()
            .expect("python runs");
        lines.extend(String::from_utf8_lossy(&out.stdout).lines().map(str::to_string));
    }
    assert_eq!(lines.len(), files.len(), "one line per file");
    lines
}

/// The driver of the agreement test: reads lines `F kind L a b j [A B x y q^e,...]` (a form, with the Rust
/// certificate's fields when Rust proved it) and `X N A B x y q^e,...` (a forgery), and prints per line the
/// prototype's prover verdict and its checker's verdict on the Rust certificate, or the checker's (recheck_cert.py)
/// and the prototype's verdicts on the forgery.
const DRIVER: &str = r#"
import random, sys
sys.path.insert(0, "software")
sys.setrecursionlimit(10000)
import spiral_cm_prototype as P
import recheck_cert as C
from gmpy2 import mpz
rng = random.Random(5)
def facs(t):
    return [(mpz(q), int(e)) for q, e in (x.split("^") for x in t.split(","))]
for line in open(sys.argv[1]):
    w = line.split()
    if w[0] == "F":
        kind, L, a, b, j = w[1], int(w[2]), int(w[3]), int(w[4]), int(w[5])
        if kind == "espiral":
            f = {"kind": "eisenstein", "a": a, "b": b, "L": L}
        else:
            c = (1, 0)
            for _ in range(j):
                c = (c[0] - c[1], c[0] + c[1])
            f = {"kind": "mirror" if kind == "gspiral-mirror" else "spiral", "a": a, "b": b, "L": L, "c": c}
        v, _, _ = P.prove(f, tries=96, rng=rng)
        ok = "-"
        if len(w) > 6:
            cert = {"form": f, "A": int(w[6]), "B": int(w[7]), "x": int(w[8]), "y": int(w[9]),
                    "factors": {int(q): e for q, e in facs(w[10])}}
            ok = "accept" if P.verify(cert)[0] else "refuse"
            if int(P.form_N(f)) != int(C.cm_value(kind, L, mpz(a), mpz(b), j)):
                ok = "N-differs"
        print(v.replace(" ", "-"), ok)
    else:
        N, A, B, x, y = (mpz(v) for v in w[1:6])
        fs = facs(w[6])
        try:
            C.cm_verify_n(N, A, B, x, y, fs)
            c1 = "accept"
        except Exception:
            c1 = "refuse"
        ok, _ = P.verify_N(N, {"A": A, "B": B, "x": x, "y": y, "factors": {int(q): e for q, e in fs}})
        print(c1, "accept" if ok else "refuse")
"#;

/// Agreement of the four: the Rust prover and checker, the Python prototype (prover and checker) and the Python
/// checker of recheck_cert.py, on several hundred primes of each kind (and the rule's lines), every forgery of the
/// prototype's list, every malformed text and every spoiled certificate.
#[test]
fn python_agreement() {
    let dir = temp_dir("agree");
    let mut input = String::new();
    let mut want = Vec::new();
    let mut cert_files = Vec::new();
    let mut per_kind = std::collections::BTreeMap::new();
    for kind in SPIRAL_KINDS {
        let mut ps = sample_primes(kind, 300, 101 + kind.name().len() as u64);
        ps.extend(line_primes(kind).into_iter().take(40));
        for p in ps {
            let line = format!("F {} {} {} {} {}", kind.name(), p.l, p.a, p.b, p.j);
            match prove(kind, &p, 0.0).unwrap() {
                CmOutcome::Proved { cert, .. } => {
                    let fs = cert.factors.iter().map(|(q, e)| format!("{q}^{e}")).collect::<Vec<_>>().join(",");
                    input += &format!("{line} {} {} {} {} {fs}\n", cert.a_coef, cert.b_coef, cert.x, cert.y);
                    want.push("proved accept".to_string());
                    let f = dir.join(format!("c{}.txt", cert_files.len()));
                    std::fs::write(&f, cert.to_text()).unwrap();
                    cert_files.push(f);
                    *per_kind.entry(kind.name()).or_insert(0) += 1;
                }
                CmOutcome::NotProved { .. } => {
                    input += &format!("{line}\n");
                    want.push("not-proved -".to_string());
                }
            }
        }
    }
    let forg: Vec<Forgery> = forgeries(100, 21).into_iter().chain(equal_order_forgeries(60, 23)).collect();
    for g in &forg {
        let fs = g.factors.iter().map(|(q, e)| format!("{q}^{e}")).collect::<Vec<_>>().join(",");
        input += &format!("X {} {} {} {} {} {fs}\n", g.n, g.a, g.b, g.x, g.y);
        want.push("refuse refuse".to_string());
    }
    let inp = dir.join("input.txt");
    std::fs::write(&inp, &input).unwrap();
    let drv = dir.join("driver.py");
    std::fs::write(&drv, DRIVER).unwrap();
    let out = std::process::Command::new("python").arg(&drv).arg(&inp).current_dir(repo_root()).output().expect("python runs");
    let got: Vec<String> = String::from_utf8_lossy(&out.stdout).lines().map(str::to_string).collect();
    assert_eq!(got.len(), want.len(), "driver output: {}", String::from_utf8_lossy(&out.stderr));
    let lines: Vec<&str> = input.lines().collect();
    for (i, (g, w)) in got.iter().zip(&want).enumerate() {
        assert_eq!(g, w, "line {}: {}", i + 1, lines[i]);
    }
    for k in SPIRAL_KINDS {
        assert!(per_kind.get(k.name()).copied().unwrap_or(0) >= 250, "{per_kind:?}");
    }
    // The checker of recheck_cert.py on every Rust certificate.
    for (f, l) in cert_files.iter().zip(python_check_lines(&cert_files)) {
        assert!(l.starts_with("OK "), "{}: {l}", f.display());
    }
    // Malformed texts and spoiled certificates: the Python checker's verdict equals the Rust checker's, and the
    // malformed ones are all refused.
    let mut files = Vec::new();
    let mut rust = Vec::new();
    for kind in SPIRAL_KINDS {
        for p in provable_primes(kind, 3, 31) {
            let c = cert_of(kind, &p);
            let texts: Vec<String> = malformed_texts(&c).into_iter().map(|(_, t)| t).chain(spoiled(&c).iter().map(CmCertificate::to_text)).collect();
            for t in texts {
                let f = dir.join(format!("m{}.txt", files.len()));
                std::fs::write(&f, &t).unwrap();
                files.push(f);
                rust.push(check_text(&t).is_ok());
            }
        }
    }
    let py = python_check_lines(&files);
    let mut refused = 0;
    for ((f, l), r) in files.iter().zip(&py).zip(&rust) {
        assert_eq!(l.starts_with("OK "), *r, "{}: Python says {l}, Rust {r}", f.display());
        refused += usize::from(!r);
    }
    assert!(refused > 500, "{refused}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Cipolla's square root: a true root mod a prime; "composite" only when a step shows it (a t whose t² − v has
/// Jacobi symbol 0 mod N); and when no t up to 10,000 gives a non-residue it gives up, which the prover reports as
/// "not proved", never as "composite" (here N = p², where no Jacobi symbol mod N is −1, so the search never ends).
#[test]
fn cipolla_gives_up_without_calling_composite() {
    let p = Integer::from(Integer::u_pow_u(10, 40)).next_prime();
    for v in 2..60u32 {
        let v = Integer::from(v);
        if v.jacobi(&p) == 1 {
            match cipolla(&v, &p) {
                Root::Found(y) => assert_eq!(Integer::from(y.square_ref()) % &p, v),
                other => panic!("no root of {v} mod a prime: {other:?}"),
            }
        }
    }
    let p2 = Integer::from(p.square_ref());
    let two = Integer::from(2);
    assert_eq!(two.jacobi(&p2), 1);
    assert_eq!(cipolla(&two, &p2), Root::GaveUp);
    let (reason, composite) = no_root(Root::GaveUp);
    assert!(reason.starts_with("not proved") && !composite, "{reason}");
    // N = 3p, v = 4: t = 1 gives t² − v = −3, a multiple of 3, so Jacobi 0 and N is shown composite.
    let n3 = Integer::from(&p * 3u32);
    assert_eq!(cipolla(&Integer::from(4), &n3), Root::Composite);
    let (reason, composite) = no_root(Root::Composite);
    assert!(reason == "N is composite: no square root" && composite, "{reason}");
}
