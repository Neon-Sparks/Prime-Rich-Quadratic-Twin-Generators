//! The kinds built on powers of a base b at a fixed level n (the *base family*; see the notes of [`crate::kind`]):
//!
//! * `gfermat`: generalised Fermat primes b^(2^n) + 1, b even;
//! * `cyclo-plus`: N₊ = b^(2^n) − b^(2^(n−1)) + 1 = Φ_(3·2^n)(b), the cyclotomic value;
//! * `cyclo-minus`: N₋ = b^(2^n) − b^(2^(n−1)) − 1 = N₊ − 2;
//! * `cyclo`: cyclotomic twins (N₋, N₊), N₊ tested first.
//!
//! With x = b^(2^(n−1)): N₊ = x² − x + 1 and N₋ = x² − x − 1, so N₊ − 1 = N₋ + 1 = x(x − 1) (the design in
//! docs/superpowers/specs/2026-12-10-cyclotomic-twins-design.md, Section 3).
//!
//! **Factor laws** (each checked against trial division in the tests; p an odd prime):
//!
//! * b^(2^n) + 1: p | N gives b^(2^n) ≡ −1, so b has order exactly 2^(n+1) mod p and **p ≡ 1 (mod 2^(n+1))**. With
//!   b even N is odd. The b mod p with p | N are the 2^n elements of order 2^(n+1): c^j for odd j < 2^(n+1), c any
//!   element of that order.
//! * Φ_(3·2^n)(b): a prime factor of a cyclotomic value Φ_M(b) divides M or is ≡ 1 (mod M); N₊ is odd, and for
//!   n ≥ 2 x is a square, so x ≡ 0 or 1 (mod 3) and N₊ ≡ 1 (mod 3). So **p ≡ 1 (mod 3·2^n)**, and the roots are
//!   the 2^n elements of order exactly 3·2^n: c^j for j < 3·2^n prime to 6.
//! * x² − x − 1: p | N₋ means x ≡ r with r² − r − 1 ≡ 0, i.e. (2r − 1)² ≡ 5, so 5 is a square mod p (p ≠ 5):
//!   by quadratic reciprocity (5/p) = (p/5), so **p ≡ ±1 (mod 10)**. 2 never divides N₋ (x² − x is even), 3 never
//!   (x² − x − 1 ≡ 2, 2, 1 for x ≡ 0, 1, 2 mod 3), and 5 not for n ≥ 2 (that needs x ≡ 3 mod 5, and x is then a
//!   square, ≡ 0, 1 or 4). The law is a condition on p only; which b it takes is the further condition that
//!   r = (1 ± √5)/2 be a 2^(n−1)-th power: the roots are found by n − 1 repeated square roots from each r.
//!
//! **Size.** The b of one level n are below [`B_LIMIT`] = 2^31 (one transform word per base-b digit later; the
//! design's cap). For a target of D digits the hunt takes the smallest n ≥ the kind's least n at which some b
//! below 2^31 gives D digits, and the band of b whose largest member has exactly D digits ([`band`]).

use crate::family::Result;
use crate::modp::{mulmod, powmod, sqrt_mod};
use crate::sieve::Mont;
use rug::ops::Pow;
use rug::Integer;

/// Every b of a hunt is below this (31 bits; the design's cap, Section 3.3).
pub const B_LIMIT: u64 = 1 << 31;
/// The largest level n taken (2^n fits a u32 exponent with room; far beyond any useful size).
pub const N_MAX: u32 = 24;

/// One number of a find of the base family, for the candidate's b and n.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BaseMember {
    /// b^(2^n) + 1.
    GFermat,
    /// b^(2^n) − b^(2^(n−1)) + 1 = Φ_(3·2^n)(b).
    CycloPlus,
    /// b^(2^n) − b^(2^(n−1)) − 1.
    CycloMinus,
}

impl BaseMember {
    /// The least level n of the member: 1 for b^(2^n) + 1, 2 for the cyclotomic pair (the factor laws above need
    /// x to be a square).
    pub fn min_n(self) -> u32 {
        match self {
            BaseMember::GFermat => 1,
            _ => 2,
        }
    }

    /// The member's number for b and n.
    pub fn value(self, b: u64, n: u32) -> Integer {
        match self {
            BaseMember::GFermat => Integer::from(b).pow(1u32 << n) + 1u32,
            BaseMember::CycloPlus | BaseMember::CycloMinus => {
                let x = Integer::from(b).pow(1u32 << (n - 1));
                let v = Integer::from(&x * &x) - x;
                if self == BaseMember::CycloPlus {
                    v + 1u32
                } else {
                    v - 1u32
                }
            }
        }
    }

    /// The member as the certificate and the records write it: "b^(2^n)+1".
    pub fn label(self) -> &'static str {
        match self {
            BaseMember::GFermat => "b^(2^n)+1",
            BaseMember::CycloPlus => "b^(2^n)-b^(2^(n-1))+1",
            BaseMember::CycloMinus => "b^(2^n)-b^(2^(n-1))-1",
        }
    }

    /// The member in plain text for people: "b^(2^n) + 1".
    pub fn equation(self) -> &'static str {
        match self {
            BaseMember::GFermat => "b^(2^n) + 1",
            BaseMember::CycloPlus => "b^(2^n) − b^(2^(n−1)) + 1",
            BaseMember::CycloMinus => "b^(2^n) − b^(2^(n−1)) − 1",
        }
    }

    /// The member with b and n filled in, in the syntax of PFGW and PRST: "30^32+1", "6^8-6^4+1".
    pub fn text(self, b: u64, n: u32) -> String {
        let e = 1u64 << n;
        match self {
            BaseMember::GFermat => format!("{b}^{e}+1"),
            BaseMember::CycloPlus => format!("{b}^{e}-{b}^{}+1", e / 2),
            BaseMember::CycloMinus => format!("{b}^{e}-{b}^{}-1", e / 2),
        }
    }

    /// Whether the member is proved from N − 1 (Pocklington); otherwise from N + 1 (Morrison).
    pub fn by_n_minus_1(self) -> bool {
        self != BaseMember::CycloMinus
    }

    /// The test that proves the member prime, in words.
    pub fn proof_name(self) -> &'static str {
        if self.by_n_minus_1() {
            "the N − 1 test (Pocklington)"
        } else {
            "the N + 1 test (Morrison)"
        }
    }

    /// The factor law in words, for n.
    pub fn factor_law(self, n: u32) -> String {
        match self {
            BaseMember::GFermat => format!("every prime factor is 1 mod 2^{}", n + 1),
            BaseMember::CycloPlus => format!("every prime factor is 1 mod 3*2^{n}"),
            BaseMember::CycloMinus => "every prime factor is 1 or 9 mod 10".into(),
        }
    }

    /// Whether the odd prime p may divide the member at level n (the factor law).
    pub fn admits(self, p: u64, n: u32) -> bool {
        match self {
            BaseMember::GFermat => (p - 1).is_multiple_of(1u64 << (n + 1)),
            BaseMember::CycloPlus => (p - 1).is_multiple_of(3u64 << n),
            BaseMember::CycloMinus => matches!(p % 10, 1 | 9),
        }
    }

    /// The order the roots of a +1 form have mod p (2^(n+1), or 3·2^n), and the primes dividing it.
    fn order(self, n: u32) -> (u64, &'static [u64]) {
        match self {
            BaseMember::GFermat => (1u64 << (n + 1), &[2]),
            _ => (3u64 << n, &[2, 3]),
        }
    }

    /// Every b mod p (0 <= b < p) for which the odd prime p (below 2^63) divides the member at level n, in
    /// increasing order; empty when the factor law excludes p.
    pub fn roots(self, p: u64, n: u32) -> Vec<u64> {
        if !self.admits(p, n) {
            return Vec::new();
        }
        let mut out = match self {
            BaseMember::GFermat | BaseMember::CycloPlus => {
                let (m, qs) = self.order(n);
                let c = element_of_order(p, m, qs);
                // c^j for j < m prime to m's primes: the elements of order exactly m.
                let mut out = Vec::with_capacity(1 << n);
                let mut r = 1u64;
                for j in 0..m {
                    if qs.iter().all(|&q| !j.is_multiple_of(q)) {
                        out.push(r);
                    }
                    r = mulmod(r, c, p);
                }
                out
            }
            BaseMember::CycloMinus => {
                // r = (1 ± √5)/2, then n − 1 square roots: b^(2^(n−1)) ≡ r.
                let s = sqrt_mod(5, p).expect("5 is a square mod p = ±1 mod 10");
                let half = p.div_ceil(2);
                let mut set = vec![mulmod((1 + s) % p, half, p), mulmod((1 + p - s) % p, half, p)];
                for _ in 1..n {
                    set = set.into_iter().flat_map(|x| square_roots(x, p)).collect();
                }
                set
            }
        };
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The modulus M of the member's factor law where it is a progression (every prime factor is 1 mod M): 2^(n+1)
    /// for b^(2^n) + 1, 3·2^n for N₊; None for N₋ (p ≡ ±1 mod 10 is half of all primes).
    pub fn law_modulus(self, n: u32) -> Option<u64> {
        match self {
            BaseMember::CycloMinus => None,
            _ => Some(self.order(n).0),
        }
    }

    /// Calls `f(b)` for every b mod p (0 <= b < p) for which the odd prime p (below 2^63) divides the member at level
    /// n, each once, in no fixed order: the set of [`BaseMember::roots`], with Montgomery arithmetic and no list or
    /// sort. Nothing when the factor law excludes p.
    pub fn for_each_root(self, p: u64, n: u32, mut f: impl FnMut(u64)) {
        if !self.admits(p, n) {
            return;
        }
        let mt = Mont::new(p);
        match self {
            BaseMember::GFermat | BaseMember::CycloPlus => {
                let (m, qs) = self.order(n);
                let Some(c) = element_of_order_mont(&mt, p, m, qs) else { return };
                let c = mt.to_m(c);
                // b^(2^n) + 1: c^j, j odd < 2^(n+1). N₊: c^j, j < 3·2^n with j ≡ 1 or 5 (mod 6).
                let (firsts, stride, count): (&[u64], u64, u64) = if self == BaseMember::GFermat {
                    (&[1], 2, 1u64 << n)
                } else {
                    (&[1, 5], 6, 1u64 << (n - 1))
                };
                let step = mt.pow_m(c, stride);
                for &j in firsts {
                    let mut x = mt.pow_m(c, j);
                    for _ in 0..count {
                        f(mt.from_m(x));
                        x = mt.mul(x, step);
                    }
                }
            }
            BaseMember::CycloMinus => {
                // r = (1 ± √5)/2 must be a 2^(n−1)-th power: r^((p−1)/gcd(p−1, 2^(n−1))) = 1. Then n − 1 square roots.
                let Some(s) = mt.sqrt_residue(5 % p) else { return };
                let half = mt.to_m(p.div_ceil(2));
                let one = mt.one();
                let sm = mt.to_m(s);
                let d = 1u64 << (n - 1).min((p - 1).trailing_zeros());
                let e = (p - 1) / d;
                let mut level: Vec<u64> = Vec::new();
                for r in [mt.mul(mt.add(one, sm), half), mt.mul(mt.sub(one, sm), half)] {
                    if r == 0 || mt.pow_m(r, e) == one {
                        level.push(r);
                    }
                }
                for _ in 1..n {
                    if level.is_empty() {
                        return;
                    }
                    let mut next = Vec::with_capacity(level.len() * 2);
                    for &x in &level {
                        if x == 0 {
                            next.push(0);
                        } else if mt.pow_m(x, (p - 1) / 2) == one {
                            if let Some(y) = mt.sqrt_residue(mt.from_m(x)) {
                                let y = mt.to_m(y);
                                next.push(y);
                                next.push(mt.sub(0, y));
                            }
                        }
                    }
                    level = next;
                }
                for x in level {
                    f(mt.from_m(x));
                }
            }
        }
    }

    /// Whether the odd prime p (below 2^63; `mt` its Montgomery context) divides the member at b and level n: the
    /// member's value mod p from x = b^(2^(n−1)) by n − 1 squarings, the definition itself.
    #[inline]
    pub(crate) fn divides_at(self, mt: &Mont, b: u64, n: u32) -> bool {
        let mut x = mt.to_m(b);
        for _ in 1..n {
            x = mt.mul(x, x);
        }
        let x2 = mt.mul(x, x);
        let one = mt.one();
        match self {
            BaseMember::GFermat => mt.add(x2, one) == 0,
            BaseMember::CycloPlus => mt.add(mt.sub(x2, x), one) == 0,
            BaseMember::CycloMinus => mt.sub(mt.sub(x2, x), one) == 0,
        }
    }

    /// How many b mod p the odd prime p takes: the length of [`BaseMember::roots`], in closed form where there is
    /// one (2^n for an admitted p of the +1 forms).
    pub fn root_count(self, p: u64, n: u32) -> u64 {
        match self {
            BaseMember::CycloMinus => self.roots(p, n).len() as u64,
            _ if self.admits(p, n) => 1u64 << n,
            _ => 0,
        }
    }
}

/// An element of order exactly m mod the prime p (m | p − 1; `qs` the primes dividing m): a^((p−1)/m) for the first
/// a = 2, 3, … whose power is not of a smaller order.
fn element_of_order(p: u64, m: u64, qs: &[u64]) -> u64 {
    (2..p)
        .map(|a| powmod(a, (p - 1) / m, p))
        .find(|&c| qs.iter().all(|&q| powmod(c, m / q, p) != 1))
        .expect("the multiplicative group mod p is cyclic of order p − 1, which m divides")
}

/// [`element_of_order`] with Montgomery arithmetic (the same element: the same a and the same power), plain result.
/// The search stops at a = 2^16 (for a prime p the first a is far smaller): a composite p fed in by a fault gives
/// None, not a hang.
fn element_of_order_mont(mt: &Mont, p: u64, m: u64, qs: &[u64]) -> Option<u64> {
    let one = mt.one();
    (2..p.min(1 << 16)).map(|a| mt.pow_m(mt.to_m(a), (p - 1) / m)).find(|&c| qs.iter().all(|&q| mt.pow_m(c, m / q) != one)).map(|c| mt.from_m(c))
}

/// Every y with y² ≡ x (mod p): none, one (x = 0) or two.
fn square_roots(x: u64, p: u64) -> Vec<u64> {
    match sqrt_mod(x, p) {
        Some(0) => vec![0],
        Some(y) => vec![y, p - y],
        None => Vec::new(),
    }
}

/// A kind of the base family; see the module notes.
#[derive(Debug)]
pub struct BaseKind {
    name: &'static str,
    plain_name: &'static str,
    description: &'static str,
    plain_line: &'static str,
    words: (&'static str, &'static str),
    members: &'static [BaseMember],
}

pub static GFERMAT: BaseKind = BaseKind {
    name: "gfermat",
    plain_name: "Generalised Fermat primes",
    description: "generalised Fermat primes b^(2^n)+1 (b even)",
    plain_line: "One prime of the form b^(2^n) + 1 with b even.",
    words: ("prime", "primes"),
    members: &[BaseMember::GFermat],
};

pub static CYCLO_PLUS: BaseKind = BaseKind {
    name: "cyclo-plus",
    plain_name: "Cyclotomic primes (+1)",
    description: "primes b^(2^n)-b^(2^(n-1))+1, the cyclotomic value Phi(3*2^n, b)",
    plain_line: "One prime of the form b^(2^n) − b^(2^(n−1)) + 1.",
    words: ("prime", "primes"),
    members: &[BaseMember::CycloPlus],
};

pub static CYCLO_MINUS: BaseKind = BaseKind {
    name: "cyclo-minus",
    plain_name: "Cyclotomic primes (−1)",
    description: "primes b^(2^n)-b^(2^(n-1))-1",
    plain_line: "One prime of the form b^(2^n) − b^(2^(n−1)) − 1.",
    words: ("prime", "primes"),
    members: &[BaseMember::CycloMinus],
};

pub static CYCLO: BaseKind = BaseKind {
    name: "cyclo",
    plain_name: "Cyclotomic twin primes",
    description: "cyclotomic twins b^(2^n)-b^(2^(n-1)) -/+ 1",
    plain_line: "Two primes that differ by 2, b^(2^n) − b^(2^(n−1)) ∓ 1.",
    words: ("twin", "twins"),
    members: &[BaseMember::CycloPlus, BaseMember::CycloMinus],
};

/// Every kind of the base family, in the order `kt kinds` lists them (after the kinds of K·2^m).
pub static BASE_KINDS: &[&BaseKind] = &[&GFERMAT, &CYCLO_PLUS, &CYCLO_MINUS, &CYCLO];

/// The base kind of this name.
pub fn base_by_name(name: &str) -> Option<&'static BaseKind> {
    BASE_KINDS.iter().copied().find(|k| k.name == name)
}

impl BaseKind {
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
    pub fn words(&self) -> (&'static str, &'static str) {
        self.words
    }
    /// The members in test order: the first is tested for every survivor, the others only while those before them
    /// are prime.
    pub fn members(&self) -> &'static [BaseMember] {
        self.members
    }

    /// The least level n of the kind.
    pub fn min_n(&self) -> u32 {
        self.members.iter().map(|m| m.min_n()).max().unwrap_or(1)
    }

    /// The distance between two candidates b: 2 for `gfermat` (b even: an odd b makes b^(2^n) + 1 even), else 1.
    pub fn step(&self) -> u64 {
        if self.members.contains(&BaseMember::GFermat) {
            2
        } else {
            1
        }
    }

    /// The smallest b of the kind: 2.
    pub fn first_b(&self) -> u64 {
        2
    }

    /// The member with the most digits: N₊ wherever it is a member (N₋ = N₊ − 2).
    pub fn largest(&self) -> BaseMember {
        if self.members.contains(&BaseMember::CycloPlus) {
            BaseMember::CycloPlus
        } else {
            self.members[0]
        }
    }

    /// Refuses a level n outside [least n, [`N_MAX`]].
    pub fn check_n(&self, n: u32) -> Result<()> {
        if n < self.min_n() || n > N_MAX {
            return Err(format!("kind {}: n must be {} to {N_MAX}, got {n}", self.name, self.min_n()));
        }
        Ok(())
    }

    /// Refuses a base b outside [2, 2^32), and for `gfermat` an odd b (b^(2^n) + 1 is then even, never a prime): the
    /// candidates a hunt takes ([`BaseKind::step`]), so `kt prove` takes the same.
    pub fn check_b(&self, b: u64) -> Result<()> {
        if !(2..1 << 32).contains(&b) {
            return Err(format!("kind {}: give 2 <= b < 2^32, got b = {b}", self.name));
        }
        if self.step() == 2 && b % 2 == 1 {
            return Err(format!("kind {}: b must be even (an odd b makes b^(2^n)+1 even, never a prime), got b = {b}", self.name));
        }
        Ok(())
    }

    /// Decimal digits of the find's largest member, exactly.
    pub fn digits(&self, b: u64, n: u32) -> u64 {
        digits_of(&self.largest().value(b, n))
    }

    /// The find with b and n filled in: the members, separated by commas.
    pub fn find_text(&self, b: u64, n: u32) -> String {
        self.members.iter().map(|m| m.text(b, n)).collect::<Vec<_>>().join(", ")
    }

    /// The members' rules of the sieve and their proofs in words, for the hunt's first lines.
    pub fn proofs_text(&self) -> String {
        let mut names: Vec<&str> = Vec::new();
        for m in self.members {
            if !names.contains(&m.proof_name()) {
                names.push(m.proof_name());
            }
        }
        names.join(" and ")
    }

    /// The heuristic constant C of the kind at level n, so that a candidate b is a find with chance C / ∏ ln N_i
    /// (Bateman and Horn's heuristic, as the twin constant Π₂ for K·2^m ± 1):
    ///
    /// C = 2^k ∏_(p >= 3) (1 − ω(p)/p) / (1 − 1/p)^k,
    ///
    /// k the number of members and ω(p) the classes of b mod p that put a factor p in some member (the members'
    /// roots; disjoint, as two members differ by 2). The 2^k is the prime 2, which divides no member of a candidate
    /// (b even for `gfermat`). ω(p) is 2^n on the primes p ≡ 1 (mod 2^(n+1)) for b^(2^n) + 1 and (mod 3·2^n) for
    /// N₊, and 0 elsewhere; for N₋ it is counted by [`BaseMember::roots`]. Computed: the product over every prime
    /// below [`TAIL_EXACT`] = 2^22 exactly, then for the +1 forms along their progression up to max(2^22, 2^14·M)
    /// (M the modulus of the law), the factor (1 − 1/p)^(−1) there by Mertens's theorem; beyond that, and for N₋
    /// beyond 2^22, ω(p) averages 1 and the factors are taken as 1. Checked against a direct count at n = 3 in the
    /// tests.
    pub fn constant(&self, n: u32) -> f64 {
        cached((self.name, n, 0), || {
            let k = self.members.len() as i32;
            2f64.powi(k) * (local_log(self.members, n, 3, TAIL_EXACT) + self.progression_log(n, TAIL_EXACT)).exp()
        })
    }

    /// Σ over the +1 members of ln ∏ (1 − ω(p)/p)/(1 − 1/p) over the primes in [lo, their progression's end): the
    /// part of the products beyond [`TAIL_EXACT`], where only the +1 forms' strong congruence keeps ω from
    /// averaging 1 (see [`BaseKind::sieve_factor`]).
    fn progression_log(&self, n: u32, lo: u64) -> f64 {
        self.members
            .iter()
            .filter(|m| m.by_n_minus_1())
            .map(|&m| {
                let (order, _) = m.order(n);
                let hi = TAIL_EXACT.max(order << 14);
                if lo >= hi {
                    return 0.0;
                }
                let mut s = 0.0;
                let mut p = (lo - 1).div_ceil(order) * order + 1;
                while p < hi {
                    if is_prime_u64(p) {
                        s += (-((1u64 << n) as f64) / p as f64).ln_1p();
                    }
                    p += order;
                }
                // ∏ (1 − 1/p)^(−1) over [lo, hi) by Mertens's theorem: ln hi / ln lo.
                s + ((hi as f64).ln() / (lo as f64).ln()).ln()
            })
            .sum()
    }

    /// Expected finds per candidate b (before any sieve) for members of size ln N each.
    pub fn finds_per_b(&self, n: u32, ln_n: f64) -> f64 {
        self.constant(n) / ln_n.powi(self.members.len() as i32)
    }

    /// The chance that a survivor of a sieve to `depth` (every prime 3 <= p < depth applied) is a find, times
    /// ∏ ln N_i: the chance of a candidate, C / ∏ ln N_i, divided by the share that survives, ∏_(3<=p<B) (1 − ω(p)/p).
    /// That is (2 ∏_(3<=p<B) (1 − 1/p)^(−1))^k · ∏_(p>=B) (1 − ω(p)/p)/(1 − 1/p)^k: the first factor is
    /// e^γ ln B by Mertens's theorem (computed exactly below 2^26), the second the tail of C beyond the depth,
    /// computed as [`BaseKind::constant`] is (it matters where the depth is small against the law's modulus).
    pub fn sieve_factor(&self, n: u32, depth: u64) -> f64 {
        let depth = depth.max(3);
        cached((self.name, n, depth), || {
            let k = self.members.len() as i32;
            let tail = if depth < TAIL_EXACT {
                local_log(self.members, n, depth, TAIL_EXACT) + self.progression_log(n, TAIL_EXACT)
            } else {
                self.progression_log(n, depth)
            };
            mertens(depth).powi(k) * tail.exp()
        })
    }

    /// Expected tests of the first member per find after a sieve to `depth`, for members of size ln N.
    pub fn tests_per_find(&self, n: u32, ln_n: f64, depth: u64) -> f64 {
        ln_n.powi(self.members.len() as i32) / self.sieve_factor(n, depth)
    }
}

/// The primes below this enter the heuristic's products exactly ([`BaseKind::constant`]).
pub const TAIL_EXACT: u64 = 1 << 22;

/// The products of the heuristic, worked out once per kind, level and depth (0 for the constant) in a process.
fn cached(key: (&'static str, u32, u64), f: impl FnOnce() -> f64) -> f64 {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    type Cache = Mutex<HashMap<(&'static str, u32, u64), f64>>;
    static CACHE: OnceLock<Cache> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(&v) = cache.lock().unwrap().get(&key) {
        return v;
    }
    let v = f();
    cache.lock().unwrap().insert(key, v);
    v
}

/// ln ∏ (1 − ω(p)/p)/(1 − 1/p)^k over the primes p in [max(lo, 3), hi), ω(p) the members' roots together.
fn local_log(members: &[BaseMember], n: u32, lo: u64, hi: u64) -> f64 {
    use rayon::prelude::*;
    let k = members.len() as f64;
    crate::primes_in(lo.max(3), hi)
        .par_iter()
        .map(|&p| {
            let w: u64 = members.iter().map(|m| m.root_count(p, n)).sum();
            let pf = p as f64;
            (-(w as f64) / pf).ln_1p() - k * (-1.0 / pf).ln_1p()
        })
        .sum()
}

/// 2 ∏_(3<=p<B) (1 − 1/p)^(−1): exactly for B up to 2^26, else e^γ ln B (Mertens's theorem).
fn mertens(b: u64) -> f64 {
    if b > 1 << 26 {
        return crate::search::EULER_GAMMA.exp() * (b as f64).ln();
    }
    cached(("mertens", 0, b), || 2.0 * crate::primes_in(3, b).iter().map(|&p| -(-1.0 / p as f64).ln_1p()).sum::<f64>().exp())
}

/// Decimal digits of a positive number, exactly, without writing it out.
pub fn digits_of(v: &Integer) -> u64 {
    if *v < 10u32 {
        return 1;
    }
    // A first count from the bits, then put right against powers of 10.
    let bits = u64::from(v.significant_bits());
    let mut d = ((bits - 1) as f64 * std::f64::consts::LOG10_2).floor() as u64; // 10^d <= v, give or take one
    let mut p = Integer::from(10u32).pow(d as u32);
    while p > *v {
        p /= 10u32;
        d -= 1;
    }
    loop {
        let q = Integer::from(&p * 10u32);
        if q > *v {
            return d + 1;
        }
        p = q;
        d += 1;
    }
}

/// The digits of the kind's largest member at b and n: from 2^n log10 b where that is far from a whole number (and
/// b^(2^n) above 10^30, where the members' ±b^(2^(n−1)) ± 1 cannot move it across), else exactly.
fn digits_fast(kind: &BaseKind, b: u64, n: u32) -> u64 {
    let t = (1u64 << n) as f64 * (b as f64).log10();
    if t > 30.0 && (t - t.round()).abs() > 1e-6 {
        return t.floor() as u64 + 1;
    }
    kind.digits(b, n)
}

/// The largest b of the kind below [`B_LIMIT`].
fn top_b(kind: &BaseKind) -> u64 {
    let s = kind.step();
    kind.first_b() + (B_LIMIT - 1 - kind.first_b()) / s * s
}

/// The smallest b of the kind (from b0 on, b0 a b of the kind) whose largest member has at least `digits` digits;
/// None if no b below [`B_LIMIT`] has.
fn first_b_with(kind: &BaseKind, n: u32, b0: u64, digits: u64) -> Option<u64> {
    let s = kind.step();
    let top = top_b(kind);
    if digits_fast(kind, top, n) < digits {
        return None;
    }
    // Indices into b0, b0 + s, …: the answer is in [lo, hi].
    let (mut lo, mut hi) = (0u64, (top - b0) / s);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if digits_fast(kind, b0 + mid * s, n) >= digits {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    Some(b0 + lo * s)
}

/// ln N for the members of level n at b: 2^n ln b (the members differ from b^(2^n) by less than b^(2^(n−1)) + 1).
pub fn ln_member(b: u64, n: u32) -> f64 {
    (b as f64).ln() * (1u64 << n) as f64
}

/// The b of `kind` at level n whose largest member has exactly `digits` digits: [lo, hi) with lo a b of the kind
/// (even for `gfermat`), hi <= [`B_LIMIT`]; an error when there is none.
pub fn band(kind: &BaseKind, n: u32, digits: u64) -> Result<(u64, u64)> {
    kind.check_n(n)?;
    let none = || format!("kind {}: no b below 2^31 gives {digits} digits at n = {n}", kind.name);
    let lo = first_b_with(kind, n, kind.first_b(), digits).ok_or_else(none)?;
    if kind.digits(lo, n) != digits {
        return Err(none());
    }
    let hi = first_b_with(kind, n, lo, digits + 1).unwrap_or(top_b(kind) + kind.step());
    Ok((lo, hi.min(B_LIMIT)))
}

/// The level n a hunt of `kind` for `digits` digits takes: the smallest n >= the kind's least n at which some b of the
/// kind below [`B_LIMIT`] gives that many digits (so the b are as large as the cap allows and n as small).
pub fn level_for(kind: &BaseKind, digits: u64) -> Result<u32> {
    for n in kind.min_n()..=N_MAX {
        if digits_fast(kind, kind.first_b(), n) > digits {
            break;
        }
        if band(kind, n, digits).is_ok() {
            return Ok(n);
        }
    }
    Err(format!("kind {}: no level n and b below 2^31 give {digits} digits", kind.name))
}

/// Deterministic Miller–Rabin for u64 (the bases 2, 3, 5, …, 37 are exact below 3.3·10^24).
pub fn is_prime_u64(n: u64) -> bool {
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if n < 2 {
        return false;
    }
    for p in BASES {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'base: for a in BASES {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'base;
            }
        }
        return false;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::integer::IsPrime;

    /// The value of a member mod p by plain modular arithmetic, for the brute-force checks.
    fn value_mod(m: BaseMember, b: u64, n: u32, p: u64) -> u64 {
        let x = powmod(b, 1u64 << (n - 1), p);
        match m {
            BaseMember::GFermat => (mulmod(x, x, p) + 1) % p,
            BaseMember::CycloPlus => (mulmod(x, x, p) + p - x + 1) % p,
            BaseMember::CycloMinus => (mulmod(x, x, p) + 2 * p - x - 1) % p,
        }
    }

    #[test]
    fn registry_and_words() {
        let names: Vec<&str> = BASE_KINDS.iter().map(|k| k.name()).collect();
        assert_eq!(names, ["gfermat", "cyclo-plus", "cyclo-minus", "cyclo"]);
        assert_eq!(base_by_name("cyclo").unwrap().members(), [BaseMember::CycloPlus, BaseMember::CycloMinus]);
        assert_eq!(GFERMAT.step(), 2);
        assert_eq!(CYCLO.step(), 1);
        assert_eq!((GFERMAT.min_n(), CYCLO_MINUS.min_n()), (1, 2));
        assert_eq!(CYCLO.largest(), BaseMember::CycloPlus);
        assert_eq!(CYCLO_MINUS.largest(), BaseMember::CycloMinus);
        assert!(base_by_name("twin").is_none());
        assert_eq!(BaseMember::CycloPlus.text(6, 3), "6^8-6^4+1");
        assert_eq!(BaseMember::GFermat.text(30, 5), "30^32+1");
        assert!(CYCLO.check_n(1).is_err() && CYCLO.check_n(2).is_ok() && GFERMAT.check_n(1).is_ok());
    }

    /// Known values, each verified here with GMP rather than taken on trust: 2^16 + 1 and 30^32 + 1 are generalised
    /// Fermat primes (n = 4 and 5), 2^8 + 1 = 257 too; at b = 2, n = 2 the cyclotomic pair is (11, 13) and at
    /// n = 3 (239, 241); 6^8 + 1 = 1679617 = 17·98801 is composite.
    #[test]
    fn member_values_and_known_primes() {
        assert_eq!(BaseMember::GFermat.value(2, 4), 65537);
        assert_eq!(BaseMember::GFermat.value(2, 3), 257);
        assert_eq!(BaseMember::CycloPlus.value(2, 2), 13);
        assert_eq!(BaseMember::CycloMinus.value(2, 2), 11);
        assert_eq!(BaseMember::CycloPlus.value(2, 3), 241);
        assert_eq!(BaseMember::CycloMinus.value(2, 3), 239);
        let g = BaseMember::GFermat.value(30, 5);
        assert_eq!(g, Integer::from(30).pow(32u32) + 1u32);
        for v in [BaseMember::GFermat.value(2, 4), g.clone(), BaseMember::CycloPlus.value(2, 3)] {
            assert_ne!(v.is_probably_prime(30), IsPrime::No, "{v}");
        }
        assert_eq!(BaseMember::GFermat.value(6, 3), Integer::from(17u32 * 98_801u32));
        // N₊ − 1 = N₋ + 1 = x(x − 1).
        let x = Integer::from(1234u32).pow(16u32);
        assert_eq!(BaseMember::CycloPlus.value(1234, 5) - 1u32, Integer::from(&x * &x) - &x);
        assert_eq!(BaseMember::CycloMinus.value(1234, 5) + 1u32, Integer::from(&x * &x) - &x);
    }

    /// The roots of every member mod every odd prime below 3000, at every level 1 (2 for the cyclotomic forms) to 6,
    /// against a brute force over all b mod p; the closed-form count and the factor law agree with them.
    #[test]
    fn roots_match_brute_force() {
        for m in [BaseMember::GFermat, BaseMember::CycloPlus, BaseMember::CycloMinus] {
            for n in m.min_n()..=6 {
                for p in crate::primes_in(3, 3000) {
                    let want: Vec<u64> = (0..p).filter(|&b| value_mod(m, b, n, p) == 0).collect();
                    assert_eq!(m.roots(p, n), want, "{m:?} n={n} p={p}");
                    assert_eq!(m.root_count(p, n), want.len() as u64, "{m:?} n={n} p={p}");
                    if !want.is_empty() {
                        assert!(m.admits(p, n), "{m:?} n={n} p={p} has roots but the law excludes it");
                    }
                }
            }
        }
        // Large primes: every root found is a root.
        for (m, n, p) in [
            (BaseMember::GFermat, 5u32, 4_294_967_681u64), // 1 mod 64
            (BaseMember::CycloPlus, 4, 1_000_000_033),
            (BaseMember::CycloMinus, 6, 1_000_000_021),
        ] {
            for r in m.roots(p, n) {
                assert_eq!(value_mod(m, r, n, p), 0, "{m:?} {p} {r}");
            }
        }
    }

    /// The sieve's Montgomery roots (no list, no sort) are the set of [`BaseMember::roots`], each once, for every
    /// member at levels up to 9 over the odd primes below 20,000 and over primes of the law's progression up to
    /// 2^40; and the per-candidate test [`BaseMember::divides_at`] agrees with the member's value mod p.
    #[test]
    fn montgomery_roots_and_direct_test_match() {
        let mut compared = 0u64;
        for m in [BaseMember::GFermat, BaseMember::CycloPlus, BaseMember::CycloMinus] {
            for n in m.min_n()..=9 {
                let mut ps = crate::primes_in(3, 20_000);
                let lm = m.law_modulus(n).unwrap_or(2);
                ps.extend(crate::primes::primes_1_mod(lm, (1 << 40) - (lm << 12), 1 << 40).into_iter().take(40));
                ps.extend(crate::primes_in((1 << 33) + 1, (1 << 33) + 3000));
                for p in ps {
                    let want = m.roots(p, n);
                    let mut got = Vec::new();
                    m.for_each_root(p, n, |r| got.push(r));
                    got.sort_unstable();
                    assert_eq!(got, want, "{m:?} n={n} p={p}");
                    compared += 1;
                    if p < 3000 {
                        let mt = Mont::new(p);
                        for b in 0..p {
                            assert_eq!(m.divides_at(&mt, b, n), value_mod(m, b, n, p) == 0, "{m:?} n={n} p={p} b={b}");
                        }
                    } else if let Some(&r) = want.first() {
                        let mt = Mont::new(p);
                        assert!(m.divides_at(&mt, r, n) && !m.divides_at(&mt, (r + 1) % p, n) || want.contains(&((r + 1) % p)));
                    }
                }
            }
        }
        assert!(compared > 50_000, "{compared}");
    }

    /// 0.4.0, the prime 5 and N₋ = x² − x − 1: mod 5 that polynomial is (x − 3)², a double root at x ≡ 3. But
    /// x = b^(2^(n−1)) is a square for every level the kind takes (n >= 2), and the squares mod 5 are 0, 1 and 4, so
    /// x ≡ 3 never happens and 5 divides no N₋. The sieve therefore rightly has no root for 5 (it removes no b for
    /// it), and none is to be added: here for every n from 2 to N_MAX and every b mod 5, against the value itself,
    /// and the law's exclusion of 5. At x ≡ 3 itself the polynomial is 0 mod 5 (the root that is never reached).
    #[test]
    fn five_divides_no_cyclo_minus_member() {
        assert_eq!((3u64 * 3 + 5 - 3 - 1) % 5, 0, "x = 3 is a root of x^2 - x - 1 mod 5");
        assert!((0..5u64).all(|x| x * x % 5 != 3), "3 is no square mod 5");
        for n in BaseMember::CycloMinus.min_n()..=N_MAX {
            assert!(!BaseMember::CycloMinus.admits(5, n), "n = {n}");
            assert!(BaseMember::CycloMinus.roots(5, n).is_empty(), "n = {n}");
            for b in 0..5u64 {
                assert_ne!(value_mod(BaseMember::CycloMinus, b, n, 5), 0, "b = {b}, n = {n}");
            }
        }
        // And the members themselves, for b from 2 to 999 at n = 2 and 3.
        for n in 2..=3 {
            for b in 2..1000u64 {
                assert!(!BaseMember::CycloMinus.value(b, n).is_divisible_u(5), "b = {b}, n = {n}");
            }
        }
    }

    /// The factor laws hold for every prime factor found by trial division to 10^5 of the members for b in a sample
    /// (b < 400 at n = 2 to 5).
    #[test]
    fn factor_laws_hold_for_a_sample() {
        let primes = crate::primes_in(3, 100_000);
        let mut seen = 0;
        for m in [BaseMember::GFermat, BaseMember::CycloPlus, BaseMember::CycloMinus] {
            for n in 2..=5 {
                for b in (2..400u64).filter(|b| m != BaseMember::GFermat || b % 2 == 0) {
                    let v = m.value(b, n);
                    for &p in &primes {
                        if v.is_divisible_u(p as u32) && v != p {
                            assert!(m.admits(p, n), "{m:?} b={b} n={n}: factor {p} breaks the law");
                            seen += 1;
                        }
                    }
                }
            }
        }
        assert!(seen > 1000, "{seen} factors is too few a sample");
        assert!(is_prime_u64(4_294_967_681) && !is_prime_u64(4_294_967_297) && is_prime_u64(2) && !is_prime_u64(1));
        for v in 0..20_000u64 {
            assert_eq!(is_prime_u64(v), Integer::from(v).is_probably_prime(30) != IsPrime::No, "{v}");
        }
    }

    /// Digits exactly (against the decimal text), the band of b for a digit count, and the level a target takes.
    #[test]
    fn digits_band_and_level() {
        for (b, n) in [(2u64, 3u32), (10, 4), (99, 3), (100, 3), (999_999, 2), (1_000_000, 2), (31_622, 2), (31_623, 2)] {
            for k in BASE_KINDS {
                if n >= k.min_n() {
                    assert_eq!(k.digits(b, n), k.largest().value(b, n).to_string().len() as u64, "{} {b} {n}", k.name());
                }
            }
        }
        // 10^24 + 1 has 25 digits: at n = 2 (b^4 + 1) the b of 25 digits are [10^6, 1778280) and of them the even.
        let (lo, hi) = band(&GFERMAT, 2, 25).unwrap();
        assert_eq!(lo, 1_000_000);
        assert_eq!(GFERMAT.digits(lo, 2), 25);
        assert_eq!(GFERMAT.digits(lo - 2, 2), 24);
        assert_eq!(GFERMAT.digits(hi - 2, 2), 25);
        assert_eq!(GFERMAT.digits(hi, 2), 26);
        assert_eq!(lo % 2, 0);
        let (lo, hi) = band(&CYCLO, 3, 40).unwrap();
        assert!(CYCLO.digits(lo, 3) == 40 && CYCLO.digits(lo - 1, 3) == 39 && CYCLO.digits(hi - 1, 3) == 40);
        assert!(hi == B_LIMIT || CYCLO.digits(hi, 3) == 41);
        // Level: the smallest n whose b below 2^31 reach the digits. 2^31 at n = 4 gives 150 digits, at n = 3 75.
        assert_eq!(level_for(&GFERMAT, 75).unwrap(), 3);
        assert_eq!(level_for(&GFERMAT, 76).unwrap(), 4);
        assert_eq!(level_for(&CYCLO, 20).unwrap(), 2);
        assert!(band(&GFERMAT, 2, 1).is_err(), "no even b gives 1 digit at n = 2 (2^4 + 1 = 17 is the least)");
        assert_eq!(band(&GFERMAT, 2, 2).unwrap(), (2, 4));
    }

    /// The heuristic against a direct count at small size, for each kind: the b of the kind in [2, 2 + 2·10^5) at
    /// n = 3 (members of up to 43 digits), sieved here by trial division with the primes below 2^10 (only primes the
    /// factor laws admit can remove a b), every survivor's members tested with GMP. The finds are compared with the
    /// sum over the survivors of 1 / tests_per_find, and with the sum over all b of finds_per_b, within four standard
    /// deviations plus 5 %.
    #[test]
    fn heuristic_against_a_direct_count() {
        use rayon::prelude::*;
        let (n, depth) = (3u32, 1u64 << 10);
        let primes = crate::primes_in(3, depth);
        for k in BASE_KINDS {
            let bs: Vec<u64> = (2..200_002u64).step_by(k.step() as usize).collect();
            let rows: Vec<(bool, bool, f64)> = bs
                .par_iter()
                .map(|&b| {
                    let values: Vec<Integer> = k.members().iter().map(|m| m.value(b, n)).collect();
                    let survivor = values.iter().all(|v| primes.iter().all(|&p| !v.is_divisible_u(p as u32) || *v == p));
                    let find = values.iter().all(|v| v.is_probably_prime(25) != IsPrime::No);
                    (survivor, find, ln_member(b, n))
                })
                .collect();
            let finds = rows.iter().filter(|r| r.1).count() as f64;
            // No find is removed by the sieve.
            assert!(rows.iter().all(|r| !r.1 || r.0), "{}", k.name());
            let want_sieved: f64 = rows.iter().filter(|r| r.0).map(|r| 1.0 / k.tests_per_find(n, r.2, depth)).sum();
            let want_all: f64 = rows.iter().map(|r| k.finds_per_b(n, r.2)).sum();
            for (what, want) in [("sieved", want_sieved), ("all b", want_all)] {
                let tol = 4.0 * want.sqrt() + 0.05 * want;
                assert!((finds - want).abs() < tol, "{} ({what}): {finds} finds, {want:.1} expected", k.name());
            }
            assert!(finds >= 100.0, "{}: {finds} finds is too few to judge by", k.name());
        }
    }
}
