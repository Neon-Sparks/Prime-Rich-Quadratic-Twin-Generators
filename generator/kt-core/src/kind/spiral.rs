//! The kinds of the *spiral family* (see the notes of [`crate::kind`] and research/spiral_cm_proof.md): norms of
//! Gaussian and Eisenstein integers near a power, proved prime by an elliptic curve with complex multiplication
//! ([`crate::kind::cm_proof`]).
//!
//! With z = a + b·i (Gaussian, i² = −1) or z = a + b·ω (Eisenstein, ω = (−1 + √−3)/2, ω² = −1 − ω), and
//! Norm(x + y·i) = x² + y², Norm(x + y·ω) = x² − x·y + y²:
//!
//! * `gspiral`: **N = |z^L − i|²** = A² + (B − 1)² for z^L = A + B·i; L = 2^k (1 <= L <= 2^24); a ≡ b (mod 2), which
//!   makes N odd ((1 + i) | z, so for L >= 2 both A and B are even; for L = 1, N = a² + (b − 1)²).
//! * `gspiral-mirror`: **N = |z^L + i|²** = A² + (B + 1)², the same conditions.
//! * `gmult`: **N = |c·z^L − i|²** with the multiplier c = (1 + i)^j, 1 <= j <= 64; any a, b (1 + i divides c, so N is
//!   odd). (The mirror with a multiplier is not a kind here.)
//! * `espiral`: **N = Norm(z^L + ω)** = X² − X·(Y + 1) + (Y + 1)² for z^L = X + Y·ω; L = 2^k or 3·2^k (up to 2^24 and
//!   3·2^23).
//!
//! Every kind: |a|, |b| < 2^31, z not 0 and not a unit (Norm(z) >= 2), Norm(z) < 2^63 (so the primes of Norm(z), the
//! factors of the proof's order, are below the limit ψ₁₃ of the certificate's primality rule). These are also the
//! checker's range checks: a certificate cannot prove a number under a wrong form label.
//!
//! **The element Λ and the exponent of the group** (research/spiral_cm_proof.md, sections 4.2 and 4.3). For N prime, N
//! is the norm of π = 1 + i·c·z^L (spiral, multiplier), 1 − i·c·z^L (mirror) or z^L + ω (Eisenstein), and the right
//! twist of y² = x³ − Dx (Gaussian) or y² = x³ + D (Eisenstein) has the group Z[i]/(Λ) or Z[ω]/(Λ), Λ a unit times
//! c·z^L or z^L. Its exponent e(Λ) (the largest order a point can have) is, prime by prime of Norm(z), with g =
//! gcd(a, b):
//!
//! * a split q (q ≡ 1 mod 4, resp. 1 mod 3): q^(L·(v_q(Norm z) − v_q(g))) — the larger of the exponents of the two
//!   primes above q in z^L, since their smaller one is v_q(g);
//! * an inert q (q ≡ 3 mod 4, resp. 2 mod 3): q^(L·v_q(g));
//! * the ramified prime ρ (1 + i above 2, resp. 1 − ω above 3), whose exponent in Λ is γ = j + L·v₂(Norm z) (resp.
//!   L·v₃(Norm z)): its rational prime to the power ⌈γ/2⌉.
//!
//! e(Λ) = √m₀·R with m₀ = Norm(Λ) and R = 1 exactly when the primitive part w of z (z = g·t·w, t = 1 or ρ) is a unit
//! and γ is even; then no point meets the proof's bound ([`SpiralKind::coverage_fails`]). The prover decides by the
//! bound itself; the rule only predicts where it refuses.
//!
//! **Factor laws** (research/spiral_cm_proof.md, section 5.1; checked against trial division in the tests). A prime
//! 𝔮 above an odd q (q ∤ 6 for the Eisenstein form) that divides z^L ∓ i has z^L ≡ ±i of order 4, so z has order
//! exactly 4L there (L = 2^k): a split q has **q ≡ 1 (mod 4L)**, an inert q needs 4L | q² − 1 (q ≡ −1 mod 2L) and then
//! **q² | N**. The Eisenstein form likewise: z^L ≡ −ω of order 6, z of order 6L, split **q ≡ 1 (mod 6L)**, inert only
//! with q² | N; q = 2 (where −ω = ω has order 3) and q = 3 (where ω ≡ 1) can divide N for some z and are left to the
//! sieve's direct computation. The multiplier has no law (z^L ≡ i·c⁻¹ has no fixed order).
//!
//! **Size rule** ([`SpiralKind::default_l`]): for D digits, L is the largest allowed L with L <= D/8 (at least 1), so
//! that Norm(z) is about 10^(D/L), between 10^8 and 10^16: below 2^63, and large enough that a row of a at one b holds
//! many candidates of exactly D digits.

use crate::family::Result;
use crate::kind::base::{digits_of, is_prime_u64};
use crate::modp::{inv, mulmod, powmod, sqrt_mod};
use crate::sieve::Mont;
use rug::Integer;

/// The largest L of every kind.
pub const L_MAX: u32 = 1 << 24;
/// |a| and |b| stay below this.
pub const COORD_LIMIT: i64 = 1 << 31;
/// The largest power j of 1 + i of the multiplier.
pub const J_MAX: u32 = 64;
/// Below this N may be too small for the method's bound with any curve; the coverage rule is exact from here
/// (research/spiral_cm_proof.md, section 4.3).
pub const RULE_FROM: u64 = 20_000;

/// Which form a kind of the spiral family searches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SpiralForm {
    /// |z^L − i|².
    Spiral,
    /// |z^L + i|².
    Mirror,
    /// |(1 + i)^j·z^L − i|².
    Mult,
    /// Norm(z^L + ω).
    Eisenstein,
}

/// The parameters of one number of the family: L, z = a + b·i or a + b·ω, and j (the multiplier's power of 1 + i;
/// 0 for the kinds without a multiplier).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SpiralParams {
    pub l: u32,
    pub a: i64,
    pub b: i64,
    pub j: u32,
}

/// A kind of the spiral family; see the module notes. Every kind here has one member.
#[derive(Debug)]
pub struct SpiralKind {
    name: &'static str,
    plain_name: &'static str,
    description: &'static str,
    plain_line: &'static str,
    form: SpiralForm,
}

pub static GSPIRAL: SpiralKind = SpiralKind {
    name: "gspiral",
    plain_name: "Gaussian spiral primes",
    description: "Gaussian spiral primes |(a+bi)^L-i|^2 (L a power of 2, a and b both even or both odd)",
    plain_line: "One prime of the form |z^L − i|², where z = a + b·i is a Gaussian integer (i is the square root of −1) and L a power of 2.",
    form: SpiralForm::Spiral,
};

pub static GSPIRAL_MIRROR: SpiralKind = SpiralKind {
    name: "gspiral-mirror",
    plain_name: "Gaussian spiral primes, mirror",
    description: "mirror Gaussian spiral primes |(a+bi)^L+i|^2 (L a power of 2, a and b both even or both odd)",
    plain_line: "One prime of the form |z^L + i|², the mirror of the Gaussian spiral, z = a + b·i and L a power of 2.",
    form: SpiralForm::Mirror,
};

pub static GMULT: SpiralKind = SpiralKind {
    name: "gmult",
    plain_name: "Gaussian spiral primes with a multiplier",
    description: "Gaussian spiral primes with a multiplier |(1+i)^j*(a+bi)^L-i|^2 (1 <= j <= 64, L a power of 2)",
    plain_line: "One prime of the form |(1 + i)^j·z^L − i|², a Gaussian spiral with the multiplier (1 + i)^j.",
    form: SpiralForm::Mult,
};

pub static ESPIRAL: SpiralKind = SpiralKind {
    name: "espiral",
    plain_name: "Eisenstein spiral primes",
    description: "Eisenstein (triangular-grid) spiral primes Norm((a+bw)^L+w), w = (-1+sqrt(-3))/2, L = 2^k or 3*2^k",
    plain_line: "One prime of the form Norm(z^L + ω), where z = a + b·ω lies on the triangular grid (ω is a cube root of 1 other than 1) and L is 2^k or 3·2^k.",
    form: SpiralForm::Eisenstein,
};

/// Every kind of the spiral family, in the order `kt kinds` lists them (after the sparse kinds).
pub static SPIRAL_KINDS: &[&SpiralKind] = &[&GSPIRAL, &GSPIRAL_MIRROR, &GMULT, &ESPIRAL];

/// The spiral kind of this name.
pub fn spiral_by_name(name: &str) -> Option<&'static SpiralKind> {
    SPIRAL_KINDS.iter().copied().find(|k| k.name == name)
}

/// Whether L is a power of two from 1 to [`L_MAX`].
pub fn l_is_power_of_two(l: u32) -> bool {
    l.is_power_of_two() && l <= L_MAX
}

/// Whether L is 2^k or 3·2^k, from 1 to [`L_MAX`] (3·2^k up to 3·2^23).
pub fn l_is_eisenstein(l: u32) -> bool {
    l_is_power_of_two(l) || (l.is_multiple_of(3) && (l / 3).is_power_of_two() && l / 3 <= L_MAX / 2)
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// The power of q in v (v > 0, q >= 2).
fn val(mut v: u64, q: u64) -> u32 {
    let mut e = 0;
    while v > 0 && v.is_multiple_of(q) {
        v /= q;
        e += 1;
    }
    e
}

// ---------------------------------------------------------------------------------------------------------
// Gaussian and Eisenstein integers.

/// (x + y·i)(u + v·i).
pub fn g_mul(p: &(Integer, Integer), q: &(Integer, Integer)) -> (Integer, Integer) {
    let re = Integer::from(&p.0 * &q.0) - Integer::from(&p.1 * &q.1);
    let im = Integer::from(&p.0 * &q.1) + Integer::from(&p.1 * &q.0);
    (re, im)
}

/// (x + y·ω)(u + v·ω) with ω² = −1 − ω: (xu − yv) + (xv + yu − yv)·ω.
pub fn e_mul(p: &(Integer, Integer), q: &(Integer, Integer)) -> (Integer, Integer) {
    let yv = Integer::from(&p.1 * &q.1);
    let re = Integer::from(&p.0 * &q.0) - &yv;
    let im = Integer::from(&p.0 * &q.1) + Integer::from(&p.1 * &q.0) - yv;
    (re, im)
}

/// An element x + y·i (or x + y·ω) of the ring, by its two coordinates.
type Elem = (Integer, Integer);

/// z^e by repeated squaring, with `mul` the ring's product.
fn ring_pow(z: Elem, mut e: u32, mul: fn(&Elem, &Elem) -> Elem) -> Elem {
    let mut r = (Integer::from(1), Integer::new());
    let mut b = z;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(&r, &b);
        }
        e >>= 1;
        if e > 0 {
            b = mul(&b, &b);
        }
    }
    r
}

// ---------------------------------------------------------------------------------------------------------
// Small whole numbers: factorisation of Norm(z) (the prover's; the checker proves each q itself).

/// The prime factors of n >= 1 with their exponents, increasing (Pollard–Brent with the deterministic
/// Miller–Rabin test of [`is_prime_u64`]).
pub fn factor_u64(n: u64) -> Vec<(u64, u32)> {
    let mut out: Vec<(u64, u32)> = Vec::new();
    let mut stack = vec![n];
    let mut primes = Vec::new();
    while let Some(mut m) = stack.pop() {
        if m <= 1 {
            continue;
        }
        for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            while m.is_multiple_of(p) {
                primes.push(p);
                m /= p;
            }
        }
        if m == 1 {
            continue;
        }
        if is_prime_u64(m) {
            primes.push(m);
            continue;
        }
        let d = pollard_brent(m);
        stack.push(d);
        stack.push(m / d);
    }
    primes.sort_unstable();
    for p in primes {
        match out.last_mut() {
            Some((q, e)) if *q == p => *e += 1,
            _ => out.push((p, 1)),
        }
    }
    out
}

/// A proper factor of the odd composite m with no prime factor below 41 (Brent's variant of Pollard's rho).
fn pollard_brent(m: u64) -> u64 {
    for c in 1u64.. {
        let f = |x: u64| (mulmod(x, x, m) + c) % m;
        let (mut y, mut r, mut q, mut g) = (2u64, 1u64, 1u64, 1u64);
        let (mut x, mut ys) = (0u64, 0u64);
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = f(y);
            }
            let mut k = 0;
            while k < r && g == 1 {
                ys = y;
                for _ in 0..128.min(r - k) {
                    y = f(y);
                    q = mulmod(q, x.abs_diff(y), m);
                }
                g = gcd_u64(q, m);
                k += 128;
            }
            r *= 2;
        }
        if g == m {
            loop {
                ys = f(ys);
                g = gcd_u64(x.abs_diff(ys), m);
                if g > 1 {
                    break;
                }
            }
        }
        if g != m {
            return g;
        }
    }
    unreachable!("some c gives a factor")
}

// ---------------------------------------------------------------------------------------------------------
// The kinds.

impl SpiralKind {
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
    pub fn form(&self) -> SpiralForm {
        self.form
    }
    /// Over the Gaussian integers (all but `espiral`).
    pub fn gaussian(&self) -> bool {
        self.form != SpiralForm::Eisenstein
    }
    /// Whether the kind has the multiplier (1 + i)^j.
    pub fn has_j(&self) -> bool {
        self.form == SpiralForm::Mult
    }

    /// What a find is called: a prime.
    pub fn words(&self) -> (&'static str, &'static str) {
        ("prime", "primes")
    }

    /// The member as `kt kinds` and the help write it.
    pub fn label(&self) -> &'static str {
        match self.form {
            SpiralForm::Spiral => "|(a+bi)^L-i|^2",
            SpiralForm::Mirror => "|(a+bi)^L+i|^2",
            SpiralForm::Mult => "|(1+i)^j*(a+bi)^L-i|^2",
            SpiralForm::Eisenstein => "Norm((a+bw)^L+w)",
        }
    }

    /// The member in plain text for people.
    pub fn equation(&self) -> &'static str {
        match self.form {
            SpiralForm::Spiral => "|(a + b·i)^L − i|²",
            SpiralForm::Mirror => "|(a + b·i)^L + i|²",
            SpiralForm::Mult => "|(1 + i)^j·(a + b·i)^L − i|²",
            SpiralForm::Eisenstein => "Norm((a + b·ω)^L + ω)",
        }
    }

    /// The proof in words.
    pub fn proof_name(&self) -> &'static str {
        "an elliptic-curve proof (Goldwasser–Kilian, a curve with complex multiplication)"
    }

    /// How a find is proved, in one line.
    pub fn proofs_text(&self) -> String {
        format!(
            "{}: a probable-prime test (Fermat, base 3, under the Gerbicz-Li check), then a proof by an elliptic curve \
             with complex multiplication (Goldwasser-Kilian: a point whose order s > (N^(1/4)+1)^2 is fully factored); \
             a proof costs about forty tests of the same size in short trials; not yet measured in a recorded test",
            self.label()
        )
    }

    /// The step between two a of a row: 2 for the spiral and its mirror (a ≡ b mod 2), else 1.
    pub fn step(&self) -> u64 {
        match self.form {
            SpiralForm::Spiral | SpiralForm::Mirror => 2,
            SpiralForm::Mult | SpiralForm::Eisenstein => 1,
        }
    }

    /// Whether L is one of the kind's.
    pub fn l_ok(&self, l: u32) -> bool {
        if self.gaussian() {
            l_is_power_of_two(l)
        } else {
            l_is_eisenstein(l)
        }
    }

    /// The default L for D digits: the largest allowed L <= max(1, D/8) (see the module notes).
    pub fn default_l(&self, digits: u64) -> u32 {
        let cap = (digits / 8).clamp(1, u64::from(L_MAX)) as u32;
        let p2 = 1u32 << (31 - cap.leading_zeros());
        if self.gaussian() {
            p2
        } else {
            let t = if cap >= 3 { 3 * (1u32 << (31 - (cap / 3).leading_zeros())) } else { 0 };
            p2.max(t)
        }
    }

    /// The conditions of one number (see the module notes); the checker's range checks too.
    pub fn check(&self, p: &SpiralParams) -> Result<()> {
        let name = self.name;
        if !self.l_ok(p.l) {
            return Err(if self.gaussian() {
                format!("kind {name}: L must be a power of 2 from 1 to 2^24, got {}", p.l)
            } else {
                format!("kind {name}: L must be 2^k or 3*2^k, from 1 to 2^24, got {}", p.l)
            });
        }
        if self.has_j() {
            if !(1..=J_MAX).contains(&p.j) {
                return Err(format!("kind {name}: j must be 1 to {J_MAX}, got {}", p.j));
            }
        } else if p.j != 0 {
            return Err(format!("kind {name} has no multiplier j (only gmult has)"));
        }
        if p.a.unsigned_abs() >= COORD_LIMIT as u64 || p.b.unsigned_abs() >= COORD_LIMIT as u64 {
            return Err(format!("kind {name}: a and b must lie strictly between -2^31 and 2^31"));
        }
        if matches!(self.form, SpiralForm::Spiral | SpiralForm::Mirror) && (p.a - p.b) % 2 != 0 {
            return Err(format!("kind {name}: a and b must be both even or both odd (else N is even), got a = {}, b = {}", p.a, p.b));
        }
        let nz = self.norm_z_i128(p);
        if nz < 2 {
            return Err(format!("kind {name}: z = a + b{} must be neither 0 nor a unit", if self.gaussian() { "i" } else { "w" }));
        }
        if nz >= 1i128 << 63 {
            return Err(format!("kind {name}: Norm(z) must be below 2^63"));
        }
        Ok(())
    }

    fn norm_z_i128(&self, p: &SpiralParams) -> i128 {
        let (a, b) = (i128::from(p.a), i128::from(p.b));
        if self.gaussian() {
            a * a + b * b
        } else {
            a * a - a * b + b * b
        }
    }

    /// Norm(z) (for checked parameters).
    pub fn norm_z(&self, p: &SpiralParams) -> u64 {
        self.norm_z_i128(p) as u64
    }

    /// c·z^L (Gaussian, c = 1 or (1 + i)^j) or z^L (Eisenstein), as (real part, i or ω part).
    pub fn element(&self, p: &SpiralParams) -> (Integer, Integer) {
        let z = (Integer::from(p.a), Integer::from(p.b));
        if self.gaussian() {
            let w = ring_pow(z, p.l, g_mul);
            if p.j == 0 {
                w
            } else {
                g_mul(&ring_pow((Integer::from(1), Integer::from(1)), p.j, g_mul), &w)
            }
        } else {
            ring_pow(z, p.l, e_mul)
        }
    }

    /// N of the parameters (no check of the conditions).
    pub fn value(&self, p: &SpiralParams) -> Integer {
        let (x, y) = self.element(p);
        match self.form {
            SpiralForm::Spiral | SpiralForm::Mult => Integer::from(x.square_ref()) + (y - 1u32).square(),
            SpiralForm::Mirror => Integer::from(x.square_ref()) + (y + 1u32).square(),
            SpiralForm::Eisenstein => {
                let y = y + 1u32;
                Integer::from(x.square_ref()) - Integer::from(&x * &y) + y.square()
            }
        }
    }

    /// π with Norm(π) = N: 1 + i·c·z^L (spiral, multiplier), 1 − i·c·z^L (mirror), z^L + ω (Eisenstein); as
    /// (real part, i or ω part).
    pub fn pi(&self, p: &SpiralParams) -> (Integer, Integer) {
        let (x, y) = self.element(p);
        match self.form {
            // i·(x + y·i) = −y + x·i.
            SpiralForm::Spiral | SpiralForm::Mult => (1 - y, x),
            SpiralForm::Mirror => (1 + y, -x),
            SpiralForm::Eisenstein => (x, y + 1u32),
        }
    }

    /// ln N in floating point: ln Norm(c) + L·ln Norm(z) (the ∓i or +ω changes N by a factor 1 + O(|z|^(−L))).
    pub fn ln_value(&self, p: &SpiralParams) -> f64 {
        f64::from(p.j) * std::f64::consts::LN_2 + f64::from(p.l) * (self.norm_z(p) as f64).ln()
    }

    /// Decimal digits of N, exactly: from the logarithm where it is far from a whole number, else from N itself.
    pub fn digits(&self, p: &SpiralParams) -> u64 {
        let t = self.ln_value(p) / std::f64::consts::LN_10;
        if t > 600.0 && (t - t.round()).abs() > 1e-6 {
            return t.floor() as u64 + 1;
        }
        digits_of(&self.value(p))
    }

    /// The number written out: "|(3+5i)^8-i|^2", "|(1+i)^3*(3-5i)^8-i|^2", "Norm((3+5w)^6+w)".
    pub fn text(&self, p: &SpiralParams) -> String {
        let z = format!("{}{}{}", p.a, if p.b < 0 { '-' } else { '+' }, p.b.unsigned_abs());
        match self.form {
            SpiralForm::Spiral => format!("|({z}i)^{}-i|^2", p.l),
            SpiralForm::Mirror => format!("|({z}i)^{}+i|^2", p.l),
            SpiralForm::Mult => format!("|(1+i)^{}*({z}i)^{}-i|^2", p.j, p.l),
            SpiralForm::Eisenstein => format!("Norm(({z}w)^{}+w)", p.l),
        }
    }

    /// The rational prime below the ramified prime: 2 (1 + i) or 3 (1 − ω).
    pub fn ramified(&self) -> u64 {
        if self.gaussian() {
            2
        } else {
            3
        }
    }

    /// Whether the odd prime q (other than the ramified one) splits: q ≡ 1 mod 4, resp. 1 mod 3.
    pub fn splits(&self, q: u64) -> bool {
        if self.gaussian() {
            q % 4 == 1
        } else {
            q % 3 == 1
        }
    }

    /// The exponent γ of the ramified prime in Λ: j + L·v₂(Norm z), resp. L·v₃(Norm z).
    pub fn gamma(&self, p: &SpiralParams) -> u64 {
        u64::from(p.j) + u64::from(p.l) * u64::from(val(self.norm_z(p), self.ramified()))
    }

    /// The exponent e(Λ) of the group of the right twist (see the module notes), factored: (q, exponent) with
    /// q increasing, every exponent >= 1.
    pub fn exponent(&self, p: &SpiralParams) -> Vec<(u64, u64)> {
        let nz = self.norm_z(p);
        let g = gcd_u64(p.a.unsigned_abs(), p.b.unsigned_abs());
        let l = u64::from(p.l);
        let r = self.ramified();
        let mut out = Vec::new();
        let gamma = self.gamma(p);
        if gamma > 0 {
            out.push((r, gamma.div_ceil(2)));
        }
        for (q, v) in factor_u64(nz) {
            if q == r {
                continue;
            }
            let vg = u64::from(val(g, q));
            let e = if self.splits(q) { l * (u64::from(v) - vg) } else { l * vg };
            if e > 0 {
                out.push((q, e));
            }
        }
        out.sort_unstable();
        out
    }

    /// m₀ = Norm(Λ) = 2^j·Norm(z)^L, resp. Norm(z)^L, factored.
    pub fn group_order(&self, p: &SpiralParams) -> Vec<(u64, u64)> {
        let mut out: Vec<(u64, u64)> = factor_u64(self.norm_z(p)).into_iter().map(|(q, v)| (q, u64::from(v) * u64::from(p.l))).collect();
        if p.j > 0 {
            match out.first_mut() {
                Some((2, e)) => *e += u64::from(p.j),
                _ => out.insert(0, (2, u64::from(p.j))),
            }
        }
        out
    }

    /// The coverage rule (research/spiral_cm_proof.md, section 4.3): true when the primitive part w of z is a unit
    /// (Norm(z/g) is 1 or the ramified prime) and γ is even. Then e(Λ) = √m₀ and no point meets the bound; for
    /// N >= [`RULE_FROM`] the bound is met otherwise. The prover does not use this rule.
    pub fn coverage_fails(&self, p: &SpiralParams) -> bool {
        let g = gcd_u64(p.a.unsigned_abs(), p.b.unsigned_abs()).max(1) as i64;
        let w = SpiralParams { a: p.a / g, b: p.b / g, ..*p };
        let nw = self.norm_z_i128(&w);
        let unit = nw == 1 || nw == i128::from(self.ramified());
        unit && self.gamma(p).is_multiple_of(2)
    }

    /// Why the method cannot prove a number on the lines of the coverage rule. Whether another kind proves the
    /// number depends on the number itself ([`crate::spiralhunt::other_kind`]), so it is not said here.
    pub fn line_note(&self) -> &'static str {
        if self.gaussian() {
            "z lies on a line where c·z^L is a unit times a whole number W (the axes and the diagonals a = ±b), so the \
             group of the curve is far from cyclic and no point reaches the bound; there N = W^2 + 1 or a square"
        } else {
            "z lies on a line where z^L is a unit times a whole number W (b = 0, a = 0, a = b, or a unit times 1 - w), \
             so the group of the curve is far from cyclic and no point reaches the bound; there N = W^2 +/- W + 1 or \
             a square"
        }
    }

    // -----------------------------------------------------------------------------------------------------
    // Arithmetic modulo a small prime, for the sieve.

    /// The law's modulus: every split prime factor of N is 1 mod it (4L for the spiral and its mirror, 6L for the
    /// Eisenstein form); None for the multiplier, which has no law.
    pub fn law_modulus(&self, l: u32) -> Option<u64> {
        match self.form {
            SpiralForm::Spiral | SpiralForm::Mirror => Some(4 * u64::from(l)),
            SpiralForm::Eisenstein => Some(6 * u64::from(l)),
            SpiralForm::Mult => None,
        }
    }

    /// N mod q for z = a + b·i (or ω) with a, b given mod q, by the ring's arithmetic mod q (any q >= 2).
    pub fn value_mod(&self, q: u64, a: u64, b: u64, l: u32, j: u32) -> u64 {
        let gm = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
            let re = (mulmod(x.0, y.0, q) + q - mulmod(x.1, y.1, q)) % q;
            let im = (mulmod(x.0, y.1, q) + mulmod(x.1, y.0, q)) % q;
            (re, im)
        };
        let em = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
            let yv = mulmod(x.1, y.1, q);
            let re = (mulmod(x.0, y.0, q) + q - yv) % q;
            let im = (mulmod(x.0, y.1, q) + mulmod(x.1, y.0, q) + q - yv) % q;
            (re, im)
        };
        let pow = |z: (u64, u64), mut e: u32, mul: &dyn Fn((u64, u64), (u64, u64)) -> (u64, u64)| {
            let (mut r, mut bb) = ((1 % q, 0u64), z);
            while e > 0 {
                if e & 1 == 1 {
                    r = mul(r, bb);
                }
                bb = mul(bb, bb);
                e >>= 1;
            }
            r
        };
        let z = (a % q, b % q);
        let sq = |v: u64| mulmod(v, v, q);
        match self.form {
            SpiralForm::Eisenstein => {
                let (x, y) = pow(z, l, &em);
                let y = (y + 1) % q;
                (sq(x) + q - mulmod(x, y, q) + sq(y)) % q
            }
            _ => {
                let mut w = pow(z, l, &gm);
                if j > 0 {
                    w = gm(pow((1 % q, 1 % q), j, &gm), w);
                }
                let y = if self.form == SpiralForm::Mirror { (w.1 + 1) % q } else { (w.1 + q - 1 % q) % q };
                (sq(w.0) + sq(y)) % q
            }
        }
    }

    /// The classes of a mod the prime q (q ≡ 1 mod 4, resp. 1 mod 3; q > 3) for which q | N at this b, L and j:
    /// for each embedding of Z[i] (Z[ω]) into F_q, the a with a + b·r ≡ x for every root x of the equation that a
    /// prime above q divides the element (see the module notes). Empty when no root exists.
    pub fn a_classes(&self, q: u64, b: u64, l: u32, j: u32) -> Vec<u64> {
        let b = b % q;
        let mut out = Vec::new();
        let l64 = u64::from(l);
        match self.form {
            SpiralForm::Spiral | SpiralForm::Mirror => {
                // ζ of order exactly 4L (q ≡ 1 mod 4L): r = ζ^L is a square root of −1; z^L = ±i under i ↦ r has the
                // roots ζ^(1+4t) (for r) or ζ^(3+4t) (for −r), t < L.
                if !(q - 1).is_multiple_of(4 * l64) {
                    return out;
                }
                let Some(zeta) = root_of_unity(q, 4 * l64, &[2]) else { return out };
                let r = powmod(zeta, l64, q);
                let step = powmod(zeta, 4, q);
                let roots = |first: u64| -> Vec<u64> {
                    let mut x = powmod(zeta, first, q);
                    (0..l64)
                        .map(|_| {
                            let v = x;
                            x = mulmod(x, step, q);
                            v
                        })
                        .collect()
                };
                let (one, three) = (roots(1), roots(3));
                // Spiral z^L = i: under i ↦ r the roots of x^L = r, under i ↦ −r those of x^L = −r. Mirror: the other way.
                let (with_r, with_minus_r) = if self.form == SpiralForm::Spiral { (&one, &three) } else { (&three, &one) };
                let br = mulmod(b, r, q);
                out.extend(with_r.iter().map(|&x| (x + q - br) % q));
                out.extend(with_minus_r.iter().map(|&x| (x + br) % q));
            }
            SpiralForm::Eisenstein => {
                // ζ of order exactly 6L (q ≡ 1 mod 6L): ρ = ζ^(2L) a cube root of 1; z^L = −ω under ω ↦ ρ has the roots
                // ζ^(5+6t), under ω ↦ ρ² the roots ζ^(1+6t).
                if !(q - 1).is_multiple_of(6 * l64) {
                    return out;
                }
                let Some(zeta) = root_of_unity(q, 6 * l64, &[2, 3]) else { return out };
                let rho = powmod(zeta, 2 * l64, q);
                let rho2 = mulmod(rho, rho, q);
                let step = powmod(zeta, 6, q);
                for (first, r) in [(5u64, rho), (1, rho2)] {
                    let mut x = powmod(zeta, first, q);
                    let br = mulmod(b, r, q);
                    for _ in 0..l64 {
                        out.push((x + q - br) % q);
                        x = mulmod(x, step, q);
                    }
                }
            }
            SpiralForm::Mult => {
                // c·z^L = i: z^L = i·c⁻¹ under i ↦ ±r, roots by repeated square roots (L = 2^k).
                let Some(r) = sqrt_mod(q - 1, q) else { return out };
                for rr in [r, q - r] {
                    let c = powmod((1 + rr) % q, u64::from(j), q);
                    let Some(ci) = inv(c, q) else { continue };
                    let t = mulmod(rr, ci, q);
                    let br = mulmod(b, rr, q);
                    out.extend(roots_pow2(t, l, q).into_iter().map(|x| (x + q - br) % q));
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

impl SpiralKind {
    /// Calls `f(a)` for every class of [`SpiralKind::a_classes`] (q odd, below 2^63), in no fixed order and perhaps
    /// with a class more than once: for the spiral, its mirror and the Eisenstein form with Montgomery arithmetic and
    /// no list or sort; for the multiplier through `a_classes` itself.
    pub fn for_each_a_class(&self, q: u64, b: u64, l: u32, j: u32, mut f: impl FnMut(u64)) {
        let l64 = u64::from(l);
        let (order, primes, firsts): (u64, &[u64], [u64; 2]) = match self.form {
            SpiralForm::Spiral => (4 * l64, &[2], [1, 3]),
            SpiralForm::Mirror => (4 * l64, &[2], [3, 1]),
            SpiralForm::Eisenstein => (6 * l64, &[2, 3], [5, 1]),
            SpiralForm::Mult => {
                self.mult_classes(q, b, l, j, f);
                return;
            }
        };
        if !(q - 1).is_multiple_of(order) {
            return;
        }
        let mt = Mont::new(q);
        let one = mt.one();
        // ζ = g^((q−1)/order) for the first g = 2, 3, … below 10^4 of exact order (as `root_of_unity`).
        let Some(zeta) = (2..q.min(10_000))
            .map(|g| mt.pow_m(mt.to_m(g), (q - 1) / order))
            .find(|&z| primes.iter().all(|&p| mt.pow_m(z, order / p) != one))
        else {
            return;
        };
        let bm = mt.to_m(b % q);
        // Gaussian: the embedding i ↦ r = ζ^L takes z^L = ±i to roots ζ^(1+4t) or ζ^(3+4t); the class of a is
        // x − b·r, and under i ↦ −r it is x + b·r. Eisenstein: ω ↦ ρ = ζ^(2L) with roots ζ^(5+6t), ω ↦ ρ² with
        // ζ^(1+6t); the class is x − b·ρ (resp. x − b·ρ²).
        let (r1, r2) = if self.gaussian() {
            let r = mt.pow_m(zeta, l64);
            (r, mt.sub(0, r))
        } else {
            let rho = mt.pow_m(zeta, 2 * l64);
            (rho, mt.mul(rho, rho))
        };
        let stride = if self.gaussian() { 4 } else { 6 };
        let step = mt.pow_m(zeta, stride);
        for (first, r) in [(firsts[0], r1), (firsts[1], r2)] {
            let br = mt.mul(bm, r);
            let mut x = mt.pow_m(zeta, first);
            for _ in 0..l64 {
                f(mt.from_m(mt.sub(x, br)));
                x = mt.mul(x, step);
            }
        }
    }
}

impl SpiralKind {
    /// The multiplier's classes with Montgomery arithmetic (q ≡ 1 mod 4, below 2^63; L = 2^k). With q − 1 = 2^v·o
    /// (o odd) and g = z^o for a non-residue z (a generator of the 2-part S, of order 2^v): r = g^(2^(v−2)) is a
    /// square root of −1. For each of ±r, t = r·c⁻¹ with c = (1 + r)^j, and the roots of x^(2^k) = t are found
    /// without a tree of square roots: with w = 2^(−k) mod o, h = t^(1 − w·2^k) lies in S; its discrete log e to the
    /// base g (bit by bit, v² products) gives y = g^(e/2^k) when 2^k | e, and x0 = t^w·y is a root (checked: x0^(2^k)
    /// = t, else there is none). The roots are then x0·μ^i, i < d = 2^min(k, v), μ = g^(2^(v − min(k, v))) of order
    /// d: all of them, as x^(2^k) = t has exactly gcd(2^k, q − 1) = d roots when it has one. The class of a is
    /// x − b·r (as in `a_classes`).
    fn mult_classes(&self, q: u64, b: u64, l: u32, j: u32, mut f: impl FnMut(u64)) {
        if q % 4 != 1 || !l.is_power_of_two() {
            return;
        }
        let k = l.trailing_zeros();
        let mt = Mont::new(q);
        let one = mt.one();
        let v = (q - 1).trailing_zeros();
        let o = (q - 1) >> v;
        // Bounded search: a composite q (a fault) gives nothing rather than a hang.
        let Some(z) = (2..q.min(1 << 16)).find(|&z| crate::modp::jacobi_u64(z, q) == -1) else { return };
        let g = mt.pow_m(mt.to_m(z), o);
        let r = (0..v - 2).fold(g, |x, _| mt.mul(x, x));
        let ginv = mt.pow_m(g, (1u64 << v) - 1);
        let pow2k = |mut x: u64, times: u32| {
            for _ in 0..times {
                x = mt.mul(x, x);
            }
            x
        };
        // w = 2^(−k) mod o, and the exponent (1 − w·2^k) mod (q − 1).
        let w = if o == 1 { 0 } else { crate::modp::inv((1u64 << k) % o, o).expect("2^k is prime to the odd o") };
        let n1 = u128::from(q - 1);
        let ex = ((1 + n1 * n1 - (u128::from(w) << k) % n1) % n1) as u64;
        let dm = k.min(v);
        let mu = pow2k(g, v - dm);
        let bm = mt.to_m(b % q);
        for rr in [r, mt.sub(0, r)] {
            let c = mt.pow_m(mt.add(one, rr), u64::from(j));
            let t = mt.mul(rr, mt.pow_m(c, q - 2));
            let h = mt.pow_m(t, ex);
            // e = log_g h, bit by bit: cur = h·g^(−e).
            let (mut e, mut cur, mut gi) = (0u64, h, ginv);
            for i in 0..v {
                if pow2k(cur, v - 1 - i) != one {
                    e |= 1 << i;
                    cur = mt.mul(cur, gi);
                }
                gi = mt.mul(gi, gi);
            }
            // y^(2^k) = h needs 2^min(k, v) | e.
            if e & ((1u64 << dm) - 1) != 0 {
                continue;
            }
            let y = if k < v { mt.pow_m(g, e >> k) } else { one };
            let x0 = mt.mul(mt.pow_m(t, w), y);
            if pow2k(x0, k) != t {
                continue;
            }
            let br = mt.mul(bm, rr);
            let mut x = x0;
            for _ in 0..(1u64 << dm) {
                f(mt.from_m(mt.sub(x, br)));
                x = mt.mul(x, mu);
            }
        }
    }
}

/// An element of order exactly n in F_q (n | q − 1, `primes` the primes of n): ζ = g^((q−1)/n) for g = 2, 3, … until
/// ζ^(n/p) ≠ 1 for every p.
fn root_of_unity(q: u64, n: u64, primes: &[u64]) -> Option<u64> {
    (2..q.min(10_000)).map(|g| powmod(g, (q - 1) / n, q)).find(|&z| primes.iter().all(|&p| powmod(z, n / p, q) != 1))
}

/// Every x in F_q with x^L = t, L a power of 2 (repeated square roots, after a check that a root exists).
fn roots_pow2(t: u64, l: u32, q: u64) -> Vec<u64> {
    if t == 0 {
        return vec![0];
    }
    let d = gcd_u64(u64::from(l), q - 1);
    if powmod(t, (q - 1) / d, q) != 1 {
        return Vec::new();
    }
    let mut level = vec![t];
    let mut k = l;
    while k > 1 {
        let mut next = Vec::new();
        for &w in &level {
            if let Some(s) = sqrt_mod(w, q) {
                next.push(s);
                if s != 0 {
                    next.push(q - s);
                }
            }
        }
        next.sort_unstable();
        next.dedup();
        level = next;
        k /= 2;
    }
    level
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::integer::IsPrime;
    use rug::ops::Pow;

    fn sp(l: u32, a: i64, b: i64, j: u32) -> SpiralParams {
        SpiralParams { l, a, b, j }
    }

    /// N and π: Norm(π) = N for every kind, N is the defining expression written out by hand for small cases, and
    /// the conditions are refused where the definition says.
    #[test]
    fn values_and_conditions() {
        // (3 + 5i)^2 = −16 + 30i: |−16 + 29i|² = 256 + 841 = 1097; mirror |−16 + 31i|² = 1217.
        assert_eq!(GSPIRAL.value(&sp(2, 3, 5, 0)), 1097);
        assert_eq!(GSPIRAL_MIRROR.value(&sp(2, 3, 5, 0)), 1217);
        // (1 + i)(3 + 5i)^2 = (1 + i)(−16 + 30i) = −46 + 14i: |−46 + 13i|² = 2116 + 169 = 2285.
        assert_eq!(GMULT.value(&sp(2, 3, 5, 1)), 2285);
        // (2 + 3ω)^2 = 4 + 12ω + 9ω² = −5 + 3ω: Norm(−5 + 4ω) = 25 + 20 + 16 = 61.
        assert_eq!(ESPIRAL.value(&sp(2, 2, 3, 0)), 61);
        for kind in SPIRAL_KINDS {
            for (l, a, b) in [(1u32, 3i64, 5i64), (2, 7, 3), (4, -9, 13), (6, 4, 6), (8, 11, -5), (3, 2, 7)] {
                let j = u32::from(kind.has_j()) * 3;
                let p = sp(l, a, b, j);
                if kind.check(&p).is_err() {
                    continue;
                }
                let (x, y) = kind.pi(&p);
                let norm = if kind.gaussian() {
                    Integer::from(x.square_ref()) + Integer::from(y.square_ref())
                } else {
                    Integer::from(x.square_ref()) - Integer::from(&x * &y) + Integer::from(y.square_ref())
                };
                assert_eq!(norm, kind.value(&p), "{} {p:?}", kind.name());
                assert_eq!(kind.digits(&p), kind.value(&p).to_string().len() as u64);
            }
        }
        assert!(GSPIRAL.check(&sp(4, 3, 5, 0)).is_ok());
        for bad in [sp(3, 3, 5, 0), sp(0, 3, 5, 0), sp(4, 3, 4, 0), sp(4, 0, 0, 0), sp(4, 1, 0, 0), sp(4, 0, -1, 0), sp(4, 3, 5, 1), sp(4, 1 << 31, 1, 0)] {
            assert!(GSPIRAL.check(&bad).is_err(), "{bad:?}");
        }
        // gspiral: Norm(1 + i) = 2 is a unit times the ramified prime, allowed; Norm 1 is refused above.
        assert!(GSPIRAL.check(&sp(4, 1, -1, 0)).is_ok());
        assert!(GMULT.check(&sp(4, 3, 4, 1)).is_ok() && GMULT.check(&sp(4, 3, 4, 0)).is_err() && GMULT.check(&sp(4, 3, 4, 65)).is_err());
        assert!(GMULT.check(&sp(4, 1, 0, 1)).is_err() && GMULT.check(&sp(4, 0, -1, 1)).is_err() && ESPIRAL.check(&sp(4, 1, 1, 0)).is_err());
        assert!(ESPIRAL.check(&sp(12, 3, 4, 0)).is_ok() && ESPIRAL.check(&sp(5, 3, 4, 0)).is_err() && ESPIRAL.check(&sp(9, 3, 4, 0)).is_err());
        assert!(ESPIRAL.check(&sp(3 << 23, 3, 4, 0)).is_ok() && ESPIRAL.check(&sp(3 << 24, 3, 4, 0)).is_err());
        assert_eq!(GSPIRAL.text(&sp(8, 3, -5, 0)), "|(3-5i)^8-i|^2");
        assert_eq!(GMULT.text(&sp(8, 3, 5, 2)), "|(1+i)^2*(3+5i)^8-i|^2");
        assert_eq!(ESPIRAL.text(&sp(6, -3, 5, 0)), "Norm((-3+5w)^6+w)");
        assert_eq!(GSPIRAL.default_l(1000), 64);
        assert_eq!(ESPIRAL.default_l(1000), 96);
        assert_eq!(ESPIRAL.default_l(20), 2);
        assert_eq!(GSPIRAL.default_l(3), 1);
    }

    /// N mod q by the ring arithmetic mod q agrees with N itself.
    #[test]
    fn value_mod_agrees() {
        for kind in SPIRAL_KINDS {
            for q in [2u64, 3, 5, 7, 13, 97, 1009, 65537] {
                for (l, a, b) in [(4u32, 3i64, 5i64), (8, 6, 10), (12, 7, 3), (16, 101, 33)] {
                    let p = sp(l, a, b, u32::from(kind.has_j()) * 5);
                    if kind.check(&p).is_err() {
                        continue;
                    }
                    let want = kind.value(&p).mod_u(q as u32) as u64;
                    let got = kind.value_mod(q, a.rem_euclid(q as i64) as u64, b.rem_euclid(q as i64) as u64, l, p.j);
                    assert_eq!(got, want, "{} q = {q} {p:?}", kind.name());
                }
            }
        }
    }

    /// The factor laws against trial division: every prime factor q < 10^5 of N (other than 2 and 3 for the
    /// Eisenstein form) is 1 mod 4L (6L) or has q² | N, for many z of each kind with a law; and the classes of a
    /// given by [`SpiralKind::a_classes`] are exactly those a mod q with q | N, for split q.
    #[test]
    fn factor_laws_and_classes() {
        let qs = crate::primes_in(3, 100_000);
        let mut seen = 0;
        for kind in [&GSPIRAL, &GSPIRAL_MIRROR, &ESPIRAL] {
            for l in [2u32, 4, 8, 3, 6] {
                if !kind.l_ok(l) {
                    continue;
                }
                for a in 0..40i64 {
                    for b in [1i64, 3, 4, 7, 10] {
                        let p = sp(l, a, b, 0);
                        if kind.check(&p).is_err() {
                            continue;
                        }
                        let v = kind.value(&p);
                        for &q in &qs {
                            if (kind.gaussian() || q > 3) && v.is_divisible_u(q as u32) && v != q {
                                let m = kind.law_modulus(l).unwrap();
                                let sq = v.is_divisible(&Integer::from(q * q));
                                assert!((q - 1).is_multiple_of(m) || sq, "{} {p:?}: factor {q}", kind.name());
                                seen += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(seen > 500, "{seen}");
        // The classes, against N mod q for every a mod q.
        for kind in SPIRAL_KINDS {
            for (l, j) in [(2u32, 1u32), (4, 3), (8, 2), (6, 0), (12, 0)] {
                if !kind.l_ok(l) {
                    continue;
                }
                let j = if kind.has_j() { j } else { 0 };
                // Every split q: outside the law there are no classes, and N mod q is never 0 (the law itself).
                for q in (5..30_000u64).filter(|&q| is_prime_u64(q) && kind.splits(q)).take(60) {
                    for b in [1u64, 2, 5, 12] {
                        let got = kind.a_classes(q, b, l, j);
                        let want: Vec<u64> = (0..q).filter(|&a| kind.value_mod(q, a, b, l, j) == 0).collect();
                        assert_eq!(got, want, "{} q = {q} b = {b} L = {l}", kind.name());
                    }
                }
            }
        }
    }

    /// The sieve's Montgomery classes are the set of [`SpiralKind::a_classes`], for every kind, several L, j and b,
    /// over the split primes below 30,000, primes of each law's progression near 2^40, and primes with q − 1 divisible
    /// by 2^20 (many roots of unity of order a power of 2: the multiplier's hard case) near 2^40 and 2^61.
    #[test]
    fn montgomery_classes_match() {
        let mut compared = 0;
        for kind in SPIRAL_KINDS {
            for (l, j) in [(1u32, 1u32), (2, 1), (4, 3), (8, 2), (6, 0), (12, 0), (64, 5), (3 << 6, 0), (1 << 10, 0)] {
                if !kind.l_ok(l) {
                    continue;
                }
                let j = if kind.has_j() { j } else { 0 };
                let m = kind.law_modulus(l).unwrap_or(4);
                let mut qs: Vec<u64> = (5..30_000u64).filter(|&q| is_prime_u64(q) && kind.splits(q)).collect();
                qs.extend(crate::primes::primes_1_mod(m, (1 << 40) - (m << 10), 1 << 40).into_iter().take(10));
                let m2 = (m << 20) / gcd_u64(m, 1 << 20);
                for top in [1u64 << 40, 1 << 61] {
                    qs.extend(crate::primes::primes_1_mod(m2, top - (m2 << 12), top).into_iter().take(4));
                }
                for q in qs {
                    for b in [0u64, 1, 2, 5, 12, 1 << 30] {
                        let want = kind.a_classes(q, b, l, j);
                        let mut got = Vec::new();
                        kind.for_each_a_class(q, b, l, j, |a| got.push(a));
                        got.sort_unstable();
                        got.dedup();
                        assert_eq!(got, want, "{} q = {q} b = {b} L = {l} j = {j}", kind.name());
                        compared += 1;
                    }
                }
            }
        }
        assert!(compared > 20_000, "{compared}");
    }

    /// The exponent e(Λ) against the group itself: for primes N of each kind, e(Λ) divides m₀, e(Λ)² >= m₀, and
    /// e(Λ)/√m₀ is 1 exactly when the coverage rule says the bound fails.
    #[test]
    fn exponent_and_rule() {
        let mut fails = 0;
        let mut holds = 0;
        for kind in SPIRAL_KINDS {
            for l in [1u32, 2, 3, 4, 6] {
                for a in -12..13i64 {
                    for b in -6..13i64 {
                        let p = sp(l, a, b, if kind.has_j() { (a.unsigned_abs() % 3 + 1) as u32 } else { 0 });
                        if kind.check(&p).is_err() {
                            continue;
                        }
                        let e: Integer = kind.exponent(&p).iter().map(|&(q, x)| Integer::from(q).pow(x as u32)).product();
                        let m0: Integer = kind.group_order(&p).iter().map(|&(q, x)| Integer::from(q).pow(x as u32)).product();
                        assert!(m0.is_divisible(&e), "{} {p:?}", kind.name());
                        let e2 = Integer::from(e.square_ref());
                        assert!(e2 >= m0, "{} {p:?}", kind.name());
                        assert_eq!(e2 == m0, kind.coverage_fails(&p), "{} {p:?}", kind.name());
                        if kind.coverage_fails(&p) {
                            fails += 1;
                        } else {
                            holds += 1;
                        }
                        // m₀ is the norm of 1 − u·π: (√N − 1)² <= m₀ <= (√N + 1)².
                        let s = Integer::from(kind.value(&p).sqrt_ref());
                        assert!(m0 <= Integer::from(&s + 2u32).square() && m0 >= Integer::from(&s - 1u32).square(), "{} {p:?}", kind.name());
                    }
                }
            }
        }
        assert!(fails > 50 && holds > 1000, "{fails} {holds}");
        // Examples of the write-up: c = 1 + i with b = 0 holds; z = a(1 − ω) with L = 3 holds; the axis and the
        // diagonals of the spiral fail.
        assert!(!GMULT.coverage_fails(&sp(4, 7, 0, 1)));
        assert!(!ESPIRAL.coverage_fails(&sp(3, 5, -5, 0)));
        assert!(ESPIRAL.coverage_fails(&sp(4, 5, -5, 0)));
        assert!(GSPIRAL.coverage_fails(&sp(4, 0, 6, 0)) && GSPIRAL.coverage_fails(&sp(4, 6, 6, 0)) && GSPIRAL.coverage_fails(&sp(4, 6, -6, 0)));
        assert!(!GSPIRAL.coverage_fails(&sp(4, 2, 6, 0)));
        assert_eq!(GSPIRAL.value(&sp(4, 0, 4, 0)), 65537);
        assert_ne!(GSPIRAL.value(&sp(4, 0, 4, 0)).is_probably_prime(20), IsPrime::No);
    }

    #[test]
    fn factorisation() {
        for n in [1u64, 2, 12, 97, 1 << 62, 999_999_999_989, 600_851_475_143, (1u64 << 63) - 25, 4_611_686_014_132_420_609] {
            let f = factor_u64(n);
            assert_eq!(f.iter().map(|&(q, e)| q.pow(e)).product::<u64>(), n);
            assert!(f.iter().all(|&(q, _)| is_prime_u64(q)));
            assert!(f.windows(2).all(|w| w[0].0 < w[1].0));
        }
    }
}
