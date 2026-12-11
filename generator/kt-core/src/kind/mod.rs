//! Kinds of search: what a hunt looks for, behind one interface, so that the command line and a later window
//! front end offer every kind as one choice and the hunt's driver ([`crate::search`]) does not depend on it.
//!
//! **Words.** A *candidate* is an odd K (record mode) or a c (family mode) with its normalised form K·2^m; a *member*
//! is one number K·2^(m+j) ± 1 built from it; a *find* is a candidate whose members are all prime, every one proved.
//! The twin kind has two members (K·2^m − 1, K·2^m + 1), the single kinds `riesel` and `proth` one each; the pair,
//! triple, chain and bi-twin kinds ([`tuple`]) add members at m + 1 and m + 2 (j = 1, 2).
//!
//! **What a kind supplies** ([`Kind`]): its name (on the command line and in records) and a line of description;
//! its members in test order; the word for a find; the expected tests per find after a sieve to B (the depth rule,
//! the progress lines) and the default range length; and, where they differ from the common ones, the record's
//! kind field, the certificate and the order of tests the kind allows. The hunt takes the rest from the members:
//!
//! * the sieve removes a candidate when any member has a prime factor below the depth ([`crate::sieve`]: each
//!   member is a linear form in K, with one root per prime);
//! * the first member is tested on the fast checked path (a Fermat test to base 3 with the Gerbicz check, on the
//!   processor's vector chain or on a device that takes the member's sign), and only a probable prime goes on;
//! * each member is then proved in order with GMP (LLR for a −1 member, Proth for a +1 member), the next only while
//!   the earlier ones are prime, so a composite member ends the candidate;
//! * a find gets a certificate that is read back and re-checked with plain GMP before it is recorded as proven.
//!
//! **Why a trait and not an enum.** With an enum every kind would be a branch in every `match` over kinds, spread
//! through the hunt and the command line. With the trait a new kind is one file (a unit struct and its `impl Kind`,
//! or a `static` of the shared struct of [`tuple`]) plus its line in [`KINDS`]; what kinds share (member tests, proofs, the general certificate) is written once,
//! here and in the hunt, in terms of members. The first member of every kind has j = 0 (checked in the tests), so
//! the devices are given the candidates' forms as they are.

pub mod base;
pub mod base_proof;
pub mod sparse;
pub mod sparse_proof;
pub mod spiral;
pub mod cm_proof;
mod proth;
mod riesel;
mod tuple;
mod twin;

use crate::family::{Form, Result};
use crate::proof::verify_member;
use rug::Integer;
use std::fmt::Debug;
use std::path::Path;

pub use proth::Proth;
pub use riesel::Riesel;
pub use tuple::{Tuple, BITWIN, CHAIN3, CHAIN3_2, CUNNINGHAM2, SOPHIE, TWIN_SOPHIE};
pub use twin::Twin;

/// Every kind, in the order `kt kinds` lists them. A new kind is added here (and as its own file).
pub static KINDS: &[&dyn Kind] = &[&Twin, &Proth, &Riesel, &SOPHIE, &CUNNINGHAM2, &TWIN_SOPHIE, &CHAIN3, &CHAIN3_2, &BITWIN];

/// Any kind of search, of one of four families: the kinds of K·2^m ± 1 ([`Kind`], [`KINDS`]), the kinds built on
/// powers of a base b ([`base::BaseKind`], [`base::BASE_KINDS`]), the sparse kinds whose candidate is a k or p at a
/// fixed level ([`sparse::SparseKind`], [`sparse::SPARSE_KINDS`]: roof, Gaussian and Eisenstein Mersenne norms), or
/// the spiral kinds over the Gaussian and Eisenstein integers ([`spiral::SpiralKind`], [`spiral::SPIRAL_KINDS`]).
///
/// **Why a second family and not a wider [`Kind`].** The [`Kind`] trait is written in terms of the candidate's form
/// K·2^m: each member is K·2^(m+j) ± 1, a linear form in K (one sieve root per prime), tested by the vector chain, the
/// card or LLR/Proth, with the base-2 special reduction. A number b^(2^n) + 1 or Φ_(3·2^n)(b) is none of that: the
/// candidate is b at a fixed level n; a member is a polynomial of degree 2^n in b (up to 2^n sieve roots per prime,
/// and only primes of the factor law have any); the proofs are by N − 1 and N + 1 with F a power of b. Widening
/// [`Kind`] to cover both would put a branch in every method and change the arguments of every call the hunt, the
/// devices and the certificates of K·2^m make; the records, certificates and speed of those kinds would no longer be
/// unchanged by construction. So the base family is its own small type, with its own sieve over b, its own proofs and
/// certificate (`kt-base-cert-1`), and a driver ([`crate::basehunt`]) that shares with the hunt of K everything
/// that is not about the numbers: the tag's lock, the control file, the progress output, the record (`kt-hunt-2`,
/// with `k` holding b and `m` holding n of a find, and the level in `settings.n`), resume and windows. This enum is
/// the smallest join: what the command line and the window ask of a kind (its names, words, members' labels and
/// proofs, the devices that take it) for both families, and which family it is, so a command branches once.
///
/// **The sparse family.** A roof number 2^(2m) − k·2^m + 1 is (2^m − k)·2^m + 1, but its K = 2^m − k has m bits, far
/// past the u64 K of [`Kind`], and its candidate is k at a fixed m (one sieve root per prime in k, not in K); a
/// Gaussian Mersenne norm is one number per prime p. So they are a third small type with their own sieve, test (the
/// test is Proth's proof, under the Gerbicz check), certificate (`kt-sparse-cert-1`) and driver
/// ([`crate::sparsehunt`]), sharing the record and the hunt's machinery like the base family. The Eisenstein
/// Mersenne norm 3^p ∓ 3^((p+1)/2) + 1 is the same shape in base 3 (Pocklington with F = 3^((p+1)/2) > √N, a
/// cubing chain under the base-3 Gerbicz check), so it is a kind of this family, not a new one.
///
/// **The spiral family** ([`spiral::SpiralKind`], [`spiral::SPIRAL_KINDS`]: `gspiral`, `gspiral-mirror`, `gmult`,
/// `espiral`; the roadmap's rows G1–G3). Off the real axis none of these numbers has a known factored part of N − 1 or
/// N + 1 (over 40 random primitive z of each form the part of N ∓ 1 below 10^6 was at most N^0.16), so no N ∓ 1
/// theorem proves them. They are proved instead by an elliptic curve with complex multiplication whose group order is
/// known factored (the Goldwasser–Kilian theorem; research/spiral_cm_proof.md, [`cm_proof`]): a fourth small type,
/// with its own candidate (a at fixed L, b and j), sieve, probable-prime test, proof, certificate (`kt-cm-cert-1`) and
/// driver ([`crate::spiralhunt`]). The method cannot reach the lines where c·z^L is a unit times a whole number (the
/// axes and diagonals; on the real axis the spiral is b^(2^n) + 1, kind `gfermat`, and the triangular-grid spiral
/// Φ6(a^L), kind `cyclo-plus`): a probable prime there is reported "not proved". The step-changing spiral
/// |z(z+1)···(z+h−1) − i|² is not built (research/spiral_cm_proof.md, section 5.2).
///
/// **Later forms.** The
/// processor's fast arithmetic for the base family ([`crate::vsq::base`]) takes groups of b at one n and returns
/// Fermat verdicts with a Gerbicz–Li check, behind the test step of [`crate::basehunt::test_group`]; the graphics
/// card would do the same, as the devices of K·2^m take forms.
#[derive(Clone, Copy, Debug)]
pub enum AnyKind {
    Power2(&'static dyn Kind),
    Base(&'static base::BaseKind),
    Sparse(&'static sparse::SparseKind),
    Spiral(&'static spiral::SpiralKind),
}

impl AnyKind {
    pub fn name(&self) -> &'static str {
        match self {
            AnyKind::Power2(k) => k.name(),
            AnyKind::Base(k) => k.name(),
            AnyKind::Sparse(k) => k.name(),
            AnyKind::Spiral(k) => k.name(),
        }
    }

    pub fn plain_name(&self) -> &'static str {
        match self {
            AnyKind::Power2(k) => k.plain_name(),
            AnyKind::Base(k) => k.plain_name(),
            AnyKind::Sparse(k) => k.plain_name(),
            AnyKind::Spiral(k) => k.plain_name(),
        }
    }

    pub fn description(&self) -> &'static str {
        match self {
            AnyKind::Power2(k) => k.description(),
            AnyKind::Base(k) => k.description(),
            AnyKind::Sparse(k) => k.description(),
            AnyKind::Spiral(k) => k.description(),
        }
    }

    pub fn plain_line(&self) -> &'static str {
        match self {
            AnyKind::Power2(k) => k.plain_line(),
            AnyKind::Base(k) => k.plain_line(),
            AnyKind::Sparse(k) => k.plain_line(),
            AnyKind::Spiral(k) => k.plain_line(),
        }
    }

    /// The word for one find and for several.
    pub fn words(&self) -> (&'static str, &'static str) {
        match self {
            AnyKind::Power2(k) => k.words(),
            AnyKind::Base(k) => k.words(),
            AnyKind::Sparse(k) => k.words(),
            AnyKind::Spiral(k) => k.words(),
        }
    }

    /// The members' labels in test order: "K*2^m-1", "b^(2^n)+1".
    pub fn labels(&self) -> Vec<String> {
        match self {
            AnyKind::Power2(k) => k.members().iter().map(|m| m.label()).collect(),
            AnyKind::Base(k) => k.members().iter().map(|m| m.label().to_string()).collect(),
            AnyKind::Sparse(k) => vec![k.label().to_string()],
            AnyKind::Spiral(k) => vec![k.label().to_string()],
        }
    }

    /// The members in plain text for people: "K·2^m − 1", "b^(2^n) + 1".
    pub fn equations(&self) -> Vec<String> {
        match self {
            AnyKind::Power2(k) => k.members().iter().map(|m| m.equation()).collect(),
            AnyKind::Base(k) => k.members().iter().map(|m| m.equation().to_string()).collect(),
            AnyKind::Sparse(k) => vec![k.equation().to_string()],
            AnyKind::Spiral(k) => vec![k.equation().to_string()],
        }
    }

    /// The name of each member's proof, in test order.
    pub fn proof_names(&self) -> Vec<&'static str> {
        match self {
            AnyKind::Power2(k) => k.members().iter().map(|&m| proof_name(m)).collect(),
            AnyKind::Base(k) => k.members().iter().map(|m| m.proof_name()).collect(),
            AnyKind::Sparse(k) => vec![k.proof_name()],
            AnyKind::Spiral(k) => vec![k.proof_name()],
        }
    }

    pub fn member_count(&self) -> usize {
        match self {
            AnyKind::Power2(k) => k.members().len(),
            AnyKind::Base(k) => k.members().len(),
            AnyKind::Sparse(_) | AnyKind::Spiral(_) => 1,
        }
    }

    /// How a find is proved, in one line.
    pub fn proofs_text(&self) -> String {
        match self {
            AnyKind::Power2(k) => proofs_text(*k),
            AnyKind::Base(k) => k.proofs_text(),
            AnyKind::Sparse(k) => k.proofs_text(),
            AnyKind::Spiral(k) => k.proofs_text(),
        }
    }

    /// The devices that take the kind's tests: the card for the kinds of K·2^m and for the kinds of a base b whose
    /// first member is b^(2^n) + 1 or the +1 cyclotomic member (its Fermat tests, inside the card's bound).
    pub fn devices(&self) -> &'static [&'static str] {
        match self {
            AnyKind::Power2(_) => &["cpu", "gpu"],
            AnyKind::Base(k) if k.members()[0] != base::BaseMember::CycloMinus => &["cpu", "gpu"],
            AnyKind::Base(_) | AnyKind::Sparse(_) | AnyKind::Spiral(_) => &["cpu"],
        }
    }

    /// "1 twin", "2 primes".
    pub fn count_text(&self, n: u64) -> String {
        match self {
            AnyKind::Power2(k) => count_text(*k, n),
            AnyKind::Base(k) => crate::basehunt::count_text(k, n),
            AnyKind::Sparse(k) => crate::sparsehunt::count_text(k, n),
            AnyKind::Spiral(k) => crate::spiralhunt::count_text(k, n),
        }
    }

    /// The kind of K·2^m ± 1, if it is one.
    pub fn power2(&self) -> Option<&'static dyn Kind> {
        match self {
            AnyKind::Power2(k) => Some(*k),
            AnyKind::Base(_) | AnyKind::Sparse(_) | AnyKind::Spiral(_) => None,
        }
    }

    /// The kind of the base family, if it is one.
    pub fn base(&self) -> Option<&'static base::BaseKind> {
        match self {
            AnyKind::Base(k) => Some(*k),
            AnyKind::Power2(_) | AnyKind::Sparse(_) | AnyKind::Spiral(_) => None,
        }
    }

    /// The kind of the sparse family, if it is one.
    pub fn sparse(&self) -> Option<&'static sparse::SparseKind> {
        match self {
            AnyKind::Sparse(k) => Some(*k),
            AnyKind::Power2(_) | AnyKind::Base(_) | AnyKind::Spiral(_) => None,
        }
    }

    /// The kind of the spiral family, if it is one.
    pub fn spiral(&self) -> Option<&'static spiral::SpiralKind> {
        match self {
            AnyKind::Spiral(k) => Some(*k),
            AnyKind::Power2(_) | AnyKind::Base(_) | AnyKind::Sparse(_) => None,
        }
    }

    /// The family's name as `kt kinds --json` gives it: "power2", "base", "sparse" or "spiral".
    pub fn group(&self) -> &'static str {
        match self {
            AnyKind::Power2(_) => "power2",
            AnyKind::Base(_) => "base",
            AnyKind::Sparse(_) => "sparse",
            AnyKind::Spiral(_) => "spiral",
        }
    }
}

/// Every kind of the four families, in the order `kt kinds` lists them: those of K·2^m ± 1, the base family, the
/// sparse family, then the spiral family.
pub fn all_kinds() -> Vec<AnyKind> {
    KINDS
        .iter()
        .map(|&k| AnyKind::Power2(k))
        .chain(base::BASE_KINDS.iter().map(|&k| AnyKind::Base(k)))
        .chain(sparse::SPARSE_KINDS.iter().map(|&k| AnyKind::Sparse(k)))
        .chain(spiral::SPIRAL_KINDS.iter().map(|&k| AnyKind::Spiral(k)))
        .collect()
}

/// The kind of either family with this name, or an error listing every name.
pub fn any_by_name(name: &str) -> Result<AnyKind> {
    all_kinds().into_iter().find(|k| k.name() == name).ok_or_else(|| {
        format!("unknown kind {name:?} ({})", all_kinds().iter().map(|k| k.name()).collect::<Vec<_>>().join(", "))
    })
}

/// The kind of a hunt when none is named, and of every record without a kind field.
pub fn twin() -> &'static dyn Kind {
    &Twin
}

/// The kind of this name, or an error listing the names.
pub fn by_name(name: &str) -> Result<&'static dyn Kind> {
    KINDS.iter().copied().find(|k| k.name() == name).ok_or_else(|| {
        format!("unknown kind {name:?} ({})", KINDS.iter().map(|k| k.name()).collect::<Vec<_>>().join(", "))
    })
}

/// The sign of a member: K·2^(m+j) − 1 or K·2^(m+j) + 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Sign {
    Minus,
    Plus,
}

/// One number of a find: K·2^(m + shift) + sign, for the candidate's K and m.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Member {
    pub shift: u32,
    pub sign: Sign,
}

impl Member {
    /// K·2^(m + shift) − 1.
    pub const fn minus(shift: u32) -> Member {
        Member { shift, sign: Sign::Minus }
    }

    /// K·2^(m + shift) + 1.
    pub const fn plus(shift: u32) -> Member {
        Member { shift, sign: Sign::Plus }
    }

    pub fn is_minus(&self) -> bool {
        self.sign == Sign::Minus
    }

    /// The member's own form K·2^(m + shift) for the candidate's form K·2^m.
    pub fn form(&self, f: &Form) -> Form {
        Form { k: f.k.clone(), m: f.m + self.shift }
    }

    /// The member's number.
    pub fn value(&self, f: &Form) -> Integer {
        let n = Integer::from(&f.k << (f.m + self.shift));
        match self.sign {
            Sign::Minus => n - 1u32,
            Sign::Plus => n + 1u32,
        }
    }

    /// "K*2^m-1", "K*2^(m+1)+1".
    pub fn label(&self) -> String {
        let e = if self.shift == 0 { "m".to_string() } else { format!("(m+{})", self.shift) };
        format!("K*2^{e}{}", self.sign_text())
    }

    /// The member with K and m filled in: "3*2^954-1".
    pub fn text(&self, f: &Form) -> String {
        format!("{}*2^{}{}", f.k, f.m + self.shift, self.sign_text())
    }

    fn sign_text(&self) -> &'static str {
        match self.sign {
            Sign::Minus => "-1",
            Sign::Plus => "+1",
        }
    }

    /// The member in plain text for people: "K·2^m − 1", "K·2^(m+1) + 1".
    pub fn equation(&self) -> String {
        let e = if self.shift == 0 { "m".to_string() } else { format!("(m+{})", self.shift) };
        format!("K·2^{e} {} 1", if self.is_minus() { "−" } else { "+" })
    }

    /// How the member is proved, as the certificate states it, before its start value or base.
    fn proof_text(&self) -> &'static str {
        match self.sign {
            Sign::Minus => "prime by LLR (Rodseth), x = ",
            Sign::Plus => "prime by Proth, a = ",
        }
    }
}

/// A kind of search; see the module notes. Every method but the first seven has the meaning a kind added from
/// now on should have; the twin kind overrides them to keep what twin hunts wrote before kinds existed.
pub trait Kind: Send + Sync + Debug {
    /// The name on the command line and in records: a lower-case letter, then lower-case letters, digits and '-';
    /// stable for ever.
    fn name(&self) -> &'static str;
    /// One line for `kt kinds`, the help text and the front end.
    fn description(&self) -> &'static str;
    /// The kind's name for people, as the window front end shows it ("Twin primes"). Default: [`Kind::name`].
    fn plain_name(&self) -> &'static str {
        self.name()
    }
    /// One plain line on what a find is, for people ("Two primes that differ by 2."). Default:
    /// [`Kind::description`].
    fn plain_line(&self) -> &'static str {
        self.description()
    }
    /// The members in test order. The first has shift 0 and is tested on the fast checked path; the others
    /// follow in this order, each only while those before it are prime.
    fn members(&self) -> &'static [Member];
    /// What a find is called, singular and plural ("twin", "twins").
    fn words(&self) -> (&'static str, &'static str);
    /// Expected tests of the first member per find after a sieve to `b`, for numbers of size N (ln N given): the
    /// depth rule's N_needed and the progress lines' estimates.
    fn tests_per_find(&self, ln_n: f64, b: u64) -> f64;
    /// The default number of candidates of a range: about 20 expected finds, at most [`crate::search::RANGE_CAP`].
    fn range_len(&self, ln_n: f64) -> u64;

    /// The constant C of a kind of two or more members (see [`tuple_constant`]); None for the single kinds, which
    /// have none, and for the twin kind, whose formulas keep their own Π₂ ([`crate::search::TWIN_CONST`]).
    fn constant(&self) -> Option<f64> {
        None
    }

    /// Decimal digits of the find's largest member, as the hunt's lines and the record give them. For the twin,
    /// riesel and proth kinds this is the digit count of K·2^m + 1 that their records always held (K·2^(m+j) − 1 has
    /// as many digits as K·2^(m+j) + 1: K·2^(m+j) is no power of 10 for odd K < 2^(m+j)).
    fn digits(&self, form: &Form) -> u64 {
        self.members().iter().map(|mb| mb.form(form).digits()).max().unwrap_or(0)
    }

    /// The kind as the record and its settings name it; None for the twin kind, whose records have no such field.
    fn record_kind(&self) -> Option<&'static str> {
        Some(self.name())
    }

    /// Whether the kind also runs the plain order (the LLR test of the first member with spot checks, `--chain
    /// plain`). Only the twin kind, which had it before the checked order existed; the others run the checked
    /// order on every device, with GMP where the vector chain does not take the size.
    fn plain_order(&self) -> bool {
        false
    }

    /// Whether family hunts (K = k·c²·4^e) run this kind; their sieve finds the roots of the twin kind only.
    fn family(&self) -> bool {
        false
    }

    /// The find with K and m filled in, as the hunt's lines show it: the members, separated by commas.
    fn find_text(&self, f: &Form) -> String {
        self.members().iter().map(|mb| mb.text(f)).collect::<Vec<_>>().join(", ")
    }

    /// Writes the certificate of a find to `path`, reads it back and re-checks it: Ok only then. `tags` holds the
    /// LLR start value x or the Proth base a of each member, in member order. The default writes `kt-cert-2`
    /// ([`KindCertificate`]).
    fn prove(&self, form: &Form, tags: &[u32], seconds: f64, path: &Path) -> Result<()> {
        prove_members(self.name(), self.members(), form, tags, seconds, path)
    }
}

/// The test that proves a member prime, in words: the Lucas–Lehmer–Riesel test for K·2^(m+j) − 1, Proth's test for
/// K·2^(m+j) + 1.
pub fn proof_name(mb: Member) -> &'static str {
    if mb.is_minus() {
        "the Lucas–Lehmer–Riesel test"
    } else {
        "Proth's test"
    }
}

/// The proofs of a kind's members in words, each named once in member order: "the Lucas–Lehmer–Riesel test and
/// Proth's test".
pub fn proofs_text(kind: &dyn Kind) -> String {
    let mut names: Vec<&str> = Vec::new();
    for &mb in kind.members() {
        let n = proof_name(mb);
        if !names.contains(&n) {
            names.push(n);
        }
    }
    names.join(" and ")
}

/// A number of finds of `kind` with its word in the singular or the plural: "1 pair", "2 pairs", "0 primes".
pub fn count_text(kind: &dyn Kind, n: u64) -> String {
    let (one, many) = kind.words();
    format!("{n} {}", if n == 1 { one } else { many })
}

/// "single", "double", "triple", "quadruple" for a kind of 1, 2, 3, 4 members.
pub fn size_word(members: usize) -> String {
    match members {
        1 => "single".into(),
        2 => "double".into(),
        3 => "triple".into(),
        4 => "quadruple".into(),
        n => format!("{n} numbers"),
    }
}

/// Expected tests per find of a single kind after a sieve to B: ln N / (e^γ ln B). A number of size N with no
/// prime factor 3 <= p < B is prime with probability about e^γ ln B / ln N (Mertens: the odd numbers free of those
/// primes are a share 2e^(−γ)/ln B, the odd primes 2/ln N); for K·2^m ± 1 over odd K each odd prime takes one class
/// of K, as for odd numbers at random, so no constant of the form enters.
pub fn single_tests_per_find(ln_n: f64, b: u64) -> f64 {
    ln_n / (crate::search::EULER_GAMMA.exp() * (b.max(3) as f64).ln())
}

/// Default range of a single kind: about 20 expected primes. The survivors after a sieve to B are n·2e^(−γ)/ln B,
/// and divided by [`single_tests_per_find`] that gives n·2/ln N primes whatever B is: n = 20·ln N/2.
pub fn single_range_len(ln_n: f64) -> u64 {
    ((crate::search::TWINS_IN_RANGE * ln_n / 2.0).ceil() as u64).clamp(1, crate::search::RANGE_CAP)
}

/// ω(p) for odd prime p: the classes of K mod p for which some member K·2^(m+j) ± 1 is divisible by p. Member
/// K·2^(m+j) − 1 takes the class 2^(−(m+j)), member K·2^(m+j) + 1 the class −2^(−(m+j)); the common factor 2^(−m)
/// does not change how many of them coincide, so m = 0 is taken.
pub fn classes_mod(members: &[Member], p: u64) -> usize {
    let half = p.div_ceil(2); // 2^(−1) mod p
    let mut roots: Vec<u64> = members
        .iter()
        .map(|mb| {
            let r = crate::modp::powmod(half, u64::from(mb.shift), p);
            if mb.is_minus() { r } else { (p - r) % p }
        })
        .collect();
    roots.sort_unstable();
    roots.dedup();
    roots.len()
}

/// The constant of a kind of k members, as the twin constant Π₂ is derived: C = ∏ (1 − ω(p)/p)/(1 − 1/p)^k over
/// the odd primes p below `bound` ([`classes_mod`]). Over odd K the k members are all odd, and at an odd prime p a
/// share ω(p)/p of the K puts a factor p in some member where k numbers at random would lose 1 − (1 − 1/p)^k; C
/// is the product of those corrections. From p = 7 on ω(p) = k for every kind here (two members share a class
/// only when p divides 2^j ± 1 for a difference j of at most 2), so the factors are 1 − O(k²/p²) and the product
/// beyond `bound` is 1 − O(k²/(bound ln bound)).
pub fn tuple_constant(members: &[Member], bound: u64) -> f64 {
    let k = members.len() as f64;
    crate::primes_in(3, bound)
        .into_iter()
        .map(|p| {
            let p_f = p as f64;
            (-(classes_mod(members, p) as f64) / p_f).ln_1p() - k * (-1.0 / p_f).ln_1p()
        })
        .sum::<f64>()
        .exp()
}

/// ln N_j = ln N + j ln 2 for each member at shift j, for numbers N = K·2^m of size `ln_n`.
fn member_logs(members: &[Member], ln_n: f64) -> impl Iterator<Item = f64> + '_ {
    members.iter().map(move |mb| ln_n + f64::from(mb.shift) * std::f64::consts::LN_2)
}

/// Expected tests of the first member per find after a sieve to `b`, for a kind of k members:
/// ∏_j ln N_j / (e^γ ln B)^k, N_j the size of the member at shift j.
///
/// Why: the K free of every prime factor 3 <= p < B in every member are a share ∏_{3<=p<B} (1 − ω(p)/p) of the
/// odd K, and the finds a share 2^k C / ∏_j ln N_j (the heuristic of Hardy and Littlewood, with C of
/// [`tuple_constant`]). Their ratio, the chance that a survivor is a find, is
/// 2^k ∏_{3<=p<B} (1 − 1/p)^(−k) · ∏_{p>=B} (1 − ω(p)/p)/(1 − 1/p)^k / ∏_j ln N_j. By Mertens's theorem
/// 2 ∏_{3<=p<B} (1 − 1/p)^(−1) ≈ e^γ ln B, and for B >= 7 the last product is 1 − O(k²/(B ln B)) (see
/// [`tuple_constant`]), taken as 1. So the constant does not enter after a sieve: the sieve has already removed
/// the classes it counts. It enters the finds per K before a sieve ([`tuple_finds_per_k`]) and so the default
/// range. For the twin's members this is the twin's own formula, (ln N / (e^γ ln B))².
pub fn tuple_tests_per_find(members: &[Member], ln_n: f64, b: u64) -> f64 {
    let sieve = crate::search::EULER_GAMMA.exp() * (b.max(3) as f64).ln();
    member_logs(members, ln_n).map(|l| l / sieve).product()
}

/// Expected finds per odd K before any sieve: 2^k C / ∏_j ln N_j (see [`tuple_tests_per_find`]).
pub fn tuple_finds_per_k(members: &[Member], constant: f64, ln_n: f64) -> f64 {
    2f64.powi(members.len() as i32) * constant / member_logs(members, ln_n).product::<f64>()
}

/// Default range of a kind of two or more members: about 20 expected finds, 20 / [`tuple_finds_per_k`] odd K, at
/// most [`crate::search::RANGE_CAP`].
pub fn tuple_range_len(members: &[Member], constant: f64, ln_n: f64) -> u64 {
    let n = crate::search::TWINS_IN_RANGE / tuple_finds_per_k(members, constant, ln_n);
    if n >= crate::search::RANGE_CAP as f64 {
        crate::search::RANGE_CAP
    } else {
        (n.ceil() as u64).max(1)
    }
}

// ---------------------------------------------------------------------------------------------------------
// The general certificate.

/// A proof that every member of a find is prime, for kinds other than twin. Text format `kt-cert-2`:
///
/// ```text
/// format = kt-cert-2
/// kind = riesel
/// K = 592339604955
/// m = 954
/// member = K*2^m-1 prime by LLR (Rodseth), x = 5
/// digits = 299
/// found = 2026-12-10T12:00:00Z
/// seconds = 0.01
/// program = kt 0.1.0
/// ```
///
/// One `member` line per member, in the kind's order (K*2^(m+1)+1 for a member at m + 1, with "prime by Proth,
/// a = " for a +1 member). `digits` is the decimal length of the largest member.
#[derive(Clone, Debug, PartialEq)]
pub struct KindCertificate {
    pub kind: String,
    pub k: Integer,
    pub m: u32,
    /// Each member with its LLR start value x or Proth base a.
    pub members: Vec<(Member, u32)>,
    pub digits: u64,
    pub found_utc: String,
    pub seconds: f64,
    pub program: String,
}

const KEYS2: [&str; 8] = ["format", "kind", "K", "m", "digits", "found", "seconds", "program"];

/// Decimal digits of the largest member of a find.
fn find_digits(members: &[Member], f: &Form) -> u64 {
    members.iter().map(|mb| mb.value(f).to_string_radix(10).len() as u64).max().unwrap_or(0)
}

impl KindCertificate {
    /// The certificate of a find of `kind` (named) with these members and tags, stamped with the current UTC time.
    pub fn new(kind: &str, members: &[Member], form: &Form, tags: &[u32], seconds: f64) -> KindCertificate {
        KindCertificate {
            kind: kind.to_string(),
            k: form.k.clone(),
            m: form.m,
            members: members.iter().copied().zip(tags.iter().copied()).collect(),
            digits: find_digits(members, form),
            found_utc: crate::proof::utc_now(),
            seconds,
            program: format!("kt {}", env!("CARGO_PKG_VERSION")),
        }
    }

    pub fn to_text(&self) -> String {
        let mut s = format!("format = kt-cert-2\nkind = {}\nK = {}\nm = {}\n", self.kind, self.k, self.m);
        for (mb, tag) in &self.members {
            s.push_str(&format!("member = {} {}{tag}\n", mb.label(), mb.proof_text()));
        }
        s.push_str(&format!(
            "digits = {}\nfound = {}\nseconds = {}\nprogram = {}\n",
            self.digits, self.found_utc, self.seconds, self.program
        ));
        s
    }

    /// Parse the text format: every key but `member` exactly once, `member` at least once; blank lines ignored.
    pub fn from_text(s: &str) -> Result<KindCertificate> {
        let mut vals: [Option<&str>; 8] = [None; 8];
        let mut members = Vec::new();
        for line in s.lines().map(str::trim).filter(|l| !l.is_empty()) {
            let (key, val) = line.split_once(" = ").ok_or_else(|| format!("bad line: {line}"))?;
            if key == "member" {
                members.push(parse_member(val)?);
                continue;
            }
            let i = KEYS2.iter().position(|&k| k == key).ok_or_else(|| format!("unknown key: {key}"))?;
            if vals[i].replace(val).is_some() {
                return Err(format!("repeated key: {key}"));
            }
        }
        let get = |i: usize| vals[i].ok_or_else(|| format!("missing key: {}", KEYS2[i]));
        if get(0)? != "kt-cert-2" {
            return Err(format!("unknown format: {}", get(0)?));
        }
        if members.is_empty() {
            return Err("missing key: member".into());
        }
        Ok(KindCertificate {
            kind: get(1)?.to_string(),
            k: get(2)?.parse().map_err(|e| format!("bad K: {e}"))?,
            m: get(3)?.parse().map_err(|e| format!("bad m: {e}"))?,
            members,
            digits: get(4)?.parse().map_err(|e| format!("bad digits: {e}"))?,
            found_utc: get(5)?.to_string(),
            seconds: get(6)?.parse().map_err(|e| format!("bad seconds: {e}"))?,
            program: get(7)?.to_string(),
        })
    }
}

/// One `member` value: "K*2^m-1 prime by LLR (Rodseth), x = 5".
fn parse_member(val: &str) -> Result<(Member, u32)> {
    let bad = || format!("bad member: {val}");
    let (label, rest) = val.split_once(' ').ok_or_else(bad)?;
    let body = label.strip_prefix("K*2^").ok_or_else(bad)?;
    let (exp, sign) = if let Some(e) = body.strip_suffix("-1") {
        (e, Sign::Minus)
    } else if let Some(e) = body.strip_suffix("+1") {
        (e, Sign::Plus)
    } else {
        return Err(bad());
    };
    let shift = if exp == "m" {
        0
    } else {
        let j = exp.strip_prefix("(m+").and_then(|e| e.strip_suffix(')')).ok_or_else(bad)?;
        j.parse::<u32>().map_err(|_| bad()).and_then(|j| if j == 0 { Err(bad()) } else { Ok(j) })?
    };
    let mb = Member { shift, sign };
    let tag = rest.strip_prefix(mb.proof_text()).ok_or_else(bad)?;
    if !tag.bytes().all(|b| b.is_ascii_digit()) {
        return Err(bad());
    }
    Ok((mb, tag.parse().map_err(|_| bad())?))
}

/// Re-check a `kt-cert-2` certificate with plain GMP (`pow_mod`, `%`): the kind is known and its members are the
/// certificate's, in order; each member's form K·2^(m+j) has K odd and below 2^(m+j) (and m + j >= 2 for LLR); the
/// digit count; and each member's test run again from its x or a. False on any mismatch.
pub fn verify_kind_certificate(c: &KindCertificate) -> bool {
    let Ok(kind) = by_name(&c.kind) else { return false };
    let want: Vec<Member> = kind.members().to_vec();
    let have: Vec<Member> = c.members.iter().map(|(mb, _)| *mb).collect();
    let form = Form { k: c.k.clone(), m: c.m };
    if want != have || form.check_proth_range().is_err() || c.digits != find_digits(&want, &form) {
        return false;
    }
    c.members.iter().all(|(mb, tag)| verify_member(&mb.form(&form), mb.is_minus(), *tag))
}

/// The default [`Kind::prove`]: writes `kt-cert-2` to `path`, reads it back and re-checks it; otherwise the file is
/// renamed `<path>.failed` (if it was written) and an error is returned.
pub fn prove_members(kind: &str, members: &[Member], form: &Form, tags: &[u32], seconds: f64, path: &Path) -> Result<()> {
    if tags.len() != members.len() {
        return Err(format!("{} tags for {} members", tags.len(), members.len()));
    }
    let cert = KindCertificate::new(kind, members, form, tags, seconds);
    crate::search::write_atomic(path, cert.to_text().as_bytes())?;
    let back = std::fs::read_to_string(path).map_err(|e| e.to_string()).and_then(|s| KindCertificate::from_text(&s));
    match back {
        Ok(c) if c.k == form.k && c.m == form.m && c.kind == kind && verify_kind_certificate(&c) => Ok(()),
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
    use crate::proof::{llr, proth};

    /// The registry lists every kind, by name, with its members; names are unique and the first member of every
    /// kind has shift 0 (the devices are given the candidates' forms as they are).
    #[test]
    fn registry_lists_the_kinds() {
        let names: Vec<&str> = KINDS.iter().map(|k| k.name()).collect();
        assert_eq!(names, ["twin", "proth", "riesel", "sophie", "cunningham2", "twin-sophie", "chain3", "chain3-2", "bitwin"]);
        assert_eq!(twin().name(), "twin");
        assert_eq!(by_name("proth").unwrap().members(), [Member::plus(0)]);
        assert_eq!(by_name("riesel").unwrap().members(), [Member::minus(0)]);
        assert_eq!(by_name("twin").unwrap().members(), [Member::minus(0), Member::plus(0)]);
        let (m, p) = (Member::minus, Member::plus);
        assert_eq!(by_name("sophie").unwrap().members(), [m(0), m(1)]);
        assert_eq!(by_name("cunningham2").unwrap().members(), [p(0), p(1)]);
        assert_eq!(by_name("twin-sophie").unwrap().members(), [m(0), p(0), m(1)]);
        assert_eq!(by_name("chain3").unwrap().members(), [m(0), m(1), m(2)]);
        assert_eq!(by_name("chain3-2").unwrap().members(), [p(0), p(1), p(2)]);
        assert_eq!(by_name("bitwin").unwrap().members(), [m(0), p(0), m(1), p(1)]);
        let words: Vec<&str> = KINDS[3..].iter().map(|k| k.words().0).collect();
        assert_eq!(words, ["pair", "pair", "triple", "chain", "chain", "bi-twin"]);
        assert!(by_name("cousin").unwrap_err().contains("twin, proth, riesel, sophie"));
        let mut seen = std::collections::HashSet::new();
        for k in KINDS {
            let mbs = k.members();
            assert!(seen.insert(k.name()), "{} named twice", k.name());
            assert_eq!(mbs[0].shift, 0, "{}", k.name());
            assert!(mbs.len() <= crate::search::MAX_MEMBERS, "{}", k.name());
            // A −1 member first wherever the kind has one, so that the card and the checked chain serve it.
            assert_eq!(mbs[0].is_minus(), mbs.iter().any(|mb| mb.is_minus()), "{}", k.name());
            // The others cheapest first: no member is larger than one after it.
            assert!(mbs[1..].windows(2).all(|w| w[0].shift <= w[1].shift), "{}", k.name());
            assert!(!k.description().is_empty());
            assert!(k.name().starts_with(|c: char| c.is_ascii_lowercase()), "{}", k.name());
            assert!(k.name().bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'-'), "{}", k.name());
        }
        assert_eq!(twin().record_kind(), None);
        assert_eq!(by_name("riesel").unwrap().record_kind(), Some("riesel"));
        assert_eq!(by_name("chain3-2").unwrap().record_kind(), Some("chain3-2"));
        assert!(twin().plain_order() && twin().family());
        assert!(KINDS[1..].iter().all(|k| !k.plain_order() && !k.family()));
        assert_eq!(size_word(1), "single");
        assert_eq!(size_word(2), "double");
        assert_eq!(size_word(3), "triple");
        assert_eq!(size_word(4), "quadruple");
    }

    /// The constant of each kind of two or more members is the product over odd primes of its local densities
    /// ([`tuple_constant`], here to 2^22), and that product for the twin's members is the twin constant Π₂.
    #[test]
    fn tuple_constants_are_the_products() {
        let bound = 1 << 22;
        let twin_c = tuple_constant(twin().members(), bound);
        assert!((twin_c / crate::search::TWIN_CONST - 1.0).abs() < 1e-6, "{twin_c}");
        for k in &KINDS[3..] {
            let c = k.constant().expect("a kind of two or more members has its constant");
            let direct = tuple_constant(k.members(), bound);
            assert!((c / direct - 1.0).abs() < 1e-6, "{}: {c} against {direct}", k.name());
        }
        // ω(p): the classes of K mod p that put a factor p in some member. Mod 3 the members K·2^m − 1 and
        // K·2^(m+2) − 1 share their class (2^2 ≡ 1), as do K·2^m − 1 and K·2^(m+1) + 1.
        assert_eq!(classes_mod(by_name("chain3").unwrap().members(), 3), 2);
        assert_eq!(classes_mod(by_name("bitwin").unwrap().members(), 3), 2);
        assert_eq!(classes_mod(by_name("bitwin").unwrap().members(), 5), 4);
        assert_eq!(classes_mod(by_name("sophie").unwrap().members(), 3), 2);
        assert_eq!(twin().constant(), None);
        assert_eq!(by_name("riesel").unwrap().constant(), None);
    }

    /// The expected tests per find and the finds per K against a direct count at small size: odd K in
    /// [2^22, 5·2^22), m = 12 (members of 35 to 38 bits), sieved here by trial division to B = 2^10, and every
    /// survivor's members tested with GMP. The finds are compared with the sum over the survivors of
    /// 1 / tests_per_find, and with the sum over all K of [`tuple_finds_per_k`], within four standard deviations of
    /// the expected count plus 6 % for the approximations of the heuristic (Mertens's product at B = 2^10).
    #[test]
    fn tests_per_find_against_a_direct_count() {
        use rayon::prelude::*;
        let (m, lo, n, b) = (12u32, (1u64 << 22) + 1, 1u64 << 23, 1u64 << 10);
        let primes = crate::primes_in(3, b);
        for k in &KINDS[3..] {
            let mbs = k.members();
            let c = k.constant().unwrap();
            // (survivor?, find?, ln N) per odd K; the members fit in 64 bits.
            let rows: Vec<(bool, bool, f64)> = (0..n)
                .into_par_iter()
                .map(|i| {
                    let kk = lo + 2 * i;
                    let values: Vec<u64> = mbs
                        .iter()
                        .map(|mb| {
                            let v = kk << (m + mb.shift);
                            if mb.is_minus() { v - 1 } else { v + 1 }
                        })
                        .collect();
                    let survivor = values.iter().all(|&v| primes.iter().all(|&p| v % p != 0));
                    let find = survivor
                        && values.iter().all(|&v| Integer::from(v).is_probably_prime(25) != rug::integer::IsPrime::No);
                    (survivor, find, (kk as f64).ln() + f64::from(m) * std::f64::consts::LN_2)
                })
                .collect();
            let finds = rows.iter().filter(|r| r.1).count() as f64;
            let want_sieved: f64 = rows.iter().filter(|r| r.0).map(|r| 1.0 / k.tests_per_find(r.2, b)).sum();
            let want_all: f64 = rows.iter().map(|r| tuple_finds_per_k(mbs, c, r.2)).sum();
            for (what, want) in [("sieved", want_sieved), ("all K", want_all)] {
                let tol = 4.0 * want.sqrt() + 0.06 * want;
                assert!((finds - want).abs() < tol, "{} ({what}): {finds} finds, {want:.1} expected", k.name());
            }
            assert!(finds >= 100.0, "{}: {finds} finds is too few to judge by", k.name());
        }
    }

    /// The pair and twin kinds' expected tests are the square root of a single kind's squared, apart from the
    /// sizes of the members at m + j; a kind's default range holds about 20 finds by its own constant.
    #[test]
    fn tuple_formulas() {
        let (ln_n, b) = (2302.6, 1u64 << 30);
        let single = by_name("riesel").unwrap().tests_per_find(ln_n, b);
        let t = twin().tests_per_find(ln_n, b);
        assert!((tuple_tests_per_find(twin().members(), ln_n, b) / t - 1.0).abs() < 1e-12);
        let sophie = by_name("sophie").unwrap().tests_per_find(ln_n, b);
        assert!((sophie / (single * single * (ln_n + std::f64::consts::LN_2) / ln_n) - 1.0).abs() < 1e-12);
        let bitwin = by_name("bitwin").unwrap();
        assert!(bitwin.tests_per_find(ln_n, b) > single.powi(4));
        // range_len × finds per K = 20 (before the ceiling and the cap).
        let chain = by_name("chain3").unwrap();
        let n = chain.range_len(300.0);
        let per = tuple_finds_per_k(chain.members(), chain.constant().unwrap(), 300.0);
        assert!((n as f64 * per - crate::search::TWINS_IN_RANGE).abs() < per + 1e-9, "{n} {per}");
        assert_eq!(bitwin.range_len(11_500.0), crate::search::RANGE_CAP);
    }

    /// Small finds of each new kind, found by hand from the definitions and checked here with GMP: every member is
    /// a probable prime, its proof (LLR or Proth on its own form K·2^(m+j)) passes, and the `kt-cert-2` certificate
    /// is written, read back and accepted. 11, 23, 47 is the start of the Cunningham chain 2, 5, 11, 23, 47.
    #[test]
    fn small_finds_are_proved() {
        let cases: [(&str, u32, u32, &[u64]); 6] = [
            ("sophie", 3, 2, &[11, 23]),
            ("cunningham2", 3, 5, &[97, 193]),
            ("twin-sophie", 3, 2, &[11, 13, 23]),
            ("chain3", 3, 2, &[11, 23, 47]),
            ("chain3-2", 231, 11, &[473_089, 946_177, 1_892_353]),
            ("bitwin", 855, 10, &[875_519, 875_521, 1_751_039, 1_751_041]),
        ];
        let dir = std::env::temp_dir().join(format!("kt_kind_small_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (name, k, m, values) in cases {
            let kind = by_name(name).unwrap();
            let f = Form { k: Integer::from(k), m };
            let got: Vec<Integer> = kind.members().iter().map(|mb| mb.value(&f)).collect();
            assert_eq!(got, values.iter().map(|&v| Integer::from(v)).collect::<Vec<_>>(), "{name}");
            let mut tags = Vec::new();
            for (mb, v) in kind.members().iter().zip(&got) {
                assert_ne!(v.is_probably_prime(30), rug::integer::IsPrime::No, "{name}: {v}");
                let own = mb.form(&f);
                tags.push(if mb.is_minus() { llr(&own).unwrap().x } else { proth(&own).unwrap().base });
                assert!(verify_member(&own, mb.is_minus(), *tags.last().unwrap()), "{name}: {v}");
            }
            let path = dir.join(format!("{name}.cert"));
            kind.prove(&f, &tags, 0.0, &path).unwrap();
            let c = KindCertificate::from_text(&std::fs::read_to_string(&path).unwrap()).unwrap();
            assert_eq!(c.digits, values.last().unwrap().to_string().len() as u64, "{name}");
            assert_eq!(kind.digits(&f), c.digits, "{name}");
            // A composite last member is refused whatever its tag: K = 3, m = 4 gives 47 and 95 = 5·19 for sophie.
            if name == "sophie" {
                let g = Form { k: Integer::from(3u32), m: 4 };
                let x0 = llr(&g).unwrap().x;
                assert!((3..40).all(|x| !verify_kind_certificate(&KindCertificate::new(name, kind.members(), &g, &[x0, x], 0.0))));
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The twin kind's numbers are the hunt's own: the same expected tests and range as before kinds.
    #[test]
    fn twin_kind_keeps_the_formulas() {
        for (ln_n, b) in [(690.0, 1u64 << 20), (11_500.0, 1 << 33)] {
            let t = twin();
            assert_eq!(t.tests_per_find(ln_n, b).to_bits(), crate::search::expected_tests_per_twin(ln_n, b).to_bits());
            assert_eq!(t.range_len(ln_n), crate::search::default_range_len(ln_n));
            // A single kind's expected tests are the square root of the twin's (no form constant in either).
            let s = by_name("riesel").unwrap().tests_per_find(ln_n, b);
            assert!((s * s / t.tests_per_find(ln_n, b) - 1.0).abs() < 1e-12);
        }
        assert_eq!(single_range_len(2302.6), 23_026);
    }

    #[test]
    fn member_labels_and_values() {
        let f = Form { k: Integer::from(3u32), m: 4 };
        assert_eq!(Member::minus(0).value(&f), 47);
        assert_eq!(Member::plus(0).value(&f), 49);
        assert_eq!(Member::minus(1).value(&f), 95);
        assert_eq!(Member::plus(2).label(), "K*2^(m+2)+1");
        assert_eq!(Member::minus(0).label(), "K*2^m-1");
        assert_eq!(Member::plus(1).text(&f), "3*2^5+1");
        assert_eq!(twin().find_text(&f), "3*2^4 -/+ 1");
        assert_eq!(by_name("proth").unwrap().find_text(&f), "3*2^4+1");
    }

    /// A `kt-cert-2` certificate round-trips through its text and verifies; a changed K, tag, digit count, kind or
    /// member fails the re-check.
    #[test]
    fn kind_certificate_round_trip_and_tamper() {
        // 3·2^2 − 1 = 11 and 3·2^2 + 1 = 13: a Riesel prime and a Proth prime.
        let f = Form { k: Integer::from(3u32), m: 2 };
        let (x, a) = (llr(&f).unwrap().x, proth(&f).unwrap().base);
        for (name, tag) in [("riesel", x), ("proth", a)] {
            let kind = by_name(name).unwrap();
            let c = KindCertificate::new(name, kind.members(), &f, &[tag], 0.5);
            let back = KindCertificate::from_text(&c.to_text()).unwrap();
            assert_eq!(back, c);
            assert!(verify_kind_certificate(&back), "{name}");
            let mut bad = c.clone();
            bad.k = Integer::from(5u32);
            assert!(!verify_kind_certificate(&bad), "{name}: other K");
            let mut bad = c.clone();
            // Another x or a that meets the conditions proves the same prime; 2 meets neither test's conditions.
            bad.members[0].1 = 2;
            assert!(!verify_kind_certificate(&bad), "{name}: other tag");
            let mut bad = c.clone();
            bad.digits += 1;
            assert!(!verify_kind_certificate(&bad), "{name}: digits");
            let mut bad = c.clone();
            bad.kind = if name == "proth" { "riesel".into() } else { "proth".into() };
            assert!(!verify_kind_certificate(&bad), "{name}: other kind");
            let mut bad = c.clone();
            bad.kind = "nothing".into();
            assert!(!verify_kind_certificate(&bad), "{name}: unknown kind");
        }
        // 7·2^4 − 1 = 111 = 3·37 is no Riesel prime, whatever x is given.
        let g = Form { k: Integer::from(7u32), m: 4 };
        let kind = by_name("riesel").unwrap();
        assert!((3..40).all(|x| !verify_kind_certificate(&KindCertificate::new("riesel", kind.members(), &g, &[x], 0.0))));
        // The text: a member at m + 1 parses; damaged lines are refused.
        assert_eq!(parse_member("K*2^(m+1)+1 prime by Proth, a = 3"), Ok((Member::plus(1), 3)));
        for bad in [
            "K*2^m-1 prime by Proth, a = 3",
            "K*2^(m+0)-1 prime by LLR (Rodseth), x = 3",
            "K*2^m*1 prime by LLR (Rodseth), x = 3",
            "K*2^m-1 prime by LLR (Rodseth), x = -3",
        ] {
            assert!(parse_member(bad).is_err(), "{bad}");
        }
        let text = KindCertificate::new("riesel", kind.members(), &f, &[x], 0.0).to_text();
        assert!(KindCertificate::from_text(&text.replace("kt-cert-2", "kt-cert-1")).is_err());
        assert!(KindCertificate::from_text(&text.replace("member = ", "members = ")).is_err());
        assert!(KindCertificate::from_text(&format!("{text}kind = proth\n")).is_err());
    }
}
