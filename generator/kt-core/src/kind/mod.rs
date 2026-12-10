//! Kinds of search: what a hunt looks for, behind one interface, so that the command line and a later window
//! front end offer every kind as one choice and the hunt's driver ([`crate::search`]) does not depend on it.
//!
//! **Words.** A *candidate* is an odd K (record mode) or a c (family mode) with its normalised form K·2^m; a *member*
//! is one number K·2^(m+j) ± 1 built from it; a *find* is a candidate whose members are all prime, every one proved.
//! The twin kind has two members (K·2^m − 1, K·2^m + 1), the single kinds `riesel` and `proth` one each; pair and
//! triple kinds add members at m + 1 (j = 1).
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
//! through the hunt and the command line. With the trait a new kind is one file (a unit struct and its `impl Kind`)
//! plus its line in [`KINDS`]; what kinds share (member tests, proofs, the general certificate) is written once,
//! here and in the hunt, in terms of members. The first member of every kind has j = 0 (checked in the tests), so
//! the devices are given the candidates' forms as they are.

mod proth;
mod riesel;
mod twin;

use crate::family::{Form, Result};
use crate::proof::verify_member;
use rug::Integer;
use std::fmt::Debug;
use std::path::Path;

pub use proth::Proth;
pub use riesel::Riesel;
pub use twin::Twin;

/// Every kind, in the order `kt kinds` lists them. A new kind is added here (and as its own file).
pub static KINDS: &[&dyn Kind] = &[&Twin, &Proth, &Riesel];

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
    /// The name on the command line and in records: lower-case letters, stable for ever.
    fn name(&self) -> &'static str;
    /// One line for `kt kinds`, the help text and the front end.
    fn description(&self) -> &'static str;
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

/// "single", "double", "triple" for a kind of 1, 2, 3 members.
pub fn size_word(members: usize) -> String {
    match members {
        1 => "single".into(),
        2 => "double".into(),
        3 => "triple".into(),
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

    /// The registry lists twin, proth and riesel, by name, with their members; names are unique and the first
    /// member of every kind has shift 0 (the devices are given the candidates' forms as they are).
    #[test]
    fn registry_lists_the_kinds() {
        let names: Vec<&str> = KINDS.iter().map(|k| k.name()).collect();
        assert_eq!(names, ["twin", "proth", "riesel"]);
        assert_eq!(twin().name(), "twin");
        assert_eq!(by_name("proth").unwrap().members(), [Member::plus(0)]);
        assert_eq!(by_name("riesel").unwrap().members(), [Member::minus(0)]);
        assert_eq!(by_name("twin").unwrap().members(), [Member::minus(0), Member::plus(0)]);
        assert!(by_name("cousin").unwrap_err().contains("twin, proth, riesel"));
        for k in KINDS {
            assert_eq!(k.members()[0].shift, 0, "{}", k.name());
            assert!(!k.description().is_empty());
            assert!(k.name().bytes().all(|b| b.is_ascii_lowercase()));
        }
        assert_eq!(twin().record_kind(), None);
        assert_eq!(by_name("riesel").unwrap().record_kind(), Some("riesel"));
        assert!(twin().plain_order() && twin().family());
        assert_eq!(size_word(1), "single");
        assert_eq!(size_word(2), "double");
        assert_eq!(size_word(3), "triple");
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
