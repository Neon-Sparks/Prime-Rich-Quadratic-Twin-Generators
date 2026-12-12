//! The hunt of the spiral family ([`crate::kind::spiral`]: `gspiral`, `gspiral-mirror`, `gmult`, `espiral`): a row of
//! candidates z = a + b·i (or a + b·ω) at fixed L, b (and j), sieved by the factor laws, each survivor put to a
//! probable-prime test, and each probable prime to the elliptic-curve proof ([`crate::kind::cm_proof`]); every find
//! written as a `kt-cm-cert-1` certificate and re-checked, in the same resumable record (`<results>/<tag>.json`,
//! format `kt-hunt-2`) as the other hunts. It runs inside [`crate::search::hunt_with`] when
//! [`crate::search::HuntConfig::spiral`] is set.
//!
//! **The candidates.** One row: L, b >= 1 (and j for `gmult`) fixed, a = lo, lo + s, lo + 2s, … with s = 2 for
//! `gspiral` and its mirror (a ≡ b mod 2) and s = 1 otherwise, a >= 0 (`espiral`: a >= ⌈b/2⌉, where Norm(z) =
//! a² − ab + b² grows with a). Parameters outside the kind (z a unit, say) are no candidates.
//!
//! **Size rule and windows.** With `--digits D`: L = [`SpiralKind::default_l`] unless given; b, unless given, is the
//! least b >= 1 whose first a gives at least D digits (an error if it gives more: then give L or b); the *band* is
//! the a of the row whose N has exactly D digits, found by bisection on the digit count, which grows with a here up
//! to the ±1 of the form (so the band's ends may be off by a candidate or two; every find's digits are its own). The
//! window: ⌈10·ln N⌉ candidates (about twenty primes among odd numbers of that size if they were as likely prime as
//! random odd numbers; a rule of thumb, not an estimate), at most the band and 10^9, placed in the band by the seed;
//! the next windows are runs of as many a above the first, then below it. With `--a-lo` and `--a-hi` (L and b
//! given) the window is that range and the band every a >= the first a, below 2^31.
//!
//! **Sieve.** One bit per candidate. Every prime q below min(2^11, the depth) clears its classes of a, found by
//! computing N mod q for every a mod q (q = 2 and 3 included: they divide some Eisenstein numbers). Above 2^11 only
//! the split primes the factor law allows: q ≡ 1 mod 4L (`gspiral`, mirror), q ≡ 1 mod 6L (`espiral`), q ≡ 1 mod 4
//! (`gmult`), with the classes of [`SpiralKind::a_classes`] (inert primes divide N only squared and are left to the
//! test). A candidate whose N equals q is never cleared. Where the law is one progression (all but `gmult`) only its
//! primes are generated ([`crate::primes::Progression`]), and the classes come by Montgomery arithmetic without a
//! list ([`SpiralKind::for_each_a_class`]). Bounds up to 2^62 are taken, in bounded memory
//! (see [`crate::primes`]); deeper ones are refused. **Depth rule** (0.8.0): `--depth auto` is the cost rule of
//! [`crate::costdepth`]; the survivors are modelled by Mertens's product above the factor law's modulus
//! ([`survivor_model`]). The fixed rule of 0.7.0 ([`auto_depth`]) stays for old records.
//!
//! **Tests and counts.** The survivors in a seeded order, in batches on the hunt's threads. Each:
//! [`crate::kind::cm_proof::prp_checked`] (Fermat base 3 under the Gerbicz–Li check, which guards every "composite"
//! verdict); a probable prime then goes to [`crate::kind::cm_proof::prove`]. Counts: `next_index` and `tests_plus`
//! the tests, `fermat_prp` the probable primes, `fermat_pseudoprimes` those the proof's arithmetic showed composite,
//! `gerbicz_checks` and `gerbicz_failures` the checks. A proof is written as `certs/<tag>_<a>_<b>_<L>.cert`, read back
//! and checked before the find is recorded (`twins`: `k` holds a, `m` holds L, `c` holds b). A probable prime the
//! method cannot prove (on the lines of the coverage rule) is **not a find**: it is recorded in `rejected` with the
//! reason "not proved by this method: …" and counted in the stop line. Results are applied in test order, so the
//! record does not depend on the threads or the batch. A resume must give the same settings.

use crate::device::{card_error_notes, decided_on_device, FailureRule, GeneralDevice, CARD_ERRORS};
use crate::family::Result;
use crate::kind::cm_proof::{prove, prove_find, prp_checked, CmOutcome};
use crate::proof::ArithStats;
use crate::kind::sparse_proof::CheckStats;
use crate::kind::spiral::{SpiralForm, SpiralKind, SpiralParams, COORD_LIMIT};
use crate::search::{
    auto_batch, emit_in, permute, progress_fields, read_record, remove_if_there, say_in, settings_diff,
    sieve_fields, window_seed, window_sieve_file, write_atomic, write_record, DepthRule, HuntConfig, HuntRecord, Rejected,
    Session, Settings, SplitMix64, StageRec, Target, Twin, WindowRec, RANGE_CAP, SEED_OFFSET,
};
use crate::sieve::{count_ones, for_each_prime, full_bits, set_indices, StageStats};
use rayon::prelude::*;
use rug::Integer;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;

/// Below this every prime is applied by computing N mod q for every class of a.
pub const BRUTE_BELOW: u64 = 1 << 11;
/// The largest a of a row (a < 2^31).
const A_LIMIT: u64 = COORD_LIMIT as u64;

/// What a hunt of the spiral family is asked for, besides the digits and the seed of its target.
#[derive(Clone, Copy, Debug)]
pub struct SpiralSpec {
    pub kind: &'static SpiralKind,
    /// L (default: the size rule's).
    pub l: Option<u32>,
    /// b (default: the size rule's).
    pub b: Option<i64>,
    /// j of `gmult` (default 1); None for the other kinds.
    pub j: Option<u32>,
    /// The window [lo, hi) of a, both or neither.
    pub lo: Option<u64>,
    pub hi: Option<u64>,
}

/// A sized hunt of the spiral family.
#[derive(Clone, Debug)]
pub struct SpiralPlan {
    pub kind: &'static SpiralKind,
    pub l: u32,
    pub b: i64,
    pub j: u32,
    pub digits: u64,
    pub seed: u64,
    /// The window [lo, hi) of a and its candidates (every `kind.step()`-th a from lo).
    pub lo: u64,
    pub hi: u64,
    pub candidates: u64,
    /// The a the windows go through, [band.0, band.1).
    pub band: (u64, u64),
    pub explicit: bool,
    /// Digits at the first and the last candidate.
    pub digit_range: (u64, u64),
    /// ln N at the middle of the window.
    pub ln_n: f64,
}

/// The first a of the row of b: a >= 0 with a ≡ b (mod 2) for the spiral and its mirror, a >= ⌈b/2⌉ for `espiral`.
pub fn first_a(kind: &SpiralKind, b: i64) -> u64 {
    match kind.form() {
        SpiralForm::Spiral | SpiralForm::Mirror => b.rem_euclid(2) as u64,
        SpiralForm::Mult => 0,
        SpiralForm::Eisenstein => b.unsigned_abs().div_ceil(2),
    }
}

impl SpiralPlan {
    /// The parameters of the candidate a of the window's row.
    pub fn params(&self, a: u64) -> SpiralParams {
        SpiralParams { l: self.l, a: a as i64, b: self.b, j: self.j }
    }

    /// The i-th candidate's a.
    pub fn a_of(&self, i: u64) -> u64 {
        self.lo + i * self.kind.step()
    }

    /// Digits of N at a (any a of the row; parameters outside the kind give 0).
    fn digits_at(&self, a: u64) -> u64 {
        let p = self.params(a);
        if self.kind.check(&p).is_err() {
            return 0;
        }
        self.kind.digits(&p)
    }

    /// The settings a resume must match.
    pub fn settings(&self, depth: &DepthRule) -> Settings {
        Settings {
            mode: "record".into(),
            k: Some(self.b.to_string()),
            k_bits: None,
            digits: self.digits,
            m: None,
            e: self.kind.has_j().then_some(self.j),
            range_lo: self.lo,
            range_hi: self.hi,
            seed: self.seed,
            depth: depth.text(),
            reduce: "generic".into(),
            reduce_resolved: "generic".into(),
            exact_digits: false,
            chain: "gmp".into(),
            kind: Some(self.kind.name().into()),
            n: Some(self.l),
        }
    }

    /// The hunt's first line.
    pub fn describe(&self) -> String {
        let j = if self.kind.has_j() { format!(", j = {}", self.j) } else { String::new() };
        format!(
            "kind {}: {} at L = {}, b = {}{j}; a in [{}, {}) ({} a{}), numbers of {}-{} digits",
            self.kind.name(),
            self.kind.label(),
            self.l,
            self.b,
            self.lo,
            self.hi,
            self.candidates,
            if self.kind.step() == 2 { ", every other a" } else { "" },
            self.digit_range.0,
            self.digit_range.1
        )
    }

    /// Window `w` (0: the plan itself): runs of as many candidates above the first window, then below it, inside
    /// the band; None when the band is used up.
    pub fn window(&self, w: u64) -> Option<SpiralPlan> {
        if w == 0 {
            return Some(self.clone());
        }
        let s = self.kind.step();
        let (bottom, top) = self.band;
        let span = s * self.candidates;
        let above = top.saturating_sub(self.hi).div_ceil(span);
        let (a, b) = if w <= above {
            let a = self.hi + span * (w - 1);
            (a, (a + span).min(top))
        } else {
            match self.lo.checked_sub(span * (w - above - 1)) {
                Some(b) if b > bottom => (b.saturating_sub(span).max(bottom), b),
                _ => return None,
            }
        };
        let mut p = self.clone();
        p.lo = a;
        p.hi = b;
        p.candidates = (b - a).div_ceil(s);
        p.digit_range = (self.digits_at(a), self.digits_at(p.a_of(p.candidates - 1)));
        Some(p)
    }
}

/// Size the hunt; see the module notes.
pub fn plan_spiral(t: &Target, spec: &SpiralSpec) -> Result<SpiralPlan> {
    let kind = spec.kind;
    let name = kind.name();
    let s = kind.step();
    let j = match (kind.has_j(), spec.j) {
        (true, j) => j.unwrap_or(1),
        (false, None) => 0,
        (false, Some(_)) => return Err(format!("kind {name} has no multiplier j (only gmult has)")),
    };
    if kind.has_j() && !(1..=crate::kind::spiral::J_MAX).contains(&j) {
        return Err(format!("kind {name}: j must be 1 to {}, got {j}", crate::kind::spiral::J_MAX));
    }
    let mut plan = SpiralPlan {
        kind,
        l: 1,
        b: 1,
        j,
        digits: t.digits,
        seed: t.seed,
        lo: 0,
        hi: 0,
        candidates: 0,
        band: (0, 0),
        explicit: false,
        digit_range: (0, 0),
        ln_n: 0.0,
    };
    let row_top = |plan: &SpiralPlan, from: u64| -> u64 {
        // The first a = from + s·i (below 2^31) with more digits than plan.digits, by bisection on i.
        let last = (A_LIMIT - 1 - from) / s;
        let (mut lo, mut hi) = (0u64, last + 1);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if plan.digits_at(from + s * mid) <= plan.digits {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        from + s * lo
    };
    match (spec.lo, spec.hi) {
        (Some(lo), Some(hi)) => {
            let l = spec.l.ok_or_else(|| format!("kind {name}: --a-lo and --a-hi need --l and --b"))?;
            let b = spec.b.ok_or_else(|| format!("kind {name}: --a-lo and --a-hi need --l and --b"))?;
            if b < 1 {
                return Err(format!("kind {name}: b must be at least 1 (the other rows are the same numbers turned), got {b}"));
            }
            plan.l = l;
            plan.b = b;
            let start = first_a(kind, b);
            let mut lo = lo.max(start);
            if s == 2 && lo % 2 != start % 2 {
                lo += 1;
            }
            if hi > A_LIMIT || lo >= hi {
                return Err(format!("kind {name}: the range of a must hold an a >= {start} (a and b of one parity for this kind) and end at most at 2^31"));
            }
            kind.check(&plan.params(lo)).or_else(|e| kind.check(&plan.params(lo + s)).map_err(|_| e))?;
            plan.lo = lo;
            plan.hi = hi;
            plan.band = (start, A_LIMIT);
            plan.explicit = true;
            // The record's digits stay 0: the hunt is sized by its range (its finds carry their own digits).
        }
        (None, None) => {
            if t.digits == 0 {
                return Err(format!("kind {name}: give --digits, or --l, --b, --a-lo and --a-hi"));
            }
            let l = spec.l.unwrap_or_else(|| kind.default_l(t.digits));
            if !kind.l_ok(l) {
                kind.check(&SpiralParams { l, a: 3, b: 5, j })?;
            }
            plan.l = l;
            let b = match spec.b {
                Some(b) => b,
                None => {
                    // The least b whose first a has at least D digits: digits grow with b along a = first_a(b).
                    let at = |plan: &mut SpiralPlan, b: i64| {
                        plan.b = b;
                        let a = first_a(kind, b);
                        plan.digits_at(a).max(plan.digits_at(a + s))
                    };
                    let (mut lo, mut hi) = (1i64, COORD_LIMIT - 1);
                    if at(&mut plan, hi) < t.digits {
                        return Err(format!("kind {name}: no b below 2^31 gives {} digits at L = {l}; give a larger --l", t.digits));
                    }
                    while lo < hi {
                        let mid = lo + (hi - lo) / 2;
                        if at(&mut plan, mid) >= t.digits {
                            hi = mid;
                        } else {
                            lo = mid + 1;
                        }
                    }
                    lo
                }
            };
            if b < 1 {
                return Err(format!("kind {name}: b must be at least 1, got {b}"));
            }
            plan.b = b;
            let start = first_a(kind, b);
            // The first a of the row that is a candidate with D digits.
            let mut a0 = start;
            while a0 < start + 8 * s && plan.digits_at(a0) != t.digits {
                a0 += s;
            }
            if plan.digits_at(a0) != t.digits {
                return Err(format!(
                    "kind {name}: the row b = {b} at L = {l} does not start at {} digits (it has {}); give another --l or --b",
                    t.digits,
                    plan.digits_at(start)
                ));
            }
            let top = row_top(&plan, a0);
            let total = (top - a0).div_ceil(s);
            let ln = kind.ln_value(&plan.params(a0));
            let want = (10.0 * ln).ceil();
            let count = if want >= RANGE_CAP as f64 { RANGE_CAP } else { (want as u64).max(1) }.min(total);
            let offset = SplitMix64(t.seed ^ SEED_OFFSET).below(total - count + 1);
            plan.lo = a0 + s * offset;
            plan.hi = plan.lo + s * count;
            plan.band = (a0, top);
        }
        _ => return Err("give both ends of the range of a, or neither".into()),
    }
    plan.candidates = (plan.hi - plan.lo).div_ceil(s);
    let last = plan.a_of(plan.candidates - 1);
    plan.digit_range = (plan.digits_at(plan.lo), plan.digits_at(last));
    plan.ln_n = kind.ln_value(&plan.params(plan.a_of(plan.candidates / 2)));
    Ok(plan)
}

/// The fixed rule of `--depth auto` before 0.8.0: the base family's, 2^20·(D/100)² within [2^20, 2^62].
pub fn auto_depth(digits: u64) -> u64 {
    crate::basehunt::auto_depth(digits)
}

/// The cost rule's model of the survivors after a sieve to `b` (in proportion to them, [`crate::costdepth`]): the
/// family has no density of its own, so 1 / ∏_(q<B') (1 − 1/q)^(−1) with B' = max(B, the law's modulus + 1), since no
/// prime below the modulus divides N (`gmult` has no law). An estimate: it takes every admitted prime as removing
/// 1/q on average.
pub fn survivor_model(kind: &SpiralKind, l: u32, b: u64) -> f64 {
    let floor = kind.law_modulus(l).map_or(0, |m| m + 1);
    1.0 / crate::kind::sparse::inverse_product(b.max(floor))
}

/// The fixed rule in words, as records written before 0.8.0 have it.
pub const AUTO_DEPTH_RULE: &str = "fixed rule of the spiral family: B = 2^20 x (D/100)^2 within [2^20, 2^62], D the \
digits of the window's first candidate; every window sieved to the first window's depth";

// ---------------------------------------------------------------------------------------------------------
// The sieve.

/// The sieve of a window: one bit per candidate, set while no prime below the depth is known to divide its number.
#[derive(Clone, Debug, PartialEq)]
pub struct SpiralSieve {
    kind: &'static str,
    l: u32,
    b: i64,
    j: u32,
    lo: u64,
    hi: u64,
    step: u64,
    bits: Vec<u64>,
    depth: u64,
}

const SIEVE_MAGIC: &str = "KTZSIEVE1";

/// FNV-1a over the words of a bitset, to find a damaged file.
fn checksum(bits: &[u64]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for w in bits {
        for byte in w.to_le_bytes() {
            h = (h ^ u64::from(byte)).wrapping_mul(0x100_0000_01b3);
        }
    }
    h
}

impl SpiralSieve {
    /// The window's sieve before any prime: every candidate set but the a outside the kind.
    pub fn new(plan: &SpiralPlan) -> SpiralSieve {
        let mut bits = full_bits(plan.candidates);
        for i in 0..plan.candidates {
            if plan.kind.check(&plan.params(plan.a_of(i))).is_err() {
                bits[(i / 64) as usize] &= !(1u64 << (i % 64));
            }
        }
        SpiralSieve {
            kind: plan.kind.name(),
            l: plan.l,
            b: plan.b,
            j: plan.j,
            lo: plan.lo,
            hi: plan.hi,
            step: plan.kind.step(),
            bits,
            depth: 2,
        }
    }

    fn candidates(&self) -> u64 {
        (self.hi - self.lo).div_ceil(self.step)
    }

    pub fn depth(&self) -> u64 {
        self.depth
    }

    pub fn bits(&self) -> &[u64] {
        &self.bits
    }

    /// The surviving a, increasing.
    pub fn survivors(&self) -> Vec<u64> {
        set_indices(&self.bits).map(|i| self.lo + i * self.step).collect()
    }

    /// Whether the sieve is that of this plan's window.
    pub fn fits(&self, plan: &SpiralPlan) -> bool {
        (self.kind, self.l, self.b, self.j, self.lo, self.hi, self.step)
            == (plan.kind.name(), plan.l, plan.b, plan.j, plan.lo, plan.hi, plan.kind.step())
    }

    /// Applies every prime depth <= q < `to` with `threads` workers (see the module notes), then depth = `to`.
    pub fn sieve_to(&mut self, kind: &SpiralKind, to: u64, threads: usize) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        if kind.name() != self.kind {
            return Err(format!("the sieve is of kind {}, not {}", self.kind, kind.name()));
        }
        let law = kind.law_modulus(self.l);
        crate::sieve::check_bound(to)?;
        let n_cand = self.candidates();
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        let (lo, step, l, b, j, from) = (self.lo, self.step, self.l, self.b, self.j, self.depth);
        let params = |i: u64| SpiralParams { l, a: (lo + i * step) as i64, b, j };
        // N >= (|z|^L − 1)² grows with a: a candidate may equal a sieving prime only if the first one is small.
        let any_small = kind.value(&params(0)) < Integer::from(to) * 2u32 + 64u32;
        let clear_from = |q: u64, i0: u64| {
            let mut i = i0;
            while i < n_cand {
                if !(any_small && kind.value(&params(i)) == q) {
                    atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                }
                i += q;
            }
        };
        let bq = b.rem_euclid(1 << 62) as u64;
        // Below 2^11 every prime, every class by brute force (as before).
        let brute_to = to.min(BRUTE_BELOW);
        if from < brute_to {
            for_each_prime(from.max(2), brute_to, threads, |q| {
                let inv_step = if step == 1 { 1 } else { crate::modp::inv(step % q, q).unwrap_or(0) };
                for cls in 0..q {
                    if kind.value_mod(q, cls, bq % q, l, j) != 0 {
                        continue;
                    }
                    if step != 1 && q == 2 {
                        // a ≡ b mod 2 is fixed along the row: q = 2 divides every N of the row or none (those N are odd).
                        if (lo % 2) == cls {
                            for i in 0..n_cand {
                                if !(any_small && kind.value(&params(i)) == q) {
                                    atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                                }
                            }
                        }
                        continue;
                    }
                    clear_from(q, crate::modp::mulmod((cls + q - lo % q) % q, inv_step, q));
                }
            })?;
        }
        // From 2^11 the split primes of the law: one progression q ≡ 1 (mod 4L or 6L), or for the multiplier every
        // q ≡ 1 (mod 4); each class of a by Montgomery arithmetic, its index i ≡ (cls − lo)·step⁻¹ (step 1 or 2).
        let split = |q: u64| {
            let lq = lo % q;
            kind.for_each_a_class(q, bq % q, l, j, |cls| {
                let x = if cls >= lq { cls - lq } else { cls + q - lq };
                clear_from(q, if step == 1 || x % 2 == 0 { x / step } else { (x + q) / 2 });
            });
        };
        let law_from = from.max(BRUTE_BELOW);
        if law_from < to {
            match law {
                Some(m) => crate::sieve::for_each_prime_1_mod(m, law_from, to, threads, split)?,
                None => for_each_prime(law_from, to, threads, |q| {
                    if kind.splits(q) {
                        split(q);
                    }
                })?,
            }
        }
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        self.depth = to;
        Ok(StageStats { from_p: from, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// The sieve as it was before the progression generator and the Montgomery classes (every prime generated and
    /// filtered, u128 arithmetic, classes listed and sorted, at most 2^40): the reference of the equality tests.
    #[cfg(test)]
    fn sieve_to_reference(&mut self, kind: &SpiralKind, to: u64, threads: usize) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        if to > 1 << 40 {
            return Err(format!("sieve bound {to} above 2^40"));
        }
        let n_cand = self.candidates();
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        let (lo, step, l, b, j, from) = (self.lo, self.step, self.l, self.b, self.j, self.depth);
        let params = |i: u64| SpiralParams { l, a: (lo + i * step) as i64, b, j };
        // N >= (|z|^L − 1)² grows with a: a candidate may equal a sieving prime only if the first one is small.
        let any_small = kind.value(&params(0)) < Integer::from(to) * 2u32 + 64u32;
        let modulus = kind.law_modulus(l).unwrap_or(4);
        let clear_class = |q: u64, cls: u64| {
            // a = lo + i·step ≡ cls (mod q): i ≡ (cls − lo)·step⁻¹.
            let inv_step = if step == 1 { 1 } else { crate::modp::inv(step % q, q).unwrap_or(0) };
            if step != 1 && q == 2 {
                // a ≡ b mod 2 is fixed along the row: q = 2 divides every N of the row or none (those N are odd).
                if (lo % 2) == cls {
                    for i in 0..n_cand {
                        if !(any_small && kind.value(&params(i)) == q) {
                            atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                        }
                    }
                }
                return;
            }
            let i0 = crate::modp::mulmod((cls + q - lo % q) % q, inv_step, q);
            let mut i = i0;
            while i < n_cand {
                if !(any_small && kind.value(&params(i)) == q) {
                    atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                }
                i += q;
            }
        };
        let bq = b.rem_euclid(1 << 62) as u64;
        for_each_prime(from.max(2), to, threads, |q| {
            if q < BRUTE_BELOW {
                for cls in 0..q {
                    if kind.value_mod(q, cls, bq % q, l, j) == 0 {
                        clear_class(q, cls);
                    }
                }
            } else if (q - 1).is_multiple_of(modulus) && kind.splits(q) {
                for cls in kind.a_classes(q, bq % q, l, j) {
                    clear_class(q, cls);
                }
            }
        })?;
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        self.depth = to;
        Ok(StageStats { from_p: from, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// Writes the sieve atomically: a header line with its facts and a checksum, then the words.
    pub fn save(&self, path: &Path) -> Result<()> {
        let head = serde_json::json!({
            "kind": self.kind, "l": self.l, "b": self.b, "j": self.j, "lo": self.lo, "hi": self.hi, "step": self.step,
            "depth": self.depth, "words": self.bits.len(), "checksum": checksum(&self.bits),
        });
        let mut data = format!("{SIEVE_MAGIC}\n{head}\n").into_bytes();
        for w in &self.bits {
            data.extend_from_slice(&w.to_le_bytes());
        }
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        }
        write_atomic(path, &data)
    }

    /// Reads a sieve written by [`SpiralSieve::save`]; refuses a damaged file.
    pub fn load(path: &Path) -> Result<SpiralSieve> {
        let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let bad = |why: &str| format!("sieve file {}: {why}", path.display());
        let magic_end = data.iter().position(|&c| c == b'\n').ok_or_else(|| bad("no header"))?;
        if &data[..magic_end] != SIEVE_MAGIC.as_bytes() {
            return Err(bad("not a sieve of the spiral family"));
        }
        let rest = &data[magic_end + 1..];
        let head_end = rest.iter().position(|&c| c == b'\n').ok_or_else(|| bad("no header"))?;
        let head: serde_json::Value = serde_json::from_slice(&rest[..head_end]).map_err(|e| bad(&e.to_string()))?;
        let body = &rest[head_end + 1..];
        let num = |k: &str| head[k].as_u64().ok_or_else(|| bad(&format!("no {k}")));
        let words = num("words")? as usize;
        if body.len() != words * 8 {
            return Err(bad("its length does not match its header"));
        }
        let bits: Vec<u64> = body.as_chunks::<8>().0.iter().map(|c| u64::from_le_bytes(*c)).collect();
        if checksum(&bits) != num("checksum")? {
            return Err(bad("its checksum does not match"));
        }
        let name = head["kind"].as_str().ok_or_else(|| bad("no kind"))?;
        let kind = crate::kind::spiral::spiral_by_name(name).ok_or_else(|| bad("unknown kind"))?;
        let s = SpiralSieve {
            kind: kind.name(),
            l: u32::try_from(num("l")?).map_err(|_| bad("bad l"))?,
            b: head["b"].as_i64().ok_or_else(|| bad("no b"))?,
            j: u32::try_from(num("j")?).map_err(|_| bad("bad j"))?,
            lo: num("lo")?,
            hi: num("hi")?,
            step: num("step")?,
            bits,
            depth: num("depth")?,
        };
        if s.step == 0 || s.lo >= s.hi || s.bits.len() as u64 != s.candidates().div_ceil(64) {
            return Err(bad("its range does not match its words"));
        }
        Ok(s)
    }
}

// ---------------------------------------------------------------------------------------------------------
// Tests of one candidate.

/// One candidate tested: whether it is a probable prime, the proof's outcome then, the checks' counts and the times.
#[derive(Clone, Debug, Default)]
pub struct SpiralOutcome {
    pub prp: bool,
    pub proof: Option<CmOutcome>,
    pub stats: CheckStats,
    pub prp_seconds: f64,
    pub seconds: f64,
}

/// Tests one candidate: the probable-prime test, then for a probable prime the proof.
pub fn test_candidate(kind: &SpiralKind, p: &SpiralParams) -> Result<SpiralOutcome> {
    let t0 = Instant::now();
    let n = kind.value(p);
    let (prp, stats) = prp_checked(&n, None)?;
    let prp_seconds = t0.elapsed().as_secs_f64();
    let proof = if prp { Some(prove(kind, p, 0.0)?) } else { None };
    Ok(SpiralOutcome { prp, proof, stats, prp_seconds, seconds: t0.elapsed().as_secs_f64() })
}

/// Candidates tested with the probable-prime tests on a general device ([`test_on_device`]): per candidate its
/// outcome, the device's counts, and the tests the device made and decided for it and those it handed to the
/// processor (refused, flagged, a failed check, or a device error), added to the session's counts when the candidate
/// is applied; over the batch, the errors of the device's calls.
pub struct DeviceTested {
    pub outs: Vec<Result<SpiralOutcome>>,
    pub arith: Vec<ArithStats>,
    pub made: Vec<u64>,
    pub handed: Vec<u64>,
    pub errors: Vec<String>,
}

/// The tests of `ps` with Fermat's test to base 3 on the device: a number the device does not take, or whose call
/// fails (an error, or fewer answers than numbers), is tested on the processor ([`test_candidate`]); once
/// `errors_left` calls have failed the device is not called again. A probable prime of the device is first confirmed
/// with GMP (one Fermat test, base 3): if GMP does not confirm it, its outcome is an error that says so (the card and
/// GMP disagree), never a find or a silent drop. A confirmed one is proved on the processor exactly as in
/// [`test_candidate`] (the elliptic-curve proof).
pub fn test_on_device(kind: &SpiralKind, ps: &[SpiralParams], dev: &dyn GeneralDevice, pool: &rayon::ThreadPool, errors_left: usize) -> DeviceTested {
    let ns: Vec<Integer> = ps.iter().map(|p| kind.value(p)).collect();
    let (mut made, mut handed) = (vec![0u64; ps.len()], vec![0u64; ps.len()]);
    let mut errors: Vec<String> = Vec::new();
    let mut arith = vec![ArithStats::default(); ps.len()];
    // Per candidate: the device's answer (probable prime, seconds), or None for the processor.
    let mut answer: Vec<Option<(bool, f64)>> = vec![None; ps.len()];
    let take: Vec<usize> = (0..ps.len())
        .filter(|&i| {
            let n = &ns[i];
            let ok = errors_left > 0 && *n >= 5u32 && n.is_odd() && dev.takes(u64::from(n.significant_bits()), 3);
            if !ok {
                handed[i] += 1;
            }
            ok
        })
        .collect();
    let per = dev.batch(take.iter().map(|&i| u64::from(ns[i].significant_bits())).max().unwrap_or(0)).max(1);
    for chunk in take.chunks(per) {
        if errors.len() >= errors_left {
            for &i in chunk {
                handed[i] += 1;
            }
            continue;
        }
        let batch: Vec<Integer> = chunk.iter().map(|&i| ns[i].clone()).collect();
        let t = Instant::now();
        match dev.fermat3(&batch) {
            Ok(v) if v.len() == chunk.len() => {
                let each = t.elapsed().as_secs_f64() / chunk.len() as f64;
                for (&i, (prp, st)) in chunk.iter().zip(v) {
                    if decided_on_device(&st) {
                        made[i] += 1;
                    } else {
                        handed[i] += 1;
                    }
                    arith[i] = st;
                    answer[i] = Some((prp, each));
                }
            }
            // A device error (or a short answer): kept for the hunt to say; these candidates are tested on the
            // processor.
            other => {
                errors.push(match other {
                    Err(e) => e,
                    Ok(v) => format!("the device gave {} answers for {} numbers", v.len(), chunk.len()),
                });
                for &i in chunk {
                    handed[i] += 1;
                }
            }
        }
    }
    let outs = pool.install(|| {
        (0..ps.len())
            .into_par_iter()
            .map(|i| {
                let Some((prp, prp_seconds)) = answer[i] else { return test_candidate(kind, &ps[i]) };
                let stats = CheckStats { checks: arith[i].gerbicz_checks, failures: arith[i].gerbicz_failures };
                if !prp {
                    return Ok(SpiralOutcome { prp, proof: None, stats, prp_seconds, seconds: prp_seconds });
                }
                let t0 = Instant::now();
                let n = &ns[i];
                if Integer::from(3).pow_mod(&Integer::from(n - 1u32), n).map_or(true, |r| r != 1u32) {
                    return Err(format!(
                        "the graphics card answered that {} is a probable prime, and GMP on the processor does not \
                         confirm it (Fermat's test to base 3 fails): the card and GMP disagree, so nothing is recorded \
                         for it; the hunt can go on with --device cpu",
                        kind.text(&ps[i])
                    ));
                }
                let proof = Some(prove(kind, &ps[i], 0.0)?);
                Ok(SpiralOutcome { prp, proof, stats, prp_seconds, seconds: prp_seconds + t0.elapsed().as_secs_f64() })
            })
            .collect()
    });
    DeviceTested { outs, arith, made, handed, errors }
}

/// Up to 3 numbers of the window the kind takes: its first (`largest` false: the ones a hunt times for its cost
/// rule), or its last, the largest (`largest` true: the size the card's trial is made at, which `--device auto`
/// compares the processor on, so that a wide window does not lean to the processor).
fn timed_values(plan: &SpiralPlan, largest: bool) -> Vec<Integer> {
    let order: Box<dyn Iterator<Item = u64>> = if largest { Box::new((0..plan.candidates).rev()) } else { Box::new(0..plan.candidates) };
    order
        .map(|i| plan.params(plan.a_of(i)))
        .filter(|p| plan.kind.check(p).is_ok())
        .map(|p| plan.kind.value(&p))
        .filter(|n| !largest || (*n >= 5 && n.is_odd()))
        .take(3)
        .collect()
}

/// The probable-prime test times on `ns`, one thread: whole tests (stopping after one longer than
/// [`crate::autodevice::TIMING_CAP_SECONDS`]) where one is predicted within
/// [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], else an estimate from part of a test ([`estimate_prp`]); [0.0]
/// where there is none.
fn time_on(ns: &[Integer]) -> crate::autodevice::TestTimes {
    let mut out = crate::autodevice::time_bounded(ns, &estimate_prp, &|n| {
        let _ = prp_checked(n, None);
    });
    if out.samples.is_empty() && out.estimate.is_none() {
        out.samples.push(0.0);
    }
    out
}

/// The time of one probable-prime test of n ([`prp_checked`]) estimated from part of it.
///
/// **Why the scaling holds.** The test is one step per bit of N − 1 (a square and a division by N, and for a 1 bit
/// a product by 3 and a division), under the Gerbicz–Li check, which adds about 2√bits steps (a product per block of
/// √bits steps, and √bits squarings of the check); the rest is a few operations. Every step is the same GMP
/// arithmetic on operands of N's size, whose cost does not depend on the values; so the time of some of the test's
/// own steps on N (with the bits of N − 1 from its top), scaled by the steps of the test, is the time of the test.
fn estimate_prp(n: &Integer) -> crate::autodevice::Estimate {
    let e = Integer::from(n - 1u32);
    let nb = e.significant_bits().max(1);
    let whole = f64::from(nb) + 2.0 * f64::from(nb).sqrt();
    let mut y = Integer::from(n >> 1u32) + 7u32;
    let mut i = 0u32;
    crate::autodevice::time_part(whole, "squarings", &mut || {
        y.square_mut();
        y %= n;
        if e.get_bit(nb - 1 - i % nb) {
            y *= 3u32;
            y %= n;
        }
        i += 1;
    })
}

/// Seconds per probable-prime test on the window's first candidates (one thread, up to 3, bounded as
/// [`time_tests_timed`]; the median taken by the caller; an estimate alone where one was made).
pub fn time_tests(plan: &SpiralPlan) -> Vec<f64> {
    time_tests_timed(plan).list()
}

/// The single-thread probable-prime test times on the window's first candidates, bounded as [`time_on`].
pub fn time_tests_timed(plan: &SpiralPlan) -> crate::autodevice::TestTimes {
    time_on(&timed_values(plan, false))
}

/// Seconds per probable-prime test on the window's largest candidates (one thread, up to 3, bounded as
/// [`time_tests_timed`]): the processor's single-thread time `--device auto` compares.
pub fn time_compared(plan: &SpiralPlan) -> Vec<f64> {
    time_compared_timed(plan).list()
}

/// [`time_compared`] with how the time was found (whole tests or an estimate from part of one).
pub fn time_compared_timed(plan: &SpiralPlan) -> crate::autodevice::TestTimes {
    time_on(&timed_values(plan, true))
}

/// The processor's probable-prime tests per second on `threads` threads loaded at once, on the window's largest
/// candidates (up to 3, round again): the rate `--device auto` compares. From whole tests where one is predicted within [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], else from parts
/// of tests on every thread at once ([`rate_on_threads_parts`]), bounded at any size.
pub fn rate_on_threads(plan: &SpiralPlan, threads: usize) -> f64 {
    let ns = timed_values(plan, true);
    if ns.is_empty() {
        return 0.0;
    }
    if estimate_prp(&ns[0]).seconds > crate::autodevice::whole_test_budget() {
        rate_on_threads_parts(plan, threads)
    } else {
        rate_on_threads_whole(plan, threads)
    }
}

/// Tests per second with one whole probable-prime test on each of `threads` threads at once, the wall time to the
/// last finish.
fn rate_on_threads_whole(plan: &SpiralPlan, threads: usize) -> f64 {
    let ns = timed_values(plan, true);
    if ns.is_empty() {
        return 0.0;
    }
    crate::autodevice::on_threads(threads, &|i| {
        let _ = prp_checked(&ns[i % ns.len()], None);
        1
    })
}

/// Tests per second on `threads` threads at once from a part of a probable-prime test on each
/// ([`crate::autodevice::parts_on_threads`] with [`estimate_prp`]'s steps).
fn rate_on_threads_parts(plan: &SpiralPlan, threads: usize) -> f64 {
    let ns = timed_values(plan, true);
    if ns.is_empty() {
        return 0.0;
    }
    crate::autodevice::parts_on_threads(threads, &|i| estimate_prp(&ns[i % ns.len()]).seconds)
}

/// A number of finds: "1 prime", "2 primes".
pub fn count_text(kind: &SpiralKind, n: u64) -> String {
    let (one, many) = kind.words();
    format!("{n} {}", if n == 1 { one } else { many })
}

/// The line that says plainly where the tests run, how the finds are proved and what a proof costs.
pub fn path_line(kind: &SpiralKind) -> String {
    format!(
        "kind {} runs on the processor with GMP, or with --device gpu its probable-prime tests on the graphics \
         card (a number the card refuses or fails on the processor, and each probable prime of the card confirmed \
         with GMP): a probable-prime test per candidate (Fermat, under the Gerbicz-Li check), then for each probable \
         prime {}, always on the processor. A proof costs about {} tests of the same size in short trials; not yet measured in a recorded test. A \
         probable prime on a line where c*z^L is a whole number times a unit (the axes and diagonals; six lines \
         on the triangular grid) cannot be proved by this method unless the power of the ramified prime is odd, \
         and is then reported 'not proved', not as a find. Every proved prime gets a certificate that is checked again",
        kind.name(),
        kind.proof_name(),
        PROOF_COST
    )
}

/// What a proof costs in probable-prime tests of the same size, as measured at 1,000 and 2,000 digits (34 to 51
/// tests, the built-in check of the certificate included; research/spiral_cm_proof.md, section 9).
pub const PROOF_COST: &str = "forty";

/// The certificate's file name of a find.
fn cert_name(tag: &str, p: &SpiralParams) -> String {
    format!("{tag}_{}_{}_{}.cert", p.a, p.b, p.l)
}

/// The probable primes of the record the method could not prove.
pub fn not_proved(rec: &HuntRecord) -> usize {
    rec.rejected.iter().filter(|r| r.reason.starts_with("not proved")).count()
}

/// Another kind of the program that proves the number `n`, found from the number itself: `gfermat` when
/// n = B^(2^k) + 1 with 2 <= B < 2^32 and 1 <= k <= 24, `cyclo-plus` when n = W² − W + 1 with W = B^(2^(k−1)),
/// 2 <= B < 2^32 and 2 <= k <= 24 (the least B is given). The kind, B and k; None when the number is of neither form.
pub fn other_kind(n: &Integer) -> Option<(&'static str, u64, u32)> {
    use rug::ops::Pow;
    // The least B with B^e = x, 2 <= B < 2^32, for e = 2^k (k from the largest down).
    let root = |x: &Integer, ks: std::ops::RangeInclusive<u32>, shift: u32| -> Option<(u64, u32)> {
        for k in ks.rev() {
            let e = 1u32 << (k - shift);
            // B < 2^32 needs x < 2^(32·e).
            if x.significant_bits() > 32 * e || *x < 4 {
                continue;
            }
            let r = Integer::from(x.root_ref(e));
            if r >= 2 && Integer::from((&r).pow(e)) == *x {
                return r.to_u64().map(|b| (b, k));
            }
        }
        None
    };
    let n_max = crate::kind::base::N_MAX;
    if n.is_odd() {
        let m = Integer::from(n - 1u32);
        if let Some((b, k)) = root(&m, 1..=n_max, 0) {
            return Some(("gfermat", b, k));
        }
    }
    // n = W² − W + 1: 4n − 3 = (2W − 1)².
    let d = Integer::from(n * 4u32) - 3u32;
    if d > 0 && d.is_perfect_square() {
        let w = (d.sqrt() + 1u32) >> 1u32;
        if let Some((b, k)) = root(&w, 2..=n_max, 1) {
            return Some(("cyclo-plus", b, k));
        }
    }
    None
}

/// Which kind of the program proves a number not proved here, in words for people: the command, or that none does.
pub fn other_kind_text(n: &Integer) -> String {
    match other_kind(n) {
        Some((kind, b, k)) => format!("kind {kind} proves it: kt prove --kind {kind} --b {b} --n {k}"),
        None => "no kind in this program proves it".into(),
    }
}

/// The progress line of a hunt of the spiral family.
fn progress_line(kind: &SpiralKind, rec: &HuntRecord, session_tests: u64, secs: f64) -> String {
    let rate = if secs > 0.0 { session_tests as f64 / secs } else { 0.0 };
    let window = match rec.window() {
        0 => String::new(),
        w => format!("window {w}, survivor {} of {}; ", rec.next_index - rec.window_start(), rec.window_survivors()),
    };
    let finds = count_text(kind, rec.twins.len() as u64);
    let np = match not_proved(rec) {
        0 => String::new(),
        n => format!(", {n} probable {} not proved by this method", if n == 1 { "prime" } else { "primes" }),
    };
    format!("[{}] {window}tests {}, {rate:.1} tests/s, {finds} proved{np}", rec.tag, rec.first_tests())
}

/// The hunt of the spiral family once [`crate::search::hunt_with`] holds the tag's lock; see the module notes.
pub(crate) fn hunt_spiral_locked(
    cfg: &HuntConfig,
    spec: &SpiralSpec,
    stop: &AtomicBool,
    by_control: &AtomicBool,
    card: Option<&dyn GeneralDevice>,
) -> Result<HuntRecord> {
    let t0 = Instant::now();
    let started_utc = crate::proof::utc_now();
    let say = |s: &str| say_in(cfg, s);
    let emit = |event: &str, fields: serde_json::Value| emit_in(cfg, event, fields);
    let plan = plan_spiral(&cfg.target, spec)?;
    let kind = plan.kind;
    let next_window = cfg.next_window.unwrap_or(!plan.explicit);
    let json_path = cfg.results.join(format!("{}.json", cfg.tag));
    let certs = cfg.results.join("certs");
    let settings = plan.settings(&cfg.depth);
    let (mut rec, sieve, prior_total) = if json_path.exists() {
        let rec = read_record(&json_path)?;
        if rec.kind_name() != kind.name() {
            return Err(format!(
                "tag {} is a hunt of kind {}, not {}; use another tag (the record is unchanged)",
                cfg.tag,
                rec.kind_name(),
                kind.name()
            ));
        }
        if rec.settings != settings {
            return Err(format!("tag {} exists with other settings ({}); use another tag", cfg.tag, settings_diff(&rec.settings, &settings)));
        }
        let wplan = match rec.windows.last() {
            None => plan.clone(),
            Some(w) => plan
                .window(w.window)
                .filter(|p| (p.lo, p.hi) == (w.range_lo, w.range_hi))
                .ok_or_else(|| format!("window {} of the record is not a window of this hunt", w.window))?,
        };
        let sieve = SpiralSieve::load(&cfg.results.join(rec.window_sieve_file()))?;
        if !sieve.fits(&wplan) || sieve.depth() != rec.window_depth() {
            return Err(format!("sieve file {} is for another window or depth", rec.window_sieve_file()));
        }
        let w = rec.window();
        if w > 0 {
            let before = rec.windows.len().checked_sub(2).map_or(&rec.sieve_file, |i| &rec.windows[i].sieve_file);
            remove_if_there(&cfg.results.join(before))?;
        }
        say(&format!(
            "[{}] resuming{} at survivor {} of {} ({} tests, {} so far)",
            cfg.tag,
            if w == 0 { String::new() } else { format!(" in window {w}") },
            rec.next_index - rec.window_start(),
            rec.window_survivors(),
            rec.first_tests(),
            count_text(kind, rec.twins.len() as u64)
        ));
        emit(
            "resumed",
            serde_json::json!({
                "next_index": rec.next_index,
                "tests_first": rec.first_tests(),
                "finds": rec.twins.len(),
                "window": w,
                "depth": rec.window_depth(),
                "survivors": rec.window_survivors(),
                "expected_tests_per_find": rec.expected_tests_per_twin,
            }),
        );
        say(&format!("[{}] {}", cfg.tag, path_line(kind)));
        let prior = rec.total_seconds;
        (rec, sieve, prior)
    } else {
        for d in [cfg.results.clone(), cfg.results.join("sieve"), certs.clone()] {
            std::fs::create_dir_all(&d).map_err(|e| format!("{}: {e}", d.display()))?;
        }
        say(&format!("[{}] {}", cfg.tag, plan.describe()));
        say(&format!("[{}] {}", cfg.tag, path_line(kind)));
        // Whole tests where one fits the budget, else an estimate from part of a test (said, and no samples kept).
        let timed = time_tests_timed(&plan);
        let (t_samples, t_test, t_estimated) = (timed.samples.clone(), timed.seconds(), timed.estimate.is_some());
        say(&format!("[{}] t_test = {t_test:.6} s ({}, GMP probable-prime test)", cfg.tag, timed.words()));
        // V of the cost rule (0.8.0): on a card its trial's wall seconds per test times the threads, else GMP's. The
        // tests per find of a target: the progress line's rule of thumb at the predicted survivors.
        let rate = card.and(cfg.device_report.as_ref()).map(|r| r.tests_per_second).filter(|r| *r > 0.0 && r.is_finite());
        let model_at = |b: u64| survivor_model(kind, plan.l, b);
        let base_model = model_at(3);
        let tpf = |b: u64| {
            let s = plan.candidates as f64 * model_at(b) / base_model;
            s / (plan.candidates as f64 * 2.0 / plan.ln_n.max(1.0)) * kind.step() as f64 / 2.0
        };
        let model = crate::costdepth::CostModel {
            value: rate.map_or(t_test, |r| crate::costdepth::card_value(r, cfg.threads)),
            threads: cfg.threads,
            want: crate::costdepth::Want { finds: cfg.twins, tests: cfg.max_tests, seconds: cfg.max_seconds },
            tests_per_find: &tpf,
        };
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        let ts = Instant::now();
        let mut sieve = SpiralSieve::new(&plan);
        let mut count = 0;
        let stages = crate::costdepth::sieve_by_rule(
            &cfg.depth,
            &model,
            &mut |to| {
                let st = sieve.sieve_to(kind, to, cfg.threads)?;
                Ok((st, count_ones(sieve.bits())))
            },
            &mut |s, d| {
                count += 1;
                say(&format!("[{}] {}", cfg.tag, s.line_of("a")));
                if let Some(d) = d {
                    say(&format!("[{}] {}", cfg.tag, d.line()));
                }
                emit("sieve", sieve_fields(s, count, &cfg.depth, 0));
            },
        )?;
        let sieve_file = window_sieve_file(&cfg.tag, 0);
        sieve.save(&cfg.results.join(&sieve_file))?;
        let survivors = count_ones(sieve.bits());
        // A rule of thumb for the progress line: survivors per prime if a candidate were prime as often as a random
        // odd number of its size kept by the sieve (not an estimate of this kind's density).
        let per_find = (survivors.max(1) as f64) / (plan.candidates as f64 * 2.0 / plan.ln_n.max(1.0)) * plan.kind.step() as f64 / 2.0;
        let rec = HuntRecord {
            format: "kt-hunt-2".into(),
            tag: cfg.tag.clone(),
            settings: settings.clone(),
            k_label: None,
            depth_rule: match cfg.depth {
                DepthRule::Auto => model.text(),
                DepthRule::Fixed(b) => format!("fixed: sieve straight to B = {b}"),
            },
            threads: cfg.threads,
            twins_target: cfg.twins,
            pair_digits: [plan.digit_range.0, plan.digit_range.1],
            candidates: plan.candidates,
            sieve_file,
            sieve_stages: stages,
            depth: sieve.depth(),
            sieve_seconds: ts.elapsed().as_secs_f64(),
            t_test,
            t_test_samples: t_samples,
            t_test_estimated: t_estimated,
            survivors,
            expected_tests_per_twin: per_find,
            next_index: 0,
            tests_minus: 0,
            tests_plus: 0,
            minus_primes: 0,
            twins: Vec::new(),
            rejected: Vec::new(),
            test_seconds: 0.0,
            total_seconds: t0.elapsed().as_secs_f64(),
            status: "running".into(),
            sessions: Vec::new(),
            fft_fallbacks: 0,
            max_fft_error: 0.0,
            spot_checks: 0,
            spot_disagreements: 0,
            plus_checks: 0,
            plus_disagreements: 0,
            gerbicz_checks: 0,
            gerbicz_failures: 0,
            fermat_prp: 0,
            fermat_pseudoprimes: 0,
            trial: None,
            // The device the hunt was made on, as for the base kinds: kept when a later session uses another.
            device: card.and(cfg.device_report.clone()),
            sieve_value: (cfg.depth == DepthRule::Auto).then_some(model.value),
            device_choice: cfg.device_choice.clone(),
            windows: Vec::new(),
        };
        say(&format!("[{}] depth {}: {survivors} survivors of {}", cfg.tag, rec.depth, plan.candidates));
        let mut done = serde_json::json!({
            "window": 0,
            "depth": rec.depth,
            "survivors": survivors,
            "candidates": plan.candidates,
            "expected_tests_per_find": rec.expected_tests_per_twin,
            "t_test": rec.t_test,
            "seconds": rec.sieve_seconds,
        });
        if t_estimated {
            done["t_test_estimated"] = serde_json::json!(true);
        }
        emit("sieve_done", done);
        write_record(&json_path, &rec)?;
        (rec, sieve, 0.0)
    };
    rec.threads = cfg.threads;
    rec.twins_target = cfg.twins;
    let mut survivors = sieve.survivors();
    drop(sieve);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(cfg.threads).build().map_err(|e| format!("thread pool: {e}"))?;
    let batch = cfg.batch.unwrap_or_else(|| {
        // On a card at least one of its batches at the window's largest size.
        let bits = (rec.pair_digits[1] as f64 * std::f64::consts::LOG2_10).ceil() as u64 + 1;
        auto_batch(cfg.threads, rec.t_test).max(card.map_or(0, |d| d.batch(bits)))
    });
    if let Some(p) = &cfg.progress {
        p.stage("testing");
    }
    let tl0 = Instant::now();
    let prior_test = rec.test_seconds;
    let tests0 = rec.first_tests();
    // The probable-prime tests of this session the card made and decided, and those it handed to the processor.
    let card_made = std::cell::Cell::new(0u64);
    let card_handed = std::cell::Cell::new(0u64);
    // The card's failed calls in this session (each said once); at CARD_ERRORS the rest of the session runs on the
    // processor. The failed checks of the card's tests stop the hunt by the rule of the K*2^m hunts.
    let mut card_errors = 0usize;
    let mut rule = FailureRule::new();
    let (mut last_ckpt, mut last_prog) = (Instant::now(), Instant::now());
    let mut printed_at = None;
    let save = |rec: &mut HuntRecord, status: &str| -> Result<()> {
        rec.status = status.to_string();
        rec.test_seconds = prior_test + tl0.elapsed().as_secs_f64();
        rec.total_seconds = prior_total + t0.elapsed().as_secs_f64();
        write_record(&json_path, rec)
    };
    let session = |rec: &HuntRecord, stop: String| Session {
        started_utc: started_utc.clone(),
        threads: cfg.threads,
        tests_minus: rec.first_tests() - tests0,
        batch,
        seconds: t0.elapsed().as_secs_f64(),
        stop,
        spot_check: 0,
        simd: if card.is_some() { "card".into() } else { String::new() },
        device: card.map_or_else(|| "cpu".into(), |d| d.general_name()),
        card_tests: card.map(|_| card_made.get()),
        card_to_processor: card.map(|_| card_handed.get()),
        device_choice: cfg.device_choice.clone(),
    };
    let fail = |rec: &mut HuntRecord, e: String| -> String {
        rec.sessions.push(session(rec, format!("error: {e}")));
        match save(rec, &format!("error: {e}")) {
            Ok(()) => e,
            Err(se) => format!("{e} (and the record could not be saved: {se})"),
        }
    };
    let finds_done = |rec: &HuntRecord| cfg.twins.is_some_and(|t| rec.twins.len() as u64 >= t);
    let time_up = || cfg.max_seconds.is_some_and(|s| t0.elapsed().as_secs_f64() >= s);
    let other_stop = |rec: &HuntRecord| -> Option<&'static str> {
        if cfg.max_tests.is_some_and(|mx| rec.first_tests() >= mx) {
            Some("test cap")
        } else if time_up() {
            Some("time cap")
        } else if stop.load(Ordering::SeqCst) {
            Some("interrupted")
        } else {
            None
        }
    };
    let reason = 'windows: loop {
        let mut order = std::mem::take(&mut survivors);
        if order.len() as u64 != rec.window_survivors() {
            return Err(format!("sieve file has {} survivors, the record {}", order.len(), rec.window_survivors()));
        }
        permute(&mut order, window_seed(rec.settings.seed, rec.window()));
        let base = rec.window_start() as usize;
        let end_pos = base + order.len();
        let reason = loop {
            if finds_done(&rec) {
                break "target of finds reached";
            }
            if rec.next_index >= end_pos as u64 {
                break "survivors exhausted";
            }
            if let Some(r) = other_stop(&rec) {
                break r;
            }
            let start = rec.next_index as usize;
            let mut end = (start + batch).min(end_pos);
            if let Some(mx) = cfg.max_tests {
                end = end.min(start + (mx - rec.first_tests()) as usize);
            }
            let tested = card.map(|dev| {
                let ps: Vec<SpiralParams> = order[start - base..end - base].iter().map(|&a| plan.params(a)).collect();
                test_on_device(kind, &ps, dev, &pool, CARD_ERRORS.saturating_sub(card_errors))
            });
            if let (Some(t), Some(dev)) = (&tested, card) {
                // Each failed call of the card said once, with its text; its numbers went to the processor.
                for (code, msg) in card_error_notes(&dev.general_name(), &t.errors, &mut card_errors) {
                    eprintln!("[{}] WARNING: {msg}", cfg.tag);
                    emit("warning", serde_json::json!({ "code": code, "message": msg }));
                }
            }
            let (outs, arith, made, handed): (Vec<Result<SpiralOutcome>>, Vec<ArithStats>, Vec<u64>, Vec<u64>) = match tested {
                Some(t) => (t.outs, t.arith, t.made, t.handed),
                None => (
                    pool.install(|| order[start - base..end - base].par_iter().map(|&a| test_candidate(kind, &plan.params(a))).collect()),
                    vec![ArithStats::default(); end - start],
                    vec![0; end - start],
                    vec![0; end - start],
                ),
            };
            for (j, out) in outs.into_iter().enumerate() {
                let idx = start + j;
                let a = order[idx - base];
                let p = plan.params(a);
                let out = match out {
                    Ok(o) => o,
                    Err(e) => return Err(fail(&mut rec, format!("a = {a} (position {idx}): {e}"))),
                };
                let before = (rec.next_index, rec.tests_plus, rec.fermat_prp, rec.fermat_pseudoprimes, rec.gerbicz_checks, rec.gerbicz_failures);
                let arith_before = (rec.fft_fallbacks, rec.max_fft_error);
                let card_before = (card_made.get(), card_handed.get());
                // The card's counts are those of the candidates applied, so that a candidate not applied (a target
                // reached in the batch, an error) is counted once, when a resume tests it.
                card_made.set(card_made.get() + made[j]);
                card_handed.set(card_handed.get() + handed[j]);
                rec.gerbicz_checks += out.stats.checks;
                rec.gerbicz_failures += out.stats.failures;
                rec.fft_fallbacks += arith[j].fft_fallbacks;
                rec.max_fft_error = rec.max_fft_error.max(arith[j].max_error);
                rec.tests_plus += 1;
                rec.next_index = idx as u64 + 1;
                'apply: {
                    if !out.prp {
                        break 'apply;
                    }
                    rec.fermat_prp += 1;
                    let text = kind.text(&p);
                    let reject = |rec: &mut HuntRecord, reason: String| {
                        rec.rejected.push(Rejected { k: a.to_string(), m: plan.l, index: idx as u64, reason });
                    };
                    match out.proof {
                        Some(CmOutcome::Proved { mut cert, .. }) => {
                            cert.seconds = out.seconds;
                            let name = cert_name(&cfg.tag, &p);
                            match prove_find(&cert, &certs.join(&name)) {
                                Ok(()) => {
                                    let digits = cert.digits;
                                    say(&format!("[{}] prime proven: {text} ({digits} digits)", cfg.tag));
                                    if cfg.progress.as_ref().is_some_and(|pr| pr.json()) {
                                        emit(
                                            "find",
                                            serde_json::json!({
                                                "kind": kind.name(),
                                                "a": a,
                                                "b": plan.b,
                                                "L": plan.l,
                                                "j": kind.has_j().then_some(plan.j),
                                                "digits": digits,
                                                "index": idx,
                                                "text": text,
                                                "members": [serde_json::json!({
                                                    "label": kind.label(),
                                                    "text": text,
                                                    "digits": digits,
                                                    "proof": kind.proof_name(),
                                                })],
                                                "certificate": format!("certs/{name}"),
                                                "certificate_path": certs.join(&name).display().to_string(),
                                                "rechecked": true,
                                                "seconds": out.seconds,
                                                "finds": rec.twins.len() + 1,
                                            }),
                                        );
                                    }
                                    rec.twins.push(Twin {
                                        k: a.to_string(),
                                        m: plan.l,
                                        c: Some(plan.b as u64),
                                        digits,
                                        cert: format!("certs/{name}"),
                                        seconds: out.seconds,
                                        index: idx as u64,
                                        status: "proven".into(),
                                    });
                                }
                                Err(e) if e.contains(crate::progress::DISK_FULL) => {
                                    (rec.next_index, rec.tests_plus, rec.fermat_prp, rec.fermat_pseudoprimes, rec.gerbicz_checks, rec.gerbicz_failures) =
                                        before;
                                    (rec.fft_fallbacks, rec.max_fft_error) = arith_before;
                                    card_made.set(card_before.0);
                                    card_handed.set(card_before.1);
                                    return Err(fail(&mut rec, e));
                                }
                                Err(e) => {
                                    eprintln!("[{}] WARNING: prime {text} not recorded as proven: {e}", cfg.tag);
                                    emit(
                                        "warning",
                                        serde_json::json!({ "code": "find_not_proven", "message": format!("prime {text} not recorded as proven: {e}") }),
                                    );
                                    reject(&mut rec, e);
                                }
                            }
                        }
                        Some(CmOutcome::NotProved { reason, composite: true, .. }) => {
                            rec.fermat_pseudoprimes += 1;
                            say(&format!("[{}] {text} passed the probable-prime test but is composite: {reason}", cfg.tag));
                            reject(&mut rec, format!("composite (a probable prime the proof showed composite): {reason}"));
                        }
                        Some(CmOutcome::NotProved { reason, .. }) => {
                            let reason = if reason.starts_with("not proved") { reason } else { format!("not proved: {reason}") };
                            say(&format!("[{}] probable prime {text}: {reason}", cfg.tag));
                            emit("warning", serde_json::json!({ "code": "not_proved", "message": format!("probable prime {text}: {reason}") }));
                            reject(&mut rec, reason);
                        }
                        None => return Err(fail(&mut rec, format!("a = {a}: a probable prime without a proof's outcome"))),
                    }
                }
                // The card's failed checks, by the rule of the K*2^m hunts (the candidate itself is applied: it was
                // tested again on the processor).
                if let Some(dev) = card {
                    if let Err(e) = rule.feed(arith[j].gerbicz_failures, &dev.general_name()) {
                        return Err(fail(&mut rec, e));
                    }
                }
                if finds_done(&rec) {
                    break;
                }
            }
            if last_prog.elapsed().as_secs_f64() >= cfg.progress_secs {
                say(&progress_line(kind, &rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64()));
                last_prog = Instant::now();
                printed_at = Some(rec.first_tests());
            }
            if let Some(pr) = cfg.progress.as_deref().filter(|pr| pr.progress_due()) {
                pr.progress(progress_fields(&rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64(), prior_total + t0.elapsed().as_secs_f64()));
            }
            if last_ckpt.elapsed().as_secs_f64() >= cfg.checkpoint_secs {
                if let Err(e) = save(&mut rec, "running") {
                    return Err(fail(&mut rec, e));
                }
                last_ckpt = Instant::now();
                emit("checkpoint", serde_json::json!({ "record": json_path.display().to_string(), "next_index": rec.next_index }));
            }
        };
        if reason != "survivors exhausted" || !next_window {
            break 'windows reason;
        }
        if let Some(r) = other_stop(&rec) {
            break 'windows r;
        }
        let next = rec.window() + 1;
        let Some(np) = plan.window(next) else {
            say(&format!("[{}] no next window: every a of the band [{}, {}) has been in a window of this tag", cfg.tag, plan.band.0, plan.band.1));
            break 'windows "no next window";
        };
        say(&format!(
            "[{}] window {next}: a in [{}, {}) ({} candidates); sieved to the depth of the first window, {}",
            cfg.tag, np.lo, np.hi, np.candidates, rec.depth
        ));
        emit("window", serde_json::json!({ "window": next, "range_lo": np.lo, "range_hi": np.hi, "candidates": np.candidates, "depth": rec.depth }));
        let ts = Instant::now();
        let mut sieve = SpiralSieve::new(&np);
        let stats = sieve.sieve_to(kind, rec.depth, cfg.threads)?;
        let stage = StageRec::of(&stats, cfg.threads, count_ones(sieve.bits()));
        say(&format!("[{}] {}", cfg.tag, stage.line_of("a")));
        emit("sieve", sieve_fields(&stage, 1, &DepthRule::Fixed(rec.depth), next));
        let file = window_sieve_file(&cfg.tag, next);
        sieve.save(&cfg.results.join(&file))?;
        let old = rec.window_sieve_file().to_string();
        survivors = sieve.survivors();
        rec.windows.push(WindowRec {
            window: next,
            range_lo: np.lo,
            range_hi: np.hi,
            candidates: np.candidates,
            first_index: rec.next_index,
            sieve_file: file,
            sieve_stages: vec![stage],
            depth: sieve.depth(),
            sieve_seconds: ts.elapsed().as_secs_f64(),
            survivors: survivors.len() as u64,
        });
        save(&mut rec, "running")?;
        last_ckpt = Instant::now();
        remove_if_there(&cfg.results.join(old))?;
        emit(
            "sieve_done",
            serde_json::json!({
                "window": next,
                "depth": rec.window_depth(),
                "survivors": survivors.len(),
                "candidates": np.candidates,
                "expected_tests_per_find": rec.expected_tests_per_twin,
                "t_test": rec.t_test,
                "seconds": rec.windows.last().map_or(0.0, |w| w.sieve_seconds),
            }),
        );
    };
    rec.sessions.push(session(&rec, reason.into()));
    save(&mut rec, reason)?;
    if printed_at != Some(rec.first_tests()) {
        say(&progress_line(kind, &rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64()));
    }
    if let Some(p) = &cfg.progress {
        p.progress(progress_fields(&rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64(), rec.total_seconds));
    }
    let np = not_proved(&rec);
    let np_text = if np == 0 {
        String::new()
    } else {
        // 0.5.0 (T57): another kind is named only for a number that is of its form.
        let others: Vec<String> = rec
            .rejected
            .iter()
            .filter(|r| r.reason.starts_with("not proved"))
            .filter_map(|r| {
                let a: i64 = r.k.parse().ok()?;
                let p = SpiralParams { l: r.m, a, b: plan.b, j: plan.j };
                other_kind(&kind.value(&p)).map(|(k, b, n)| format!("a = {a}: kt prove --kind {k} --b {b} --n {n}"))
            })
            .collect();
        let (it, them) = if np == 1 { ("it", "it") } else { ("them", "the others") };
        let hint = if others.is_empty() {
            format!("no kind in this program proves {it}")
        } else if others.len() == np {
            format!("another kind proves {it}: {}", others.join("; "))
        } else {
            format!("another kind proves {} of them: {}; no kind in this program proves {them}", others.len(), others.join("; "))
        };
        format!(
            "; {np} probable {} not proved by this method (listed under \"rejected\" in the record; {hint})",
            if np == 1 { "prime" } else { "primes" },
        )
    };
    say(&format!("[{}] stopped: {}; total {:.2} s; record {}{np_text}", cfg.tag, crate::progress::stop_words(reason), rec.total_seconds, json_path.display()));
    if let Some(p) = &cfg.progress {
        let by = (reason == "interrupted").then(|| if by_control.load(Ordering::SeqCst) { "control file" } else { "signal" });
        p.emit(
            "stopped",
            serde_json::json!({
                "reason": reason,
                "code": crate::progress::stop_code(reason),
                "by": by,
                "finds": rec.twins.len(),
                "not_proved": np,
                "tests_first": rec.first_tests(),
                "total_seconds": rec.total_seconds,
                "record": json_path.display().to_string(),
                "part_batch": false,
            }),
        );
        p.stopped(reason, false);
    }
    Ok(rec)
}

#[cfg(test)]
mod tests;
