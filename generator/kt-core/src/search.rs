//! Hunt pipeline: size the form, sieve in stages, test the survivors in a seeded order, prove every twin with a
//! certificate, and keep a resumable JSON record (`<results>/<tag>.json`).
//!
//! **Range.** Record mode: odd K in a window of [2^(k_bits−1), 2^k_bits); the seed picks the window's start.
//! Family mode: c in [c_lo, c_hi), by default [1, 1 + n). The default length n (odd K, or c) is chosen so that the
//! range holds about 20 twins:
//! survivors after a sieve to B ≈ n · 4Π₂e^(−2γ)/ln²B (Π₂ = 0.6601…, the pair (N − 1, N + 1) loses 2 residues
//! mod every odd p) and expected tests per twin E(B) = (ln N/(e^γ ln B))², so survivors / E(B) = n·4Π₂/ln²N
//! whatever B is; n = 20·ln²N/(4Π₂) makes the survivors 20 × E at any final depth (about 3.6·10^6 at 300 digits,
//! 3.6·10^8 at 3,000). n is capped at 10^9 (a 125 MB bitset); above about 3,600 digits the cap binds and the
//! range holds fewer than 20 expected twins. In family mode the same n is used for every k (a k with a larger twin
//! constant simply has more twins in it); `--c-lo/--c-hi` fix the range instead.
//!
//! **Automatic depth.** First t = the median single-thread seconds of 3 LLR tests on candidates of the range
//! (the first ones whose −1 side has no factor 3 or 5, which would end the test at once). Then sieve in stages to
//! B = 2^16, 2^17, 2^18, … After each stage compute cost = (stage wall seconds × threads) / pairs removed, the
//! thread-seconds the sieve spent per removed pair (∞ if none was removed), and stop after the first stage whose
//! cost exceeds t·f, where f = min(1, N_needed / S), S = survivors after the stage and N_needed = the tests the
//! hunt still expects to run: (twins wanted) × E(B) with E(B) = (ln N/(e^γ ln B))² at the stage's B; with no twin
//! target but a time cap of X s, X·threads/t; with neither, f = 1. A removed pair is worth t only if it would
//! have been tested, which for a short hunt in a 20-twin range is a fraction f of the survivors. Also stop before a stage whose bound would exceed 2^40 (the cap of this plan) or reach
//! N_min − 1 (the guard: no sieving prime may equal a candidate). `DepthRule::Fixed(B)` sieves straight to B in one
//! stage (no stage if B <= 3).
//!
//! **Tests.** The survivors are shuffled by a Fisher–Yates permutation driven by SplitMix64 from the seed, and
//! tested in batches (default about 10 s of wall time: threads × 10 / t, within [threads, 4096]) on a rayon pool: LLR on K·2^m − 1, then Proth on K·2^m + 1 only if the −1 side is prime.
//! The results of a batch are applied in order, one position at a time; a hunt that reaches its twin target or
//! test cap stops exactly at that position (later results of the batch are discarded and re-done on resume), so
//! the counts do not depend on threads or batch size, and `next_index` always equals the −1 tests done.
//!
//! **Twins.** For each twin the certificate is written to `<results>/certs/<tag>_<K>_<m>.cert`, read back,
//! parsed and re-checked with `verify_certificate`; only then is the twin added to the record with
//! `"status": "proven"`. A certificate that fails is renamed `….cert.failed` and listed under `rejected`.
//!
//! **Checkpoint and resume.** The JSON record is the checkpoint: settings, sieve file (`sieve/<tag>.sieve`),
//! next index, counts and twins. It is written (atomically) after the sieve, every 60 s at a batch boundary and at
//! exit (twin target, test cap, time cap, Ctrl+C, survivors exhausted, no next window). Running the same tag again
//! resumes from `next_index` and refuses if the settings differ (mode, k / k_bits, digits, m / e, range, seed, depth
//! rule, resolved reduction; threads, batch, spot checks, the stop conditions and `next_window` may change).
//!
//! **Windows** (record mode; `HuntConfig::next_window`, `kt hunt --next-window`). The range of a record hunt is its
//! first window. When every survivor of the current window is tested and no target or cap is reached, the hunt
//! goes on in the next window, by default when the program chose the range (no `k_count`), not when the user gave
//! `k_count` (then the hunt ends "survivors exhausted", as before). With n odd K in the first window [lo, hi) and
//! the K of k_bits bits in [2^(k_bits−1), 2^k_bits): window w = 1, 2, … is [hi + 2n(w − 1), hi + 2nw) while that
//! begins below 2^k_bits (the last of these cut at 2^k_bits), then, going down from lo, [lo − 2nj, lo − 2n(j − 1))
//! for j = 1, 2, … (the last cut at 2^(k_bits−1)); after that there is none and the hunt ends "no next window". So
//! windows never overlap, depend on nothing but the first window, and together hold every odd K of k_bits bits
//! once; m, and so the digits, stay those of the first window. Each window is sieved in one stage to the depth of
//! the first (so the expected tests per find stay the first window's figure, and no test is timed again), and its
//! survivors are tested in the order of a seed mixed from the hunt's seed and the window's number. Test positions
//! (`next_index`, a find's `index`, the test cap, the spot checks) run on across windows. The record lists every
//! window after the first in `windows` (range, first position, sieve file, stages, depth, survivors, sieve
//! seconds); the fields `candidates`, `sieve_file`, `sieve_stages`, `depth`, `sieve_seconds` and `survivors` stay
//! those of the first window, and a record in its first window has no `windows` field, so it is as before. The
//! counts, finds and times are totals over all windows. A window's sieve file is `sieve/<tag>.w<w>.sieve`; it is
//! written and named in the record before the file of the window before it is removed, so a stop at any point
//! leaves the record with its file (a file left by a stop between those two steps is removed on resume), and at
//! most one window's file is kept. A test cap, time cap or stop request due when a window ends stops the hunt
//! before the next window is sieved; a stop asked for during that sieve stops it once the sieve is saved. A next
//! window whose K the device of the checked order does not take, or that leaves the Proth range, is not begun:
//! the hunt ends "no next window" and says why.
//!
//! **Reduction.** `--reduce special|generic|fft|vfft|auto`. `auto` is resolved once, for a new tag, by
//! [`resolve_for_hunt`] (Vfft for a record hunt where the CPU and the size allow it, else Special or Fft by
//! [`resolve_auto`] on the first candidate) and stored as `reduce_resolved` next to the `reduce`
//! asked for; the tests then use the resolved method. A resume compares `reduce_resolved`: `--reduce auto` keeps
//! the stored method (no new timing, so a resume never changes it), an explicit method must equal it. A record
//! written before `reduce_resolved` existed resolves to its `reduce` (and one without `reduce` to generic).
//!
//! **Groups** (resolved Vfft). A worker tests the −1 sides of 8 survivors at once (4 with AVX2; see
//! [`crate::proof::llr_batch`]), consecutive in test order, so the record is the same as with any other reduction.
//! A batch is rounded up to a whole number of groups (the default batch to a whole number of groups per thread);
//! only a test cap or the end of the survivors leaves a part group. The +1 side of a −1 prime is tested with
//! Special at once (it is rare and would run alone in a group), so a Vfft hunt makes no +1 re-checks.
//!
//! **Load trial** (T47, default of `kt hunt` since T48; `HuntConfig::lane_trial`, `kt hunt --load-trial off` turns it off). A new record hunt that `auto` gives
//! to Vfft first runs [`load_trial`]: each setting (the lanes of this CPU, 8 and 4 or only 4, on all threads and,
//! from 4 threads up, on half of them) squares the hunt's first candidates for about a second with all its
//! threads working at once, as the tests will. The first setting stands unless a later one is more than 2%
//! faster than the one standing ([`pick_setting`]). The tests then run with the lanes and threads taken; the
//! sieve keeps all threads. Why: on the whole PC the best setting depends on the size (T40, T43: above about
//! 20,000 digits 8 numbers per thread on every thread fall far behind), and on the processor. The trial is
//! stored in the record (`trial`) and a resumed tag keeps its choice. `--threads` or `KT_SIMD` set by the user
//! are obeyed: then no trial runs and a stored choice is not applied in that session. The sessions record the
//! test threads and the level they ran with.
//!
//! **Checked order** (`--chain checked`, resolved Vfft only; the order of a new Vfft tag since T31). The −1 side
//! of every survivor gets a Fermat test to base 3 in the vertical chain with the Gerbicz check ([`crate::proof::fermat_batch`]): a wrong residue in any
//! squaring is found and the number is tested again with GMP. A Fermat composite is done (a prime always passes).
//! A probable prime gets the LLR test with Special; if that says composite it was a base-3 pseudoprime (counted,
//! the hunt goes on); if prime, the +1 side is tested with Special. So every "prime" comes from GMP arithmetic and
//! every "composite" from a checked chain, and no spot checks are made. The order is a stored setting (`chain`:
//! "plain" or "checked"; "plain" in records written before it existed); a resume must use the stored order
//! (`--chain auto` keeps it). The record counts `gerbicz_checks`, `gerbicz_failures`, `fermat_prp` and
//! `fermat_pseudoprimes`. The Fermat tests of a batch are asked of a [`FermatDevice`] in one call (the processor,
//! [`CpuDevice`], unless [`hunt_with`] is given another); the follow-up of each probable prime runs on the test
//! threads, and the results are applied in test order, so the record does not depend on the device.
//!
//! **Spot checks** (resolved Fft or Vfft, plain order). With `--spot-check N` (default 100; 0 disables) a −1 test at test-order
//! position i ≡ 0 (mod N) that Fft found composite is tested again with Special in the same worker, so about 1 in N
//! of the −1 composites is re-tested; positions do not depend on threads or batch size. A disagreement saves the
//! record (status "error: …", `spot_disagreements` counted; the disputed position is not counted as tested, so a
//! resume tests it again) and stops the hunt with an error naming K and m. Also with a resolved Fft, every +1
//! composite (Proth composite after a prime −1 side) is tested again with Special whatever `--spot-check` says (one
//! per −1 prime that is not a twin, so cheap; each could be a lost twin); a disagreement is handled the same way
//! (`plus_checks`, `plus_disagreements`). Any error that stops the hunt also records the session. The
//! record also sums `fft_fallbacks` (FFT squares redone with GMP) and keeps `max_fft_error` (largest accepted
//! round-off error).

use crate::device::{CpuDevice, DeviceReport, FailureRule, FermatDevice, MidBatch, Part, PartFile, StagedDevice};
use crate::family::{family_sizing, record_sizing, record_sizing_exact, Form, Result};
use crate::kind::{Kind, Member};
use crate::proof::{
    fermat_batch, fermat_batch_plus, llr_batch, llr_with, llr_with_stats, proth_batch, proth_with, proth_with_stats,
    resolve_auto, utc_now,
    verify_certificate, vfft_lanes, ArithStats, Certificate, LlrResult, ProthResult, Reduce,
};
use crate::sieve::{FamilySieve, RecordSieve, Sieve, StageStats};
use rayon::prelude::*;
use rug::Integer;
use serde::{Deserialize, Serialize};
use std::any::Any;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Barrier, Mutex};
use std::time::{Duration, Instant};

pub const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;
/// Twin prime constant Π₂ = ∏_{p>2} (1 − 1/(p−1)²).
pub const TWIN_CONST: f64 = 0.660_161_815_846_869_6;
/// Largest default range (odd K or c).
pub const RANGE_CAP: u64 = 1_000_000_000;
/// Expected twins in a default range.
pub const TWINS_IN_RANGE: f64 = 20.0;
pub const AUTO_START: u64 = 1 << 16;
pub const AUTO_CAP: u64 = 1 << 40;
pub const AUTO_RULE: &str = "stages to B = 2^16, 2^17, ...; after each stage cost = stage wall seconds x threads / \
pairs removed and f = min(1, N_needed / S) with S = survivors after the stage; stop after the first stage with \
cost > t_test x f (t_test = median single-thread seconds of 3 LLR tests at this size), or before a stage above \
2^40 or reaching N_min - 1. N_needed = expected tests still to run: twins wanted x E(B), E(B) = \
(ln N / (e^gamma ln B))^2; with no twin target but a time cap of X s, X x threads / t_test; with neither, f = 1";

fn need_text(n: Need) -> String {
    match n {
        Need::All => "no twin target or time cap, f = 1".into(),
        Need::Twins(t) => format!("twin target {t}, N_needed = {t} x E(B)"),
        Need::Seconds(x) => format!("time cap {x} s, N_needed = {x} x threads / t_test"),
    }
}

/// Expected −1 tests per twin after a sieve to B: (ln N / (e^γ ln B))².
pub fn expected_tests_per_twin(ln_n: f64, b: u64) -> f64 {
    (ln_n / (EULER_GAMMA.exp() * (b.max(3) as f64).ln())).powi(2)
}

/// Default range length for numbers of size N (see the module notes).
pub fn default_range_len(ln_n: f64) -> u64 {
    ((TWINS_IN_RANGE * ln_n * ln_n / (4.0 * TWIN_CONST)).ceil() as u64).clamp(1, RANGE_CAP)
}

fn ln_of(form: &Form) -> f64 {
    let (mant, exp) = form.k.to_f64_exp();
    mant.ln() + (exp as f64 + form.m as f64) * std::f64::consts::LN_2
}

pub(crate) fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    if s.is_empty() {
        0.0
    } else {
        s[s.len() / 2]
    }
}

/// SplitMix64 (Steele, Lea, Flood 2014): a small seeded generator, fixed forever so orders can be reproduced.
pub(crate) struct SplitMix64(pub(crate) u64);

impl SplitMix64 {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// A number in [0, n) (n >= 1), by the high half of a 128-bit product.
    pub(crate) fn below(&mut self, n: u64) -> u64 {
        ((self.next() as u128 * n as u128) >> 64) as u64
    }
}

pub(crate) const SEED_OFFSET: u64 = 0xE703_7ED1_A0B4_28DB;
const SEED_ORDER: u64 = 0xA076_1D64_78BD_642F;
const SEED_WINDOW: u64 = 0xD6E8_FEB8_6659_FD93;

/// Fisher–Yates shuffle of the survivors, from the seed.
pub fn permute(v: &mut [u64], seed: u64) {
    let mut rng = SplitMix64(seed ^ SEED_ORDER);
    for i in (1..v.len()).rev() {
        let j = rng.below(i as u64 + 1) as usize;
        v.swap(i, j);
    }
}

// ---------------------------------------------------------------------------------------------------------
// What to search.

#[derive(Clone, Debug)]
pub enum ModeSpec {
    /// Odd K of k_bits bits; k_count odd K (default: see the module notes). `exact`: size m so that every K of
    /// k_bits bits gives exactly the asked digits on both sides (`record_sizing_exact`); without it m is sized
    /// for the largest K, and smaller K can give one digit less.
    Record { k_bits: u32, k_count: Option<u64>, exact: bool },
    /// k·c²·4^e for c in [c_lo, c_hi) (default [1, 1 + n)); `label` is how k was given (e.g. "table:3").
    Family { k: Integer, label: String, c_lo: Option<u64>, c_hi: Option<u64> },
}

#[derive(Clone, Debug)]
pub struct Target {
    pub mode: ModeSpec,
    pub digits: u64,
    pub seed: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DepthRule {
    Auto,
    Fixed(u64),
}

impl DepthRule {
    pub(crate) fn text(&self) -> String {
        match self {
            DepthRule::Auto => "auto".into(),
            DepthRule::Fixed(b) => b.to_string(),
        }
    }
}

#[derive(Clone, Debug)]
enum Shape {
    Record { m: u32 },
    Family { k: Integer, e: u32 },
}

/// A sized search: the kind, the form, the candidate range and derived numbers.
#[derive(Clone, Debug)]
pub struct Plan {
    /// What is searched for ([`crate::kind`]); the twin kind unless [`plan_for`] names another.
    pub kind: &'static dyn Kind,
    shape: Shape,
    /// Record mode: sized by the exact-digits rule.
    pub exact_digits: bool,
    pub k_bits: Option<u32>,
    pub k_label: Option<String>,
    pub digits: u64,
    pub seed: u64,
    /// Range [lo, hi): odd K in it (record) or every c in it (family).
    pub lo: u64,
    pub hi: u64,
    pub candidates: u64,
    /// Digits of K·2^m + 1 for the first and last candidate.
    pub pair_digits: (u64, u64),
    /// ln N at the middle of the range.
    pub ln_n: f64,
    n_min_minus_1: Integer,
}

/// Size the form and choose the range of a twin hunt (see the module notes).
pub fn plan(t: &Target) -> Result<Plan> {
    plan_for(t, crate::kind::twin())
}

/// [`plan`] for a hunt of `kind`: the default range holds about 20 of its finds, and the sieve removes what any of
/// its members excludes. Family hunts run the twin kind only.
pub fn plan_for(t: &Target, kind: &'static dyn Kind) -> Result<Plan> {
    if t.digits < 2 {
        return Err("digits must be at least 2".into());
    }
    if matches!(t.mode, ModeSpec::Family { .. }) && !kind.family() {
        return Err(format!("family hunts search twins only; kind {} runs as a record hunt", kind.name()));
    }
    let mut p = match &t.mode {
        ModeSpec::Record { k_bits, k_count, exact } => {
            let kb = *k_bits;
            if !(3..=62).contains(&kb) {
                return Err(format!("k_bits must be 3..=62, got {kb}"));
            }
            let m = if *exact { record_sizing_exact(t.digits, kb)? } else { record_sizing(t.digits, kb) };
            let reference = Form { k: (Integer::from(1u32) << kb) - 1u32, m };
            let total = 1u64 << (kb - 2); // odd K in [2^(kb−1), 2^kb)
            let n = match k_count {
                Some(0) => return Err("k-count must be at least 1".into()),
                Some(n) if *n > total => return Err(format!("k-count {n} exceeds the {total} odd K of {kb} bits")),
                Some(n) => *n,
                None => kind.range_len(ln_of(&reference)).min(total),
            };
            let offset = SplitMix64(t.seed ^ SEED_OFFSET).below(total - n + 1);
            let lo = (1u64 << (kb - 1)) + 2 * offset;
            Plan {
                kind,
                shape: Shape::Record { m },
                exact_digits: *exact,
                k_bits: Some(kb),
                k_label: None,
                digits: t.digits,
                seed: t.seed,
                lo,
                hi: lo + 2 * n,
                candidates: n,
                pair_digits: (0, 0),
                ln_n: 0.0,
                n_min_minus_1: Integer::new(),
            }
        }
        ModeSpec::Family { k, label, c_lo, c_hi } => {
            if *k < 1 {
                return Err("k must be at least 1".into());
            }
            let e = family_sizing(k, t.digits);
            let ln1 = ln_of(&Form::normalise(k.clone(), 2 * e)?);
            let lo = c_lo.unwrap_or(1);
            let hi = match c_hi {
                Some(h) => *h,
                None => lo.checked_add(kind.range_len(ln1)).ok_or("c range overflows")?,
            };
            if lo == 0 || lo >= hi {
                return Err(format!("family mode needs 1 <= c_lo < c_hi, got [{lo}, {hi})"));
            }
            Plan {
                kind,
                shape: Shape::Family { k: k.clone(), e },
                exact_digits: false,
                k_bits: None,
                k_label: Some(label.clone()),
                digits: t.digits,
                seed: t.seed,
                lo,
                hi,
                candidates: hi - lo,
                pair_digits: (0, 0),
                ln_n: 0.0,
                n_min_minus_1: Integer::new(),
            }
        }
    };
    let first = p.form_of(p.candidate(0))?;
    let last = p.form_of(p.candidate(p.candidates - 1))?;
    // K < 2^m for every candidate. Record mode: K grows with the candidate, so the last one decides. Family mode:
    // with v = 2-adic valuation of c, K < 2^m  <=>  k·c² < 2^(2e + 2·v2(k) + 4v); the bound is lowest for odd c,
    // where k·c² is largest at the largest odd c, and every even c <= (largest odd c) + 1 passes when that one
    // does (its k·c² is at most 4 times larger while the bound is at least 16 times larger). K itself is not
    // monotone in c after normalising, so the largest odd c is checked as well as the first and last.
    let mut checks = vec![first.clone(), last.clone()];
    if p.is_family() {
        let top = p.hi - 1;
        let odd = if top % 2 == 1 { top } else { top - 1 };
        if odd >= p.lo {
            checks.push(p.form_of(odd)?);
        }
    }
    for f in &checks {
        f.check_proth_range()?;
        if f.m < 2 {
            return Err("m must be at least 2 for LLR".into());
        }
    }
    p.pair_digits = (first.digits(), last.digits());
    p.ln_n = ln_of(&p.form_of(p.candidate(p.candidates / 2))?);
    p.n_min_minus_1 = (first.k.clone() << first.m) - 1u32;
    Ok(p)
}

impl Plan {
    /// The i-th candidate of the range (odd K or c).
    pub fn candidate(&self, i: u64) -> u64 {
        match self.shape {
            Shape::Record { .. } => (self.lo | 1) + 2 * i,
            Shape::Family { .. } => self.lo + i,
        }
    }

    /// The normalised form K·2^m of a candidate.
    pub fn form_of(&self, cand: u64) -> Result<Form> {
        match &self.shape {
            Shape::Record { m } => Ok(Form { k: Integer::from(cand), m: *m }),
            Shape::Family { k, e } => {
                let m = e.checked_mul(2).ok_or("exponent overflow")?;
                Form::normalise(Integer::from(k * cand) * cand, m)
            }
        }
    }

    pub fn is_family(&self) -> bool {
        matches!(self.shape, Shape::Family { .. })
    }

    /// Settings of a hunt: `reduce` as asked, `resolved` the method the tests use (equal unless `reduce` is Auto).
    pub fn settings(&self, depth: &DepthRule, reduce: Reduce, resolved: Reduce) -> Settings {
        let (mode, k, m, e) = match &self.shape {
            Shape::Record { m } => ("record", None, Some(*m), None),
            Shape::Family { k, e } => ("family", Some(k.to_string()), None, Some(*e)),
        };
        Settings {
            mode: mode.into(),
            k,
            k_bits: self.k_bits,
            digits: self.digits,
            m,
            e,
            range_lo: self.lo,
            range_hi: self.hi,
            seed: self.seed,
            depth: depth.text(),
            reduce: reduce.name().into(),
            reduce_resolved: resolved.name().into(),
            exact_digits: self.exact_digits,
            chain: Chain::Plain.name().into(),
            kind: self.kind.record_kind().map(String::from),
            n: None,
        }
    }

    /// The kind's first member: the one tested on the fast checked path.
    pub fn first(&self) -> Member {
        self.kind.members()[0]
    }

    pub fn describe(&self) -> String {
        let (d0, d1) = self.pair_digits;
        if self.kind.record_kind().is_some() {
            let Shape::Record { m } = &self.shape else { unreachable!("family hunts are of twins only") };
            let members: Vec<String> = self.kind.members().iter().map(|mb| mb.label()).collect();
            // Digits of the largest member, for the first and the last K (for riesel and proth those of K·2^m + 1).
            let digits = |i: u64| self.form_of(self.candidate(i)).map(|f| self.kind.digits(&f));
            let (d0, d1) = match (digits(0), digits(self.candidates - 1)) {
                (Ok(a), Ok(b)) => (a, b),
                _ => (d0, d1),
            };
            return format!(
                "kind {}: {}; record mode: K odd in [{}, {}) ({} odd K of {} bits), m = {m}, numbers of {d0}-{d1} digits",
                self.kind.name(),
                members.join(", "),
                self.lo,
                self.hi,
                self.candidates,
                self.k_bits.unwrap_or(0)
            );
        }
        match &self.shape {
            Shape::Record { m } => format!(
                "record mode: K odd in [{}, {}) ({} odd K of {} bits), m = {m}, pairs of {d0}-{d1} digits",
                self.lo,
                self.hi,
                self.candidates,
                self.k_bits.unwrap_or(0)
            ),
            Shape::Family { k, e } => format!(
                "family mode: k = {k} ({}), e = {e}, c in [{}, {}) ({} values), pairs of {d0}-{d1} digits",
                self.k_label.as_deref().unwrap_or(""),
                self.lo,
                self.hi,
                self.candidates
            ),
        }
    }

    fn new_sieve(&self) -> Result<AnySieve> {
        Ok(match &self.shape {
            Shape::Record { m } => AnySieve::Record(RecordSieve::with_members(*m, self.lo, self.hi, self.kind.members())?),
            Shape::Family { k, e } => AnySieve::Family(FamilySieve::new(k.clone(), *e, self.lo, self.hi)?),
        })
    }

    /// Load a sieve file and check it belongs to this plan.
    fn load_sieve(&self, path: &Path) -> Result<AnySieve> {
        match &self.shape {
            Shape::Record { m } => {
                let s = RecordSieve::load(path)?;
                if s.m() != *m || s.k_range() != (self.lo, self.hi) || s.members() != self.kind.members() {
                    return Err(format!("sieve file {} is for another range", path.display()));
                }
                Ok(AnySieve::Record(s))
            }
            Shape::Family { k, e } => {
                let s = FamilySieve::load(path)?;
                if s.k() != k || s.e() != *e || s.c_range() != (self.lo, self.hi) {
                    return Err(format!("sieve file {} is for another range", path.display()));
                }
                Ok(AnySieve::Family(s))
            }
        }
    }

    /// Record mode: window `w` of this hunt's K (see the module notes, **Windows**); window 0 is the plan itself.
    /// Ok(None) when every odd K of `k_bits` bits has been in an earlier window; an error when the window's K are
    /// outside the Proth range (K below 2^m) or the plan is a family plan. The window keeps the plan's m, seed and
    /// ln N (so the expected tests per find are those of the first window).
    pub fn window(&self, w: u64) -> Result<Option<Plan>> {
        let (Shape::Record { .. }, Some(kb)) = (&self.shape, self.k_bits) else {
            return Err("a family hunt has one range of c; only record hunts go on in a next window".into());
        };
        if w == 0 {
            return Ok(Some(self.clone()));
        }
        // All in u128: the bounds of 62-bit K and products of the window number cannot overflow.
        let (bottom, top) = (1u128 << (kb - 1), 1u128 << kb);
        let (lo, hi, span, w) = (u128::from(self.lo), u128::from(self.hi), 2 * u128::from(self.candidates), u128::from(w));
        let above = (top - hi).div_ceil(span);
        let (a, b) = if w <= above {
            let a = hi + span * (w - 1);
            (a, (a + span).min(top))
        } else {
            match lo.checked_sub(span * (w - above - 1)) {
                Some(b) if b > bottom => (b.saturating_sub(span).max(bottom), b),
                _ => return Ok(None),
            }
        };
        let mut p = self.clone();
        p.lo = a as u64;
        p.hi = b as u64;
        p.candidates = ((b - a) / 2) as u64;
        let first = p.form_of(p.candidate(0))?;
        let last = p.form_of(p.candidate(p.candidates - 1))?;
        for f in [&first, &last] {
            f.check_proth_range()?;
        }
        p.pair_digits = (first.digits(), last.digits());
        p.n_min_minus_1 = (first.k.clone() << first.m) - 1u32;
        Ok(Some(p))
    }
}

/// The seed of the test order of window `w`: the hunt's seed for the first window, so that its order is as before
/// windows existed; for a later window the seed mixed with the window's number.
pub(crate) fn window_seed(seed: u64, w: u64) -> u64 {
    if w == 0 {
        seed
    } else {
        SplitMix64(seed ^ w.wrapping_mul(SEED_WINDOW)).next()
    }
}

/// The sieve file of window `w` of a tag, relative to the results folder.
pub(crate) fn window_sieve_file(tag: &str, w: u64) -> String {
    if w == 0 {
        format!("sieve/{tag}.sieve")
    } else {
        format!("sieve/{tag}.w{w}.sieve")
    }
}

/// The plan of the record's current window, checked against the range the record holds for it.
fn window_plan(plan: &Plan, rec: &HuntRecord) -> Result<Plan> {
    let Some(w) = rec.windows.last() else { return Ok(plan.clone()) };
    let p = plan
        .window(w.window)?
        .ok_or_else(|| format!("window {} of the record is not a window of this hunt", w.window))?;
    if (p.lo, p.hi) != (w.range_lo, w.range_hi) {
        return Err(format!(
            "window {} of the record is [{}, {}), the hunt's window {} is [{}, {})",
            w.window, w.range_lo, w.range_hi, w.window, p.lo, p.hi
        ));
    }
    Ok(p)
}

/// Removes a file; a file already gone is no error.
pub(crate) fn remove_if_there(path: &Path) -> Result<()> {
    match std::fs::remove_file(path) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(format!("remove {}: {e}", path.display())),
        _ => Ok(()),
    }
}

enum AnySieve {
    Record(RecordSieve),
    Family(FamilySieve),
}

impl AnySieve {
    fn sieve_to(&mut self, b: u64, threads: usize) -> Result<StageStats> {
        match self {
            AnySieve::Record(s) => s.sieve_to(b, threads),
            AnySieve::Family(s) => s.sieve_to(b, threads),
        }
    }
    fn survivors(&self) -> Vec<u64> {
        match self {
            AnySieve::Record(s) => s.survivors(),
            AnySieve::Family(s) => s.survivors(),
        }
    }
    fn depth(&self) -> u64 {
        match self {
            AnySieve::Record(s) => s.depth(),
            AnySieve::Family(s) => s.depth(),
        }
    }
    fn save(&self, path: &Path) -> Result<()> {
        match self {
            AnySieve::Record(s) => s.save(path),
            AnySieve::Family(s) => s.save(path),
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Timing and sieving.

fn free_of_3_and_5(n: &Integer) -> bool {
    n.mod_u(3) != 0 && n.mod_u(5) != 0
}

/// What `--reduce auto` means for a new hunt (and for `kt sieve`, so that its depth matches): Vfft for a record
/// hunt whose size and K the vertical chain takes on this CPU (T33: 2.2 times the −1 tests per second of Fft on
/// the whole PC at 5,000 and 10,000 digits, and the fastest per number from 300 digits up); otherwise, and for a
/// family hunt, [`resolve_auto`] on the first candidate (Special or Fft).
pub fn resolve_for_hunt(plan: &Plan) -> Result<Reduce> {
    let first = plan.form_of(plan.candidate(0))?;
    if !plan.is_family() && crate::proof::vfft_available(&first) {
        return Ok(Reduce::Vfft);
    }
    Ok(resolve_auto(&first))
}

/// A hunt with the Vfft reduction needs the vector lanes of this CPU. Without them it is refused before anything
/// is written: a new tag with the advice to use fft, an existing tag (`existing`) with the advice to continue it
/// where the lanes are (a tag keeps its reduction, so it cannot go on as fft).
fn need_lanes(tag: &str, reduce: Reduce, existing: bool) -> Result<()> {
    if reduce != Reduce::Vfft || vfft_lanes().is_some() {
        return Ok(());
    }
    let lacks = "needs AVX-512, or AVX2 with FMA, which this CPU or KT_SIMD setting lacks";
    Err(if existing {
        format!(
            "tag {tag} uses the vfft reduction, which {lacks}: continue it on a PC that has them (the record is              unchanged), or start a new tag with --reduce fft"
        )
    } else {
        format!("reduce vfft {lacks} (use --reduce fft)")
    })
}

/// Numbers a worker tests at once with a resolved `reduce`: the lanes of the vertical chain for Vfft, else 1.
pub fn group_of(reduce: Reduce) -> usize {
    if reduce == Reduce::Vfft {
        vfft_lanes().unwrap_or(1)
    } else {
        1
    }
}

/// Seconds per number of the −1 tests of `forms` on one thread: with `checked` the checked Fermat test in one call
/// (the vector chain's group for Vfft; of the +1 sides unless `minus`), else one group of LLR tests for Vfft, else
/// one LLR test after another.
fn time_minus(forms: &[Form], reduce: Reduce, checked: bool, minus: bool) -> Result<(f64, ArithStats)> {
    let t = Instant::now();
    let mut stats = ArithStats::default();
    if checked && minus {
        fermat_batch(forms)?.iter().for_each(|(_, st)| stats.add(st));
    } else if checked {
        fermat_batch_plus(forms)?.iter().for_each(|(_, st)| stats.add(st));
    } else if reduce == Reduce::Vfft {
        llr_batch(forms)?.iter().for_each(|(_, st)| stats.add(st));
    } else {
        for f in forms {
            stats.add(&llr_with_stats(f, reduce)?.1);
        }
    }
    Ok((t.elapsed().as_secs_f64() / forms.len() as f64, stats))
}

/// As [`time_minus`], for the +1 tests.
fn time_plus(forms: &[Form], reduce: Reduce) -> Result<(f64, ArithStats)> {
    let t = Instant::now();
    let mut stats = ArithStats::default();
    if reduce == Reduce::Vfft {
        proth_batch(forms)?.iter().for_each(|(_, st)| stats.add(st));
    } else {
        for f in forms {
            stats.add(&proth_with_stats(f, reduce)?.1);
        }
    }
    Ok((t.elapsed().as_secs_f64() / forms.len() as f64, stats))
}

// ---------------------------------------------------------------------------------------------------------
// The load trial (T47).

/// One setting of the load trial as measured: `threads` threads, each squaring `lanes` numbers at once at the
/// vector level `simd`; `rate` is the squarings of numbers per second of all the threads together.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TrialRow {
    pub simd: String,
    pub lanes: usize,
    pub threads: usize,
    pub rate: f64,
}

/// The load trial of a hunt: its settings in the order they were run, the index of the one taken
/// ([`pick_setting`]) and the wall seconds the whole trial took.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Trial {
    pub rows: Vec<TrialRow>,
    pub chosen: usize,
    pub seconds: f64,
}

impl Trial {
    /// The vector level and the test threads of the setting taken.
    pub fn choice(&self) -> Result<(crate::fftsq::Simd, usize)> {
        let row = self.rows.get(self.chosen).ok_or("the record's trial has no chosen setting")?;
        let level = crate::fftsq::parse_simd_request(Some(&row.simd))?;
        Ok((level, row.threads.max(1)))
    }

    /// One line per setting, the taken one marked.
    pub fn lines(&self) -> Vec<String> {
        self.rows
            .iter()
            .enumerate()
            .map(|(i, r)| {
                format!(
                    "load trial: {} lanes ({}) on {} threads: {:.0} squarings of numbers per second{}",
                    r.lanes,
                    r.simd,
                    r.threads,
                    r.rate,
                    if i == self.chosen { "  <- taken" } else { "" }
                )
            })
            .collect()
    }
}

/// A later setting must beat the standing one by more than this factor to replace it.
pub const TRIAL_MARGIN: f64 = 1.02;

/// The index of the setting the rule takes: the first one stands, and a later one replaces the standing one
/// only if its rate is more than 2% higher ([`TRIAL_MARGIN`]), so that near ties do not flip the choice.
pub fn pick_setting(rates: &[f64]) -> usize {
    let mut best = 0;
    for (i, &r) in rates.iter().enumerate().skip(1) {
        if r > rates[best] * TRIAL_MARGIN {
            best = i;
        }
    }
    best
}

/// The vector levels the trial compares on this CPU, widest first, each with its lanes: the level in use if the
/// own transform has a kernel for it, and AVX2 below a level of 8 lanes. Empty where there is no kernel.
pub fn trial_levels() -> Vec<(crate::fftsq::Simd, usize)> {
    use crate::fftsq::Simd;
    let level = crate::fftsq::simd_in_use();
    let mut out = Vec::new();
    if let Some(w) = crate::vsq::lanes(level) {
        out.push((level, w));
        if w == 8 && crate::vsq::lanes(Simd::Avx2) == Some(4) {
            out.push((Simd::Avx2, 4));
        }
    }
    out
}

/// The settings of the trial, in the order they are run and compared: every level on all `threads`, then every
/// level on half of them where there are at least 4.
pub fn trial_settings(levels: &[(crate::fftsq::Simd, usize)], threads: usize) -> Vec<(crate::fftsq::Simd, usize, usize)> {
    let mut counts = vec![threads.max(1)];
    if threads >= 4 {
        counts.push(threads / 2);
    }
    counts.iter().flat_map(|&n| levels.iter().map(move |&(level, lanes)| (level, lanes, n))).collect()
}

/// The first `count` candidates of the range whose first member (the −1 side of a twin) has no factor 3 or 5
/// (fewer if the range is short).
fn first_forms(plan: &Plan, count: usize) -> Result<Vec<Form>> {
    let mut forms = Vec::new();
    for i in 0..plan.candidates.min(100_000) {
        let form = plan.form_of(plan.candidate(i))?;
        if free_of_3_and_5(&plan.first().value(&form)) {
            forms.push(form);
            if forms.len() == count {
                break;
            }
        }
    }
    Ok(forms)
}

/// Squarings per second of one setting, summed over its threads: every thread builds a chain of `forms` at
/// `level` (modulo the −1 sides, or the +1 sides unless `minus`), all start together, and each squares until `secs`
/// have passed and counts by its own clock.
fn trial_rate(forms: &[Form], level: crate::fftsq::Simd, threads: usize, secs: f64, minus: bool) -> Result<f64> {
    let barrier = Barrier::new(threads + 1);
    let stop = AtomicBool::new(false);
    let rates: Vec<Result<f64>> = std::thread::scope(|s| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| -> Result<f64> {
                    // Built and warmed before the start, so that the timed part is squarings only. The start
                    // value is of full size after the first squaring. A panic here must not keep this thread
                    // from the barrier (the others would wait for it for ever), so it becomes an error.
                    let made = std::panic::catch_unwind(|| {
                        crate::vsq::VChain::new(forms, minus, level).map(|mut ch| {
                            for lane in 0..forms.len() {
                                let x = Integer::from(ch.modulus(lane) / 3u32) + 7u32;
                                ch.set(lane, &x);
                            }
                            for _ in 0..4 {
                                ch.square();
                            }
                            ch
                        })
                    });
                    barrier.wait();
                    let mut ch = made.map_err(|_| "the load trial could not build its chain".to_string())??;
                    let (t, mut n) = (Instant::now(), 0u64);
                    while !stop.load(Ordering::Relaxed) {
                        ch.square();
                        n += 1;
                    }
                    Ok(n as f64 / t.elapsed().as_secs_f64())
                })
            })
            .collect();
        barrier.wait();
        std::thread::sleep(Duration::from_secs_f64(secs));
        stop.store(true, Ordering::Relaxed);
        workers.into_iter().map(|w| w.join().unwrap_or_else(|_| Err("a thread of the load trial failed".into()))).collect()
    });
    let mut sum = 0.0;
    for r in rates {
        sum += r?;
    }
    Ok(sum)
}

/// The load trial (T47): each setting of [`trial_settings`] squares the hunt's first candidates for about `secs`
/// seconds with all its threads at once, as the hunt's test threads will, and [`pick_setting`] takes one. Error
/// if this CPU has no kernel for the own transform or the chain does not take the candidates.
pub fn load_trial(plan: &Plan, threads: usize, secs: f64) -> Result<Trial> {
    let t0 = Instant::now();
    let settings = trial_settings(&trial_levels(), threads);
    if settings.is_empty() {
        return Err("the load trial needs AVX-512, or AVX2 with FMA".into());
    }
    let forms = first_forms(plan, 8)?;
    if forms.is_empty() {
        return Err("no candidate to run the load trial on".into());
    }
    let mut rows = Vec::new();
    for (level, lanes, n) in settings {
        let rate = trial_rate(&forms[..forms.len().min(lanes)], level, n, secs, plan.first().is_minus())? * lanes as f64;
        rows.push(TrialRow { simd: crate::fftsq::simd_name(level), lanes, threads: n, rate });
    }
    let chosen = pick_setting(&rows.iter().map(|r| r.rate).collect::<Vec<_>>());
    Ok(Trial { rows, chosen, seconds: t0.elapsed().as_secs_f64() })
}

/// The thread pool of a hunt's tests: `threads` workers, each at the vector level `level`.
pub(crate) fn test_pool(threads: usize, level: crate::fftsq::Simd) -> Result<rayon::ThreadPool> {
    // Only to refuse a level this CPU lacks before a worker meets it (the guard goes at once).
    drop(crate::fftsq::ThreadLevel::set(level)?);
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .start_handler(move |_| {
            crate::fftsq::ThreadLevel::set_for_good(level).expect("the level was checked before the pool was built");
        })
        .build()
        .map_err(|e| format!("thread pool: {e}"))
}

/// Single-thread seconds of `count` LLR tests (with reduction `reduce`, which must be resolved) on the first
/// candidates of the range whose −1 side has no factor 3 or 5 (those end at once and would not measure a test).
/// With Vfft each figure is the seconds per number of one full group ([`group_of`]), as a hunt runs them.
pub fn measure_llr(plan: &Plan, count: usize, reduce: Reduce) -> Result<Vec<f64>> {
    measure_test(plan, count, reduce, false)
}

/// [`measure_llr`], or with `checked` (Vfft) the same for the checked Fermat test that a checked hunt runs. For a
/// kind other than twin the test is that of its first member, and `checked` means the checked test whatever the
/// reduction (such kinds run it with GMP where the vector chain does not take the size).
pub fn measure_test(plan: &Plan, count: usize, reduce: Reduce, checked: bool) -> Result<Vec<f64>> {
    let group = group_of(reduce);
    let checked = checked && (reduce == Reduce::Vfft || !plan.kind.plain_order());
    let minus = plan.first().is_minus();
    let mut out = Vec::new();
    let mut forms = Vec::new();
    for i in 0..plan.candidates.min(100_000) {
        let form = plan.form_of(plan.candidate(i))?;
        if !free_of_3_and_5(&plan.first().value(&form)) {
            continue;
        }
        forms.push(form);
        if forms.len() == group {
            out.push(time_minus(&forms, reduce, checked, minus)?.0);
            forms.clear();
            if out.len() == count {
                return Ok(out);
            }
        }
    }
    if out.is_empty() {
        // Fewer candidates than one group: time the part group there is.
        if forms.is_empty() {
            return Err("no candidate to time the LLR test on".into());
        }
        out.push(time_minus(&forms, reduce, checked, minus)?.0);
    }
    Ok(out)
}

/// One sieve stage as recorded.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StageRec {
    pub from_p: u64,
    pub to_p: u64,
    pub removed: u64,
    pub seconds: f64,
    pub threads: usize,
    /// seconds × threads / removed; None when nothing was removed.
    pub thread_seconds_per_removed: Option<f64>,
    /// Survivors after the stage.
    #[serde(default)]
    pub survivors: u64,
    /// Automatic depth: f = min(1, N_needed / survivors), the share of survivors expected to be tested; the stage
    /// stops the sieve when its cost exceeds t·f. None for a fixed depth.
    #[serde(default)]
    pub value_factor: Option<f64>,
}

impl StageRec {
    pub(crate) fn of(s: &StageStats, threads: usize, survivors: u64) -> StageRec {
        StageRec {
            survivors,
            value_factor: None,
            from_p: s.from_p,
            to_p: s.to_p,
            removed: s.removed,
            seconds: s.seconds,
            threads,
            thread_seconds_per_removed: (s.removed > 0).then(|| s.seconds * threads as f64 / s.removed as f64),
        }
    }
    /// The stage's line for a twin hunt: what is removed is a pair (K·2^m ∓ 1).
    pub fn line(&self) -> String {
        self.line_of("pair")
    }

    /// The stage's line for a hunt of `kind`: "per removed pair" for twins, as before kinds; "per removed
    /// candidate" for the other kinds.
    pub fn line_for(&self, kind: &dyn Kind) -> String {
        self.line_of(if kind.record_kind().is_none() { "pair" } else { "candidate" })
    }

    pub fn line_of(&self, removed: &str) -> String {
        let cost = match self.thread_seconds_per_removed {
            Some(c) => format!("{c:.3e} thread-s per removed {removed}"),
            None => "nothing removed".into(),
        };
        let f = match self.value_factor {
            Some(f) => format!(", f = {f:.3e}"),
            None => String::new(),
        };
        format!(
            "sieve {} .. {}: removed {} in {:.3} s ({cost}), {} survivors{f}",
            self.from_p, self.to_p, self.removed, self.seconds, self.survivors
        )
    }
}

/// How many survivors the hunt expects to test; sets the value of a removed pair under automatic depth.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Need {
    /// Every survivor may be tested (f = 1).
    All,
    /// This many more twins (finds of the hunt's kind) wanted: N_needed = twins × E(B), E(B) the kind's expected
    /// tests per find.
    Twins(u64),
    /// A time budget of this many wall seconds: N_needed = seconds × threads / t.
    Seconds(f64),
}

impl Need {
    /// f = min(1, N_needed / survivors) after a stage to `b`, for finds of `kind`.
    fn factor(&self, kind: &dyn Kind, ln_n: f64, b: u64, survivors: u64, threads: usize, t: f64) -> f64 {
        let needed = match *self {
            Need::All => return 1.0,
            Need::Twins(r) => r as f64 * kind.tests_per_find(ln_n, b),
            Need::Seconds(x) => x * threads as f64 / t,
        };
        if survivors == 0 {
            1.0
        } else {
            (needed / survivors as f64).min(1.0)
        }
    }
}

/// The test time the automatic depth rule weighs a removal at, in thread-seconds: the measured single-thread time
/// `t_test` on the processor; with a device's rate (tests per second) its wall seconds per test times the threads,
/// since a removal saves 1 / rate of wall time and the sieve's stages, counted in thread-seconds, spread over all the
/// threads (the sieve runs before the tests, so its wall time adds to the hunt's; the processor is not idle while
/// the device tests, as `staged_loop` prepares and judges batches then). 0.8.0; before, 1 / rate, which valued a
/// removal at 1/threads of its worth.
pub fn sieve_test_time(t_test: f64, device_rate: Option<f64>, threads: usize) -> f64 {
    match device_rate {
        Some(r) => crate::costdepth::card_value(r, threads),
        None => t_test,
    }
}

/// Sieve a fresh sieve by `rule` (see the module notes); `t` is the measured test time used by `Auto`.
fn run_sieve(
    plan: &Plan,
    sieve: &mut AnySieve,
    rule: &DepthRule,
    threads: usize,
    t: f64,
    need: Need,
    log: &mut dyn FnMut(&StageRec),
) -> Result<Vec<StageRec>> {
    let mut stages = Vec::new();
    // A fresh sieve holds every candidate; survivors after a stage = candidates − everything removed so far.
    let mut left = plan.candidates;
    match *rule {
        DepthRule::Fixed(b) => {
            if b > sieve.depth() {
                let st = sieve.sieve_to(b, threads)?;
                left -= st.removed;
                let s = StageRec::of(&st, threads, left);
                log(&s);
                stages.push(s);
            }
        }
        DepthRule::Auto => {
            let mut b = AUTO_START;
            while b <= AUTO_CAP && plan.n_min_minus_1 > b {
                let st = sieve.sieve_to(b, threads)?;
                left -= st.removed;
                let mut s = StageRec::of(&st, threads, left);
                let f = need.factor(plan.kind, plan.ln_n, b, left, threads, t);
                s.value_factor = Some(f);
                log(&s);
                let cost = s.thread_seconds_per_removed.unwrap_or(f64::INFINITY);
                stages.push(s);
                if cost > t * f {
                    break;
                }
                b *= 2;
            }
        }
    }
    Ok(stages)
}

/// Result of `sieve_only`.
pub struct SieveReport {
    pub t_samples: Vec<f64>,
    pub t_test: f64,
    pub stages: Vec<StageRec>,
    pub depth: u64,
    pub survivors: u64,
    pub expected_tests_per_twin: f64,
    /// ln N at the middle of the range.
    pub ln_n: f64,
    /// The reduction the test time was measured with (automatic depth only): `reduce` as given, or for `Auto` the
    /// method `hunt` would resolve to for a new tag (first candidate).
    pub reduce: Option<Reduce>,
}

/// Size, time (for automatic depth) and sieve, without testing. Used by `kt sieve`. Under automatic depth the test
/// time is measured with `reduce`, `Auto` resolved as `hunt` resolves it, so the depth matches a hunt's.
pub fn sieve_only(
    t: &Target,
    rule: DepthRule,
    threads: usize,
    need: Need,
    reduce: Reduce,
    log: &mut dyn FnMut(&StageRec),
) -> Result<SieveReport> {
    sieve_only_for(t, crate::kind::twin(), rule, threads, need, reduce, log)
}

/// [`sieve_only`] for a hunt of `kind`: its members are sieved, and the test time is that of the test its hunt runs
/// first (for a kind other than twin, the checked test of its first member).
pub fn sieve_only_for(
    t: &Target,
    kind: &'static dyn Kind,
    rule: DepthRule,
    threads: usize,
    need: Need,
    reduce: Reduce,
    log: &mut dyn FnMut(&StageRec),
) -> Result<SieveReport> {
    let plan = plan_for(t, kind)?;
    let reduce = match (rule, reduce) {
        (DepthRule::Fixed(_), _) => None,
        (DepthRule::Auto, Reduce::Auto) => Some(resolve_for_hunt(&plan)?),
        (DepthRule::Auto, r) => Some(r),
    };
    let t_samples = match reduce {
        Some(r) => measure_test(&plan, 3, r, !kind.plain_order())?,
        None => Vec::new(),
    };
    let t_test = median(&t_samples);
    let mut sieve = plan.new_sieve()?;
    let stages = run_sieve(&plan, &mut sieve, &rule, threads, t_test, need, log)?;
    let depth = sieve.depth();
    Ok(SieveReport {
        t_samples,
        t_test,
        stages,
        depth,
        survivors: sieve.survivors().len() as u64,
        expected_tests_per_twin: kind.tests_per_find(plan.ln_n, depth),
        ln_n: plan.ln_n,
        reduce,
    })
}

/// The depth the automatic rule would reach, worked out without sieving the hunt's range ([`predict_depth`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DepthPrediction {
    /// The bound B of the last stage the rule would run.
    pub depth: u64,
    /// The survivors expected after it.
    pub survivors: f64,
    /// Thread-seconds per candidate and per 1/p of the stage's primes (the marking), and per prime and member (the
    /// roots), as measured on two small samples of the range.
    pub mark_cost: f64,
    pub root_cost: f64,
    /// Wall seconds the two samples took.
    pub seconds: f64,
}

/// Candidates of the first sample of [`predict_depth`] (the marking cost), at most.
pub const PREDICT_SAMPLE: u64 = 1 << 22;

/// The automatic depth rule (see the module notes) as a function of the test time `t` (single-thread seconds per
/// test, or 1 / the device's tests per second) without sieving the hunt's range: two small samples of the range
/// are sieved and timed, and the stages of the rule are then worked out from them.
///
/// The model: a stage from B/2 to B on n candidates takes c_mark · n · k · Σ 1/p + c_root · k · π(stage)
/// thread-seconds (k members; Σ 1/p ≈ ln(ln B / ln(B/2)) over the stage's primes, π(stage) ≈ B / (2 ln(0.75 B)) of
/// them), and leaves S(B) = S(2^16) · (ln 2^16 / ln B)^k survivors (Mertens's theorem for k classes per prime). The
/// first sample (at most [`PREDICT_SAMPLE`] candidates of the range, sieved to 2^16) gives S(2^16) per candidate and,
/// with c_root, c_mark; the second (4,096 candidates sieved from 2^16 to 2^22, where the roots dominate) gives
/// c_root. Each sample's thread-seconds are its wall seconds times the workers it kept busy
/// ([`crate::sieve::stage_workers`]). The rule then stops after the first stage whose thread-seconds per removed
/// candidate (counted as the hunt counts them: wall seconds times all threads) exceed t·f, as the hunt does, f from
/// `need`. The real sieve's depth may differ by a stage or so; a hunt's own figure is the one its record keeps.
pub fn predict_depth(t: &Target, kind: &'static dyn Kind, threads: usize, t_test: f64, need: Need) -> Result<DepthPrediction> {
    let started = Instant::now();
    let plan = plan_for(t, kind)?;
    let k = kind.members().len() as f64;
    let threads = threads.max(1);
    let sample = |count: u64| -> Result<Plan> {
        let mode = match &t.mode {
            ModeSpec::Record { k_bits, exact, .. } => ModeSpec::Record { k_bits: *k_bits, k_count: Some(count), exact: *exact },
            ModeSpec::Family { k, label, c_lo, .. } => {
                let lo = c_lo.unwrap_or(1);
                ModeSpec::Family { k: k.clone(), label: label.clone(), c_lo: Some(lo), c_hi: Some(lo + count) }
            }
        };
        plan_for(&Target { mode, digits: t.digits, seed: t.seed }, kind)
    };
    let first = AUTO_START;
    if plan.n_min_minus_1 <= first {
        return Ok(DepthPrediction { depth: 0, survivors: plan.candidates as f64, mark_cost: 0.0, root_cost: 0.0, seconds: 0.0 });
    }
    // The thread-seconds of a stage over the primes of [lo, hi) that took `secs` of wall time: the workers it kept
    // busy times the time. (Until 0.3.0 every sample was counted as `threads` workers busy, though the root sample
    // of 2^16 to 2^20 is cut into 3 pieces and the marking sample into 1: the costs came out 4 and 12 times too
    // high on 12 threads, and the predicted depth one or two stages short of the hunt's.)
    let busy = |lo: u64, hi: u64, secs: f64| secs * crate::sieve::stage_workers(lo, hi, threads);
    // The roots: 4,096 candidates from 2^16 to 2^22.
    let small = sample(4096.min(plan.candidates))?;
    let mut s = small.new_sieve()?;
    s.sieve_to(first, threads)?;
    let to = (first << 6).min(AUTO_CAP);
    let root_cost = if small.n_min_minus_1 > to {
        let st = s.sieve_to(to, threads)?;
        let primes = (crate::primes_in(3, to).len() - crate::primes_in(3, first).len()) as f64;
        busy(first, to, st.seconds) / (k * primes)
    } else {
        0.0
    };
    // The marking: up to PREDICT_SAMPLE candidates to 2^16.
    let n_a = PREDICT_SAMPLE.min(plan.candidates);
    let big = sample(n_a)?;
    let mut s = big.new_sieve()?;
    let st = s.sieve_to(first, threads)?;
    let surv_a = n_a.saturating_sub(st.removed).max(1) as f64;
    let first_primes = crate::primes_in(3, first);
    let inv: f64 = first_primes.iter().map(|&p| 1.0 / p as f64).sum();
    let mark_cost =
        ((busy(3, first, st.seconds) - root_cost * k * first_primes.len() as f64) / (n_a as f64 * k * inv)).max(0.0);
    // The stages of the rule on the whole range.
    let n = plan.candidates as f64;
    let s16 = n * surv_a / n_a as f64;
    let ln16 = (first as f64).ln();
    let survivors_at = |b: u64| s16 * (ln16 / (b as f64).ln()).powf(k);
    let (mut b, mut prev) = (first, n);
    let mut depth = 0;
    let mut left = n;
    while b <= AUTO_CAP && plan.n_min_minus_1 > b {
        let (lo, hi) = if b == first { (3.0f64, b as f64) } else { (b as f64 / 2.0, b as f64) };
        let (sum_inv, count) = if b == first {
            (inv, first_primes.len() as f64)
        } else {
            ((hi.ln() / lo.ln()).ln(), hi / (2.0 * (0.75 * hi).ln()))
        };
        // The hunt counts a stage's wall seconds times all its threads, so a stage that keeps fewer of them busy
        // (the first) is counted as the hunt counts it.
        let (lo_p, hi_p) = if b == first { (3, b) } else { (b / 2, b) };
        let work = mark_cost * n * k * sum_inv + root_cost * k * count;
        let cost_thread_s = work * threads as f64 / crate::sieve::stage_workers(lo_p, hi_p, threads);
        left = if b == first { s16 } else { survivors_at(b) };
        let removed = prev - left;
        depth = b;
        let f = need.factor(kind, plan.ln_n, b, left as u64, threads, t_test);
        let cost = if removed > 0.0 { cost_thread_s / removed } else { f64::INFINITY };
        if cost > t_test * f {
            break;
        }
        prev = left;
        b *= 2;
    }
    Ok(DepthPrediction { depth, survivors: left, mark_cost, root_cost, seconds: started.elapsed().as_secs_f64() })
}

/// `kt time`: the forms used and the single-thread seconds of 3 LLR and 3 Proth tests at a size. With Vfft the
/// tests run in 3 full groups and each figure is the seconds per number of a group.
pub struct TimeReport {
    pub forms: Vec<Form>,
    pub llr: Vec<f64>,
    pub proth: Vec<f64>,
    /// The reduction used (`auto` resolved on the first form).
    pub reduce: Reduce,
    /// FFT counts of all the tests timed.
    pub stats: ArithStats,
}

impl TimeReport {
    pub fn llr_median(&self) -> f64 {
        median(&self.llr)
    }
    pub fn proth_median(&self) -> f64 {
        median(&self.proth)
    }
}

/// Time 3 LLR and 3 Proth tests on numbers of `digits` digits. Without `k`: K = 2^40 − 1, 2^40 − 3, … at the
/// record-mode m for 40-bit K. With `k`: K = k normalised, K + 2, K + 4, … at the smallest m giving `digits`
/// digits. Only forms whose two sides have no factor 3 or 5 are timed. `reduce` chooses the reduction; `auto` is
/// resolved on the first such form (not timed). With Vfft, 3 full groups of such forms are timed ([`group_of`]).
pub fn time_size(k: Option<&Integer>, digits: u64, reduce: Reduce) -> Result<TimeReport> {
    let (mut kk, m, step): (Integer, u32, i32) = match k {
        None => ((Integer::from(1u32) << 40u32) - 1u32, record_sizing(digits, 40), -2),
        Some(k) => {
            let f = Form::normalise(k.clone(), 0)?;
            let mut m = 2u32;
            while (Form { k: f.k.clone(), m }).digits() < digits {
                m += 1;
            }
            (f.k, m, 2)
        }
    };
    let mut rep =
        TimeReport { forms: Vec::new(), llr: Vec::new(), proth: Vec::new(), reduce, stats: ArithStats::default() };
    for _ in 0..1000 {
        if kk < 1 {
            break;
        }
        let form = Form { k: kk.clone(), m };
        let n = form.k.clone() << m;
        if free_of_3_and_5(&(n.clone() - 1u32)) && free_of_3_and_5(&(n + 1u32)) {
            form.check_proth_range()?;
            if rep.reduce == Reduce::Auto {
                rep.reduce = resolve_auto(&form);
            }
            rep.forms.push(form);
            let group = group_of(rep.reduce);
            if rep.forms.len() == 3 * group {
                for g in rep.forms.chunks(group) {
                    let (tl, sl) = time_minus(g, rep.reduce, false, true)?;
                    let (tp, sp) = time_plus(g, rep.reduce)?;
                    rep.llr.push(tl);
                    rep.proth.push(tp);
                    rep.stats.add(&sl);
                    rep.stats.add(&sp);
                }
                return Ok(rep);
            }
        }
        kk += step;
    }
    Err("no form to time found".into())
}

// ---------------------------------------------------------------------------------------------------------
// Files.

fn tmp_of(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

pub(crate) fn rename_retry(from: &Path, to: &Path) -> Result<()> {
    // Windows can refuse a rename for a moment (virus scanner, indexer): retry for about 10 s.
    let mut tries = 0;
    loop {
        match std::fs::rename(from, to) {
            Ok(()) => return Ok(()),
            Err(_) if tries < 200 => {
                tries += 1;
                std::thread::sleep(std::time::Duration::from_millis(50));
            }
            Err(e) => return Err(format!("rename {} to {}: {e}", from.display(), to.display())),
        }
    }
}

/// Write `path.tmp`, flush it to disk, then rename it over `path`. On a failed write the file at `path` is as it
/// was and the part written is removed; a full disk gives an error that begins with
/// [`crate::progress::DISK_FULL`] (its code is `disk_full`). The test hook KT_TEST_DISK_FULL
/// ([`crate::progress::disk_full_hook`]) makes the write of one file fail so.
pub fn write_atomic(path: &Path, data: &[u8]) -> Result<()> {
    use std::io::Write;
    let tmp = tmp_of(path);
    let io = |e: std::io::Error| crate::progress::io_message(&format!("write {}", tmp.display()), &e);
    let written = (|| -> std::io::Result<()> {
        if let Some(e) = crate::progress::disk_full_hook(path) {
            return Err(e);
        }
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(data)?;
        f.sync_all()
    })();
    if let Err(e) = written {
        let _ = std::fs::remove_file(&tmp);
        return Err(io(e));
    }
    rename_retry(&tmp, path)
}

/// `table:D`: the run 1 best k of D digits, `json["sizes"][str(D)]["k"]` in `results/kt_record.json`.
pub fn table_k(path: &Path, digits: u64) -> Result<Integer> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    table_k_text(&text, &path.display().to_string(), digits)
}

/// [`table_k`] from the text of the table; `source` names it in errors.
pub fn table_k_text(text: &str, source: &str, digits: u64) -> Result<Integer> {
    let v: serde_json::Value = serde_json::from_str(text).map_err(|e| format!("{source}: {e}"))?;
    let k = v["sizes"][digits.to_string()]["k"].as_str().ok_or_else(|| format!("{source}: no table k for {digits} digits"))?;
    k.parse().map_err(|e| format!("table k {k}: {e}"))
}

/// Write the certificate of a twin to `path`, read it back and re-check it. Ok only if the file exists, parses,
/// names the same K and m and passes `verify_certificate`; otherwise the file is renamed `<path>.failed` (if it
/// was written) and an error is returned. Only an Ok here allows a twin to be called proven.
pub fn prove_twin(form: &Form, proth_base: u32, llr_x: u32, seconds: f64, path: &Path) -> Result<Certificate> {
    let cert = Certificate::new(form, proth_base, llr_x, seconds);
    write_atomic(path, cert.to_text().as_bytes())?;
    let back = std::fs::read_to_string(path)
        .map_err(|e| e.to_string())
        .and_then(|s| Certificate::from_text(&s));
    match back {
        Ok(c) if c.k == form.k && c.m == form.m && verify_certificate(&c) => Ok(c),
        other => {
            let mut failed = path.as_os_str().to_owned();
            failed.push(".failed");
            let _ = rename_retry(path, Path::new(&failed));
            Err(match other {
                Err(e) => format!("certificate {} unreadable: {e}", path.display()),
                Ok(_) => format!("certificate {} does not verify", path.display()),
            })
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// The record.

/// Settings that must match to resume a tag.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Settings {
    pub mode: String,
    /// Family mode: k (decimal).
    pub k: Option<String>,
    /// Record mode: bits of K.
    pub k_bits: Option<u32>,
    pub digits: u64,
    /// Record mode: m.
    pub m: Option<u32>,
    /// Family mode: e (N = k·c²·4^e).
    pub e: Option<u32>,
    /// [range_lo, range_hi): odd K (record) or c (family).
    pub range_lo: u64,
    pub range_hi: u64,
    pub seed: u64,
    /// "auto" or the fixed bound B.
    pub depth: String,
    /// Reduction asked for: "special", "generic", "fft" or "auto". Records written before the option existed used
    /// the generic reduction.
    #[serde(default = "reduce_before_option")]
    pub reduce: String,
    /// The reduction the tests use: `reduce`, or for "auto" the method chosen when the tag was made. Empty in a
    /// record written before the field existed; `hunt` then fills in `reduce`.
    #[serde(default)]
    pub reduce_resolved: String,
    /// Record mode: m was sized so that every K of the range gives exactly `digits` digits. False in records
    /// written before the option existed.
    #[serde(default)]
    pub exact_digits: bool,
    /// The order of the tests: "plain" or "checked" (see [`Chain`]). Records written before the option existed
    /// used the plain order.
    #[serde(default = "chain_before_option")]
    pub chain: String,
    /// The kind of search ([`crate::kind`]); absent (None) for the twin kind, so twin records are as before kinds
    /// existed, and a record without it is a twin record.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
    /// The level n of a hunt of the base family ([`crate::basehunt`]), whose range is one of b; absent (None) in the
    /// records of K·2^m ± 1, so that they are as before.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n: Option<u32>,
}

fn reduce_before_option() -> String {
    Reduce::Generic.name().into()
}

fn chain_before_option() -> String {
    Chain::Plain.name().into()
}

/// The order of a hunt's tests. `Plain`: LLR on the −1 side, with spot checks for Fft and Vfft. `Checked` (Vfft
/// only): a Fermat test with the Gerbicz check first, the LLR test only for probable primes (see the module
/// notes). `Auto`: the stored order of an existing tag, and [`Chain::for_new_tag`] for a new one.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Chain {
    #[default]
    Auto,
    Plain,
    Checked,
}

impl Chain {
    pub fn name(self) -> &'static str {
        match self {
            Chain::Auto => "auto",
            Chain::Plain => "plain",
            Chain::Checked => "checked",
        }
    }

    pub fn parse(s: &str) -> Result<Chain> {
        match s {
            "auto" => Ok(Chain::Auto),
            "plain" => Ok(Chain::Plain),
            "checked" => Ok(Chain::Checked),
            _ => Err(format!("unknown chain {s:?} (plain, checked or auto)")),
        }
    }

    /// The order a new tag gets under `Auto`, for its resolved reduction: `Checked` for Vfft (T31: every −1 test
    /// covered, at 1.002 times the −1 tests per second of the plain order with spot checks, on the whole PC at
    /// 5,000 and 10,000 digits), `Plain` for the others. A Vfft hunt that the vertical chain does not take runs
    /// as Fft and gets `Plain`.
    pub fn for_new_tag(reduce: Reduce) -> Chain {
        if reduce == Reduce::Vfft {
            Chain::Checked
        } else {
            Chain::Plain
        }
    }
}

/// A find of the hunt, proved: a twin pair for the twin kind, else the find of the record's kind (for `proth` and
/// `riesel` a single prime, for `sophie` a pair, …). The record keeps the name `twins` for the list of finds of
/// every kind.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Twin {
    /// Odd K (decimal) of the pair K·2^m ∓ 1 (of the find's members).
    pub k: String,
    pub m: u32,
    /// Family mode: c.
    pub c: Option<u64>,
    /// Decimal digits of the find's largest member ([`Kind::digits`]): of K·2^m + 1 for twin, riesel and proth.
    pub digits: u64,
    /// Certificate path relative to the results folder.
    pub cert: String,
    /// Seconds of the two tests.
    pub seconds: f64,
    /// Position in the test order.
    pub index: u64,
    pub status: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Rejected {
    pub k: String,
    pub m: u32,
    pub index: u64,
    pub reason: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Session {
    pub started_utc: String,
    pub threads: usize,
    pub tests_minus: u64,
    pub seconds: f64,
    pub stop: String,
    /// Candidates per batch in this session.
    #[serde(default)]
    pub batch: usize,
    /// Spot-check interval N of this session (0: none, or not an Fft hunt).
    #[serde(default)]
    pub spot_check: u64,
    /// Vector level of the FFT passes in this session (`KT_SIMD`, T20): "avx512", "avx2" or "scalar"; empty when
    /// not an Fft hunt (or in records written before T20).
    #[serde(default)]
    pub simd: String,
    /// The device the −1 tests of this session ran on: "cpu" or the card's name. Records written before the field
    /// existed ran on the processor.
    #[serde(default = "device_before_field")]
    pub device: String,
    /// Hunts of the base family on a card (from 0.6.0): the Fermat tests of this session the card made and decided,
    /// and those it handed to the processor (a flagged digit or a failed check, tested again with GMP, or a b outside
    /// the card's bound). From 0.7.0 every member's tests count: the first member's of each survivor and, for
    /// `cyclo`, those of its −1 member after a proved +1 member; in 0.6.0 the first member's only. Absent for every
    /// other session.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub card_tests: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub card_to_processor: Option<u64>,
    /// 0.8.0, hunts of the base, sparse and spiral families: what `--device auto` chose for this session, both rates
    /// and why ([`crate::autodevice::DeviceChoice`]). Absent for `--device cpu` and `gpu` and in older records.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device_choice: Option<crate::autodevice::DeviceChoice>,
}

fn device_before_field() -> String {
    "cpu".into()
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HuntRecord {
    pub format: String,
    pub tag: String,
    pub settings: Settings,
    /// How k was given (family mode), e.g. "table:3".
    pub k_label: Option<String>,
    pub depth_rule: String,
    pub threads: usize,
    pub twins_target: Option<u64>,
    /// Digits of K·2^m + 1 for the first and last candidate of the range.
    pub pair_digits: [u64; 2],
    pub candidates: u64,
    pub sieve_file: String,
    pub sieve_stages: Vec<StageRec>,
    pub depth: u64,
    pub sieve_seconds: f64,
    pub t_test: f64,
    pub t_test_samples: Vec<f64>,
    /// 0.8.0: `t_test` was estimated from part of a test (one whole test on one thread would take longer than
    /// [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`]), so `t_test_samples` is empty. Left out when false; older
    /// records read as false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub t_test_estimated: bool,
    pub survivors: u64,
    pub expected_tests_per_twin: f64,
    pub next_index: u64,
    /// Tests of −1 members (in a twin hunt one per position applied), tests of +1 members, and −1 members found
    /// prime, over all sessions.
    pub tests_minus: u64,
    pub tests_plus: u64,
    pub minus_primes: u64,
    /// The finds (see [`Twin`]).
    pub twins: Vec<Twin>,
    pub rejected: Vec<Rejected>,
    pub test_seconds: f64,
    pub total_seconds: f64,
    pub status: String,
    pub sessions: Vec<Session>,
    /// FFT squares redone with GMP (error above 0.25), over all tests of all sessions.
    #[serde(default)]
    pub fft_fallbacks: u64,
    /// Largest round-off error among the accepted FFT squares (0 when not an Fft hunt).
    #[serde(default)]
    pub max_fft_error: f64,
    /// −1 composites found by Fft and tested again with Special, and how many of those disagreed.
    #[serde(default)]
    pub spot_checks: u64,
    #[serde(default)]
    pub spot_disagreements: u64,
    /// +1 composites (Proth composite after a prime −1 side) found by Fft and tested again with Special (every
    /// one), and how many of those disagreed.
    #[serde(default)]
    pub plus_checks: u64,
    #[serde(default)]
    pub plus_disagreements: u64,
    /// Checked order: −1 tests whose chain reached its Gerbicz check, and how many of those checks failed (the
    /// number was then tested again with GMP).
    #[serde(default)]
    pub gerbicz_checks: u64,
    #[serde(default)]
    pub gerbicz_failures: u64,
    /// Checked order: −1 sides that passed the Fermat test, and how many of those the LLR test found composite
    /// (base-3 pseudoprimes).
    #[serde(default)]
    pub fermat_prp: u64,
    #[serde(default)]
    pub fermat_pseudoprimes: u64,
    /// The load trial of this tag (T47) and the setting it took; None where no trial ran. A resumed tag keeps
    /// the choice unless the user sets the threads or the vector level.
    #[serde(default)]
    pub trial: Option<Trial>,
    /// The device of the session that made the tag, with its trial and rate (the test time of the depth rule); None
    /// when the processor made it.
    #[serde(default)]
    pub device: Option<DeviceReport>,
    /// 0.8.0: the test time, in thread-seconds, that `--depth auto` weighed a removal at when the tag was sieved (on a
    /// card its seconds per test times the threads; for the base family with the later members' tests added). Left
    /// out for a fixed depth and in records made before 0.8.0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sieve_value: Option<f64>,
    /// 0.8.0: what `--device auto` chose for the session that made the tag (hunts of the base, sparse and spiral
    /// families), as in its session. Absent for a tag made with `--device cpu` or `gpu` and in older records.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device_choice: Option<crate::autodevice::DeviceChoice>,
    /// The windows of K after the first, in the order the hunt reached them (see the module notes, **Windows**);
    /// the last one is the current window. Empty (and left out of the file) while the hunt is in its first window,
    /// whose facts are the fields above; a record without the field is in its first window.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub windows: Vec<WindowRec>,
}

/// A window of K after the first: its number, its range, where its tests begin, and its sieve.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WindowRec {
    /// 1 for the second window, 2 for the third, …
    pub window: u64,
    /// [range_lo, range_hi): the odd K of the window.
    pub range_lo: u64,
    pub range_hi: u64,
    /// Odd K in the range.
    pub candidates: u64,
    /// The test position of the window's first survivor: `next_index` when the window was begun. Positions go on
    /// counting across windows, so a position names one test of the tag.
    pub first_index: u64,
    /// The window's sieve file, relative to the results folder (removed once the next window's file is written).
    pub sieve_file: String,
    pub sieve_stages: Vec<StageRec>,
    pub depth: u64,
    pub sieve_seconds: f64,
    pub survivors: u64,
}

impl HuntRecord {
    /// The current window: 0 for the first.
    pub fn window(&self) -> u64 {
        self.windows.last().map_or(0, |w| w.window)
    }

    /// The test position of the current window's first survivor.
    pub fn window_start(&self) -> u64 {
        self.windows.last().map_or(0, |w| w.first_index)
    }

    /// The current window's survivors.
    pub fn window_survivors(&self) -> u64 {
        self.windows.last().map_or(self.survivors, |w| w.survivors)
    }

    /// The current window's sieve file, relative to the results folder.
    pub fn window_sieve_file(&self) -> &str {
        self.windows.last().map_or(&self.sieve_file, |w| &w.sieve_file)
    }

    /// The current window's sieve depth.
    pub fn window_depth(&self) -> u64 {
        self.windows.last().map_or(self.depth, |w| w.depth)
    }

    /// The record's kind: the stored one, or "twin" for a record without a kind field.
    pub fn kind_name(&self) -> &str {
        self.settings.kind.as_deref().unwrap_or("twin")
    }

    /// Tests of the kind's first member over all sessions, one per position applied: `tests_minus` in a twin
    /// record, `next_index` in the others (whose first member may be a +1 member).
    pub fn first_tests(&self) -> u64 {
        if self.settings.kind.is_none() {
            self.tests_minus
        } else {
            self.next_index
        }
    }

    /// Tests of the kind's later members over all sessions (each only after the members before it were found
    /// prime): the +1 tests of a twin record; none in a record of a single kind. `--max-tests` does not count them.
    pub fn later_tests(&self) -> u64 {
        (self.tests_minus + self.tests_plus).saturating_sub(self.first_tests())
    }

    /// The kind's first member found prime over all sessions: `minus_primes` in a twin record; in the others (which
    /// run the checked order) the probable primes of the first member less those its proof found composite.
    pub fn first_primes(&self) -> u64 {
        if self.settings.kind.is_none() {
            self.minus_primes
        } else {
            self.fermat_prp.saturating_sub(self.fermat_pseudoprimes)
        }
    }
}

/// The counters a position adds to a record as its results are applied, so that a position applied in part (its
/// certificate could not be written on a full disk) can be taken back whole: it is then not counted as tested, and
/// a resume tests it again and counts it once.
#[derive(Clone, Copy)]
struct PositionCounts {
    next_index: u64,
    tests: [u64; 3],
    checks: [u64; 4],
    fft: (u64, f64),
    checked: [u64; 4],
}

impl PositionCounts {
    fn of(r: &HuntRecord) -> PositionCounts {
        PositionCounts {
            next_index: r.next_index,
            tests: [r.tests_minus, r.tests_plus, r.minus_primes],
            checks: [r.spot_checks, r.spot_disagreements, r.plus_checks, r.plus_disagreements],
            fft: (r.fft_fallbacks, r.max_fft_error),
            checked: [r.gerbicz_checks, r.gerbicz_failures, r.fermat_prp, r.fermat_pseudoprimes],
        }
    }

    fn restore(self, r: &mut HuntRecord) {
        r.next_index = self.next_index;
        [r.tests_minus, r.tests_plus, r.minus_primes] = self.tests;
        [r.spot_checks, r.spot_disagreements, r.plus_checks, r.plus_disagreements] = self.checks;
        (r.fft_fallbacks, r.max_fft_error) = self.fft;
        [r.gerbicz_checks, r.gerbicz_failures, r.fermat_prp, r.fermat_pseudoprimes] = self.checked;
    }
}

pub fn read_record(path: &Path) -> Result<HuntRecord> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))
}

pub(crate) fn write_record(path: &Path, rec: &HuntRecord) -> Result<()> {
    let text = serde_json::to_string_pretty(rec).map_err(|e| e.to_string())?;
    write_atomic(path, text.as_bytes())
}

pub(crate) fn settings_diff(a: &Settings, b: &Settings) -> String {
    let (va, vb) = (serde_json::to_value(a).unwrap(), serde_json::to_value(b).unwrap());
    let (oa, ob) = (va.as_object().unwrap(), vb.as_object().unwrap());
    // A key on one side only (the kind) shows as null on the other.
    let null = serde_json::Value::Null;
    let keys: std::collections::BTreeSet<&String> = oa.keys().chain(ob.keys()).collect();
    keys.into_iter()
        .filter(|k| oa.get(*k) != ob.get(*k))
        .map(|k| format!("{k}: stored {}, asked {}", oa.get(k).unwrap_or(&null), ob.get(k).unwrap_or(&null)))
        .collect::<Vec<_>>()
        .join("; ")
}

// ---------------------------------------------------------------------------------------------------------
// The hunt.

/// The size from which a batch on the card is saved in its middle ([`HuntConfig::part_digits`]): there a batch takes
/// minutes (about 125 s for 32 numbers at 200,700 digits, 380 s for 8 at 500,000).
pub const PART_DIGITS: u64 = 200_000;
/// The least time between two saves in the middle of a batch, seconds ([`HuntConfig::part_secs`]).
pub const PART_SECS: f64 = 60.0;

pub struct HuntConfig {
    pub target: Target,
    /// What is searched for ([`crate::kind`]); the twin kind by default. Stored in the record of a new tag (as
    /// nothing for twin), and a resume with another kind is refused.
    pub kind: &'static dyn Kind,
    pub depth: DepthRule,
    pub threads: usize,
    /// Stop when this many proven twins (finds of the kind) are in the record (all sessions).
    pub twins: Option<u64>,
    /// Stop (at a batch boundary) after this many seconds of this session.
    pub max_seconds: Option<f64>,
    /// Stop after this many −1 tests in total (all sessions), exactly.
    pub max_tests: Option<u64>,
    pub tag: String,
    pub results: PathBuf,
    /// Candidates per batch; None: about 10 s of wall time, threads × 10 / t_test, within [threads, 4096].
    pub batch: Option<usize>,
    /// Reduction of the Proth and LLR squarings; Auto is resolved for a new tag (stored in the settings; a resume
    /// must resolve to the same method).
    pub reduce: Reduce,
    /// The order of the tests (see [`Chain`]); stored for a new tag, and a resume must agree with the stored one.
    pub chain: Chain,
    /// With a resolved Fft or Vfft in the plain order: re-test with Special the −1 composites at test positions
    /// i ≡ 0 (mod N); 0 disables.
    pub spot_check: u64,
    pub progress_secs: f64,
    pub checkpoint_secs: f64,
    pub verbose: bool,
    /// The rule of T47: a new record hunt that `auto` gives to the own transform runs a load trial before the
    /// sieve and tests with the lanes and threads it picks (the sieve keeps `threads`); a resumed tag keeps its
    /// stored choice. Off is the default of this struct; `kt hunt` turns it on (T48), and off again when the
    /// user sets `--threads` or `KT_SIMD`. Off: all `threads` test at the process's level.
    pub lane_trial: bool,
    /// Seconds each setting of the load trial runs.
    pub trial_secs: f64,
    /// The device the tests run on, as its trial found it: for a new tag the test time is 1 / its tests per second
    /// (no test is timed on the processor and no load trial runs), and the report goes into the record. With the
    /// device handed in, the checked order needs no processor vector chain for the size (a new tag, and its resume).
    /// Not a setting: a resume may run on another device.
    pub device_report: Option<DeviceReport>,
    /// What `--device auto` chose for a hunt of the base, sparse or spiral family, and why ([`crate::autodevice`]):
    /// the session keeps it, and so does the record of a tag it makes. None: no choice was made (`--device cpu` or
    /// `gpu`, a hunt made in code, the kinds of K·2^m ± 1).
    pub device_choice: Option<crate::autodevice::DeviceChoice>,
    /// The processor's single-thread test times `--device auto` took for a hunt of the base family, handed on so
    /// that a new tag on the processor does not time the same tests again (its `t_test` and its path). None: the
    /// hunt times them itself.
    pub base_timed: Option<crate::basehunt::BaseTimed>,
    /// From this many digits ([`PART_DIGITS`]) a batch on a staged device (a card) is saved in its middle to
    /// `<results>/<tag>.batch`, at points where its check has just passed and at least `part_secs` seconds apart
    /// ([`PART_SECS`]; zero: at every passed check), and a stop asked for (Ctrl+C, the time cap) ends that batch at
    /// its next passed check. Tests lower both.
    pub part_digits: u64,
    pub part_secs: f64,
    /// Whether a record hunt goes on in the next window of K when the survivors of its window are all tested and
    /// no target or cap is reached (see the module notes, **Windows**). None: yes when the program chose the
    /// window (no `k_count`), no when the user gave `k_count`. Not a setting: it may change on resume. Family
    /// hunts have one range: Some(true) is refused for them.
    pub next_window: Option<bool>,
    /// The hunt's progress output ([`crate::progress`]): its JSON events, its human lines (on standard error when the
    /// events are JSON) and its status file. None (the default): the human lines on standard output as `println!`,
    /// no events and no status file.
    pub progress: Option<Arc<crate::progress::Progress>>,
    /// A hunt of the base family (b at a fixed level n; [`crate::basehunt`]) instead of K·2^m ± 1: its kind and the
    /// level and range of b asked for. None (the default): a hunt of `kind`. Then `kind`, `reduce`, `chain`,
    /// `spot_check`, `lane_trial`, `device_report` and the part-batch settings do not apply; `target` gives the
    /// digits and the seed.
    pub base: Option<crate::basehunt::BaseSpec>,
    /// A hunt of the sparse family (roof and Gaussian Mersenne norms; [`crate::sparsehunt`]) instead of K·2^m ± 1: its
    /// kind and the level and range asked for. None (the default). As for `base`, only `target`, the depth, the
    /// threads, the stops and the progress apply.
    pub sparse: Option<crate::sparsehunt::SparseSpec>,
    /// A hunt of the spiral family (norms of Gaussian and Eisenstein integers near a power, proved by an elliptic
    /// curve; [`crate::spiralhunt`]) instead of K·2^m ± 1: its kind, L, b (and j) and range of a. None (the default).
    /// As for `base`, only `target`, the depth, the threads, the stops and the progress apply.
    pub spiral: Option<crate::spiralhunt::SpiralSpec>,
    /// Test-only fault injected at one test position (`spot_check_disagreement_stops`,
    /// `plus_side_checked_with_special`, `test_error_records_session`); for [`Fault::StopInSieve`] the number is
    /// a window.
    #[cfg(test)]
    pub fault: Option<(u64, Fault)>,
}

/// A test-only fault (see `HuntConfig::fault`): flip the −1 verdict of the fast method, flip its +1 verdict, make
/// the test return an error, or raise the stop request.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fault {
    FlipMinus,
    FlipPlus,
    Error,
    /// Raise the stop request once this position has been tested (as Ctrl+C would).
    Stop,
    /// Checked order: the Fermat test of this position says "probable prime" whatever it found (a composite
    /// there then stands for a base-3 pseudoprime).
    Prp,
    /// Raise the stop request when the sieve of this window begins (as Ctrl+C during that sieve would).
    StopInSieve,
}

impl HuntConfig {
    pub fn new(target: Target, tag: &str, results: &Path) -> HuntConfig {
        HuntConfig {
            target,
            kind: crate::kind::twin(),
            depth: DepthRule::Auto,
            threads: 1,
            twins: Some(1),
            max_seconds: None,
            max_tests: None,
            tag: tag.to_string(),
            results: results.to_path_buf(),
            batch: None,
            reduce: Reduce::default(),
            chain: Chain::Auto,
            spot_check: 100,
            progress_secs: 30.0,
            checkpoint_secs: 60.0,
            verbose: true,
            lane_trial: false,
            trial_secs: 1.0,
            device_report: None,
            device_choice: None,
            base_timed: None,
            part_digits: PART_DIGITS,
            part_secs: PART_SECS,
            next_window: None,
            progress: None,
            base: None,
            sparse: None,
            spiral: None,
            #[cfg(test)]
            fault: None,
        }
    }
}

/// The most members a kind may have (the registry's test checks every kind against it).
pub const MAX_MEMBERS: usize = 8;

/// The members of one candidate tested so far, in test order: (prime, x or a). Held in place, so that a candidate's
/// result needs no allocation.
#[derive(Clone, Copy, Default)]
struct Tested {
    n: usize,
    r: [(bool, u32); MAX_MEMBERS],
}

impl Tested {
    fn push(&mut self, prime: bool, tag: u32) {
        self.r[self.n] = (prime, tag);
        self.n += 1;
    }
    fn as_slice(&self) -> &[(bool, u32)] {
        &self.r[..self.n]
    }
}

struct Outcome {
    /// The kind's members in test order as far as they were tested: (prime, x or a). A member is tested only when
    /// those before it are prime; for a twin, (the −1 side, x) and, if that is prime, (the +1 side, a).
    members: Tested,
    seconds: f64,
    stats: ArithStats,
    /// Spot check made: the −1 results of Fft and of Special.
    spot: Option<(LlrResult, LlrResult)>,
    /// +1 check made (every Proth composite after a prime −1 side, with Fft): the results of Fft and of Special.
    plus_check: Option<(ProthResult, ProthResult)>,
    /// Checked order: the −1 side passed the Fermat test.
    prp: bool,
}

/// Test the candidate at test-order position `idx`: LLR, then Proth if the −1 side is prime; with a resolved Fft
/// and `spot` > 0, a −1 composite at a position ≡ 0 (mod spot) is tested again with Special; with a resolved Fft
/// every +1 composite (after a prime −1 side) is tested again with Special. `fault` (tests only) is applied when its
/// position is `idx`.
fn test_one(
    plan: &Plan,
    cand: u64,
    idx: u64,
    reduce: Reduce,
    spot: u64,
    fault: Option<(u64, Fault)>,
) -> Result<Outcome> {
    let t = Instant::now();
    let form = plan.form_of(cand)?;
    if cfg!(test) && fault == Some((idx, Fault::Error)) {
        return Err(format!("test fault: error at position {idx}"));
    }
    let (l, stats) = llr_with_stats(&form, reduce)?;
    after_minus(&form, idx, reduce, (l, stats, t.elapsed().as_secs_f64()), spot, fault)
}

/// Test the candidates at the test-order positions `idx0`, `idx0 + 1`, … as one group of a resolved Vfft: their
/// −1 sides side by side in the vertical chain, then each as in [`test_one`] (the group's time is shared equally).
/// One result per candidate, in order; an error of the group as a whole is the result of each of them.
fn test_group(plan: &Plan, cands: &[u64], idx0: u64, spot: u64, fault: Option<(u64, Fault)>) -> Vec<Result<Outcome>> {
    let t = Instant::now();
    let forms: Result<Vec<Form>> = cands.iter().map(|&c| plan.form_of(c)).collect();
    let (forms, minus) = match forms.and_then(|fs| llr_batch(&fs).map(|r| (fs, r))) {
        Ok(x) => x,
        Err(e) => return cands.iter().map(|_| Err(e.clone())).collect(),
    };
    let share = t.elapsed().as_secs_f64() / cands.len() as f64;
    forms
        .iter()
        .zip(minus)
        .enumerate()
        .map(|(j, (form, (l, stats)))| {
            let idx = idx0 + j as u64;
            if cfg!(test) && fault == Some((idx, Fault::Error)) {
                return Err(format!("test fault: error at position {idx}"));
            }
            after_minus(form, idx, Reduce::Vfft, (l, stats, share), spot, fault)
        })
        .collect()
}

/// The candidates at the test-order positions `idx0`, `idx0 + 1`, … as one batch of the checked order: the
/// checked Fermat tests of their first members (the −1 sides of twins) by `device` in one call; then on `pool`, for
/// a probable prime the members' tests with Special ([`follow_up`]). One result per candidate, in order, as
/// [`test_group`]; an error of the device is the result of each of them. Each candidate's seconds are its share
/// of the device's wall time, plus its own follow-up.
fn test_batch_checked(
    device: &dyn FermatDevice,
    pool: &rayon::ThreadPool,
    plan: &Plan,
    cands: &[u64],
    idx0: u64,
    fault: Option<(u64, Fault)>,
    progress: Option<&crate::progress::Progress>,
) -> Vec<Result<Outcome>> {
    let t = Instant::now();
    let forms: Result<Vec<Form>> = cands.iter().map(|&c| plan.form_of(c)).collect();
    let answer = forms.and_then(|fs| {
        let r = if plan.first().is_minus() { device.fermat(&fs)? } else { device.fermat_plus(&fs)? };
        Ok((fs, r))
    });
    follow_up(&device.name(), pool, plan.kind, cands.len(), answer, idx0, t.elapsed().as_secs_f64(), fault, progress)
}

/// The test of one member of a candidate's form with Special: (prime, x) by LLR for a −1 member, (prime, a) by
/// Proth for a +1 member. A member at m + j is tested on its own form K·2^(m+j).
fn test_member(form: &Form, mb: Member) -> Result<(bool, u32)> {
    let own;
    let f = if mb.shift == 0 {
        form
    } else {
        own = mb.form(form);
        &own
    };
    if mb.is_minus() {
        llr_with(f, Reduce::Special).map(|l| (l.prime, l.x))
    } else {
        proth_with(f, Reduce::Special).map(|p| (p.prime, p.base))
    }
}

/// A batch's forms and the device's verdicts for them.
type Answer = (Vec<Form>, Vec<(crate::proof::FermatResult, ArithStats)>);

/// The rest of a batch of the checked order after the device's answer (`answer`: the forms and the device's
/// verdicts, or its error) for `count` candidates at positions `idx0`, …: on `pool`, for a probable prime the tests
/// of `kind`'s members in order with Special, the next only while the earlier ones are prime (for a twin the LLR
/// test, and if that is prime the Proth test). One result per candidate, in order; an error of the device is the
/// result of each of them. `secs`: the device's wall time, shared equally. A `proving` event goes to `progress`
/// before each member's test of a probable prime.
#[allow(clippy::too_many_arguments)]
fn follow_up(
    device: &str,
    pool: &rayon::ThreadPool,
    kind: &dyn Kind,
    count: usize,
    answer: Result<Answer>,
    idx0: u64,
    secs: f64,
    fault: Option<(u64, Fault)>,
    progress: Option<&crate::progress::Progress>,
) -> Vec<Result<Outcome>> {
    let answer = answer.and_then(|(fs, r)| {
        if r.len() != fs.len() {
            return Err(format!("device {device} gave {} answers for {} forms", r.len(), fs.len()));
        }
        Ok((fs, r))
    });
    let (forms, fermat) = match answer {
        Ok(x) => x,
        Err(e) => return (0..count).map(|_| Err(e.clone())).collect(),
    };
    let share = secs / count as f64;
    pool.install(|| {
        forms
            .par_iter()
            .zip(fermat)
            .enumerate()
            .map(|(j, (form, (f, stats)))| {
                let idx = idx0 + j as u64;
                if cfg!(test) && fault == Some((idx, Fault::Error)) {
                    return Err(format!("test fault: error at position {idx}"));
                }
                let t = Instant::now();
                let mut o = Outcome {
                    members: Tested::default(),
                    seconds: share,
                    stats,
                    spot: None,
                    plus_check: None,
                    prp: f.probable_prime || (cfg!(test) && fault == Some((idx, Fault::Prp))),
                };
                if o.prp {
                    for (i, &mb) in kind.members().iter().enumerate() {
                        if let Some(p) = progress {
                            p.emit(
                                "proving",
                                serde_json::json!({
                                    "k": form.k.to_string(),
                                    "m": form.m,
                                    "index": idx,
                                    "member": mb.text(form),
                                    "member_index": i,
                                    "members": kind.members().len(),
                                    "digits": mb.form(form).digits(),
                                }),
                            );
                        }
                        let (prime, tag) = test_member(form, mb)?;
                        o.members.push(prime, tag);
                        if !prime {
                            break;
                        }
                    }
                    o.seconds += t.elapsed().as_secs_f64();
                } else {
                    o.members.push(false, 0);
                }
                Ok(o)
            })
            .collect()
    })
}

/// What the stages of a staged hunt share: the device, the hunt's pool, the plan and the test order of the window
/// (whose first entry is test position `base`), the positions [`from`, `to`) still to test (the test cap applied),
/// the batch, the test fault, and whether a stop of the kind that keeps the device's batch (the user's interrupt,
/// the time cap) has been asked for.
struct StagedRun<'a> {
    st: &'a dyn StagedDevice,
    pool: &'a rayon::ThreadPool,
    plan: &'a Plan,
    order: &'a [u64],
    base: usize,
    from: usize,
    to: usize,
    batch: usize,
    fault: Option<(u64, Fault)>,
    requested: &'a (dyn Fn() -> bool + Sync),
    part: &'a PartPlan,
    progress: Option<&'a crate::progress::Progress>,
}

/// The saves in the middle of a batch on a staged device ([`HuntConfig::part_digits`]): the file and the tag, the
/// digits from which a batch is saved and the least time between saves; the part batch to go on from (its file
/// checked against the hunt's next batch); the start of the batch whose state the file holds; and, once the device
/// stopped after a save, that batch's positions and squarings done of m.
struct PartPlan {
    path: PathBuf,
    tag: String,
    digits: u64,
    interval: Duration,
    resume: Mutex<Option<PartFile>>,
    saved: Mutex<Option<usize>>,
    stopped: Mutex<Option<(usize, usize, u64, u32)>>,
}

impl PartPlan {
    /// Removes the file and a temporary name left by a save cut short.
    fn remove(&self) -> Result<()> {
        for p in [self.path.clone(), tmp_of(&self.path)] {
            match std::fs::remove_file(&p) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => return Err(format!("remove {}: {e}", p.display())),
                _ => {}
            }
        }
        Ok(())
    }
}

/// The reasons to stop that come from outside the tests (the user's interrupt, the time cap): the batches the
/// device has begun are judged and applied before the hunt ends. The others (a target reached) apply nothing beyond
/// what the processor's hunt would have tested.
const KEEPS_BEGUN_BATCHES: [&str; 2] = ["interrupted", "time cap"];

/// A batch between two stages: its positions [start, end), its forms and the stage's work (or the error that ends
/// it), and the seconds spent on it so far.
type InFlight = (usize, usize, Result<(Vec<Form>, Box<dyn Any + Send>)>, f64);

/// Applies one batch's results (see `staged_loop`).
type ApplyFn<'f> =
    dyn FnMut(&mut HuntRecord, usize, Vec<Result<Outcome>>, &mut FailureRule) -> Result<std::result::Result<(), String>> + 'f;

/// The checked order on a staged device (the spec's "never idle"): a thread prepares batch i + 1 while the device
/// runs batch i on another, and a third judges batch i − 1 and follows up its probable primes on the hunt's pool;
/// the hunt's thread applies the results in test order (`apply`, with the failure rule), between batches decides
/// whether to stop (`stop_now`) and saves (`after_batch`). The channels between the stages hold nothing (each hand
/// over waits for the next stage), so at most one batch is prepared ahead and one judged behind.
///
/// When the stop is the user's or the time cap's ([`KEEPS_BEGUN_BATCHES`], `run.requested`), the device begins no
/// batch after it, and every batch it has begun is judged and applied in test order before the hunt ends: the
/// device's work is not wasted, and the record still holds whole batches only. When the hunt ends because a target
/// is reached (twins; the test cap and the end of the survivors are never passed, since no batch reaches beyond
/// them), the batches run or judged ahead are dropped without a trace, as is a batch prepared but not run: only the
/// hunt's thread writes the record, so it does not depend on the device.
///
/// Ok(Ok(reason)) when the hunt stops between batches, Ok(Err(e)) for an error that ends it with its session
/// recorded, Err for one that does not (as `?` in the hunt).
fn staged_loop(
    run: &StagedRun,
    rec: &mut HuntRecord,
    stop_now: &dyn Fn(&HuntRecord) -> Option<&'static str>,
    apply: &mut ApplyFn,
    after_batch: &mut dyn FnMut(&mut HuntRecord) -> Result<()>,
) -> Result<std::result::Result<&'static str, String>> {
    use std::sync::mpsc::sync_channel;
    let halt = AtomicBool::new(false);
    let name = run.st.name();
    let mut rule = FailureRule::new();
    std::thread::scope(|s| {
        let (halt, name) = (&halt, &name);
        let (tx_p, rx_p) = sync_channel::<InFlight>(0);
        let (tx_r, rx_r) = sync_channel::<InFlight>(0);
        let (tx_j, rx_j) = sync_channel::<(usize, Vec<Result<Outcome>>)>(0);
        // Prepare: the start values of each batch in turn, on the hunt's pool.
        s.spawn(move || {
            let mut start = run.from;
            while start < run.to && !halt.load(Ordering::SeqCst) && !(run.requested)() {
                let end = (start + run.batch).min(run.to);
                let t = Instant::now();
                let p = run.order[start - run.base..end - run.base]
                    .iter()
                    .map(|&c| run.plan.form_of(c))
                    .collect::<Result<Vec<Form>>>()
                    .and_then(|fs| {
                        let p = run.pool.install(|| run.st.prepare(&fs))?;
                        Ok((fs, p))
                    });
                let failed = p.is_err();
                if tx_p.send((start, end, p, t.elapsed().as_secs_f64())).is_err() || failed {
                    break;
                }
                start = end;
            }
        });
        // Run: the device's own work, one batch at a time; none is begun after a stop is asked for.
        s.spawn(move || {
            for (start, end, p, secs) in rx_p {
                if halt.load(Ordering::SeqCst) || (run.requested)() {
                    break;
                }
                let t = Instant::now();
                // A part batch goes on from its saved state; its seconds so far count with the batch's.
                let resume = run.part.resume.lock().unwrap().take().filter(|f| f.start as usize == start);
                let secs = secs + resume.as_ref().map_or(0.0, |f| f.seconds);
                let r = p.and_then(|(fs, p)| {
                    let big = fs.first().is_some_and(|f| f.digits() >= run.part.digits);
                    if !big && resume.is_none() {
                        return Ok(Some((fs, run.st.run(p)?)));
                    }
                    let mut squarings = 0;
                    let mut save = |part: &Part| -> Result<()> {
                        // Held while the file is written, so that the batch before cannot remove it meanwhile.
                        let mut saved = run.part.saved.lock().unwrap();
                        let file = PartFile {
                            tag: run.part.tag.clone(),
                            start: start as u64,
                            seconds: secs + t.elapsed().as_secs_f64(),
                            forms: fs.clone(),
                            part: part.clone(),
                        };
                        write_atomic(&run.part.path, &file.bytes())?;
                        *saved = Some(start);
                        squarings = part.squarings;
                        Ok(())
                    };
                    let never = || false;
                    let mut mid = MidBatch {
                        interval: if big { run.part.interval } else { Duration::MAX },
                        stop: if big { run.requested } else { &never },
                        save: &mut save,
                        resume: resume.map(|f| f.part),
                    };
                    let ran = run.st.run_saving(p, &mut mid)?;
                    if ran.is_none() {
                        *run.part.stopped.lock().unwrap() = Some((start, end, squarings, fs[0].m));
                    }
                    Ok(ran.map(|r| (fs, r)))
                });
                // Stopped after a save: the batch is not judged, and the stages end.
                let r = match r {
                    Ok(None) => break,
                    r => r.map(|x| x.expect("a whole batch")),
                };
                let failed = r.is_err();
                if tx_r.send((start, end, r, secs + t.elapsed().as_secs_f64())).is_err() || failed {
                    break;
                }
            }
        });
        // Judge, and follow up the probable primes, on the hunt's pool.
        s.spawn(move || {
            for (start, end, r, secs) in rx_r {
                let t = Instant::now();
                let answer = r.and_then(|(fs, r)| Ok((fs, run.pool.install(|| run.st.judge(r))?)));
                let secs = secs + t.elapsed().as_secs_f64();
                let outs = follow_up(name, run.pool, run.plan.kind, end - start, answer, start as u64, secs, run.fault, run.progress);
                if tx_j.send((start, outs)).is_err() {
                    break;
                }
            }
        });
        let mut apply_all = || -> Result<std::result::Result<&'static str, String>> {
            // Some(reason) once a stop that keeps the begun batches has been decided: the rest of the stages' output
            // is applied until they end.
            let mut draining: Option<&'static str> = None;
            loop {
                if draining.is_none() {
                    match stop_now(rec) {
                        Some(reason) if KEEPS_BEGUN_BATCHES.contains(&reason) => {
                            halt.store(true, Ordering::SeqCst);
                            draining = Some(reason);
                        }
                        Some(reason) => return Ok(Ok(reason)),
                        None => {}
                    }
                }
                let Ok((start, outs)) = rx_j.recv() else {
                    // The stages end after the last batch they began: when draining, or when a stop was asked for
                    // after this thread last looked.
                    if let Some(reason) = draining.or_else(|| stop_now(rec)) {
                        return Ok(Ok(reason));
                    }
                    return Ok(Err(format!("device {name}: its stages ended before position {}", rec.next_index)));
                };
                if start as u64 != rec.next_index {
                    return Ok(Err(format!(
                        "device {name}: a batch from position {start} arrived where position {} was due",
                        rec.next_index
                    )));
                }
                if let Err(e) = apply(rec, start, outs, &mut rule)? {
                    return Ok(Err(e));
                }
                // The batch whose part the file holds has ended: the file goes.
                let mut saved = run.part.saved.lock().unwrap();
                if *saved == Some(start) {
                    run.part.remove()?;
                    *saved = None;
                }
                drop(saved);
                after_batch(rec)?;
                // A target reached while draining (a twin in the batch the device had begun) ends the hunt there.
                if draining.is_some() {
                    if let Some(reason) = stop_now(rec).filter(|r| !KEEPS_BEGUN_BATCHES.contains(r)) {
                        return Ok(Ok(reason));
                    }
                }
            }
        };
        let result = apply_all();
        // Stop the stages: nothing more is prepared or run, and what is in flight is dropped.
        halt.store(true, Ordering::SeqCst);
        drop(rx_j);
        result
    })
}

/// What follows the −1 test (`minus`: its result, counts and seconds) of the candidate at position `idx`: the
/// spot check of a −1 composite (Fft and Vfft), and for a −1 prime the +1 test: with `reduce`, and for Fft again
/// with Special if composite; for Vfft with Special at once.
fn after_minus(
    form: &Form,
    idx: u64,
    reduce: Reduce,
    minus: (LlrResult, ArithStats, f64),
    spot: u64,
    fault: Option<(u64, Fault)>,
) -> Result<Outcome> {
    let t = Instant::now();
    let (mut l, mut stats, minus_seconds) = minus;
    let fault = fault.and_then(|(i, f)| (i == idx).then_some(f));
    if cfg!(test) && fault == Some(Fault::FlipMinus) {
        l.prime = !l.prime;
    }
    let mut o = Outcome {
        members: Tested::default(),
        seconds: 0.0,
        stats,
        spot: None,
        plus_check: None,
        prp: false,
    };
    o.members.push(l.prime, l.x);
    if matches!(reduce, Reduce::Fft | Reduce::Vfft) && spot > 0 && !l.prime && idx.is_multiple_of(spot) {
        o.spot = Some((l, llr_with(form, Reduce::Special)?));
    }
    if l.prime {
        let plus_reduce = if reduce == Reduce::Vfft { Reduce::Special } else { reduce };
        let (mut p, sp) = proth_with_stats(form, plus_reduce)?;
        if cfg!(test) && fault == Some(Fault::FlipPlus) {
            p.prime = !p.prime;
        }
        if reduce == Reduce::Fft && !p.prime {
            o.plus_check = Some((p, proth_with(form, Reduce::Special)?));
        }
        o.members.push(p.prime, p.base);
        stats.add(&sp);
        o.stats = stats;
    }
    o.seconds = minus_seconds + t.elapsed().as_secs_f64();
    Ok(o)
}

/// The line that says plainly where a hunt's tests run and how its finds are proved; printed among the first lines
/// of a hunt of a kind other than twin. `device`: the device handed in, if any.
fn path_line(plan: &Plan, device: Option<&dyn FermatDevice>) -> Result<String> {
    let form = plan.form_of(plan.candidate(0))?;
    let on = match device.map(|d| d.name()) {
        Some(name) if name != "cpu" => format!("on the device {name}"),
        _ if crate::proof::vfft_available(&form) => "on the processor's vector chain (the fast path)".into(),
        _ => "on the processor with GMP (the vector chain does not take this size here, or this CPU has no AVX2 or \
              AVX-512)"
            .into(),
    };
    let proofs: Vec<String> = plan
        .kind
        .members()
        .iter()
        .map(|mb| format!("{} by {}", mb.label(), if mb.is_minus() { "LLR" } else { "Proth" }))
        .collect();
    Ok(format!(
        "kind {}: the checked Fermat test of {} (base 3, Gerbicz check) runs {on}; each probable prime is proved with \
         GMP ({}), and every {} gets a certificate that is re-checked",
        plan.kind.name(),
        plan.first().label(),
        proofs.join(", "),
        plan.kind.words().0
    ))
}

fn check_tag(tag: &str) -> Result<()> {
    if tag.is_empty() || !tag.chars().all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c)) || tag.starts_with('.') {
        return Err(format!("tag {tag:?}: use letters, digits, '-', '_' and '.' only"));
    }
    Ok(())
}

/// Exclusive lock on one tag: `<results>/<tag>.lock`, made with `create_new` so a second run of the same tag is
/// refused, and removed when the hunt returns (normal stop, Ctrl+C stop, stop by the control file, or error). The
/// file records its holder ([`crate::lockfile::Holder`]: computer, process id, start time). A killed process leaves
/// the file behind; the next run of the tag on the same computer finds that its holder no longer runs, says so in
/// one line and takes the lock over. A lock of a running process, a lock from another computer and a lock file
/// whose holder cannot be read are refused, and left as they are.
struct TagLock(PathBuf);

impl TagLock {
    /// The lock, and the line of notice when a stale lock was taken over.
    fn take(results: &Path, tag: &str) -> Result<(TagLock, Option<String>)> {
        use crate::lockfile::{lock_state, LockState};
        std::fs::create_dir_all(results).map_err(|e| format!("{}: {e}", results.display()))?;
        let path = results.join(format!("{tag}.lock"));
        let mut notice = None;
        // At most two rounds: a stale lock is moved aside and the lock is made again.
        for _ in 0..2 {
            match Self::create(&path)? {
                Some(lock) => return Ok((lock, notice)),
                None => match lock_state(&path) {
                    // Gone between the two calls (its run ended): try again.
                    LockState::Free => {}
                    LockState::Live(h) => {
                        return Err(format!(
                            "tag {tag} is locked by {}: another run of this tag is going (lock file {})",
                            h.describe(),
                            path.display()
                        ))
                    }
                    LockState::Elsewhere(h) => {
                        return Err(format!(
                            "tag {tag} is locked by kt on another computer ({}, process {}, started {}); it is not \
                             touched from here. If no run of it is going there, delete the lock file {} and start again",
                            h.host,
                            h.pid,
                            h.started_utc,
                            path.display()
                        ))
                    }
                    LockState::Unknown(_) => {
                        return Err(format!(
                            "lock file {} exists: another run of tag {tag} may be going. If no other run is going, delete \
                             that file and start again",
                            path.display()
                        ))
                    }
                    LockState::Stale(h) => {
                        // Moved aside by rename, which only one process can do: two runs that both found the stale
                        // lock cannot both take it.
                        let mut aside = path.as_os_str().to_owned();
                        aside.push(format!(".stale-{}", std::process::id()));
                        let aside = PathBuf::from(aside);
                        if std::fs::rename(&path, &aside).is_ok() {
                            let _ = std::fs::remove_file(&aside);
                            notice = Some(format!(
                                "the lock file {} was left by process {} (started {}), which no longer runs on this \
                                 computer: taken over",
                                path.display(),
                                h.pid,
                                h.started_utc
                            ));
                        }
                    }
                },
            }
        }
        Err(format!("lock file {} exists: another run of tag {tag} may be going; start again", path.display()))
    }

    /// Makes the lock file with this process as its holder; None if it exists.
    fn create(path: &Path) -> Result<Option<TagLock>> {
        // Windows: a lock just removed by the previous run of this tag can stay "delete pending" for a moment
        // (virus scanner, indexer), which gives PermissionDenied: retry for about 2 s.
        let mut tries = 0;
        let opened = loop {
            match std::fs::OpenOptions::new().write(true).create_new(true).open(path) {
                Err(e) if e.kind() == std::io::ErrorKind::PermissionDenied && tries < 40 => {
                    tries += 1;
                    std::thread::sleep(std::time::Duration::from_millis(50));
                }
                r => break r,
            }
        };
        match opened {
            Ok(mut f) => {
                use std::io::Write;
                let holder = crate::lockfile::Holder::this_process();
                let _ = writeln!(f, "{}", serde_json::to_string(&holder).unwrap_or_default());
                let _ = f.sync_all();
                Ok(Some(TagLock(path.to_path_buf())))
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => Ok(None),
            Err(e) => Err(crate::progress::io_message(&path.display().to_string(), &e)),
        }
    }
}

impl Drop for TagLock {
    fn drop(&mut self) {
        // Retry for about 2 s if Windows refuses for a moment; a lock that still cannot be removed is reported.
        let mut last = None;
        for _ in 0..40 {
            match std::fs::remove_file(&self.0) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                    last = Some(e);
                    std::thread::sleep(std::time::Duration::from_millis(50))
                }
                _ => return,
            }
        }
        let why = last.map(|e| e.to_string()).unwrap_or_default();
        eprintln!("kt: could not remove the lock file {} ({why}); delete it by hand", self.0.display());
    }
}

/// Default batch: about 10 s of wall time on `threads` workers, at least one candidate per worker, at most 4096.
pub fn auto_batch(threads: usize, t_test: f64) -> usize {
    let b = if t_test > 0.0 { threads as f64 * 10.0 / t_test } else { 4096.0 };
    (b.min(4096.0) as usize).max(threads).max(1)
}

/// The fields of a `progress` event ([`crate::progress`]): the counts of the record, the session's rate of
/// first-member tests (`session_tests` in `secs`), the expected seconds to the next find and to the target, the
/// window, and the checks (passed and failed, fallbacks, spot checks and disagreements). `total_secs`: the hunt's
/// seconds over all sessions so far.
pub(crate) fn progress_fields(rec: &HuntRecord, session_tests: u64, secs: f64, total_secs: f64) -> serde_json::Value {
    let rate = if secs > 0.0 { session_tests as f64 / secs } else { 0.0 };
    let eta = |finds: f64| (rate > 0.0).then(|| finds * rec.expected_tests_per_twin / rate);
    let left = rec.twins_target.map(|t| t.saturating_sub(rec.twins.len() as u64));
    // Checks passed: the Gerbicz checks of the checked order and the spot and +1 checks of the plain order.
    let failed = rec.gerbicz_failures + rec.spot_disagreements + rec.plus_disagreements;
    let made = rec.gerbicz_checks + rec.spot_checks + rec.plus_checks;
    serde_json::json!({
        "tests_first": rec.first_tests(),
        "tests_later": rec.later_tests(),
        "first_primes": rec.first_primes(),
        "tests_minus": rec.tests_minus,
        "tests_plus": rec.tests_plus,
        "session_tests": session_tests,
        "rate": rate,
        "finds": rec.twins.len(),
        "target": rec.twins_target,
        "expected_tests_per_find": rec.expected_tests_per_twin,
        "expected_seconds_to_next_find": eta(1.0),
        "expected_seconds_to_target": left.and_then(|l| eta(l as f64)),
        "next_index": rec.next_index,
        "window": rec.window(),
        "window_survivor": rec.next_index - rec.window_start(),
        "window_survivors": rec.window_survivors(),
        "session_seconds": secs,
        "total_seconds": total_secs,
        // 0.5.0: the arithmetic the tests run with and their order, as the record says them.
        "reduce": rec.settings.reduce_resolved,
        "chain": rec.settings.chain,
        "checks": {
            "passed": made.saturating_sub(failed),
            "failed": failed,
            "gerbicz_checks": rec.gerbicz_checks,
            "gerbicz_failures": rec.gerbicz_failures,
            "fallbacks": rec.fft_fallbacks,
            "spot_checks": rec.spot_checks,
            "spot_disagreements": rec.spot_disagreements,
            "plus_checks": rec.plus_checks,
            "plus_disagreements": rec.plus_disagreements,
            "probable_primes": rec.fermat_prp,
            "pseudoprimes": rec.fermat_pseudoprimes,
        },
    })
}

/// The fields of a `sieve` event for one stage (`stage` counted from 1) under `rule`: the stage's bounds, what it
/// removed, the survivors, and for a fixed depth the share of the sieve done, ln(bound) / ln(depth) (None under
/// automatic depth, whose end is known only when it is reached).
pub(crate) fn sieve_fields(s: &StageRec, stage: usize, rule: &DepthRule, window: u64) -> serde_json::Value {
    let share = match *rule {
        DepthRule::Fixed(b) if b > 3 => Some(((s.to_p.max(2) as f64).ln() / (b as f64).ln()).min(1.0)),
        _ => None,
    };
    serde_json::json!({
        "stage": stage,
        "from_p": s.from_p,
        "bound": s.to_p,
        "removed": s.removed,
        "survivors": s.survivors,
        "seconds": s.seconds,
        "value_factor": s.value_factor,
        "share_done": share,
        "window": window,
    })
}

/// The members of a find as the `find` event gives them: each as text, its digits and how it is proved.
fn find_members(kind: &dyn Kind, form: &Form) -> serde_json::Value {
    kind.members()
        .iter()
        .map(|mb| {
            serde_json::json!({
                "label": mb.label(),
                "text": mb.text(form),
                "digits": mb.value(form).to_string_radix(10).len(),
                "proof": crate::kind::proof_name(*mb),
            })
        })
        .collect()
}

/// The progress line: counts, the session's rate of first-member tests, and the expected time to the next find of
/// `kind` and to the target (the words are the kind's: "twin", "twins" for a twin hunt).
fn progress_line(kind: &dyn Kind, rec: &HuntRecord, session_tests: u64, secs: f64) -> String {
    let (one, many) = kind.words();
    let rate = if secs > 0.0 { session_tests as f64 / secs } else { 0.0 };
    let eta = |twins: f64| {
        if rate > 0.0 {
            format!("~{:.1} s", twins * rec.expected_tests_per_twin / rate)
        } else {
            "unknown".into()
        }
    };
    let mut left = format!("expected time to next {one} {}", eta(1.0));
    if let Some(t) = rec.twins_target {
        let rem = t.saturating_sub(rec.twins.len() as u64);
        left.push_str(&format!(", to the target of {t} {many} {}", eta(rem as f64)));
    }
    // Past the first window: which window, and how far through its survivors.
    let window = match rec.window() {
        0 => String::new(),
        w => format!(
            "window {w}, survivor {} of {}; ",
            rec.next_index - rec.window_start(),
            rec.window_survivors()
        ),
    };
    if kind.record_kind().is_some() {
        return other_kind_progress_line(kind, rec, rate, &window, eta);
    }
    format!(
        "[{}] {window}tests {} (-1) / {} (+1), {:.1} tests/s, -1 primes {}, {many} {}, {left}",
        rec.tag,
        rec.tests_minus,
        rec.tests_plus,
        rate,
        rec.minus_primes,
        rec.twins.len()
    )
}

/// [`progress_line`] for a kind other than twin: the tests of the first member (one per candidate, what
/// `--max-tests` counts) and, for a kind of two or more members, the tests of the later members and the first
/// members found prime; the finds counted in the kind's own word ("1 pair", "2 pairs").
fn other_kind_progress_line(kind: &dyn Kind, rec: &HuntRecord, rate: f64, window: &str, eta: impl Fn(f64) -> String) -> String {
    let one = kind.words().0;
    let mut left = format!("expected time to next {one} {}", eta(1.0));
    if let Some(t) = rec.twins_target {
        let rem = t.saturating_sub(rec.twins.len() as u64);
        left.push_str(&format!(", to the target of {} {}", crate::kind::count_text(kind, t), eta(rem as f64)));
    }
    let finds = crate::kind::count_text(kind, rec.twins.len() as u64);
    let first = kind.members()[0].label();
    if kind.members().len() == 1 {
        format!("[{}] {window}tests {}, {rate:.1} tests/s, {finds}, {left}", rec.tag, rec.first_tests())
    } else {
        format!(
            "[{}] {window}tests {} of {first} and {} of later members, {rate:.1} tests/s of {first}, {} of them prime, \
             {finds}, {left}",
            rec.tag,
            rec.first_tests(),
            rec.later_tests(),
            rec.first_primes()
        )
    }
}

/// Run (or resume) a hunt; see the module notes. `stop` is checked at batch boundaries (Ctrl+C).
pub fn hunt(cfg: &HuntConfig, stop: &AtomicBool) -> Result<HuntRecord> {
    hunt_with(cfg, stop, None)
}

/// A line for people, when the hunt is `verbose`: through its progress output ([`crate::progress::Progress::human`])
/// when it has one, else on standard output.
pub(crate) fn say_in(cfg: &HuntConfig, s: &str) {
    if cfg.verbose {
        match &cfg.progress {
            Some(p) => p.human(s),
            None => println!("{s}"),
        }
    }
}

/// An event of the hunt's progress output, if it has one.
pub(crate) fn emit_in(cfg: &HuntConfig, event: &str, fields: serde_json::Value) {
    if let Some(p) = &cfg.progress {
        p.emit(event, fields);
    }
}

/// The control file of a hunt: `<results>/<tag>.control`. A front end (or a person) writes `stop` into it to stop
/// the hunt as Ctrl+C does; see [`hunt_with`].
pub fn control_file(results: &Path, tag: &str) -> PathBuf {
    results.join(format!("{tag}.control"))
}

/// The status file of a hunt: `<results>/<tag>.status.json` ([`crate::progress`]).
pub fn status_file(results: &Path, tag: &str) -> PathBuf {
    results.join(format!("{tag}.status.json"))
}

/// How often the control file is read, seconds.
pub const CONTROL_SECS: f64 = 1.0;

/// Reads the control file about every [`CONTROL_SECS`] until `done`: `stop` (the first word of the file, any case)
/// raises the stop request as Ctrl+C does and marks `by_control`; other words are named in one warning and
/// otherwise ignored (`pause` and `continue` are for later).
fn watch_control(cfg: &HuntConfig, path: &Path, stop: &AtomicBool, by_control: &AtomicBool, done: &AtomicBool) {
    let mut warned = String::new();
    let mut last = Instant::now() - Duration::from_secs_f64(CONTROL_SECS);
    while !done.load(Ordering::SeqCst) {
        if last.elapsed().as_secs_f64() >= CONTROL_SECS {
            last = Instant::now();
            if let Ok(text) = std::fs::read_to_string(path) {
                let word = text.split_whitespace().next().unwrap_or("").to_ascii_lowercase();
                if word == "stop" {
                    if !stop.swap(true, Ordering::SeqCst) {
                        by_control.store(true, Ordering::SeqCst);
                        say_in(
                            cfg,
                            &format!(
                                "[{}] control file {}: stopping after this batch, or on the graphics card from {} digits \
                                 at its next passed check with the batch saved (checkpoint follows)",
                                cfg.tag,
                                path.display(),
                                PART_DIGITS
                            ),
                        );
                        emit_in(cfg, "stopping", serde_json::json!({ "by": "control file" }));
                    }
                } else if !word.is_empty() && word != warned {
                    say_in(cfg, &format!("[{}] control file {}: {word:?} is not understood (only stop); ignored", cfg.tag, path.display()));
                    emit_in(
                        cfg,
                        "warning",
                        serde_json::json!({ "code": "control_not_understood", "message": format!("control file word {word:?} is not understood; only stop is") }),
                    );
                    warned = word;
                }
            }
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}

/// [`hunt`], with the checked Fermat tests of the checked order run by `device`; None: the processor, on the
/// hunt's own threads ([`CpuDevice`]). The device is asked once per batch; the rest of each test (LLR and Proth
/// of a probable prime) runs on the hunt's threads, and the results are applied in test order.
///
/// While the hunt holds its lock it reads its control file ([`control_file`]) about once a second: `stop` there
/// stops it at the next safe point exactly as Ctrl+C does (the record's reason is "interrupted"). A control file
/// left from before the hunt began is removed when the lock is taken, and the file is removed when the hunt ends.
/// With a progress output ([`HuntConfig::progress`]) the hunt writes its events and its status file
/// ([`status_file`]).
pub fn hunt_with(cfg: &HuntConfig, stop: &AtomicBool, device: Option<&dyn FermatDevice>) -> Result<HuntRecord> {
    check_tag(&cfg.tag)?;
    if cfg.threads == 0 || cfg.batch == Some(0) {
        return Err("threads and batch must be at least 1".into());
    }
    if matches!(cfg.target.mode, ModeSpec::Family { .. }) && cfg.next_window == Some(true) {
        return Err("a family hunt has one range of c; only record hunts go on in a next window".into());
    }
    // A hunt of the base family runs on a device that has the base family's checked test (a card made for it; it
    // has one for every member); else on the processor only.
    let base_card = match (&cfg.base, device) {
        (Some(spec), Some(d)) => match d.base() {
            Some(bd) => Some(bd),
            None => {
                return Err(format!(
                    "kind {}: the device {} does not test the numbers of a base b (a graphics card opened for the \
                     base family does, with --device gpu)",
                    spec.kind.name(),
                    d.name()
                ))
            }
        },
        _ => None,
    };
    // A hunt of the sparse or spiral family runs on a device that has the general engine (a card made for it); else
    // on the processor only.
    let family_name = cfg.sparse.as_ref().map(|s| s.kind.name()).or(cfg.spiral.as_ref().map(|s| s.kind.name()));
    let general_card = match (family_name, device) {
        (Some(name), Some(d)) => match d.general() {
            Some(g) => Some(g),
            None => {
                return Err(format!(
                    "kind {name}: the device {} has no general engine (a graphics card opened for the sparse and \
                     spiral kinds has, with --device gpu)",
                    d.name()
                ))
            }
        },
        _ => None,
    };
    if usize::from(cfg.base.is_some()) + usize::from(cfg.sparse.is_some()) + usize::from(cfg.spiral.is_some()) > 1 {
        return Err("a hunt is of one family: base, sparse or spiral, not two".into());
    }
    let (_lock, notice) = TagLock::take(&cfg.results, &cfg.tag)?;
    if let Some(n) = notice {
        say_in(cfg, &format!("[{}] {n}", cfg.tag));
        emit_in(cfg, "warning", serde_json::json!({ "code": "stale_lock_taken_over", "message": n }));
    }
    if let Some(p) = &cfg.progress {
        p.status_file(status_file(&cfg.results, &cfg.tag));
    }
    let control = control_file(&cfg.results, &cfg.tag);
    if control.exists() {
        let _ = std::fs::remove_file(&control);
        say_in(cfg, &format!("[{}] control file {} was left from before this run: removed", cfg.tag, control.display()));
    }
    let by_control = AtomicBool::new(false);
    let done = AtomicBool::new(false);
    let r = std::thread::scope(|s| {
        s.spawn(|| watch_control(cfg, &control, stop, &by_control, &done));
        let r = match (&cfg.base, &cfg.sparse, &cfg.spiral) {
            (Some(spec), _, _) => crate::basehunt::hunt_base_locked(cfg, spec, stop, &by_control, base_card),
            (None, Some(spec), _) => crate::sparsehunt::hunt_sparse_locked(cfg, spec, stop, &by_control, general_card),
            (None, None, Some(spec)) => crate::spiralhunt::hunt_spiral_locked(cfg, spec, stop, &by_control, general_card),
            (None, None, None) => hunt_locked(cfg, stop, device, &by_control),
        };
        done.store(true, Ordering::SeqCst);
        r
    });
    let _ = std::fs::remove_file(&control);
    if let (Err(e), Some(p)) = (&r, &cfg.progress) {
        p.stopped(e, true);
    }
    r
}

/// The hunt itself, once [`hunt_with`] holds the lock. `by_control`: the stop request came from the control file.
fn hunt_locked(
    cfg: &HuntConfig,
    stop: &AtomicBool,
    device: Option<&dyn FermatDevice>,
    by_control: &AtomicBool,
) -> Result<HuntRecord> {
    let t0 = Instant::now();
    let started_utc = utc_now();
    // Whether the hunt goes on in the next window of K when its window's survivors are all tested.
    let next_window = match (&cfg.target.mode, cfg.next_window) {
        (ModeSpec::Family { .. }, Some(true)) => {
            return Err("a family hunt has one range of c; only record hunts go on in a next window".into())
        }
        (ModeSpec::Family { .. }, _) => false,
        (ModeSpec::Record { .. }, Some(on)) => on,
        (ModeSpec::Record { k_count, .. }, None) => k_count.is_none(),
    };
    let say = |s: &str| say_in(cfg, s);
    let emit = |event: &str, fields: serde_json::Value| emit_in(cfg, event, fields);
    let plan = plan_for(&cfg.target, cfg.kind)?;
    let (one, many) = plan.kind.words();
    // The checked test of a +1 first member (kind proth) runs where the device takes that sign.
    if let Some(d) = device.filter(|d| !plan.first().is_minus() && !d.takes_plus()) {
        return Err(format!(
            "kind {}: device {} tests K*2^m-1 only, and this kind's first member is {}; run it on the processor",
            plan.kind.name(),
            d.name(),
            plan.first().label()
        ));
    }
    let json_path = cfg.results.join(format!("{}.json", cfg.tag));
    let certs = cfg.results.join("certs");
    let (mut rec, sieve, prior_total) = if json_path.exists() {
        let mut rec = read_record(&json_path)?;
        if rec.kind_name() != plan.kind.name() {
            return Err(format!(
                "tag {} is a hunt of kind {}, not {}; use another tag (the record is unchanged)",
                cfg.tag,
                rec.kind_name(),
                plan.kind.name()
            ));
        }
        if rec.settings.reduce_resolved.is_empty() {
            rec.settings.reduce_resolved = rec.settings.reduce.clone();
        }
        let stored = Reduce::parse(&rec.settings.reduce)?;
        // `auto` keeps the stored method; an explicit method must equal it (compared through the settings).
        let resolved =
            if cfg.reduce == Reduce::Auto { Reduce::parse(&rec.settings.reduce_resolved)? } else { cfg.reduce };
        let mut settings = plan.settings(&cfg.depth, stored, resolved);
        // As for the reduction: `auto` keeps the stored order, an explicit one must equal it.
        let chain = if cfg.chain == Chain::Auto { Chain::parse(&rec.settings.chain)? } else { cfg.chain };
        settings.chain = chain.name().into();
        if rec.settings != settings {
            return Err(format!(
                "tag {} exists with other settings ({}); use another tag",
                cfg.tag,
                settings_diff(&rec.settings, &settings)
            ));
        }
        need_lanes(&cfg.tag, resolved, true)?;
        // The checked order without a device and its report runs on the processor's vector chain: where that chain
        // does not take the size (a tag made on the card), a twin hunt is refused before anything is written. (The
        // other kinds run the checked order with GMP there.)
        if chain == Chain::Checked
            && plan.kind.plain_order()
            && !(device.is_some() && cfg.device_report.is_some())
            && (plan.is_family() || !crate::proof::vfft_available(&plan.form_of(plan.candidate(0))?))
        {
            return Err(format!(
                "tag {} uses the checked order, which at this size needs the graphics card (or a processor whose \
                 vector chain takes the size): resume it with --device gpu (the record is unchanged)",
                cfg.tag
            ));
        }
        let wplan = window_plan(&plan, &rec)?;
        let sieve = wplan.load_sieve(&cfg.results.join(rec.window_sieve_file()))?;
        if sieve.depth() != rec.window_depth() {
            return Err(format!("sieve file depth {} differs from the record's {}", sieve.depth(), rec.window_depth()));
        }
        // Twin records keep their words; the other kinds count their first member's tests and their finds in the
        // kind's own word ("1 pair").
        let (tests, so_far) = if plan.kind.record_kind().is_none() {
            ("-1 tests", format!("{} {many}", rec.twins.len()))
        } else {
            ("tests of the first member", crate::kind::count_text(plan.kind, rec.twins.len() as u64))
        };
        let w = rec.window();
        if w == 0 {
            say(&format!(
                "[{}] resuming at position {} of {} ({} {tests}, {so_far} so far)",
                cfg.tag,
                rec.next_index,
                rec.survivors,
                rec.first_tests(),
            ));
        } else {
            // A stop between the record naming this window's file and the removal of the last window's file left
            // that file behind.
            let before = rec.windows.len().checked_sub(2).map_or(&rec.sieve_file, |i| &rec.windows[i].sieve_file);
            remove_if_there(&cfg.results.join(before))?;
            say(&format!(
                "[{}] resuming in window {w} at its survivor {} of {} ({} {tests}, {so_far} so far)",
                cfg.tag,
                rec.next_index - rec.window_start(),
                rec.window_survivors(),
                rec.first_tests(),
            ));
        }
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
        if plan.kind.record_kind().is_some() {
            say(&format!("[{}] {}", cfg.tag, path_line(&plan, device)?));
        }
        let prior = rec.total_seconds;
        (rec, sieve, prior)
    } else {
        need_lanes(&cfg.tag, cfg.reduce, false)?;
        for d in [cfg.results.clone(), cfg.results.join("sieve"), certs.clone()] {
            std::fs::create_dir_all(&d).map_err(|e| format!("{}: {e}", d.display()))?;
        }
        say(&format!("[{}] {}", cfg.tag, plan.describe()));
        if plan.kind.record_kind().is_some() {
            say(&format!("[{}] {}", cfg.tag, path_line(&plan, device)?));
        }
        let resolved = match cfg.reduce {
            Reduce::Auto => {
                let r = resolve_for_hunt(&plan)?;
                // On a device with its report (a card) the processor's reduction is only stored for a later
                // session on the processor; the line would say the tests run with it, so it is left out there.
                if cfg.device_report.is_none() {
                    say(&format!("[{}] reduce auto resolved to {}", cfg.tag, r.name()));
                }
                r
            }
            r => r,
        };
        let taken = resolved == Reduce::Vfft
            && !plan.is_family()
            && crate::proof::vfft_available(&plan.form_of(plan.candidate(0))?);
        let chain = match cfg.chain {
            // Kinds other than twin run the checked order only.
            Chain::Plain if !plan.kind.plain_order() => {
                return Err(format!("kind {} runs the checked order only (--chain checked or auto)", plan.kind.name()))
            }
            _ if !plan.kind.plain_order() => Chain::Checked,
            Chain::Auto if taken => Chain::for_new_tag(resolved),
            Chain::Auto => Chain::Plain,
            c => c,
        };
        // A device handed in with its report (a card) runs the checked Fermat tests itself, so the processor's
        // vector chain need not take the size; the record keeps the processor's resolved reduction. The other
        // kinds than twin run the checked tests with GMP where the chain does not take the size.
        let on_device = (device.is_some() && cfg.device_report.is_some()) || !plan.kind.plain_order();
        if chain == Chain::Checked && resolved != Reduce::Vfft && !on_device {
            return Err(format!("--chain checked needs --reduce vfft (the reduction here is {})", resolved.name()));
        }
        if chain == Chain::Checked && !taken && !on_device {
            return Err("--chain checked: the vfft chain does not take this size or K (use --chain plain)".into());
        }
        let mut settings = plan.settings(&cfg.depth, cfg.reduce, resolved);
        settings.chain = chain.name().into();
        if let Some(r) = &cfg.device_report {
            if !(r.tests_per_second > 0.0 && r.tests_per_second.is_finite()) {
                return Err(format!("device {}: {} tests per second is not a rate to sieve by", r.name, r.tests_per_second));
            }
        }
        let trial = if cfg.lane_trial && cfg.reduce == Reduce::Auto && taken && cfg.device_report.is_none() {
            if let Some(p) = &cfg.progress {
                p.stage("measuring");
            }
            let t = load_trial(&plan, cfg.threads, cfg.trial_secs)?;
            for line in t.lines() {
                say(&format!("[{}] {line}", cfg.tag));
            }
            emit(
                "trial",
                serde_json::json!({
                    "device": "cpu",
                    "rows": t.rows.iter().map(|r| serde_json::json!({
                        "simd": r.simd, "lanes": r.lanes, "threads": r.threads, "squarings_per_second": r.rate,
                    })).collect::<Vec<_>>(),
                    "chosen": t.chosen,
                    "seconds": t.seconds,
                }),
            );
            Some(t)
        } else {
            None
        };
        // The test time is measured as the hunt will run: at the level the trial took.
        let _level = match &trial {
            Some(t) => Some(crate::fftsq::ThreadLevel::set(t.choice()?.0)?),
            None => None,
        };
        let (t_samples, t_test) = match &cfg.device_report {
            Some(r) => {
                let t = 1.0 / r.tests_per_second;
                say(&format!("[{}] t_test = {t:.6} s ({}: {:.3} tests/s in its trial)", cfg.tag, r.name, r.tests_per_second));
                (Vec::new(), t)
            }
            None => {
                let t_samples = measure_test(&plan, 3, resolved, chain == Chain::Checked)?;
                let t_test = median(&t_samples);
                say(&format!("[{}] t_test = {t_test:.6} s (median of {:?})", cfg.tag, t_samples));
                (t_samples, t_test)
            }
        };
        let ts = Instant::now();
        let mut sieve = plan.new_sieve()?;
        // A fresh record has no twins yet: the whole twin target is still to be found.
        let need = match (cfg.twins, cfg.max_seconds) {
            (Some(t), _) => Need::Twins(t),
            (None, Some(x)) => Need::Seconds(x),
            (None, None) => Need::All,
        };
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        let mut stage = 0;
        // 0.8.0: on a device, its seconds per test times the threads (see `sieve_test_time`).
        let t_sieve = sieve_test_time(t_test, cfg.device_report.as_ref().map(|r| r.tests_per_second), cfg.threads);
        let stages = run_sieve(&plan, &mut sieve, &cfg.depth, cfg.threads, t_sieve, need, &mut |s| {
            stage += 1;
            say(&format!("[{}] {}", cfg.tag, s.line_for(plan.kind)));
            emit("sieve", sieve_fields(s, stage, &cfg.depth, 0));
        })?;
        let sieve_file = format!("sieve/{}.sieve", cfg.tag);
        sieve.save(&cfg.results.join(&sieve_file))?;
        let depth = sieve.depth();
        let survivors = sieve.survivors().len() as u64;
        let rec = HuntRecord {
            // A record of another kind than twin carries its kind (in the settings) and the format kt-hunt-2.
            format: if plan.kind.record_kind().is_some() { "kt-hunt-2" } else { "kt-hunt-1" }.into(),
            tag: cfg.tag.clone(),
            settings: settings.clone(),
            k_label: plan.k_label.clone(),
            depth_rule: match cfg.depth {
                DepthRule::Auto => format!("{AUTO_RULE}; this run: {}", need_text(need)),
                DepthRule::Fixed(b) => format!("fixed: sieve straight to B = {b}"),
            },
            threads: cfg.threads,
            twins_target: cfg.twins,
            pair_digits: [plan.pair_digits.0, plan.pair_digits.1],
            candidates: plan.candidates,
            sieve_file,
            sieve_stages: stages,
            depth,
            sieve_seconds: ts.elapsed().as_secs_f64(),
            t_test,
            t_test_samples: t_samples,
            t_test_estimated: false,
            survivors,
            expected_tests_per_twin: plan.kind.tests_per_find(plan.ln_n, depth),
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
            trial,
            device: cfg.device_report.clone(),
            sieve_value: (cfg.depth == DepthRule::Auto).then_some(t_sieve),
            device_choice: None,
            windows: Vec::new(),
        };
        say(&format!(
            "[{}] depth {depth}: {survivors} survivors of {}, expected {:.0} tests per {one}",
            cfg.tag, plan.candidates, rec.expected_tests_per_twin
        ));
        emit(
            "sieve_done",
            serde_json::json!({
                "window": 0,
                "depth": depth,
                "survivors": survivors,
                "candidates": plan.candidates,
                "expected_tests_per_find": rec.expected_tests_per_twin,
                "t_test": rec.t_test,
                "seconds": rec.sieve_seconds,
            }),
        );
        write_record(&json_path, &rec)?;
        (rec, sieve, 0.0)
    };
    rec.threads = cfg.threads;
    rec.twins_target = cfg.twins;
    let reduce = Reduce::parse(&rec.settings.reduce_resolved)?;
    let checked = rec.settings.chain == Chain::Checked.name();
    let float = matches!(reduce, Reduce::Fft | Reduce::Vfft);
    let spot = if float && !checked { cfg.spot_check } else { 0 };
    // The lanes and threads of the tests: the stored choice of the tag's load trial while the rule is on (where
    // this CPU has that level), else all the threads at the level in use here.
    let (level, test_threads) = match &rec.trial {
        Some(t) if cfg.lane_trial => match t.choice() {
            Ok((level, n)) => (level, n.min(cfg.threads)),
            Err(e) => {
                say(&format!("[{}] the stored choice of the load trial is not used here ({e})", cfg.tag));
                (crate::fftsq::simd_in_use(), cfg.threads)
            }
        },
        Some(_) => {
            say(&format!("[{}] the stored choice of the load trial is not used: threads or level were set", cfg.tag));
            (crate::fftsq::simd_in_use(), cfg.threads)
        }
        None => (crate::fftsq::simd_in_use(), cfg.threads),
    };
    let _level = crate::fftsq::ThreadLevel::set(level)?;
    if rec.trial.is_some() && cfg.lane_trial {
        say(&format!(
            "[{}] tests run {} at a time on {test_threads} threads ({})",
            cfg.tag,
            group_of(reduce),
            crate::fftsq::simd_name(level)
        ));
    }
    let simd = if float { crate::fftsq::simd_name(level) } else { String::new() };
    let group = group_of(reduce);
    if reduce == Reduce::Vfft && !crate::proof::vfft_available(&plan.form_of(plan.candidate(0))?) {
        say(&format!("[{}] the vfft chain does not take this size or K: its tests run as fft, one at a time", cfg.tag));
    }
    #[cfg(test)]
    let fault = cfg.fault;
    #[cfg(not(test))]
    let fault: Option<(u64, Fault)> = None;

    // The current window's survivors (in increasing order); the loop over the windows below takes them.
    let mut survivors = sieve.survivors();
    drop(sieve);

    let pool = Arc::new(test_pool(test_threads, level)?);
    let cpu = CpuDevice::on_pool(Arc::clone(&pool), level);
    let device: &dyn FermatDevice = device.unwrap_or(&cpu);
    // A device with stages (a card) runs the checked order as a pipeline, in batches of its own size.
    let staged = if !checked { None } else if plan.first().is_minus() { device.staged() } else { device.staged_plus() };
    // Whole groups per batch; the default batch a whole number of groups per thread, so that the workers end a
    // batch together. On a staged device: the batch asked for, or the device's.
    let batch = match (staged, cfg.batch) {
        (Some(_), Some(b)) => b,
        (Some(st), None) => st.batch(&plan.form_of(plan.candidate(0))?).max(1),
        (None, Some(b)) => b.next_multiple_of(group),
        (None, None) => auto_batch(test_threads, rec.t_test).next_multiple_of(group * test_threads),
    };
    // The device the tests of this session run on: the one handed in where the checked order asks it.
    let device_name = if checked { device.name() } else { cpu.name() };
    if let Some(st) = staged {
        say(&format!("[{}] tests on {} in batches of {batch}: prepared, run and judged at once", cfg.tag, st.name()));
    }
    let tl0 = Instant::now();
    if let Some(p) = &cfg.progress {
        p.stage("testing");
    }
    let prior_test = rec.test_seconds;
    let tests0 = rec.first_tests();
    let (mut last_ckpt, mut last_prog) = (Instant::now(), Instant::now());
    // The first-member tests when the last progress line was printed: the closing line is left out when no test has
    // been applied since (it would repeat that line; T56 saw it printed twice when the target was reached in the
    // batch right after a progress line).
    let printed_at: std::cell::Cell<Option<u64>> = std::cell::Cell::new(None);
    let save = |rec: &mut HuntRecord, status: &str| -> Result<()> {
        rec.status = status.to_string();
        rec.test_seconds = prior_test + tl0.elapsed().as_secs_f64();
        rec.total_seconds = prior_total + t0.elapsed().as_secs_f64();
        write_record(&json_path, rec)
    };
    // Stopping on an error: record the session, save the record with status "error: …", give back the error.
    let fail = |rec: &mut HuntRecord, e: String| -> String {
        rec.sessions.push(Session {
            started_utc: started_utc.clone(),
            threads: test_threads,
            tests_minus: rec.first_tests() - tests0,
            batch,
            seconds: t0.elapsed().as_secs_f64(),
            stop: format!("error: {e}"),
            spot_check: spot,
            simd: simd.clone(),
            device: device_name.clone(),
            card_tests: None,
            card_to_processor: None,
            device_choice: None,
        });
        match save(rec, &format!("error: {e}")) {
            Ok(()) => e,
            Err(se) => format!("{e} (and the record could not be saved: {se})"),
        }
    };
    let twins_done = |rec: &HuntRecord| cfg.twins.is_some_and(|t| rec.twins.len() as u64 >= t);
    // The stops that come from outside the tests: the time cap and the user's interrupt.
    let time_up = || cfg.max_seconds.is_some_and(|s| t0.elapsed().as_secs_f64() >= s);
    let requested = || time_up() || stop.load(Ordering::SeqCst);
    // The stops other than a target reached and the end of the window's survivors: the test cap, the time cap and
    // the user's interrupt.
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
    // A part batch saved by an earlier session on a staged device: gone on with when it is the batch this hunt
    // begins next on a staged device; else refused and removed (staged), or left until that batch is applied (the
    // processor, which starts it again).
    let part = PartPlan {
        path: cfg.results.join(format!("{}.batch", cfg.tag)),
        tag: cfg.tag.clone(),
        digits: cfg.part_digits,
        interval: Duration::from_secs_f64(cfg.part_secs.max(0.0)),
        resume: Mutex::new(None),
        saved: Mutex::new(None),
        stopped: Mutex::new(None),
    };
    let file_name = format!("{}.batch", cfg.tag);
    let mut stale_part = false;
    let mut first_window = true;
    // One pass per window of K: the hunt's current window, then (with `next_window`) each next one.
    let reason = loop {
        // The window's survivors in test order; they hold the test positions [base, end_pos).
        let mut order = std::mem::take(&mut survivors);
        if order.len() as u64 != rec.window_survivors() {
            return Err(format!("sieve file has {} survivors, the record {}", order.len(), rec.window_survivors()));
        }
        permute(&mut order, window_seed(rec.settings.seed, rec.window()));
        let base = rec.window_start() as usize;
        let end_pos = base + order.len();
        let at = |idx: usize| order[idx - base];

        // Applies the results of the batch that starts at position `start`, in test order: Ok(Err(e)) for an error
        // that stops the hunt with its session recorded; the failure rule is fed where one is given.
        let apply = |rec: &mut HuntRecord,
                     start: usize,
                     outs: Vec<Result<Outcome>>,
                     mut rule: Option<&mut FailureRule>|
         -> Result<std::result::Result<(), String>> {
            for (j, out) in outs.into_iter().enumerate() {
                let idx = start + j;
                let out = match out {
                    Ok(o) => o,
                    Err(e) => return Ok(Err(e)),
                };
                let before = PositionCounts::of(rec);
                if let Some((f, sp)) = out.spot {
                    rec.spot_checks += 1;
                    if f != sp {
                        // This position is not counted as tested (next_index stays on it), so a resume tests it again.
                        rec.spot_disagreements += 1;
                        let form = plan.form_of(at(idx))?;
                        let e = format!(
                            "spot check disagreement at K={} m={} (position {idx}): K*2^m-1 with {}: prime={} x={}; \
                             with special: prime={} x={}; hunt stopped",
                            form.k,
                            form.m,
                            reduce.name(),
                            f.prime,
                            f.x,
                            sp.prime,
                            sp.x
                        );
                        return Ok(Err(e));
                    }
                }
                if let Some((f, sp)) = out.plus_check {
                    rec.plus_checks += 1;
                    if f != sp {
                        // As above: the position stays untested, so a resume tests it again.
                        rec.plus_disagreements += 1;
                        let form = plan.form_of(at(idx))?;
                        let e = format!(
                            "plus-side check disagreement at K={} m={} (position {idx}): K*2^m+1 with fft: prime={} a={}; \
                             with special: prime={} a={}; hunt stopped",
                            form.k, form.m, f.prime, f.base, sp.prime, sp.base
                        );
                        return Ok(Err(e));
                    }
                }
                // Counted by sign: for a twin one −1 test per position, and a +1 test where the −1 side is prime.
                let tested = out.members.as_slice();
                let kind_members = plan.kind.members();
                for (mb, &(prime, _)) in kind_members.iter().zip(tested) {
                    if mb.is_minus() {
                        rec.tests_minus += 1;
                        rec.minus_primes += u64::from(prime);
                    } else {
                        rec.tests_plus += 1;
                    }
                }
                let first_prime = tested.first().is_some_and(|t| t.0);
                let found = tested.len() == kind_members.len() && tested.iter().all(|t| t.0);
                rec.next_index = idx as u64 + 1;
                rec.fft_fallbacks += out.stats.fft_fallbacks;
                rec.max_fft_error = rec.max_fft_error.max(out.stats.max_error);
                rec.gerbicz_checks += out.stats.gerbicz_checks;
                rec.gerbicz_failures += out.stats.gerbicz_failures;
                rec.fermat_prp += u64::from(out.prp);
                rec.fermat_pseudoprimes += u64::from(out.prp && !first_prime);
                let failures = out.stats.gerbicz_failures;
                if failures > 0 {
                    let form = plan.form_of(at(idx))?;
                    emit(
                        "check_failed",
                        serde_json::json!({
                            "what": "gerbicz",
                            "count": failures,
                            "k": form.k.to_string(),
                            "m": form.m,
                            "index": idx,
                            "device": device.name(),
                            "action": "the number was tested again with exact arithmetic (GMP); its result stands",
                            "failed_total": rec.gerbicz_failures,
                        }),
                    );
                }
                if found {
                    let form = plan.form_of(at(idx))?;
                    let name = format!("{}_{}_{}.cert", cfg.tag, form.k, form.m);
                    let mut tags = [0u32; MAX_MEMBERS];
                    for (t, &(_, tag)) in tags.iter_mut().zip(tested) {
                        *t = tag;
                    }
                    match plan.kind.prove(&form, &tags[..tested.len()], out.seconds, &certs.join(&name)) {
                        Ok(_) => {
                            // The digits of the largest member: of K·2^m + 1 for twin, riesel and proth, as before.
                            let digits = plan.kind.digits(&form);
                            say(&format!("[{}] {one} proven: {} ({digits} digits)", cfg.tag, plan.kind.find_text(&form)));
                            // The members' digits are worked out only when the events are read.
                            if cfg.progress.as_ref().is_some_and(|p| p.json()) {
                                emit(
                                    "find",
                                    serde_json::json!({
                                        "kind": plan.kind.name(),
                                        "k": form.k.to_string(),
                                        "m": form.m,
                                        "c": plan.is_family().then_some(at(idx)),
                                        "digits": digits,
                                        "index": idx,
                                        "text": plan.kind.find_text(&form),
                                        "members": find_members(plan.kind, &form),
                                        "certificate": format!("certs/{name}"),
                                        "certificate_path": certs.join(&name).display().to_string(),
                                        "rechecked": true,
                                        "seconds": out.seconds,
                                        "finds": rec.twins.len() + 1,
                                    }),
                                );
                            }
                            rec.twins.push(Twin {
                                k: form.k.to_string(),
                                m: form.m,
                                c: plan.is_family().then_some(at(idx)),
                                digits,
                                cert: format!("certs/{name}"),
                                seconds: out.seconds,
                                index: idx as u64,
                                status: "proven".into(),
                            });
                        }
                        Err(e) if e.contains(crate::progress::DISK_FULL) => {
                            // Not a failed proof: the certificate could not be written. The position is taken back
                            // whole (its tests and checks too, not only next_index), so the record saved with the
                            // error counts it as untested and a resume tests and counts it once.
                            before.restore(rec);
                            return Ok(Err(e));
                        }
                        Err(e) => {
                            eprintln!("[{}] WARNING: {one} {}*2^{} not recorded as proven: {e}", cfg.tag, form.k, form.m);
                            emit(
                                "warning",
                                serde_json::json!({
                                    "code": "find_not_proven",
                                    "message": format!("{one} {}*2^{} not recorded as proven: {e}", form.k, form.m),
                                }),
                            );
                            rec.rejected.push(Rejected { k: form.k.to_string(), m: form.m, index: idx as u64, reason: e });
                        }
                    }
                    if twins_done(rec) {
                        break;
                    }
                }
                if let Some(rule) = rule.as_deref_mut() {
                    if let Err(e) = rule.feed(failures, &device.name()) {
                        return Ok(Err(e));
                    }
                }
            }
            Ok(Ok(()))
        };
        // After each applied batch: the test fault that raises the stop request, the progress line, the checkpoint.
        let mut after_batch = |rec: &mut HuntRecord| -> Result<()> {
            if cfg!(test) && matches!(fault, Some((i, Fault::Stop)) if rec.next_index > i) {
                stop.store(true, Ordering::SeqCst);
            }
            if last_prog.elapsed().as_secs_f64() >= cfg.progress_secs {
                say(&progress_line(plan.kind, rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64()));
                last_prog = Instant::now();
                printed_at.set(Some(rec.first_tests()));
            }
            if let Some(p) = cfg.progress.as_deref().filter(|p| p.progress_due()) {
                let secs = tl0.elapsed().as_secs_f64();
                p.progress(progress_fields(rec, rec.first_tests() - tests0, secs, prior_total + t0.elapsed().as_secs_f64()));
            }
            if last_ckpt.elapsed().as_secs_f64() >= cfg.checkpoint_secs {
                save(rec, "running")?;
                last_ckpt = Instant::now();
                emit("checkpoint", serde_json::json!({ "record": json_path.display().to_string(), "next_index": rec.next_index }));
            }
            Ok(())
        };
        // Why the hunt stops before its next batch, if it does.
        let stop_now = |rec: &HuntRecord| -> Option<&'static str> {
            if twins_done(rec) {
                // Twin records keep the words they always had; the other kinds' finds are not twins.
                Some(if plan.kind.record_kind().is_none() { "twins target reached" } else { "target of finds reached" })
            } else if rec.next_index >= end_pos as u64 {
                Some("survivors exhausted")
            } else {
                other_stop(rec)
            }
        };
        let to = match cfg.max_tests {
            Some(mx) => (rec.next_index + mx.saturating_sub(rec.first_tests())).min(end_pos as u64) as usize,
            None => end_pos,
        };
        if std::mem::take(&mut first_window) && part.path.exists() {
            let from = rec.next_index as usize;
            match staged {
                None => {
                    say(&format!(
                        "[{}] {file_name} holds a part batch from the graphics card, which the device here ({device_name}) \
                         does not go on from: that batch starts again, and the file is removed once it is applied",
                        cfg.tag
                    ));
                    stale_part = true;
                }
                Some(st) => {
                    let checked = (|| -> std::result::Result<PartFile, String> {
                        let bytes = std::fs::read(&part.path).map_err(|e| format!("it cannot be read ({e})"))?;
                        let f = PartFile::from_bytes(&bytes)?;
                        if f.tag != cfg.tag {
                            return Err(format!("it belongs to tag {:?}", f.tag));
                        }
                        if f.start != from as u64 {
                            return Err(format!("it is for the batch at position {}, the hunt goes on at {from}", f.start));
                        }
                        let end = (from + batch).min(to);
                        let forms = order
                            .get(from.saturating_sub(base)..end.saturating_sub(base))
                            .unwrap_or(&[])
                            .iter()
                            .map(|&c| plan.form_of(c))
                            .collect::<Result<Vec<Form>>>()?;
                        if f.forms != forms {
                            return Err(format!("its numbers are not those of the batch at position {from}"));
                        }
                        st.part_fits(&forms, &f.part)?;
                        Ok(f)
                    })();
                    match checked {
                        Ok(f) => {
                            let m = f.forms[0].m;
                            say(&format!(
                                "[{}] going on with the part batch in {file_name}: positions {from} to {}, squaring {} of {m} \
                                 ({:.1}%)",
                                cfg.tag,
                                from + f.forms.len() - 1,
                                f.part.squarings,
                                100.0 * f.part.squarings as f64 / f64::from(m)
                            ));
                            *part.saved.lock().unwrap() = Some(from);
                            *part.resume.lock().unwrap() = Some(f);
                        }
                        Err(why) => {
                            say(&format!("[{}] {file_name} refused: {why}; removed, the batch starts from its beginning", cfg.tag));
                            part.remove()?;
                        }
                    }
                }
            }
        }
        let reason = if let Some(st) = staged {
            match staged_loop(&StagedRun {
                st,
                pool: &pool,
                plan: &plan,
                order: &order,
                base,
                from: rec.next_index as usize,
                to,
                batch,
                fault,
                requested: &requested,
                part: &part,
                progress: cfg.progress.as_deref(),
            }, &mut rec, &stop_now, &mut |rec, start, outs, rule| apply(rec, start, outs, Some(rule)), &mut after_batch)? {
                Ok(reason) => reason,
                Err(e) => return Err(fail(&mut rec, e)),
            }
        } else {
            loop {
                if let Some(reason) = stop_now(&rec) {
                    break reason;
                }
                let start = rec.next_index as usize;
                let mut end = (start + batch).min(end_pos);
                if let Some(mx) = cfg.max_tests {
                    end = end.min(start + (mx - rec.first_tests()) as usize);
                }
                let cands = &order[start - base..end - base];
                let outs: Vec<Result<Outcome>> = if checked {
                    test_batch_checked(device, &pool, &plan, cands, start as u64, fault, cfg.progress.as_deref())
                } else {
                    pool.install(|| {
                        if reduce == Reduce::Vfft {
                            cands
                                .par_chunks(group)
                                .enumerate()
                                .flat_map_iter(|(g, cs)| test_group(&plan, cs, (start + g * group) as u64, spot, fault))
                                .collect()
                        } else {
                            cands
                                .par_iter()
                                .enumerate()
                                .map(|(j, &c)| test_one(&plan, c, (start + j) as u64, reduce, spot, fault))
                                .collect()
                        }
                    })
                };
                if let Err(e) = apply(&mut rec, start, outs, None)? {
                    return Err(fail(&mut rec, e));
                }
                if std::mem::take(&mut stale_part) {
                    part.remove()?;
                }
                after_batch(&mut rec)?;
            }
        };
        if reason != "survivors exhausted" || !next_window {
            break reason;
        }
        // The window's survivors are all tested: a cap reached at its end stops the hunt there (a resume begins the
        // next window); else the next window is sieved and the tests go on in it.
        if let Some(r) = other_stop(&rec) {
            break r;
        }
        let next = rec.window() + 1;
        let np = match plan.window(next) {
            Ok(Some(p)) => p,
            Ok(None) => {
                say(&format!(
                    "[{}] no next window: every odd K of {} bits has been in a window of this tag; a new tag with \
                     another --k-bits goes on",
                    cfg.tag,
                    plan.k_bits.unwrap_or(0)
                ));
                break "no next window";
            }
            Err(e) => {
                say(&format!("[{}] no next window: its K are outside what the arithmetic takes ({e})", cfg.tag));
                break "no next window";
            }
        };
        let ends = [np.form_of(np.candidate(0))?, np.form_of(np.candidate(np.candidates - 1))?];
        if checked && !ends.iter().all(|f| device.accepts(f)) {
            say(&format!(
                "[{}] no next window: the device {} does not take its K in [{}, {})",
                cfg.tag,
                device.name(),
                np.lo,
                np.hi
            ));
            break "no next window";
        }
        say(&format!(
            "[{}] window {next}: K odd in [{}, {}) ({} odd K); sieved to the depth of the first window, {}",
            cfg.tag, np.lo, np.hi, np.candidates, rec.depth
        ));
        emit(
            "window",
            serde_json::json!({ "window": next, "range_lo": np.lo, "range_hi": np.hi, "candidates": np.candidates, "depth": rec.depth }),
        );
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        if cfg!(test) && fault == Some((next, Fault::StopInSieve)) {
            stop.store(true, Ordering::SeqCst);
        }
        let ts = Instant::now();
        let mut sieve = np.new_sieve()?;
        let mut stage = 0;
        let stages = run_sieve(&np, &mut sieve, &DepthRule::Fixed(rec.depth), cfg.threads, rec.t_test, Need::All, &mut |s| {
            stage += 1;
            say(&format!("[{}] {}", cfg.tag, s.line_for(plan.kind)));
            emit("sieve", sieve_fields(s, stage, &DepthRule::Fixed(rec.depth), next));
        })?;
        // The new window's file is written and named in the record before the old one goes, so that a stop at any
        // point leaves the record with its sieve file.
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
            sieve_stages: stages,
            depth: sieve.depth(),
            sieve_seconds: ts.elapsed().as_secs_f64(),
            survivors: survivors.len() as u64,
        });
        drop(sieve);
        save(&mut rec, "running")?;
        last_ckpt = Instant::now();
        remove_if_there(&cfg.results.join(old))?;
        say(&format!(
            "[{}] window {next}: {} survivors of {}, expected {:.0} tests per {one}",
            cfg.tag,
            survivors.len(),
            np.candidates,
            rec.expected_tests_per_twin
        ));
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
        if let Some(p) = &cfg.progress {
            p.stage("testing");
        }
    };
    rec.sessions.push(Session {
        started_utc,
        threads: test_threads,
        tests_minus: rec.first_tests() - tests0,
        batch,
        seconds: t0.elapsed().as_secs_f64(),
        stop: reason.into(),
        spot_check: spot,
        simd,
        device: device_name,
        card_tests: None,
        card_to_processor: None,
        device_choice: None,
    });
    save(&mut rec, reason)?;
    if printed_at.get() != Some(rec.first_tests()) {
        say(&progress_line(plan.kind, &rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64()));
    }
    if let Some(p) = &cfg.progress {
        // The last progress event holds the counts as saved.
        p.progress(progress_fields(&rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64(), rec.total_seconds));
    }
    if let Some((start, end, squarings, m)) = *part.stopped.lock().unwrap() {
        say(&format!(
            "[{}] part batch saved in {}: positions {start} to {}, squaring {squarings} of {m} ({:.1}%); the record holds \
             whole batches only, and a resume on the graphics card goes on from there",
            cfg.tag,
            part.path.display(),
            end - 1,
            100.0 * squarings as f64 / f64::from(m)
        ));
    }
    say(&format!("[{}] stopped: {}; total {:.2} s; record {}", cfg.tag, crate::progress::stop_words(reason), rec.total_seconds, json_path.display()));
    if let Some(p) = &cfg.progress {
        let by = (reason == "interrupted").then(|| if by_control.load(Ordering::SeqCst) { "control file" } else { "signal" });
        p.emit(
            "stopped",
            serde_json::json!({
                "reason": reason,
                "code": crate::progress::stop_code(reason),
                "by": by,
                "finds": rec.twins.len(),
                "tests_first": rec.first_tests(),
                "total_seconds": rec.total_seconds,
                "record": json_path.display().to_string(),
                "part_batch": part.stopped.lock().unwrap().is_some(),
            }),
        );
        p.stopped(reason, false);
    }
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::proof::{llr, proth, verify_certificate, Certificate};

    fn repo_root() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
    }

    fn temp_results(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_search_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    fn record_target(seed: u64) -> Target {
        Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: false }, digits: 300, seed }
    }

    fn config(target: Target, tag: &str, results: &Path, threads: usize) -> HuntConfig {
        let mut c = HuntConfig::new(target, tag, results);
        c.depth = DepthRule::Fixed(1 << 20);
        c.threads = threads;
        c.verbose = false;
        c
    }

    /// Every twin in the JSON record is "proven" and backed by a certificate file that verifies.
    fn check_json_twins(results: &Path, tag: &str) -> usize {
        let rec = read_record(&results.join(format!("{tag}.json"))).unwrap();
        for t in &rec.twins {
            assert_eq!(t.status, "proven");
            let text = std::fs::read_to_string(results.join(&t.cert)).expect("certificate file exists");
            let cert = Certificate::from_text(&text).unwrap();
            assert_eq!(cert.k.to_string(), t.k);
            assert_eq!(cert.m, t.m);
            assert!(verify_certificate(&cert), "certificate {} verifies", t.cert);
        }
        rec.twins.len()
    }

    /// With `exact` every pair of the range has the asked digits; without it the plan is the old one.
    #[test]
    fn exact_digits_plan_has_one_digit_count() {
        for seed in 0..20 {
            let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: 300, seed };
            let p = plan(&t).unwrap();
            assert_eq!(p.pair_digits, (300, 300), "seed {seed}");
            assert!(matches!(p.shape, Shape::Record { m: 956 }), "seed {seed}");
            let q = plan(&record_target(seed)).unwrap();
            assert!(matches!(q.shape, Shape::Record { m: 954 }), "seed {seed}");
        }
    }

    /// A tag made without `exact` cannot be resumed with it (and the message names the setting).
    #[test]
    fn exact_digits_is_a_resume_setting() {
        let results = temp_results("exact_resume");
        let mut cfg = config(record_target(1), "exact_resume", &results, 2);
        cfg.max_tests = Some(2);
        hunt(&cfg, &AtomicBool::new(false)).unwrap();
        let exact = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: 300, seed: 1 };
        let mut cfg = config(exact, "exact_resume", &results, 2);
        cfg.max_tests = Some(4);
        let err = hunt(&cfg, &AtomicBool::new(false)).expect_err("resume with another sizing rule is refused");
        assert!(err.contains("exact_digits"), "{err}");
        let _ = std::fs::remove_dir_all(&results);
    }

    #[test]
    fn tiny_hunt_finds_twin() {
        let results = temp_results("tiny");
        let cfg = config(record_target(1), "tiny", &results, 4);
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.twins.len(), 1);
        assert_eq!(rec.status, "twins target reached");
        assert!(rec.tests_minus >= 1 && rec.tests_plus >= 1 && rec.minus_primes >= 1);
        assert_eq!(rec.tests_plus, rec.minus_primes);
        assert_eq!(check_json_twins(&results, "tiny"), 1);
        let t = &rec.twins[0];
        assert!((299..=301).contains(&t.digits));
        let cert_path = results.join(&t.cert);
        let out = std::process::Command::new("python")
            .arg("software/recheck_cert.py")
            .arg(&cert_path)
            .current_dir(repo_root())
            .output()
            .expect("python runs");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "recheck_cert failed: {stdout} {}", String::from_utf8_lossy(&out.stderr));
        assert!(stdout.starts_with("OK "), "{stdout}");
        std::fs::remove_dir_all(&results).ok();
    }

    /// Re-check one certificate with the Python checker the twin tests use.
    fn python_recheck(cert_path: &Path) {
        let out = std::process::Command::new("python")
            .arg("software/recheck_cert.py")
            .arg(cert_path)
            .current_dir(repo_root())
            .output()
            .expect("python runs");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "recheck_cert failed: {stdout} {}", String::from_utf8_lossy(&out.stderr));
        assert!(stdout.starts_with("OK "), "{stdout}");
    }

    /// A hunt of a kind other than twin over a whole small range (`digits` digits, `count` odd K of 40 bits, sieved
    /// to 2^16) finds exactly the K whose members GMP's `is_probably_prime` all call prime, each proved, with a
    /// `kt-cert-2` certificate that the Rust re-check and the Python checker accept; the record carries the kind,
    /// and each find's digits are those of its largest member.
    fn kind_hunt_matches_gmp(name: &str, digits: u64, count: u64, seed: u64) {
        use rayon::prelude::*;
        let kind = crate::kind::by_name(name).unwrap();
        let target = Target { mode: ModeSpec::Record { k_bits: 40, k_count: Some(count), exact: false }, digits, seed };
        let results = temp_results(&format!("kind_{name}"));
        let mut cfg = config(target.clone(), name, &results, 4);
        cfg.kind = kind;
        cfg.twins = None;
        cfg.depth = DepthRule::Fixed(1 << 16);
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.next_index, rec.survivors, "{name}: the whole range is tested");
        assert_eq!(rec.settings.kind.as_deref(), Some(name));
        assert_eq!(rec.format, "kt-hunt-2");
        // The independent count: every odd K of the range, GMP's probable-prime test of each member in turn.
        let p = plan_for(&target, kind).unwrap();
        let expected: std::collections::BTreeSet<String> = (0..p.candidates)
            .into_par_iter()
            .filter_map(|i| {
                let form = p.form_of(p.candidate(i)).unwrap();
                let all = kind.members().iter().all(|mb| mb.value(&form).is_probably_prime(25) != rug::integer::IsPrime::No);
                all.then(|| form.k.to_string())
            })
            .collect();
        let found: std::collections::BTreeSet<String> = rec.twins.iter().map(|t| t.k.clone()).collect();
        println!("{name}: {} finds among {} survivors of {} odd K", found.len(), rec.survivors, p.candidates);
        assert!(expected.len() >= 3, "{name}: the range should hold a few finds, has {}", expected.len());
        assert_eq!(found, expected, "{name}: the hunt finds what GMP finds");
        assert_eq!(rec.twins.len(), found.len());
        for t in &rec.twins {
            assert_eq!(t.status, "proven");
            let text = std::fs::read_to_string(results.join(&t.cert)).expect("certificate file exists");
            let c = crate::kind::KindCertificate::from_text(&text).unwrap();
            assert_eq!((c.kind.as_str(), c.k.to_string(), c.m), (name, t.k.clone(), t.m));
            assert_eq!(c.members.len(), kind.members().len());
            assert!(crate::kind::verify_kind_certificate(&c), "certificate {} verifies", t.cert);
            let form = Form { k: c.k.clone(), m: c.m };
            let largest = kind.members().iter().map(|mb| mb.value(&form).to_string().len() as u64).max().unwrap();
            assert_eq!((t.digits, c.digits), (largest, largest), "{name}: digits of the largest member");
            python_recheck(&results.join(&t.cert));
        }
        // Counts by sign. A single kind tests its one member at every position. A kind of more members tests its
        // first member at every position, and each later one only after a prime before it, so a find adds a test
        // of every member.
        let (minus, plus) = kind.members().iter().fold((0, 0), |(a, b), mb| if mb.is_minus() { (a + 1, b) } else { (a, b + 1) });
        let first_minus = kind.members()[0].is_minus();
        let firsts = (if first_minus { rec.tests_minus } else { rec.tests_plus }, rec.survivors);
        if kind.members().len() == 1 {
            assert_eq!(firsts.0, firsts.1);
            assert_eq!(rec.tests_minus + rec.tests_plus, rec.survivors);
            assert_eq!(rec.minus_primes, if first_minus { found.len() as u64 } else { 0 });
        } else {
            assert!(firsts.0 >= firsts.1, "{name}: {firsts:?}");
            assert!(rec.tests_minus >= minus * found.len() as u64 && rec.tests_plus >= plus * found.len() as u64);
        }
        assert_eq!((rec.tests_minus > 0, rec.tests_plus > 0), (minus > 0, plus > 0), "{name}");
        if first_minus {
            assert!(rec.minus_primes >= minus * found.len() as u64, "{name}");
        }
        std::fs::remove_dir_all(&results).ok();
    }

    #[test]
    fn riesel_hunt_matches_gmp() {
        kind_hunt_matches_gmp("riesel", 300, 3000, 3);
    }

    #[test]
    fn proth_hunt_matches_gmp() {
        kind_hunt_matches_gmp("proth", 300, 3000, 3);
    }

    // Pairs at 100 digits (about 20,000 odd K per pair), triples and chains at 60 digits (about 470,000), bi-twins
    // at 40 digits (about 8.8 million): each range holds a few finds and is tested whole in seconds.
    #[test]
    fn sophie_hunt_matches_gmp() {
        kind_hunt_matches_gmp("sophie", 100, 120_000, 3);
    }

    #[test]
    fn cunningham2_hunt_matches_gmp() {
        kind_hunt_matches_gmp("cunningham2", 100, 120_000, 3);
    }

    #[test]
    fn twin_sophie_hunt_matches_gmp() {
        kind_hunt_matches_gmp("twin-sophie", 60, 3_000_000, 3);
    }

    #[test]
    fn chain3_hunt_matches_gmp() {
        kind_hunt_matches_gmp("chain3", 60, 3_000_000, 3);
    }

    #[test]
    fn chain3_2_hunt_matches_gmp() {
        kind_hunt_matches_gmp("chain3-2", 60, 3_000_000, 3);
    }

    #[test]
    fn bitwin_hunt_matches_gmp() {
        kind_hunt_matches_gmp("bitwin", 40, 40_000_000, 3);
    }

    /// A sophie tag is resumed only as sophie: a twin tag refuses sophie, a sophie tag refuses twin and the other
    /// pair kind (whose sieve and record differ), the record left unchanged; a sophie resume goes on.
    #[test]
    fn sophie_resume_and_wrong_kind() {
        let results = temp_results("sophie_resume");
        let stop = AtomicBool::new(false);
        let sophie = crate::kind::by_name("sophie").unwrap();
        let mut cfg = config(record_target(1), "tw", &results, 2);
        cfg.max_tests = Some(2);
        hunt(&cfg, &stop).unwrap();
        let before = std::fs::read(results.join("tw.json")).unwrap();
        cfg.kind = sophie;
        cfg.max_tests = Some(4);
        let err = hunt(&cfg, &stop).expect_err("a twin tag is not resumed as sophie");
        assert!(err.contains("kind twin, not sophie"), "{err}");
        assert_eq!(std::fs::read(results.join("tw.json")).unwrap(), before);

        let mut cfg = config(record_target(1), "so", &results, 2);
        cfg.kind = sophie;
        cfg.max_tests = Some(2);
        cfg.twins = None;
        hunt(&cfg, &stop).unwrap();
        let before = std::fs::read(results.join("so.json")).unwrap();
        for other in ["twin", "cunningham2", "chain3"] {
            cfg.kind = crate::kind::by_name(other).unwrap();
            cfg.max_tests = Some(4);
            let err = hunt(&cfg, &stop).expect_err("a sophie tag is not resumed as another kind");
            assert!(err.contains(&format!("kind sophie, not {other}")), "{err}");
        }
        assert_eq!(std::fs::read(results.join("so.json")).unwrap(), before);
        cfg.kind = sophie;
        let rec = hunt(&cfg, &stop).unwrap();
        assert_eq!((rec.next_index, rec.sessions.len()), (4, 2));
        assert_eq!(rec.settings.kind.as_deref(), Some("sophie"));
        assert!(rec.tests_minus >= 4);
        assert_eq!(rec.status, "test cap");
        // A target of one pair: the hunt stops at its find, in the words of finds rather than twins.
        let mut cfg = config(record_target(2), "so1", &results, 4);
        cfg.kind = sophie;
        cfg.twins = Some(1);
        let rec = hunt(&cfg, &stop).unwrap();
        assert_eq!((rec.twins.len(), rec.status.as_str()), (1, "target of finds reached"));
        assert_eq!(rec.twins[0].digits, Form { k: rec.twins[0].k.parse().unwrap(), m: rec.twins[0].m + 1 }.digits());
        std::fs::remove_dir_all(&results).ok();
    }

    /// The workers a sieve stage keeps busy: one piece per 2^18 of the span, pieces in whole rounds.
    #[test]
    fn stage_workers_count_the_pieces() {
        use crate::sieve::stage_workers;
        assert_eq!(stage_workers(3, 1 << 16, 12), 1.0);
        assert_eq!(stage_workers(1 << 16, 1 << 20, 12), 3.0);
        assert_eq!(stage_workers(1 << 16, 1 << 22, 12), 7.5);
        assert_eq!(stage_workers(1 << 29, 1 << 30, 12), 12.0);
        assert_eq!(stage_workers(1 << 29, 1 << 30, 1), 1.0);
    }

    /// 0.3.0: the costs `predict_depth` measures on its samples give the thread-seconds of a deep stage as the hunt
    /// counts them, within a factor 2: a stage from 2^27 to 2^28 on 4,096 candidates at 2,000 digits (where the
    /// roots dominate), its wall seconds times the threads. Before the samples were counted by the workers they
    /// kept busy, the root cost came out about 4 times too high on 12 threads (the root sample is 3 pieces), and the
    /// predicted depth was 2^30 where the rule reaches 2^32 at this size. A timing on the whole processor: it is run
    /// alone (`cargo test -p kt-core --lib -- --ignored predicted_stage_cost`), since the other tests of this binary
    /// run beside it and slow the short samples far more than the long stage (in the suite it saw 4 to 50 times).
    /// The counting itself is checked in every run by `stage_workers_count_the_pieces`.
    #[test]
    #[ignore = "a timing on the whole processor; run alone"]
    fn predicted_stage_cost_meets_a_real_stage() {
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: false }, digits: 2000, seed: 0 };
        let small = plan(&Target { mode: ModeSpec::Record { k_bits: 40, k_count: Some(4096), exact: false }, ..t.clone() }).unwrap();
        let hi = (1u64 << 28) as f64;
        // The least of three of each, taken in turn: the other tests of the suite run at the same time and load
        // the processor, which slows the short samples far more than the long stage.
        let (mut model, mut real) = (f64::INFINITY, f64::INFINITY);
        for _ in 0..3 {
            let p = predict_depth(&t, crate::kind::twin(), threads, 0.009, Need::Twins(1)).unwrap();
            let m = 2.0 * (p.root_cost * hi / (2.0 * (0.75 * hi).ln()) + p.mark_cost * 4096.0 * (hi.ln() / (hi / 2.0).ln()).ln());
            let mut s = small.new_sieve().unwrap();
            s.sieve_to(1 << 27, threads).unwrap();
            let st = s.sieve_to(1 << 28, threads).unwrap();
            (model, real) = (model.min(m), real.min(st.seconds * threads as f64));
        }
        println!("stage 2^27 to 2^28: {real:.3} thread-s, the model {model:.3} ({threads} threads)");
        assert!(model / real < 2.0 && real / model < 2.0, "model {model:.3} thread-s, real {real:.3}");
    }

    /// The sieve's progress line says "pair" for twins, as before kinds, and "candidate" for the other kinds.
    #[test]
    fn sieve_line_names_what_is_removed() {
        let s = StageRec {
            from_p: 3,
            to_p: 1 << 16,
            removed: 10,
            seconds: 1.0,
            threads: 2,
            thread_seconds_per_removed: Some(0.2),
            survivors: 5,
            value_factor: None,
        };
        assert_eq!(s.line(), "sieve 3 .. 65536: removed 10 in 1.000 s (2.000e-1 thread-s per removed pair), 5 survivors");
        assert_eq!(s.line_for(crate::kind::twin()), s.line());
        let other = s.line_for(crate::kind::by_name("sophie").unwrap());
        assert_eq!(other, s.line().replace("removed pair", "removed candidate"));
    }

    /// A tag is resumed only with its own kind: a twin tag refuses riesel, a riesel tag refuses twin and proth, and
    /// the record is left unchanged.
    #[test]
    fn resume_with_another_kind_is_refused() {
        let results = temp_results("kind_resume");
        let stop = AtomicBool::new(false);
        let mut cfg = config(record_target(1), "tw", &results, 2);
        cfg.max_tests = Some(2);
        hunt(&cfg, &stop).unwrap();
        let before = std::fs::read(results.join("tw.json")).unwrap();
        cfg.kind = crate::kind::by_name("riesel").unwrap();
        cfg.max_tests = Some(4);
        let err = hunt(&cfg, &stop).expect_err("a twin tag is not resumed as riesel");
        assert!(err.contains("kind twin, not riesel"), "{err}");
        assert_eq!(std::fs::read(results.join("tw.json")).unwrap(), before);

        let mut cfg = config(record_target(1), "ri", &results, 2);
        cfg.kind = crate::kind::by_name("riesel").unwrap();
        cfg.max_tests = Some(2);
        hunt(&cfg, &stop).unwrap();
        let before = std::fs::read(results.join("ri.json")).unwrap();
        for other in ["twin", "proth"] {
            cfg.kind = crate::kind::by_name(other).unwrap();
            cfg.max_tests = Some(4);
            let err = hunt(&cfg, &stop).expect_err("a riesel tag is not resumed as another kind");
            assert!(err.contains(&format!("kind riesel, not {other}")), "{err}");
        }
        assert_eq!(std::fs::read(results.join("ri.json")).unwrap(), before);
        // A riesel resume goes on, and its test cap counts its tests.
        cfg.kind = crate::kind::by_name("riesel").unwrap();
        let rec = hunt(&cfg, &stop).unwrap();
        assert_eq!((rec.next_index, rec.tests_minus, rec.sessions.len()), (4, 4, 2));
        std::fs::remove_dir_all(&results).ok();
    }

    /// Family hunts are of twins only.
    #[test]
    fn family_hunt_of_another_kind_is_refused() {
        let t = Target { mode: ModeSpec::Family { k: Integer::from(3u32), label: "3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 1 };
        let err = plan_for(&t, crate::kind::by_name("riesel").unwrap()).expect_err("no family riesel hunt");
        assert!(err.contains("family hunts search twins only"), "{err}");
    }

    #[test]
    fn resume_tests_each_survivor_once() {
        let results = temp_results("resume");
        let stop = AtomicBool::new(false);
        // Uninterrupted: two twins, 4 threads, batches of 64.
        let mut whole = config(record_target(7), "whole", &results, 4);
        whole.twins = Some(2);
        whole.batch = Some(64);
        let a = hunt(&whole, &stop).unwrap();
        assert_eq!(a.twins.len(), 2);
        assert!(a.tests_minus > 50, "the twins should lie beyond the first 50 tests");
        // Stopped after exactly 50 tests, then resumed with other threads and batch size.
        let mut part = config(record_target(7), "part", &results, 2);
        part.twins = Some(2);
        part.batch = Some(16);
        part.max_tests = Some(50);
        let b1 = hunt(&part, &stop).unwrap();
        assert_eq!(b1.tests_minus, 50);
        assert_eq!(b1.next_index, 50);
        assert_eq!(b1.status, "test cap");
        part.max_tests = None;
        part.threads = 3;
        let b = hunt(&part, &stop).unwrap();
        assert_eq!(b.tests_minus, a.tests_minus);
        assert_eq!(b.tests_plus, a.tests_plus);
        assert_eq!(b.minus_primes, a.minus_primes);
        assert_eq!(b.next_index, a.next_index);
        assert_eq!(b.tests_minus, b.next_index, "one -1 test per survivor position");
        let key = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.m, t.index)).collect::<Vec<_>>();
        assert_eq!(key(&a), key(&b));
        assert_eq!(b.sieve_stages, read_record(&results.join("part.json")).unwrap().sieve_stages);
        check_json_twins(&results, "part");
        // Same tag, other seed: refused.
        let other = config(record_target(8), "part", &results, 2);
        let err = hunt(&other, &stop).unwrap_err();
        assert!(err.contains("settings"), "{err}");
        // The reduction is a stored setting: same tag, other reduction, refused.
        assert_eq!(b.settings.reduce, "special");
        let mut other = config(record_target(7), "part", &results, 2);
        other.reduce = Reduce::Generic;
        let err = hunt(&other, &stop).unwrap_err();
        assert!(err.contains("reduce"), "{err}");
        // The generic reduction gives the same hunt.
        let mut gen = config(record_target(7), "whole_generic", &results, 4);
        gen.twins = Some(2);
        gen.batch = Some(64);
        gen.reduce = Reduce::Generic;
        let g = hunt(&gen, &stop).unwrap();
        assert_eq!(g.settings.reduce, "generic");
        assert_eq!((g.tests_minus, g.tests_plus, g.minus_primes), (a.tests_minus, a.tests_plus, a.minus_primes));
        assert_eq!(key(&g), key(&a));
        check_json_twins(&results, "whole_generic");
        std::fs::remove_dir_all(&results).ok();
    }

    #[test]
    fn record_floats_round_trip_exactly() {
        // Records hold measured seconds; a resume compares them with what it reads back. serde_json parses
        // f64 exactly only with its `float_roundtrip` feature (without it this value reads back 1 ulp low).
        let x = 14.413343094678721f64;
        let s = StageRec { from_p: 3, to_p: 5, removed: 1, seconds: x, threads: 1, thread_seconds_per_removed: Some(x),
            survivors: 7, value_factor: Some(x) };
        let back: StageRec = serde_json::from_str(&serde_json::to_string_pretty(&s).unwrap()).unwrap();
        assert_eq!(back.seconds.to_bits(), x.to_bits());
        assert_eq!(back, s);
    }

    #[test]
    fn proven_only_with_certificate() {
        let dir = temp_results("proven");
        std::fs::create_dir_all(&dir).unwrap();
        // 3·2^2 ∓ 1 = 11, 13: a twin.
        let f = Form { k: Integer::from(3u32), m: 2 };
        let (l, p) = (llr(&f).unwrap(), proth(&f).unwrap());
        assert!(l.prime && p.prime);
        let good = dir.join("good.cert");
        prove_twin(&f, p.base, l.x, 0.0, &good).unwrap();
        assert!(verify_certificate(&Certificate::from_text(&std::fs::read_to_string(&good).unwrap()).unwrap()));
        // 1·2^3 ∓ 1 = 7, 9: not a twin; a made-up base and x must be refused, and no .cert is left.
        let bad = dir.join("bad.cert");
        let g = Form { k: Integer::from(1u32), m: 3 };
        assert!(prove_twin(&g, 3, 3, 0.0, &bad).is_err());
        assert!(!bad.exists());
        // A twin whose certificate cannot be written (the folder is missing) is refused.
        let nowhere = dir.join("missing_folder").join("x.cert");
        assert!(prove_twin(&f, p.base, l.x, 0.0, &nowhere).is_err());
        assert!(!nowhere.exists());
        // A hunt's JSON: every twin proven and backed by a verifying certificate.
        let cfg = config(record_target(3), "proven", &dir, 4);
        hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(check_json_twins(&dir, "proven"), 1);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn tag_lock_refuses_second_run() {
        let results = temp_results("lock");
        std::fs::create_dir_all(&results).unwrap();
        let lock = results.join("locked.lock");
        // A lock left by another run: refused with a message that names the file; the file is kept.
        std::fs::write(&lock, "other run").unwrap();
        let cfg = config(record_target(1), "locked", &results, 2);
        let err = hunt(&cfg, &AtomicBool::new(false)).unwrap_err();
        assert!(err.contains(&lock.display().to_string()) && err.contains("delete"), "{err}");
        assert!(!results.join("locked.json").exists());
        assert_eq!(std::fs::read_to_string(&lock).unwrap(), "other run");
        // Lock deleted: the run goes ahead, holds the lock, and removes it on a Ctrl+C stop.
        std::fs::remove_file(&lock).unwrap();
        let rec = hunt(&cfg, &AtomicBool::new(true)).unwrap();
        assert_eq!(rec.status, "interrupted");
        assert!(!lock.exists());
        // While a run holds the lock, a second take of the same tag is refused; another tag is not.
        let held = TagLock::take(&results, "locked").unwrap();
        assert!(TagLock::take(&results, "locked").is_err());
        assert!(TagLock::take(&results, "other").is_ok());
        drop(held);
        assert!(!lock.exists());
        // A normal stop removes it too.
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.status, "twins target reached");
        assert!(!lock.exists());
        std::fs::remove_dir_all(&results).ok();
    }

    #[test]
    fn family_hunt_table_k() {
        let k = table_k(&repo_root().join("results").join("kt_record.json"), 3).unwrap();
        assert_eq!(k, 462);
        let results = temp_results("family");
        let target = Target {
            mode: ModeSpec::Family { k, label: "table:3".into(), c_lo: None, c_hi: None },
            digits: 300,
            seed: 5,
        };
        let cfg = config(target, "fam", &results, 4);
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.twins.len(), 1);
        assert!(rec.twins[0].c.is_some());
        assert_eq!(check_json_twins(&results, "fam"), 1);
        std::fs::remove_dir_all(&results).ok();
    }

    /// Checks the stop rule on one report: stages from 2^16 doubling; every stage but the last has cost <= t·f,
    /// the last has cost > t·f or reached 2^40; f = min(1, N_needed / S) as recorded.
    fn check_auto(rep: &SieveReport, need: Need) {
        let (stages, t) = (&rep.stages, rep.t_test);
        assert!(t > 0.0);
        assert_eq!(rep.t_samples.len(), 3);
        assert_eq!(stages[0].to_p, 1 << 16);
        for w in stages.windows(2) {
            assert_eq!(w[1].from_p, w[0].to_p);
            assert_eq!(w[1].to_p, 2 * w[0].to_p);
            assert_eq!(w[1].survivors, w[0].survivors - w[1].removed);
        }
        for s in stages {
            let f = s.value_factor.expect("auto stages record f");
            let want = match need {
                Need::All => 1.0,
                Need::Twins(r) => (r as f64 * expected_tests_per_twin(rep.ln_n, s.to_p) / s.survivors as f64).min(1.0),
                Need::Seconds(x) => (x * 4.0 / t / s.survivors as f64).min(1.0),
            };
            assert!((f - want).abs() <= 1e-9 * want.max(1e-300), "f {f} want {want}");
        }
        let cost = |s: &StageRec| s.thread_seconds_per_removed.unwrap_or(f64::INFINITY);
        for s in &stages[..stages.len() - 1] {
            let lim = t * s.value_factor.unwrap();
            assert!(cost(s) <= lim, "stage to {} cost {} > t·f {lim} but the sieve went on", s.to_p, cost(s));
        }
        let last = stages.last().unwrap();
        assert!(cost(last) > t * last.value_factor.unwrap() || last.to_p == 1 << 40);
        assert_eq!(rep.depth, last.to_p);
    }

    /// 0.8.0: the test time the depth rule of a K·2^m hunt weighs its stages against. On the processor the measured
    /// single-thread time; on a card its wall seconds per test times the threads (the wall time a removal saves, in
    /// the sieve's unit of thread-seconds spread over the threads). Until 0.8.0 the card's 1 / rate was used, a
    /// removal valued at 1/threads of its worth. A time cap then needs x·rate tests, as it should.
    #[test]
    fn card_test_time_is_weighted_by_the_threads() {
        assert_eq!(sieve_test_time(0.25, None, 12), 0.25);
        assert_eq!(sieve_test_time(0.1, Some(10.0), 12), 1.2);
        let t = sieve_test_time(0.1, Some(10.0), 12);
        let f = Need::Seconds(30.0).factor(crate::kind::twin(), 1000.0, 1 << 20, 1000, 12, t);
        assert!((f - 0.3).abs() < 1e-12, "{f}");
    }

    #[test]
    fn auto_depth_rule() {
        let run = |need: Need| {
            let rep = sieve_only(&record_target(1), DepthRule::Auto, 4, need, Reduce::Auto, &mut |_| {}).unwrap();
            check_auto(&rep, need);
            rep
        };
        let all = run(Need::All);
        let one = run(Need::Twins(1));
        let many = run(Need::Twins(20));
        let quick = run(Need::Seconds(0.05));
        // A removed pair is worth less when fewer survivors will be tested: one twin sieves no deeper than 20
        // twins or than testing everything; a short time budget no deeper than testing everything.
        assert!(one.stages.last().unwrap().value_factor.unwrap() < 1.0);
        assert!(one.depth <= many.depth, "1 twin {} > 20 twins {}", one.depth, many.depth);
        assert!(one.depth <= all.depth);
        assert!(quick.depth <= all.depth);
    }

    /// T16 (added after the final review, finding 6): `kt sieve` with automatic depth times the method a hunt at
    /// the same size would use: `auto` is resolved on the first candidate, an explicit method is used as given.
    #[test]
    fn sieve_auto_depth_uses_resolved_reduce() {
        let t = record_target(1);
        let want = resolve_for_hunt(&plan(&t).unwrap()).unwrap();
        let rep = sieve_only(&t, DepthRule::Auto, 4, Need::Twins(1), Reduce::Auto, &mut |_| {}).unwrap();
        assert_eq!(rep.reduce, Some(want));
        check_auto(&rep, Need::Twins(1));
        let rep = sieve_only(&t, DepthRule::Auto, 4, Need::Twins(1), Reduce::Fft, &mut |_| {}).unwrap();
        assert_eq!(rep.reduce, Some(Reduce::Fft));
        check_auto(&rep, Need::Twins(1));
        // A fixed depth times nothing.
        let rep = sieve_only(&t, DepthRule::Fixed(1 << 16), 4, Need::All, Reduce::Auto, &mut |_| {}).unwrap();
        assert_eq!((rep.reduce, rep.t_samples.len()), (None, 0));
    }

    /// T33, adoption rule: for a record hunt `auto` is vfft where the chain takes the size on this CPU; a family
    /// hunt, and a CPU without AVX2, keep the timed choice between special and fft.
    #[test]
    fn auto_picks_vfft_for_record_hunts() {
        let p = plan(&record_target(1)).unwrap();
        let first = p.form_of(p.candidate(0)).unwrap();
        let want = if crate::proof::vfft_available(&first) { Reduce::Vfft } else { resolve_auto(&first) };
        assert_eq!(resolve_for_hunt(&p).unwrap(), want);
        assert_eq!(want == Reduce::Vfft, vfft_lanes().is_some());
        let k = table_k(&repo_root().join("results").join("kt_record.json"), 3).unwrap();
        let family = Target { mode: ModeSpec::Family { k, label: "table:3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 5 };
        assert_ne!(resolve_for_hunt(&plan(&family).unwrap()).unwrap(), Reduce::Vfft);
        let results = temp_results("autovfft");
        let mut cfg = config(record_target(1), "a", &results, 2);
        cfg.reduce = Reduce::Auto;
        cfg.twins = None;
        cfg.max_tests = Some(10);
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!((rec.settings.reduce.as_str(), rec.settings.reduce_resolved.as_str()), ("auto", want.name()));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16: a tiny hunt with reduce auto stores "auto" and the method it resolved to; the tests themselves refuse
    /// an unresolved Auto.
    #[test]
    fn auto_resolves_and_is_stored() {
        let results = temp_results("auto");
        let mut cfg = config(record_target(1), "auto", &results, 4);
        cfg.reduce = Reduce::Auto;
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.settings.reduce, "auto");
        let resolved = rec.settings.reduce_resolved.as_str();
        assert!(["special", "fft", "vfft"].contains(&resolved), "{resolved}");
        let back = read_record(&results.join("auto.json")).unwrap();
        assert_eq!(back.settings, rec.settings);
        let text = std::fs::read_to_string(results.join("auto.json")).unwrap();
        assert!(text.contains("\"reduce_resolved\""), "{text}");
        assert_eq!(rec.twins.len(), 1);
        assert_eq!(check_json_twins(&results, "auto"), 1);
        assert_eq!(rec.fft_fallbacks, 0);
        let f = plan(&record_target(1)).unwrap().form_of(rec.twins[0].k.parse().unwrap()).unwrap();
        assert!(llr_with(&f, Reduce::Auto).is_err() && crate::proof::proth_with(&f, Reduce::Auto).is_err());
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16: a resume must use the method the tag resolved to; `auto` keeps it; an old record still resumes.
    #[test]
    fn resume_refuses_changed_resolved_reduce() {
        let results = temp_results("resolved");
        let stop = AtomicBool::new(false);
        let mut cfg = config(record_target(11), "res", &results, 2);
        cfg.reduce = Reduce::Auto;
        cfg.twins = None;
        cfg.max_tests = Some(20);
        let a = hunt(&cfg, &stop).unwrap();
        assert_eq!(a.tests_minus, 20);
        let got = Reduce::parse(&a.settings.reduce_resolved).unwrap();
        let other = if got == Reduce::Fft { Reduce::Special } else { Reduce::Fft };
        // Explicit other method: refused, naming reduce_resolved; nothing tested.
        let mut c = config(record_target(11), "res", &results, 2);
        c.twins = None;
        c.max_tests = Some(40);
        c.reduce = other;
        let err = hunt(&c, &stop).unwrap_err();
        assert!(err.contains("reduce_resolved"), "{err}");
        assert_eq!(read_record(&results.join("res.json")).unwrap().tests_minus, 20);
        // auto again: the stored method is kept.
        c.reduce = Reduce::Auto;
        let b = hunt(&c, &stop).unwrap();
        assert_eq!((b.tests_minus, b.settings.reduce_resolved.as_str()), (40, a.settings.reduce_resolved.as_str()));
        assert_eq!(b.settings.reduce, "auto");
        // The stored method given explicitly: goes on.
        c.reduce = got;
        c.max_tests = Some(60);
        assert_eq!(hunt(&c, &stop).unwrap().tests_minus, 60);
        // A record written before reduce_resolved and the FFT counts existed resumes with its reduce.
        let mut old = config(record_target(11), "old", &results, 2);
        old.twins = None;
        old.max_tests = Some(10);
        hunt(&old, &stop).unwrap();
        let path = results.join("old.json");
        let mut v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        v["settings"].as_object_mut().unwrap().remove("reduce_resolved");
        let keys =
            ["fft_fallbacks", "max_fft_error", "spot_checks", "spot_disagreements", "plus_checks", "plus_disagreements"];
        for key in keys {
            v.as_object_mut().unwrap().remove(key);
        }
        for s in v["sessions"].as_array_mut().unwrap() {
            s.as_object_mut().unwrap().remove("spot_check");
        }
        std::fs::write(&path, serde_json::to_string_pretty(&v).unwrap()).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("reduce_resolved"));
        old.max_tests = Some(20);
        old.reduce = Reduce::Fft;
        let err = hunt(&old, &stop).unwrap_err();
        assert!(err.contains("reduce_resolved"), "{err}");
        old.reduce = Reduce::Special;
        let r = hunt(&old, &stop).unwrap();
        assert_eq!((r.tests_minus, r.settings.reduce_resolved.as_str()), (20, "special"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16 (review fix): a resume asked with `auto` reuses the stored `reduce_resolved` without timing again. The
    /// stored value is changed by hand to the other method; an `auto` resume must take it as it stands.
    #[test]
    fn resume_with_auto_reuses_stored_resolved() {
        let results = temp_results("autoreuse");
        let stop = AtomicBool::new(false);
        let mut cfg = config(record_target(13), "reuse", &results, 2);
        cfg.reduce = Reduce::Auto;
        cfg.twins = None;
        cfg.max_tests = Some(10);
        let a = hunt(&cfg, &stop).unwrap();
        let first = Reduce::parse(&a.settings.reduce_resolved).unwrap();
        let other = if first == Reduce::Fft { Reduce::Special } else { Reduce::Fft };
        let path = results.join("reuse.json");
        let mut v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        v["settings"]["reduce_resolved"] = serde_json::Value::from(other.name());
        std::fs::write(&path, serde_json::to_string_pretty(&v).unwrap()).unwrap();
        for (n, want) in [(20u64, other), (30, other)] {
            cfg.max_tests = Some(n);
            let r = hunt(&cfg, &stop).unwrap();
            assert_eq!((r.tests_minus, r.settings.reduce_resolved.as_str()), (n, want.name()));
            assert_eq!(r.settings.reduce, "auto");
        }
        // The method first chosen, now given explicitly, no longer matches the stored one: refused.
        cfg.reduce = first;
        cfg.max_tests = Some(40);
        assert!(hunt(&cfg, &stop).unwrap_err().contains("reduce_resolved"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16: an Fft hunt spot-checks −1 composites with Special; a flipped Fft verdict (test-only fault) stops the
    /// hunt with an error naming K and m.
    #[test]
    fn spot_check_disagreement_stops() {
        let results = temp_results("spot");
        let stop = AtomicBool::new(false);
        // A clean Fft hunt, every −1 composite spot-checked: no disagreement.
        let mut clean = config(record_target(1), "clean", &results, 4);
        clean.reduce = Reduce::Fft;
        clean.spot_check = 1;
        let a = hunt(&clean, &stop).unwrap();
        assert_eq!(a.settings.reduce_resolved, "fft");
        assert_eq!(a.twins.len(), 1);
        assert_eq!(a.spot_disagreements, 0);
        assert!(a.spot_checks > 0 && a.spot_checks <= a.tests_minus - a.minus_primes, "{}", a.spot_checks);
        assert!(a.max_fft_error > 0.0 && a.fft_fallbacks == 0);
        assert_eq!(a.sessions[0].spot_check, 1);
        // The same hunt with the −1 verdict of the twin flipped to composite.
        let tw = &a.twins[0];
        let mut bad = config(record_target(1), "fault", &results, 4);
        bad.reduce = Reduce::Fft;
        bad.spot_check = 1;
        bad.fault = Some((tw.index, Fault::FlipMinus));
        let err = hunt(&bad, &stop).unwrap_err();
        assert!(err.contains(&format!("K={} m={}", tw.k, tw.m)), "{err}");
        assert!(err.contains("with fft: prime=false") && err.contains("with special: prime=true"), "{err}");
        let rec = read_record(&results.join("fault.json")).unwrap();
        assert_eq!(rec.spot_disagreements, 1);
        assert!(rec.status.starts_with("error: spot check"), "{}", rec.status);
        assert_eq!(rec.twins.len(), 0);
        // The disputed position is not counted as tested: a resume would test it again.
        assert_eq!((rec.next_index, rec.tests_minus), (tw.index, tw.index));
        // Spot checks off: the fault goes unseen (which is why they exist).
        let mut off = config(record_target(1), "off", &results, 4);
        off.reduce = Reduce::Fft;
        off.spot_check = 0;
        off.fault = Some((tw.index, Fault::FlipMinus));
        off.max_tests = Some(tw.index + 1);
        let r = hunt(&off, &stop).unwrap();
        assert_eq!((r.spot_checks, r.twins.len()), (0, 0));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16 (added after the final review, finding 3): with a resolved Fft every +1 composite after a prime −1 side
    /// is tested again with Special, whatever --spot-check says; a flipped Fft Proth verdict stops the hunt.
    #[test]
    fn plus_side_checked_with_special() {
        let results = temp_results("plus");
        let stop = AtomicBool::new(false);
        let mut clean = config(record_target(1), "clean", &results, 4);
        clean.reduce = Reduce::Fft;
        clean.spot_check = 0;
        let a = hunt(&clean, &stop).unwrap();
        assert_eq!(a.twins.len(), 1);
        assert_eq!(a.plus_disagreements, 0);
        assert_eq!(a.plus_checks, a.minus_primes - a.twins.len() as u64, "{a:?}");
        assert!(a.plus_checks > 0, "seed 1 has −1 primes that are not twins");
        // The twin's +1 verdict flipped to composite under Fft, spot checks off: still caught.
        let tw = &a.twins[0];
        let mut bad = config(record_target(1), "fault", &results, 4);
        bad.reduce = Reduce::Fft;
        bad.spot_check = 0;
        bad.fault = Some((tw.index, Fault::FlipPlus));
        let err = hunt(&bad, &stop).unwrap_err();
        assert!(err.contains("plus-side check disagreement"), "{err}");
        assert!(err.contains(&format!("K={} m={}", tw.k, tw.m)), "{err}");
        assert!(err.contains("with fft: prime=false") && err.contains("with special: prime=true"), "{err}");
        let rec = read_record(&results.join("fault.json")).unwrap();
        assert_eq!(rec.plus_disagreements, 1);
        assert!(rec.status.starts_with("error: plus-side check"), "{}", rec.status);
        assert_eq!((rec.next_index, rec.tests_minus, rec.twins.len()), (tw.index, tw.index, 0));
        assert_eq!(rec.sessions.len(), 1);
        assert!(rec.sessions[0].stop.starts_with("error: plus-side check"), "{}", rec.sessions[0].stop);
        // Special hunts make no +1 checks.
        let mut sp = config(record_target(1), "special", &results, 4);
        sp.reduce = Reduce::Special;
        let r = hunt(&sp, &stop).unwrap();
        assert_eq!((r.plus_checks, r.twins.len()), (0, 1));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T16 (added after the final review, finding 8): an error from a test inside the hunt records a session.
    #[test]
    fn test_error_records_session() {
        let results = temp_results("testerr");
        let mut cfg = config(record_target(1), "err", &results, 2);
        cfg.twins = None;
        cfg.max_tests = Some(30);
        cfg.fault = Some((5, Fault::Error));
        let err = hunt(&cfg, &AtomicBool::new(false)).unwrap_err();
        assert!(err.contains("test fault: error at position 5"), "{err}");
        let rec = read_record(&results.join("err.json")).unwrap();
        assert!(rec.status.starts_with("error: test fault"), "{}", rec.status);
        assert_eq!((rec.next_index, rec.tests_minus), (5, 5));
        assert_eq!(rec.sessions.len(), 1, "{:?}", rec.sessions);
        assert!(rec.sessions[0].stop.starts_with("error: test fault"), "{}", rec.sessions[0].stop);
        assert_eq!(rec.sessions[0].tests_minus, 5);
        std::fs::remove_dir_all(&results).ok();
    }

    fn twin_key(r: &HuntRecord) -> Vec<(String, u32, u64)> {
        r.twins.iter().map(|t| (t.k.clone(), t.m, t.index)).collect()
    }

    fn hunt_counts(r: &HuntRecord) -> (u64, u64, u64, u64) {
        (r.tests_minus, r.tests_plus, r.minus_primes, r.next_index)
    }

    /// T33, pass mark (iv): a 300-digit hunt with `Reduce::Vfft` gives the same twins, −1 primes and test counts
    /// as with Special, for test caps around the lane count and for 1, 2 and 4 threads; and a whole hunt to two
    /// twins gives the same proven twins.
    #[test]
    fn vfft_hunt_matches_special() {
        let Some(w) = vfft_lanes() else { return };
        let results = temp_results("vfft");
        let stop = AtomicBool::new(false);
        for max in [1u64, 7, 8, 9, 200] {
            let mut sp = config(record_target(1), &format!("sp{max}"), &results, 4);
            sp.twins = None;
            sp.max_tests = Some(max);
            let a = hunt(&sp, &stop).unwrap();
            assert_eq!((a.settings.reduce_resolved.as_str(), a.tests_minus), ("special", max));
            for threads in [1usize, 2, 4] {
                let mut v = config(record_target(1), &format!("v{max}_{threads}"), &results, threads);
                v.reduce = Reduce::Vfft;
                v.chain = Chain::Plain;
                v.twins = None;
                v.max_tests = Some(max);
                let b = hunt(&v, &stop).unwrap();
                assert_eq!(b.settings.reduce_resolved, "vfft");
                assert_eq!(hunt_counts(&b), hunt_counts(&a), "cap {max}, {threads} threads");
                assert_eq!(twin_key(&b), twin_key(&a), "cap {max}, {threads} threads");
                assert_eq!(b.status, "test cap");
                assert_eq!((b.fft_fallbacks, b.plus_checks, b.spot_disagreements), (0, 0, 0));
                assert!(b.max_fft_error > 0.0 && b.max_fft_error < 0.25, "{}", b.max_fft_error);
                assert_eq!(b.sessions[0].batch % w, 0, "a batch is a whole number of groups");
                assert!(!b.sessions[0].simd.is_empty());
            }
        }
        let mut whole = config(record_target(7), "whole", &results, 4);
        whole.twins = Some(2);
        let a = hunt(&whole, &stop).unwrap();
        let mut v = config(record_target(7), "vwhole", &results, 4);
        v.twins = Some(2);
        v.reduce = Reduce::Vfft;
        v.chain = Chain::Plain;
        let b = hunt(&v, &stop).unwrap();
        assert_eq!(b.twins.len(), 2);
        assert_eq!((hunt_counts(&b), twin_key(&b)), (hunt_counts(&a), twin_key(&a)));
        assert_eq!(b.fft_fallbacks, 0);
        assert_eq!(check_json_twins(&results, "vwhole"), 2);
        std::fs::remove_dir_all(&results).ok();
    }

    /// T33: the reduction is a stored setting (an fft tag is not resumed with vfft, nor the reverse), and a stop
    /// request ends a vfft hunt after a whole batch of whole groups; the resumed hunt equals an uninterrupted one.
    #[test]
    fn vfft_resume_and_stop() {
        let Some(w) = vfft_lanes() else { return };
        let results = temp_results("vfftstop");
        let stop = AtomicBool::new(false);
        let mut f = config(record_target(7), "f", &results, 2);
        f.reduce = Reduce::Fft;
        f.twins = Some(2);
        f.max_tests = Some(10);
        assert_eq!(hunt(&f, &stop).unwrap().tests_minus, 10);
        f.reduce = Reduce::Vfft;
        f.chain = Chain::Plain;
        f.max_tests = Some(20);
        let err = hunt(&f, &stop).unwrap_err();
        assert!(err.contains("reduce"), "{err}");

        let mut whole = config(record_target(7), "whole", &results, 4);
        whole.twins = Some(2);
        let a = hunt(&whole, &stop).unwrap();
        assert!(a.tests_minus > 50);
        // A stop request raised when position 20 has been tested: the hunt ends with the batch that holds it.
        let mut v = config(record_target(7), "v", &results, 2);
        v.reduce = Reduce::Vfft;
        v.chain = Chain::Plain;
        v.twins = Some(2);
        v.batch = Some(12);
        v.fault = Some((20, Fault::Stop));
        let stopped = AtomicBool::new(false);
        let b1 = hunt(&v, &stopped).unwrap();
        let batch = 12usize.next_multiple_of(w) as u64;
        let want = (20 / batch + 1) * batch;
        assert_eq!(b1.status, "interrupted");
        assert_eq!(b1.sessions[0].batch as u64, batch, "the batch is rounded up to whole groups");
        assert_eq!((b1.next_index, b1.tests_minus), (want, want));
        assert_eq!(read_record(&results.join("v.json")).unwrap(), b1);
        v.fault = None;
        v.batch = None;
        v.threads = 3;
        let b = hunt(&v, &stop).unwrap();
        assert_eq!((hunt_counts(&b), twin_key(&b)), (hunt_counts(&a), twin_key(&a)));
        assert_eq!(b.sessions.len(), 2);
        assert_eq!(check_json_twins(&results, "v"), 2);
        // The reverse: a vfft tag is not resumed with fft.
        v.reduce = Reduce::Fft;
        let err = hunt(&v, &stop).unwrap_err();
        assert!(err.contains("reduce"), "{err}");
        std::fs::remove_dir_all(&results).ok();
    }

    /// T33: a vfft hunt spot-checks −1 composites with Special as an fft hunt does; a flipped −1 verdict stops
    /// the hunt; an error inside a group is recorded at its position.
    #[test]
    fn vfft_spot_check_and_faults() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("vfftspot");
        let stop = AtomicBool::new(false);
        let mut clean = config(record_target(1), "clean", &results, 4);
        clean.reduce = Reduce::Vfft;
        clean.chain = Chain::Plain;
        clean.spot_check = 1;
        let a = hunt(&clean, &stop).unwrap();
        assert_eq!(a.twins.len(), 1);
        assert_eq!((a.spot_disagreements, a.plus_checks, a.fft_fallbacks), (0, 0, 0));
        assert!(a.spot_checks > 0 && a.spot_checks <= a.tests_minus - a.minus_primes, "{}", a.spot_checks);
        assert_eq!(a.sessions[0].spot_check, 1);
        let tw = &a.twins[0];
        let mut bad = config(record_target(1), "fault", &results, 4);
        bad.reduce = Reduce::Vfft;
        bad.chain = Chain::Plain;
        bad.spot_check = 1;
        bad.fault = Some((tw.index, Fault::FlipMinus));
        let err = hunt(&bad, &stop).unwrap_err();
        assert!(err.contains(&format!("K={} m={}", tw.k, tw.m)), "{err}");
        assert!(err.contains("with vfft: prime=false") && err.contains("with special: prime=true"), "{err}");
        let rec = read_record(&results.join("fault.json")).unwrap();
        assert_eq!((rec.spot_disagreements, rec.next_index, rec.tests_minus), (1, tw.index, tw.index));
        let mut e = config(record_target(1), "err", &results, 2);
        e.reduce = Reduce::Vfft;
        e.chain = Chain::Plain;
        e.twins = None;
        e.max_tests = Some(30);
        e.fault = Some((5, Fault::Error));
        let err = hunt(&e, &stop).unwrap_err();
        assert!(err.contains("test fault: error at position 5"), "{err}");
        let rec = read_record(&results.join("err.json")).unwrap();
        assert_eq!((rec.next_index, rec.tests_minus), (5, 5));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T31, pass mark (iii): a 300-digit hunt in the checked order gives the same twins, −1 primes and test counts
    /// as with Special, for test caps around the lane count and 1, 2 and 4 threads; every test is checked and no
    /// spot check is made; a whole hunt to two twins gives the same proven twins.
    #[test]
    fn checked_hunt_matches_special() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("checked");
        let stop = AtomicBool::new(false);
        for max in [1u64, 8, 9, 200] {
            let mut sp = config(record_target(1), &format!("sp{max}"), &results, 4);
            sp.twins = None;
            sp.max_tests = Some(max);
            let a = hunt(&sp, &stop).unwrap();
            assert_eq!(a.settings.chain, "plain");
            for threads in [1usize, 2, 4] {
                let mut v = config(record_target(1), &format!("c{max}_{threads}"), &results, threads);
                v.reduce = Reduce::Vfft;
                v.chain = Chain::Checked;
                v.twins = None;
                v.max_tests = Some(max);
                let b = hunt(&v, &stop).unwrap();
                assert_eq!((b.settings.reduce_resolved.as_str(), b.settings.chain.as_str()), ("vfft", "checked"));
                assert_eq!(hunt_counts(&b), hunt_counts(&a), "cap {max}, {threads} threads");
                assert_eq!(twin_key(&b), twin_key(&a), "cap {max}, {threads} threads");
                assert_eq!((b.gerbicz_checks, b.gerbicz_failures, b.fft_fallbacks), (max, 0, 0));
                assert_eq!((b.spot_checks, b.plus_checks, b.fermat_pseudoprimes), (0, 0, 0));
                assert_eq!(b.fermat_prp, b.minus_primes);
                assert!(b.max_fft_error > 0.0 && b.max_fft_error < 0.25);
            }
        }
        let mut whole = config(record_target(7), "whole", &results, 4);
        whole.twins = Some(2);
        let a = hunt(&whole, &stop).unwrap();
        let mut v = config(record_target(7), "cwhole", &results, 4);
        v.twins = Some(2);
        v.reduce = Reduce::Vfft;
        v.chain = Chain::Checked;
        let b = hunt(&v, &stop).unwrap();
        assert_eq!((hunt_counts(&b), twin_key(&b)), (hunt_counts(&a), twin_key(&a)));
        assert_eq!((b.gerbicz_failures, b.fermat_prp), (0, b.minus_primes));
        assert!(b.minus_primes >= 2 && b.gerbicz_checks >= b.tests_minus);
        assert_eq!(check_json_twins(&results, "cwhole"), 2);
        std::fs::remove_dir_all(&results).ok();
    }

    /// T31, adoption: a new vfft tag gets the checked order unless told otherwise; other reductions the plain one.
    #[test]
    fn checked_is_the_order_of_new_vfft_tags() {
        assert_eq!(Chain::for_new_tag(Reduce::Vfft), Chain::Checked);
        for r in [Reduce::Special, Reduce::Generic, Reduce::Fft] {
            assert_eq!(Chain::for_new_tag(r), Chain::Plain);
        }
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("newtag");
        let stop = AtomicBool::new(false);
        let mut v = config(record_target(1), "v", &results, 2);
        v.reduce = Reduce::Vfft;
        v.twins = None;
        v.max_tests = Some(16);
        let rec = hunt(&v, &stop).unwrap();
        assert_eq!(rec.settings.chain, "checked");
        assert_eq!((rec.tests_minus, rec.gerbicz_checks, rec.spot_checks), (16, 16, 0));
        let mut f = config(record_target(1), "f", &results, 2);
        f.reduce = Reduce::Fft;
        f.twins = None;
        f.max_tests = Some(8);
        assert_eq!(hunt(&f, &stop).unwrap().settings.chain, "plain");
        // A vfft hunt the vertical chain does not take (a family: K is too large) runs as fft: plain order, and
        // the checked order is refused before a record is written.
        let k = table_k(&repo_root().join("results").join("kt_record.json"), 3).unwrap();
        let family =
            Target { mode: ModeSpec::Family { k, label: "table:3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 5 };
        let mut g = config(family.clone(), "g", &results, 2);
        g.reduce = Reduce::Vfft;
        g.twins = None;
        g.max_tests = Some(8);
        assert_eq!(hunt(&g, &stop).unwrap().settings.chain, "plain");
        let mut h = config(family, "h", &results, 2);
        h.reduce = Reduce::Vfft;
        h.chain = Chain::Checked;
        let err = hunt(&h, &stop).unwrap_err();
        assert!(err.contains("chain checked") && err.contains("does not take"), "{err}");
        assert!(!results.join("h.json").exists());
        std::fs::remove_dir_all(&results).ok();
    }

    /// Final review: a base-3 pseudoprime in a checked hunt (stood in for by a composite whose Fermat verdict is
    /// forced to "probable prime") is found composite by the LLR test and counted; the hunt goes on and ends with
    /// the same twins, −1 primes and test count.
    #[test]
    fn checked_hunt_counts_a_pseudoprime_and_goes_on() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("pseudo");
        let stop = AtomicBool::new(false);
        let mut a = config(record_target(1), "a", &results, 2);
        a.reduce = Reduce::Vfft;
        a.chain = Chain::Checked;
        let clean = hunt(&a, &stop).unwrap();
        assert_eq!((clean.twins.len(), clean.fermat_pseudoprimes), (1, 0));
        assert!(clean.twins[0].index > 3, "position 3 is tested and composite");
        let mut b = config(record_target(1), "b", &results, 2);
        b.reduce = Reduce::Vfft;
        b.chain = Chain::Checked;
        b.fault = Some((3, Fault::Prp));
        let rec = hunt(&b, &stop).unwrap();
        assert_eq!((hunt_counts(&rec), twin_key(&rec)), (hunt_counts(&clean), twin_key(&clean)));
        assert_eq!((rec.fermat_pseudoprimes, rec.fermat_prp), (1, clean.fermat_prp + 1));
        assert_eq!(check_json_twins(&results, "b"), 1);
        std::fs::remove_dir_all(&results).ok();
    }

    /// Final review: a vfft tag met where there are no vector lanes (a CPU without AVX2 and FMA, or
    /// `KT_SIMD=scalar`; here the scalar level is forced on the calling thread) is refused with a message that
    /// says so, and the record is left as it was. A new tag asked with vfft is refused too and writes no record.
    #[test]
    fn vfft_tag_without_lanes_is_refused_untouched() {
        crate::fftsq::force_scalar(true);
        assert!(vfft_lanes().is_none());
        let results = temp_results("nolanes");
        let stop = AtomicBool::new(false);
        let mut f = config(record_target(1), "t", &results, 2);
        f.reduce = Reduce::Fft;
        f.twins = None;
        f.max_tests = Some(8);
        hunt(&f, &stop).unwrap();
        // The record as a PC with lanes would have written it.
        let path = results.join("t.json");
        let mut rec = read_record(&path).unwrap();
        rec.settings.reduce = "auto".into();
        rec.settings.reduce_resolved = "vfft".into();
        rec.settings.chain = "checked".into();
        write_record(&path, &rec).unwrap();
        let before = std::fs::read(&path).unwrap();
        f.reduce = Reduce::Auto;
        f.max_tests = Some(16);
        let err = hunt(&f, &stop).unwrap_err();
        assert!(err.contains("tag t") && err.contains("AVX") && err.contains("unchanged"), "{err}");
        assert_eq!(std::fs::read(&path).unwrap(), before);
        let mut n = config(record_target(1), "n", &results, 2);
        n.reduce = Reduce::Vfft;
        let err = hunt(&n, &stop).unwrap_err();
        assert!(err.contains("AVX") && err.contains("--reduce fft"), "{err}");
        assert!(!results.join("n.json").exists());
        crate::fftsq::force_scalar(false);
        std::fs::remove_dir_all(&results).ok();
    }

    /// T31: the order is a stored setting. A tag is not resumed with the other order, `Chain::Auto` keeps the
    /// stored one, a record written before the field existed resumes with the plain order, and the checked order
    /// needs vfft. An error inside a checked group is recorded at its position.
    #[test]
    fn checked_is_a_stored_setting() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("chainset");
        let stop = AtomicBool::new(false);
        let mut p = config(record_target(7), "p", &results, 2);
        p.reduce = Reduce::Vfft;
        p.chain = Chain::Plain;
        p.twins = None;
        p.max_tests = Some(10);
        assert_eq!(hunt(&p, &stop).unwrap().settings.chain, "plain");
        p.chain = Chain::Checked;
        p.max_tests = Some(20);
        let err = hunt(&p, &stop).unwrap_err();
        assert!(err.contains("chain"), "{err}");
        p.chain = Chain::Auto;
        let r = hunt(&p, &stop).unwrap();
        assert_eq!((r.tests_minus, r.settings.chain.as_str(), r.gerbicz_checks), (20, "plain", 0));

        let mut c = config(record_target(7), "c", &results, 2);
        c.reduce = Reduce::Vfft;
        c.chain = Chain::Checked;
        c.twins = None;
        c.max_tests = Some(10);
        assert_eq!(hunt(&c, &stop).unwrap().settings.chain, "checked");
        c.chain = Chain::Plain;
        c.max_tests = Some(20);
        let err = hunt(&c, &stop).unwrap_err();
        assert!(err.contains("chain"), "{err}");
        c.chain = Chain::Auto;
        let r = hunt(&c, &stop).unwrap();
        assert_eq!((r.tests_minus, r.settings.chain.as_str(), r.gerbicz_checks), (20, "checked", 20));

        // A record from before the option: no `chain` in the settings, none of the new counts.
        let path = results.join("p.json");
        let mut v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        v["settings"].as_object_mut().unwrap().remove("chain");
        for key in ["gerbicz_checks", "gerbicz_failures", "fermat_prp", "fermat_pseudoprimes"] {
            v.as_object_mut().unwrap().remove(key);
        }
        std::fs::write(&path, serde_json::to_string_pretty(&v).unwrap()).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("chain"));
        p.max_tests = Some(30);
        let r = hunt(&p, &stop).unwrap();
        assert_eq!((r.tests_minus, r.settings.chain.as_str(), r.gerbicz_checks), (30, "plain", 0));

        // The checked order needs vfft; with another reduction a new tag is refused, and `Auto` means plain.
        let mut f = config(record_target(7), "f", &results, 2);
        f.reduce = Reduce::Fft;
        f.chain = Chain::Checked;
        f.max_tests = Some(5);
        let err = hunt(&f, &stop).unwrap_err();
        assert!(err.contains("vfft"), "{err}");
        f.chain = Chain::Auto;
        assert_eq!(hunt(&f, &stop).unwrap().settings.chain, "plain");
        // A new vfft tag with `Auto` takes the default order of the build.
        let mut d = config(record_target(7), "d", &results, 2);
        d.reduce = Reduce::Vfft;
        d.twins = None;
        d.max_tests = Some(8);
        assert_eq!(hunt(&d, &stop).unwrap().settings.chain, Chain::for_new_tag(Reduce::Vfft).name());
        assert_eq!(Chain::for_new_tag(Reduce::Fft), Chain::Plain);

        let mut e = config(record_target(1), "err", &results, 2);
        e.reduce = Reduce::Vfft;
        e.chain = Chain::Checked;
        e.twins = None;
        e.max_tests = Some(30);
        e.fault = Some((5, Fault::Error));
        let err = hunt(&e, &stop).unwrap_err();
        assert!(err.contains("test fault: error at position 5"), "{err}");
        let rec = read_record(&results.join("err.json")).unwrap();
        assert_eq!((rec.next_index, rec.tests_minus, rec.gerbicz_checks), (5, 5, 5));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T33: the test time of a vfft hunt is per number of a full group, so it is below a single fft test's.
    #[test]
    fn vfft_test_time_is_per_number() {
        let Some(w) = vfft_lanes() else { return };
        let plan = plan(&Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: false }, digits: 2000, seed: 1 })
            .unwrap();
        let v = median(&measure_llr(&plan, 3, Reduce::Vfft).unwrap());
        let f = median(&measure_llr(&plan, 3, Reduce::Fft).unwrap());
        // The comparison of times holds on the PC it was measured on (T33); on a shared build machine (the
        // variable `CI` is set there) the two times are printed and only the counts are checked.
        let timed = std::env::var_os("CI").is_none();
        println!("vfft {v} s per number in groups of {w}, fft {f} s");
        assert!(!timed || v < f, "vfft {v} s per number in groups of {w}, fft {f} s");
        let rep = time_size(None, 2000, Reduce::Vfft).unwrap();
        assert_eq!((rep.llr.len(), rep.proth.len(), rep.forms.len()), (3, 3, 3 * w));
        assert!(rep.stats.fft_squarings > 0 && rep.stats.fft_fallbacks == 0);
        assert!(!timed || rep.llr_median() < f, "{} against fft {f} s", rep.llr_median());
    }

    #[test]
    fn family_range_checks_largest_odd_c() {
        // k = 1, 5 digits: e = 7 (4^7 + 1 = 16385). c = 2^7 + 1 = 129 (odd) gives K = 129² >= 2^14 = 2^m, while the
        // last c = 130 = 2·65 gives K = 65² < 2^16. The range [1, 131) must be refused.
        let t = |hi: u64| Target {
            mode: ModeSpec::Family { k: Integer::from(1u32), label: "1".into(), c_lo: Some(1), c_hi: Some(hi) },
            digits: 5,
            seed: 0,
        };
        assert!(plan(&t(128)).is_ok());
        let err = plan(&t(131)).unwrap_err();
        assert!(err.contains("below 2^"), "{err}");
    }

    /// T47: the first setting stands unless a later one beats the one standing by more than 2%.
    #[test]
    fn trial_pick_needs_more_than_two_percent() {
        assert_eq!(pick_setting(&[100.0]), 0);
        assert_eq!(pick_setting(&[100.0, 101.9, 90.0, 80.0]), 0);
        assert_eq!(pick_setting(&[100.0, 102.0, 90.0, 80.0]), 0);
        assert_eq!(pick_setting(&[100.0, 102.1, 90.0, 80.0]), 1);
        // 104 does not beat the standing 103 by 2%; 106 does, and 108 does not beat 106.
        assert_eq!(pick_setting(&[100.0, 103.0, 104.0, 80.0]), 1);
        assert_eq!(pick_setting(&[100.0, 103.0, 106.0, 108.0]), 2);
        assert_eq!(pick_setting(&[100.0, 90.0, 80.0, 102.5]), 3);
    }

    /// T47: the settings of the trial, in the registered order: every lane count on all threads, then on half of
    /// them where there are at least 4.
    #[test]
    fn trial_settings_follow_lanes_and_threads() {
        use crate::fftsq::Simd::{Avx2, Avx512};
        let both = [(Avx512, 8), (Avx2, 4)];
        assert_eq!(trial_settings(&both, 12), vec![(Avx512, 8, 12), (Avx2, 4, 12), (Avx512, 8, 6), (Avx2, 4, 6)]);
        assert_eq!(trial_settings(&both, 4), vec![(Avx512, 8, 4), (Avx2, 4, 4), (Avx512, 8, 2), (Avx2, 4, 2)]);
        assert_eq!(trial_settings(&both, 5), vec![(Avx512, 8, 5), (Avx2, 4, 5), (Avx512, 8, 2), (Avx2, 4, 2)]);
        assert_eq!(trial_settings(&both, 3), vec![(Avx512, 8, 3), (Avx2, 4, 3)]);
        assert_eq!(trial_settings(&[(Avx2, 4)], 12), vec![(Avx2, 4, 12), (Avx2, 4, 6)]);
        assert_eq!(trial_settings(&[(Avx2, 4)], 1), vec![(Avx2, 4, 1)]);
        assert!(trial_settings(&[], 12).is_empty());
        // On this CPU: the lanes of the level in use first, then the narrower one, each with its own level.
        let levels = trial_levels();
        match vfft_lanes() {
            Some(8) => assert_eq!(levels, both.to_vec()),
            Some(4) => assert_eq!(levels.iter().map(|l| l.1).collect::<Vec<_>>(), vec![4]),
            _ => assert!(levels.is_empty()),
        }
        for (level, lanes) in levels {
            assert_eq!(crate::vsq::lanes(level), Some(lanes));
        }
    }

    /// T47: the load trial measures every setting and picks by the rule.
    #[test]
    fn load_trial_measures_every_setting() {
        if vfft_lanes().is_none() {
            return;
        }
        let p = plan(&record_target(1)).unwrap();
        let t = load_trial(&p, 4, 0.05).unwrap();
        let want = trial_settings(&trial_levels(), 4);
        assert_eq!(t.rows.len(), want.len());
        for (row, (level, lanes, threads)) in t.rows.iter().zip(want) {
            assert_eq!((row.simd.clone(), row.lanes, row.threads), (crate::fftsq::simd_name(level), lanes, threads));
            assert!(row.rate > 0.0 && row.rate.is_finite(), "{row:?}");
        }
        assert_eq!(t.chosen, pick_setting(&t.rows.iter().map(|r| r.rate).collect::<Vec<_>>()));
        assert!(t.seconds >= 0.05 * t.rows.len() as f64);
    }

    /// T47: the worker threads of a hunt run at the level the hunt was given, whatever the process's level is.
    #[test]
    fn test_pool_workers_run_at_the_given_level() {
        for level in std::iter::once(crate::fftsq::Simd::Scalar).chain(crate::fftsq::simd_available()) {
            let pool = test_pool(3, level).unwrap();
            assert_eq!(pool.current_num_threads(), 3);
            assert_eq!(pool.broadcast(|_| crate::fftsq::simd_in_use()), vec![level; 3]);
        }
    }

    /// T47: with the rule on, a new record hunt that `auto` gives to the own transform runs the load trial before
    /// the sieve, stores it, and tests with the chosen lanes and threads; the results are those of a hunt without
    /// it. A resumed tag keeps the stored choice and runs no new trial; with the rule off the stored choice is
    /// not applied.
    #[test]
    fn lane_trial_is_stored_applied_and_kept_on_resume() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("lanetrial");
        let stop = AtomicBool::new(false);
        let mut plain = config(record_target(1), "plain", &results, 4);
        plain.reduce = Reduce::Auto;
        plain.twins = None;
        plain.max_tests = Some(48);
        let p = hunt(&plain, &stop).unwrap();
        assert!(p.trial.is_none());
        assert_eq!((p.sessions[0].threads, p.settings.reduce_resolved.as_str()), (4, "vfft"));

        let mut c = config(record_target(1), "rule", &results, 4);
        c.reduce = Reduce::Auto;
        c.lane_trial = true;
        c.trial_secs = 0.05;
        c.twins = None;
        c.max_tests = Some(16);
        let a = hunt(&c, &stop).unwrap();
        let trial = a.trial.clone().expect("the trial is in the record");
        assert_eq!(trial.rows.len(), trial_settings(&trial_levels(), 4).len());
        let row = trial.rows[trial.chosen].clone();
        assert_eq!((a.threads, a.sessions[0].threads, a.sessions[0].simd.clone()), (4, row.threads, row.simd.clone()));
        assert_eq!(a.sessions[0].batch % (row.lanes * row.threads), 0);
        let stored = read_record(&results.join("rule.json")).unwrap();
        assert_eq!(stored.trial, a.trial);

        // Resume with another setting stored as the choice (the last row): it is applied, and no trial runs.
        let mut edited = stored.clone();
        let last = edited.trial.as_ref().unwrap().rows.len() - 1;
        edited.trial.as_mut().unwrap().chosen = last;
        write_record(&results.join("rule.json"), &edited).unwrap();
        let want = edited.trial.clone().unwrap().rows[last].clone();
        c.max_tests = Some(32);
        let b = hunt(&c, &stop).unwrap();
        assert_eq!(b.trial, edited.trial);
        assert_eq!((b.sessions[1].threads, b.sessions[1].simd.clone()), (want.threads, want.simd.clone()));
        assert_eq!(b.sessions[1].batch % (want.lanes * want.threads), 0);

        // Rule off (the user gave threads or a level): the stored choice is not applied.
        c.lane_trial = false;
        c.max_tests = Some(48);
        let d = hunt(&c, &stop).unwrap();
        assert_eq!(d.trial, edited.trial);
        assert_eq!((d.sessions[2].threads, d.sessions[2].simd.clone()), (4, p.sessions[0].simd.clone()));
        assert_eq!((hunt_counts(&d), twin_key(&d)), (hunt_counts(&p), twin_key(&p)));
        assert_eq!((d.gerbicz_checks, d.gerbicz_failures, d.fft_fallbacks), (p.gerbicz_checks, 0, 0));
        std::fs::remove_dir_all(&results).ok();
    }

    /// T47: no trial where the rule does not apply: a reduction the user named, a family hunt, a tag resumed
    /// without one.
    #[test]
    fn lane_trial_only_for_new_auto_record_hunts() {
        let results = temp_results("lanetrial_not");
        let stop = AtomicBool::new(false);
        for (tag, reduce) in [("v", Reduce::Vfft), ("f", Reduce::Fft), ("s", Reduce::Special)] {
            if reduce == Reduce::Vfft && vfft_lanes().is_none() {
                continue;
            }
            let mut c = config(record_target(1), tag, &results, 2);
            c.reduce = reduce;
            c.lane_trial = true;
            c.trial_secs = 0.05;
            c.twins = None;
            c.max_tests = Some(8);
            let r = hunt(&c, &stop).unwrap();
            assert!(r.trial.is_none(), "{tag}");
            assert_eq!(r.sessions[0].threads, 2, "{tag}");
        }
        let k = table_k(&repo_root().join("results").join("kt_record.json"), 3).unwrap();
        let family =
            Target { mode: ModeSpec::Family { k, label: "table:3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 5 };
        let mut g = config(family, "g", &results, 2);
        g.reduce = Reduce::Auto;
        g.lane_trial = true;
        g.twins = None;
        g.max_tests = Some(8);
        assert!(hunt(&g, &stop).unwrap().trial.is_none());
        // A tag made without the trial gets none when resumed with the rule on.
        let mut old = config(record_target(1), "old", &results, 2);
        old.reduce = Reduce::Auto;
        old.twins = None;
        old.max_tests = Some(8);
        hunt(&old, &stop).unwrap();
        old.lane_trial = true;
        old.max_tests = Some(16);
        let r = hunt(&old, &stop).unwrap();
        assert!(r.trial.is_none());
        assert_eq!(r.sessions[1].threads, 2);
        std::fs::remove_dir_all(&results).ok();
    }

    /// T47, not a pass mark: prints the load trial several times in a row at one size, to see how steady the
    /// rates and the choice are and whether they drift while the processor warms up. Run it alone:
    /// `KT_TRIAL_DIGITS=50000 KT_TRIAL_ROUNDS=12 cargo test --release -p kt-core load_trial_probe -- --ignored
    /// --nocapture`.
    #[test]
    #[ignore]
    fn load_trial_probe() {
        let env = |name: &str, default: u64| std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(default);
        let (digits, rounds, threads) = (env("KT_TRIAL_DIGITS", 50_000), env("KT_TRIAL_ROUNDS", 12), env("KT_TRIAL_THREADS", 12));
        let secs = env("KT_TRIAL_MS", 1000) as f64 / 1000.0;
        let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: Some(20_000_000), exact: true }, digits, seed: 7 };
        let p = plan(&t).unwrap();
        let t0 = Instant::now();
        for round in 0..rounds {
            let at = t0.elapsed().as_secs_f64();
            let t = load_trial(&p, threads as usize, secs).unwrap();
            let rates: Vec<String> =
                t.rows.iter().map(|r| format!("{}x{} {:9.0}", r.lanes, r.threads, r.rate)).collect();
            println!("round {round:2} at {at:6.1} s: {}  -> {}x{}", rates.join("  "), t.rows[t.chosen].lanes, t.rows[t.chosen].threads);
        }
    }

    /// T47: a record written before the trial existed reads as one without a trial.
    #[test]
    fn record_without_trial_field_reads() {
        let results = temp_results("lanetrial_old");
        let stop = AtomicBool::new(false);
        let mut c = config(record_target(1), "o", &results, 2);
        c.twins = None;
        c.max_tests = Some(4);
        let rec = hunt(&c, &stop).unwrap();
        let mut v = serde_json::to_value(&rec).unwrap();
        v.as_object_mut().unwrap().remove("trial").expect("the record has the field");
        let back: HuntRecord = serde_json::from_value(v).unwrap();
        assert_eq!(back, rec);
        std::fs::remove_dir_all(&results).ok();
    }

    /// A record as JSON without its times (and without the results folder, which is a temporary one).
    fn record_without_times(rec: &HuntRecord) -> serde_json::Value {
        let mut v = serde_json::to_value(rec).unwrap();
        let o = v.as_object_mut().unwrap();
        for key in ["sieve_seconds", "t_test", "t_test_samples", "test_seconds", "total_seconds"] {
            o.remove(key).expect("a field of the record");
        }
        for (list, keys) in [
            ("sieve_stages", &["seconds", "thread_seconds_per_removed"][..]),
            ("sessions", &["started_utc", "seconds"][..]),
            ("twins", &["seconds"][..]),
        ] {
            for item in o[list].as_array_mut().unwrap() {
                for key in keys {
                    item.as_object_mut().unwrap().remove(*key).expect("a field of the list");
                }
            }
        }
        // The windows after the first (a record in its first window has none): their sieve times.
        for w in o.get_mut("windows").and_then(|w| w.as_array_mut()).into_iter().flatten() {
            let w = w.as_object_mut().unwrap();
            w.remove("sieve_seconds").expect("a field of the window");
            for st in w["sieve_stages"].as_array_mut().unwrap() {
                for key in ["seconds", "thread_seconds_per_removed"] {
                    st.as_object_mut().unwrap().remove(key).expect("a field of the stage");
                }
            }
        }
        v
    }

    /// The record of the hunt below, times left out, as the code before the device interface (Card path 1)
    /// wrote it: the checked order on 2 threads at AVX2, batches of 16, position 3 a stand-in pseudoprime.
    const CHECKED_RECORD_BEFORE_DEVICE: &str = r#"{"candidates":3595368,"depth":1048576,"depth_rule":"fixed: sieve straight to B = 1048576","expected_tests_per_twin":777.2656819409344,"fermat_prp":4,"fermat_pseudoprimes":1,"fft_fallbacks":0,"format":"kt-hunt-1","gerbicz_checks":27,"gerbicz_failures":0,"k_label":null,"max_fft_error":0.0234375,"minus_primes":3,"next_index":27,"pair_digits":[299,299],"plus_checks":0,"plus_disagreements":0,"rejected":[],"sessions":[{"batch":16,"simd":"avx2","spot_check":0,"stop":"twins target reached","tests_minus":27,"threads":2}],"settings":{"chain":"checked","depth":"1048576","digits":300,"e":null,"exact_digits":false,"k":null,"k_bits":40,"m":954,"mode":"record","range_hi":592343365228,"range_lo":592336174492,"reduce":"vfft","reduce_resolved":"vfft","seed":1},"sieve_file":"sieve/d.sieve","sieve_stages":[{"from_p":3,"removed":3579707,"survivors":15661,"threads":2,"to_p":1048576,"value_factor":null}],"spot_checks":0,"spot_disagreements":0,"status":"twins target reached","survivors":15661,"tag":"d","tests_minus":27,"tests_plus":3,"threads":2,"trial":null,"twins":[{"c":null,"cert":"certs/d_592339604955_954.cert","digits":299,"index":26,"k":"592339604955","m":954,"status":"proven"}],"twins_target":1}"#;

    /// A device that hands every batch to the processor and counts the batches and forms it was given.
    struct Counting {
        inner: crate::device::CpuDevice,
        calls: std::sync::atomic::AtomicUsize,
        forms: std::sync::atomic::AtomicUsize,
    }

    impl FermatDevice for Counting {
        fn name(&self) -> String {
            "counting".into()
        }
        fn accepts(&self, form: &Form) -> bool {
            self.inner.accepts(form)
        }
        fn fermat(&self, forms: &[Form]) -> Result<Vec<(crate::proof::FermatResult, ArithStats)>> {
            self.calls.fetch_add(1, Ordering::SeqCst);
            self.forms.fetch_add(forms.len(), Ordering::SeqCst);
            self.inner.fermat(forms)
        }
    }

    /// Card path 1: the checked order asks a [`FermatDevice`] once per batch; through the processor's device,
    /// whether the hunt's own or one handed in, the record is the one the code before the interface wrote,
    /// field for field except the times.
    #[test]
    fn checked_hunt_record_same_through_device() {
        use crate::fftsq::Simd;
        if !crate::fftsq::simd_available().contains(&Simd::Avx2) || crate::vsq::lanes(Simd::Avx2).is_none() {
            return;
        }
        let mut want: serde_json::Value = serde_json::from_str(CHECKED_RECORD_BEFORE_DEVICE).unwrap();
        // Card path 2 added two fields: no device report (the processor ran no card trial), and each session's
        // device, "cpu" for the hunt's own and the name of the device handed in.
        want["device"] = serde_json::Value::Null;
        let mut want_given = want.clone();
        want["sessions"][0]["device"] = "cpu".into();
        want_given["sessions"][0]["device"] = "counting".into();
        crate::fftsq::force_level(Some(Simd::Avx2));
        let results = temp_results("devrec");
        let stop = AtomicBool::new(false);
        let mut c = config(record_target(1), "d", &results, 2);
        c.reduce = Reduce::Vfft;
        c.chain = Chain::Checked;
        c.batch = Some(16);
        c.fault = Some((3, Fault::Prp));
        let own = hunt(&c, &stop);
        std::fs::remove_dir_all(&results).ok();
        let dev = Counting {
            inner: crate::device::CpuDevice::new(2, Simd::Avx2).unwrap(),
            calls: Default::default(),
            forms: Default::default(),
        };
        let given = hunt_with(&c, &stop, Some(&dev));
        crate::fftsq::force_level(None);
        assert_eq!(record_without_times(&own.unwrap()), want);
        assert_eq!(record_without_times(&given.unwrap()), want_given);
        // Two batches of 16; the twin at position 26 ends the hunt inside the second.
        assert_eq!((dev.calls.load(Ordering::SeqCst), dev.forms.load(Ordering::SeqCst)), (2, 32));
        assert_eq!(check_json_twins(&results, "d"), 1);
        std::fs::remove_dir_all(&results).ok();
    }

    // -----------------------------------------------------------------------------------------------------
    // Card path 2: the hunt's three stages, with the test device `Slow` (device.rs).

    use crate::device::slow::{Slow, Stage};

    /// `Slow` on a processor device of `threads` workers at the level in use, `batch` numbers per batch.
    fn slow(threads: usize, batch: usize) -> Slow {
        Slow::new(crate::device::CpuDevice::new(threads, crate::fftsq::simd_in_use()).unwrap(), batch)
    }

    /// A checked hunt (the order a staged device needs).
    fn checked_config(target: Target, tag: &str, results: &Path, threads: usize) -> HuntConfig {
        let mut c = config(target, tag, results, threads);
        c.reduce = Reduce::Vfft;
        c.chain = Chain::Checked;
        c
    }

    /// A record without its times and without its sessions: what does not depend on the device, the batch or the
    /// threads.
    fn record_core(rec: &HuntRecord) -> serde_json::Value {
        let mut v = record_without_times(rec);
        let o = v.as_object_mut().unwrap();
        for key in ["sessions", "status"] {
            o.remove(key).expect("a field of the record");
        }
        v
    }

    /// The parts of the sessions that are not times.
    fn session_counts(rec: &HuntRecord) -> Vec<(usize, u64, String, usize)> {
        rec.sessions.iter().map(|s| (s.threads, s.tests_minus, s.stop.clone(), s.batch)).collect()
    }

    /// The staged hunt's record equals the processor hunt's (same seed, same batch), times aside; the twin target
    /// is reached inside a batch while the next one is already on its way.
    #[test]
    fn staged_hunt_record_equals_plain() {
        if vfft_lanes().is_none() {
            return;
        }
        let (ra, rb) = (temp_results("staged_eq_a"), temp_results("staged_eq_b"));
        let stop = AtomicBool::new(false);
        let mut c = checked_config(record_target(7), "s", &ra, 2);
        c.twins = Some(2);
        c.batch = Some(8);
        let a = hunt(&c, &stop).unwrap();
        assert!(a.tests_minus > 24 && !a.tests_minus.is_multiple_of(8), "{}", a.tests_minus);
        let dev = slow(2, 8);
        let mut d = checked_config(record_target(7), "s", &rb, 2);
        d.twins = Some(2);
        let b = hunt_with(&d, &stop, Some(&dev)).unwrap();
        assert_eq!(record_core(&b), record_core(&a));
        assert_eq!(b.status, a.status);
        assert_eq!(session_counts(&b), session_counts(&a), "the hunt's batch is the device's");
        assert_eq!(check_json_twins(&rb, "s"), 2);
        let judged = dev.spans().iter().filter(|s| s.stage == Stage::Judge).count() as u64;
        assert!(judged >= a.tests_minus.div_ceil(8), "every applied batch was judged");
        std::fs::remove_dir_all(&ra).ok();
        std::fs::remove_dir_all(&rb).ok();
    }

    /// The stages overlap: the device runs batch i + 1 before batch i is judged, and batch i + 1 is prepared
    /// before the device ends batch i. (The device holds each stage until the next batch's earlier stage has
    /// begun, at most 20 s: a hunt that runs the stages one after the other fails here on the recorded times.)
    #[test]
    fn staged_stages_overlap() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("staged_overlap");
        let n = 4;
        let mut dev = slow(2, 8);
        dev.gate = Some(n);
        let mut c = checked_config(record_target(1), "o", &results, 2);
        c.twins = None;
        c.max_tests = Some(8 * n as u64);
        let rec = hunt_with(&c, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!((rec.tests_minus, rec.status.as_str()), (8 * n as u64, "test cap"));
        let spans = dev.spans();
        let span = |stage: Stage, batch: usize| *spans.iter().find(|s| s.stage == stage && s.batch == batch).expect("a stage ran");
        for i in 0..n - 1 {
            assert!(span(Stage::Run, i + 1).start < span(Stage::Judge, i).end, "run {} begins before judge {i} ends", i + 1);
            assert!(span(Stage::Prepare, i + 1).start < span(Stage::Run, i).end, "prepare {} begins before run {i} ends", i + 1);
        }
        assert_eq!(spans.iter().filter(|s| s.stage == Stage::Run).count(), n, "no batch beyond the cap was run");
        std::fs::remove_dir_all(&results).ok();
    }

    /// A stop asked for while batch 2 is on the device: the hunt ends at a batch boundary with whole batches only,
    /// the batch on the device is judged and applied (its work is not wasted), the batch prepared ahead is never run
    /// and leaves no trace, and the resumed hunt gives the uninterrupted record.
    #[test]
    fn staged_stop_leaves_no_trace() {
        if vfft_lanes().is_none() {
            return;
        }
        let (ra, rb) = (temp_results("staged_stop_a"), temp_results("staged_stop_b"));
        let mut c = checked_config(record_target(7), "s", &ra, 2);
        c.twins = Some(2);
        let a = hunt(&c, &AtomicBool::new(false)).unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let mut dev = slow(2, 8);
        dev.stop_at_run = Some((1, Arc::clone(&stop)));
        let mut d = checked_config(record_target(7), "s", &rb, 2);
        d.twins = Some(2);
        let b1 = hunt_with(&d, &stop, Some(&dev)).unwrap();
        assert_eq!(b1.status, "interrupted");
        assert_eq!(b1.next_index, 16, "batches 1 and 2 (the one on the device when the stop came), whole");
        assert_eq!(b1.tests_minus, b1.next_index);
        assert_eq!(b1.gerbicz_checks, b1.tests_minus);
        assert_eq!(b1.sessions[0].tests_minus, 16);
        let runs = dev.spans().iter().filter(|s| s.stage == Stage::Run).count();
        assert_eq!(runs, 2, "the batch prepared ahead was not run");
        assert_eq!(read_record(&rb.join("s.json")).unwrap(), b1);
        let b = hunt_with(&d, &AtomicBool::new(false), Some(&slow(2, 8))).unwrap();
        assert_eq!(record_core(&b), record_core(&a));
        assert_eq!(b.sessions.len(), 2);
        assert_eq!(check_json_twins(&rb, "s"), 2);
        std::fs::remove_dir_all(&ra).ok();
        std::fs::remove_dir_all(&rb).ok();
    }

    /// The user's stop arrives while the first batch is on the device: that batch is judged and applied before the
    /// hunt ends (8 tests, not 0), nothing else runs, and a resume on the processor gives the uninterrupted record.
    /// The time cap is a stop of the same kind: every batch the device began is applied.
    #[test]
    fn staged_interrupt_keeps_running_batch() {
        if vfft_lanes().is_none() {
            return;
        }
        let (ra, rb, rc) = (temp_results("staged_keep_a"), temp_results("staged_keep_b"), temp_results("staged_keep_c"));
        let mut c = checked_config(record_target(7), "s", &ra, 2);
        c.twins = Some(2);
        let a = hunt(&c, &AtomicBool::new(false)).unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let mut dev = slow(2, 8);
        dev.stop_at_run = Some((0, Arc::clone(&stop)));
        let mut d = checked_config(record_target(7), "s", &rb, 2);
        d.twins = Some(2);
        let b1 = hunt_with(&d, &stop, Some(&dev)).unwrap();
        assert_eq!((b1.status.as_str(), b1.next_index, b1.tests_minus, b1.gerbicz_checks), ("interrupted", 8, 8, 8));
        assert_eq!(dev.spans().iter().filter(|s| s.stage == Stage::Run).count(), 1);
        assert_eq!(dev.spans().iter().filter(|s| s.stage == Stage::Judge).count(), 1);
        let cpu = crate::device::CpuDevice::new(2, crate::fftsq::simd_in_use()).unwrap();
        let b = hunt_with(&d, &AtomicBool::new(false), Some(&cpu)).unwrap();
        assert_eq!(record_core(&b), record_core(&a));
        // The time cap (here passed before the first batch, since the sieve of a new tag takes longer than 1 ms):
        // the device begins no batch after it, and whatever it did begin is applied, in whole batches.
        let mut t = checked_config(record_target(7), "s", &rc, 2);
        t.twins = Some(2);
        t.max_seconds = Some(0.001);
        let dev = slow(2, 8);
        let r = hunt_with(&t, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!(r.status, "time cap");
        let runs = dev.spans().iter().filter(|s| s.stage == Stage::Run).count() as u64;
        assert_eq!(r.tests_minus, 8 * runs, "every batch the device ran is applied, whole");
        for x in [ra, rb, rc] {
            std::fs::remove_dir_all(&x).ok();
        }
    }

    /// The last batch is short when the candidates left are not a multiple of the batch, and when the test cap
    /// is smaller than one batch; with no candidate left the hunt ends at once. Nothing waits for a batch that
    /// never comes.
    #[test]
    fn staged_last_short_batch() {
        if vfft_lanes().is_none() {
            return;
        }
        let (ra, rb) = (temp_results("staged_short_a"), temp_results("staged_short_b"));
        let small = Target { mode: ModeSpec::Record { k_bits: 40, k_count: Some(20_000), exact: false }, digits: 300, seed: 3 };
        let stop = AtomicBool::new(false);
        let mut c = checked_config(small.clone(), "s", &ra, 2);
        c.twins = None;
        let a = hunt(&c, &stop).unwrap();
        assert_eq!(a.status, "survivors exhausted");
        let n = a.survivors;
        let batch = (5..).find(|&b| !n.is_multiple_of(b) && n / b >= 2).unwrap() as usize;
        let b = hunt_with(&c_for(&small, &rb), &stop, Some(&slow(2, batch))).unwrap();
        assert_eq!(record_core(&b), record_core(&a), "{n} candidates in batches of {batch}");
        assert_eq!((b.status.as_str(), b.tests_minus), ("survivors exhausted", n));
        // Nothing left: the resumed hunt ends at once.
        let dev = slow(2, batch);
        let e = hunt_with(&c_for(&small, &rb), &stop, Some(&dev)).unwrap();
        assert_eq!((e.status.as_str(), e.tests_minus, e.sessions.len(), e.sessions[1].tests_minus), ("survivors exhausted", n, 2, 0));
        assert!(dev.spans().is_empty(), "no batch was prepared");
        // A test cap smaller than one batch.
        let (rc, rd) = (temp_results("staged_short_c"), temp_results("staged_short_d"));
        let mut p = checked_config(small.clone(), "s", &rc, 2);
        p.twins = None;
        p.max_tests = Some(3);
        let pa = hunt(&p, &stop).unwrap();
        let mut q = checked_config(small, "s", &rd, 2);
        q.twins = None;
        q.max_tests = Some(3);
        let qb = hunt_with(&q, &stop, Some(&slow(2, 16))).unwrap();
        assert_eq!((qb.status.as_str(), qb.tests_minus, qb.next_index), ("test cap", 3, 3));
        assert_eq!(record_core(&qb), record_core(&pa));
        for r in [ra, rb, rc, rd] {
            std::fs::remove_dir_all(&r).ok();
        }
    }

    /// The checked hunt of `staged_last_short_batch` to the end, in `results`.
    fn c_for(t: &Target, results: &Path) -> HuntConfig {
        let mut c = checked_config(t.clone(), "s", results, 2);
        c.twins = None;
        c
    }

    /// An error of the device in its run of batch 3: the session records it, batches 1 and 2 are applied, and the
    /// hunt resumed on the processor completes with the uninterrupted record.
    #[test]
    fn staged_device_error_stops_cleanly() {
        if vfft_lanes().is_none() {
            return;
        }
        let (ra, rb) = (temp_results("staged_err_a"), temp_results("staged_err_b"));
        let mut c = checked_config(record_target(7), "s", &ra, 2);
        c.twins = Some(2);
        let a = hunt(&c, &AtomicBool::new(false)).unwrap();
        let mut dev = slow(2, 8);
        dev.fail_run = Some(2);
        let mut d = checked_config(record_target(7), "s", &rb, 2);
        d.twins = Some(2);
        let err = hunt_with(&d, &AtomicBool::new(false), Some(&dev)).unwrap_err();
        assert!(err.contains("slow: device error in run of batch 2"), "{err}");
        let rec = read_record(&rb.join("s.json")).unwrap();
        assert!(rec.status.starts_with("error: slow"), "{}", rec.status);
        assert_eq!((rec.next_index, rec.tests_minus, rec.gerbicz_checks), (16, 16, 16));
        assert_eq!(rec.sessions.len(), 1);
        assert!(rec.sessions[0].stop.starts_with("error: slow"), "{}", rec.sessions[0].stop);
        assert_eq!(rec.sessions[0].tests_minus, 16);
        let cpu = crate::device::CpuDevice::new(2, crate::fftsq::simd_in_use()).unwrap();
        let b = hunt_with(&d, &AtomicBool::new(false), Some(&cpu)).unwrap();
        assert_eq!(record_core(&b), record_core(&a));
        assert_eq!(check_json_twins(&rb, "s"), 2);
        std::fs::remove_dir_all(&ra).ok();
        std::fs::remove_dir_all(&rb).ok();
    }

    /// The failure rule: three numbers in a row whose check failed, or ten in a hunt, stop the hunt with an error
    /// that says the device is not reliable; the record keeps what was tested up to the last of them. Two in a
    /// row and three in all do not stop it.
    #[test]
    fn failures_stop_the_hunt() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("staged_failures");
        let run = |tag: &str, failed: &[usize], max: u64| {
            let mut dev = slow(2, 8);
            dev.failed = failed.iter().copied().collect();
            let mut c = checked_config(record_target(1), tag, &results, 2);
            c.twins = None;
            c.max_tests = Some(max);
            let r = hunt_with(&c, &AtomicBool::new(false), Some(&dev));
            (r, read_record(&results.join(format!("{tag}.json"))).unwrap())
        };
        let (r, rec) = run("row", &[5, 6, 7], 64);
        let e = r.unwrap_err();
        assert!(e.contains("not reliable") && e.contains("slow") && e.contains("in a row"), "{e}");
        assert_eq!((rec.next_index, rec.tests_minus, rec.gerbicz_failures), (8, 8, 3));
        assert!(rec.status.contains("not reliable"), "{}", rec.status);
        let spread: Vec<usize> = (0..10).map(|i| 1 + 3 * i).collect();
        let (r, rec) = run("spread", &spread, 64);
        let e = r.unwrap_err();
        assert!(e.contains("not reliable") && e.contains("10"), "{e}");
        assert_eq!((rec.next_index, rec.gerbicz_failures), (29, 10));
        let (r, rec) = run("few", &[1, 2, 5], 16);
        assert_eq!(r.unwrap().status, "test cap");
        assert_eq!((rec.tests_minus, rec.gerbicz_failures), (16, 3));
        std::fs::remove_dir_all(&results).ok();
    }

    // -----------------------------------------------------------------------------------------------------
    // Card path 2: the device in the record, and the device's rate in the depth rule.

    /// A device report as a card's trial would give it, with `rate` tests per second.
    fn report(rate: f64) -> crate::device::DeviceReport {
        crate::device::DeviceReport {
            name: "test card".into(),
            batch: 64,
            arith: "d = 17, length 2^12".into(),
            trial: vec![(32, 0.9 * rate), (64, rate), (128, 0.95 * rate)],
            tests_per_second: rate,
        }
    }

    /// A record written before the device fields existed reads without error: no device report, and every
    /// session on the processor.
    #[test]
    fn record_without_device_fields_reads() {
        let results = temp_results("device_old");
        let mut c = config(record_target(1), "o", &results, 2);
        c.twins = None;
        c.max_tests = Some(4);
        let rec = hunt(&c, &AtomicBool::new(false)).unwrap();
        assert_eq!((rec.device.as_ref(), rec.sessions[0].device.as_str()), (None, "cpu"));
        let mut v = serde_json::to_value(&rec).unwrap();
        let o = v.as_object_mut().unwrap();
        o.remove("device").expect("the record has the field");
        for s in o["sessions"].as_array_mut().unwrap() {
            s.as_object_mut().unwrap().remove("device").expect("a session has the field");
        }
        let text = serde_json::to_string_pretty(&v).unwrap();
        assert!(!text.contains("\"device\""));
        let back: HuntRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(back, rec);
        // And it resumes.
        std::fs::write(results.join("o.json"), text).unwrap();
        c.max_tests = Some(8);
        let r = hunt(&c, &AtomicBool::new(false)).unwrap();
        assert_eq!((r.tests_minus, r.sessions.len(), r.sessions[1].device.as_str()), (8, 2, "cpu"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// With a device report of 50 tests per second the new tag's test time is 0.02 s: no test is timed on the
    /// processor and no load trial runs, the sieve's depth rule uses 0.02 s (its recorded factor f of a time budget
    /// is x·threads/t over the survivors), and the report is in the record.
    #[test]
    fn device_rate_sets_t_test() {
        let results = temp_results("device_rate");
        let mut c = config(record_target(1), "r", &results, 2);
        c.reduce = Reduce::Auto;
        c.lane_trial = true;
        c.trial_secs = 0.05;
        c.depth = DepthRule::Auto;
        c.twins = None;
        c.max_seconds = Some(0.01);
        c.device_report = Some(report(50.0));
        let rec = hunt(&c, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.t_test, 0.02);
        assert!(rec.t_test_samples.is_empty(), "no test was timed: {:?}", rec.t_test_samples);
        assert!(rec.trial.is_none(), "no load trial ran");
        assert_eq!(rec.device, Some(report(50.0)));
        // 0.8.0: the depth rule weighs a test on the device at its seconds per test times the threads (2 here).
        let t = 0.02 * 2.0;
        assert_eq!(rec.sieve_value, Some(t), "the record shows the weighted test time");
        let stages = &rec.sieve_stages;
        assert!(!stages.is_empty());
        for s in stages {
            let f = s.value_factor.expect("auto stages record f");
            let want = (0.01 * 2.0 / t / s.survivors as f64).min(1.0);
            assert!((f - want).abs() <= 1e-9 * want, "f {f}, want {want} for t = {t}");
        }
        let cost = |s: &StageRec| s.thread_seconds_per_removed.unwrap_or(f64::INFINITY);
        for s in &stages[..stages.len() - 1] {
            assert!(cost(s) <= t * s.value_factor.unwrap());
        }
        let last = stages.last().unwrap();
        assert!(cost(last) > t * last.value_factor.unwrap() || last.to_p == 1 << 40);
        let stored = read_record(&results.join("r.json")).unwrap();
        assert_eq!(stored.device, rec.device);
        // A rate of zero is refused before anything is written.
        let mut z = config(record_target(1), "z", &results, 2);
        z.device_report = Some(report(0.0));
        let e = hunt(&z, &AtomicBool::new(false)).unwrap_err();
        assert!(e.contains("tests per second"), "{e}");
        assert!(!results.join("z.json").exists());
        std::fs::remove_dir_all(&results).ok();
    }

    /// Each session names the device its tests ran on: a hunt on `Slow`, resumed on the processor, has two
    /// sessions, "slow" and "cpu", and one set of settings.
    #[test]
    fn session_names_its_device() {
        if vfft_lanes().is_none() {
            return;
        }
        let results = temp_results("device_sessions");
        let stop = AtomicBool::new(false);
        let mut c = checked_config(record_target(1), "n", &results, 2);
        c.twins = None;
        c.max_tests = Some(16);
        let a = hunt_with(&c, &stop, Some(&slow(2, 8))).unwrap();
        assert_eq!(a.sessions[0].device, "slow");
        c.max_tests = Some(32);
        let b = hunt(&c, &stop).unwrap();
        let names: Vec<&str> = b.sessions.iter().map(|s| s.device.as_str()).collect();
        assert_eq!(names, ["slow", "cpu"]);
        assert_eq!(b.settings, a.settings);
        assert_eq!(read_record(&results.join("n.json")).unwrap().sessions[1].device, "cpu");
        std::fs::remove_dir_all(&results).ok();
    }

    // -----------------------------------------------------------------------------------------------------
    // The checked order on a device with a report where the processor's vector chain does not take the size.

    /// A test device that answers the Fermat test to base 3 with GMP alone (`pow_mod`), so it needs no vector
    /// chain: 3^(N+1) ≡ 9 (mod N) for N = K·2^m − 1.
    struct Gmp;

    impl FermatDevice for Gmp {
        fn name(&self) -> String {
            "gmp".into()
        }
        fn accepts(&self, form: &Form) -> bool {
            form.check_proth_range().is_ok() && form.m >= 2
        }
        fn fermat(&self, forms: &[Form]) -> Result<Vec<(crate::proof::FermatResult, ArithStats)>> {
            Ok(forms
                .iter()
                .map(|f| {
                    let n = (Integer::from(&f.k) << f.m) - 1u32;
                    let e = Integer::from(&n + 1u32);
                    let x = Integer::from(3u32).pow_mod(&e, &n).expect("positive exponent");
                    let probable_prime = x == Integer::from(9u32) % &n;
                    (crate::proof::FermatResult { probable_prime, base: 3 }, ArithStats::default())
                })
                .collect())
        }
    }

    /// A checked hunt of `record_target(1)` with the vector levels ruled out on this thread (the hunt's pool takes
    /// its level), so that the processor's vector chain takes no size.
    fn no_vfft_config(tag: &str, results: &Path) -> HuntConfig {
        crate::fftsq::force_scalar(true);
        let p = plan(&record_target(1)).unwrap();
        assert!(!crate::proof::vfft_available(&p.form_of(p.candidate(0)).unwrap()));
        let mut c = config(record_target(1), tag, results, 2);
        c.chain = Chain::Checked;
        c.batch = Some(16);
        c
    }

    /// A new tag whose tests run on a device handed in with a report may use the checked order where the vector
    /// chain does not take the size: the record keeps the processor's resolved reduction and the order "checked",
    /// and its verdicts are the plain order's (a −1 prime followed up, the twin at position 26 proven).
    #[test]
    fn checked_on_device_without_vfft_runs() {
        let results = temp_results("novfft_run");
        let plain_dir = temp_results("novfft_plain");
        let stop = AtomicBool::new(false);
        let mut c = no_vfft_config("v", &results);
        c.device_report = Some(report(50.0));
        let got = hunt_with(&c, &stop, Some(&Gmp));
        let mut p = config(record_target(1), "v", &plain_dir, 2);
        p.chain = Chain::Plain;
        p.batch = Some(16);
        let plain = hunt(&p, &stop);
        crate::fftsq::force_scalar(false);
        let got = got.unwrap();
        let plain = plain.unwrap();
        assert_eq!(got.settings.chain, "checked");
        assert_ne!(got.settings.reduce_resolved, "vfft");
        assert_eq!(got.settings.reduce_resolved, plain.settings.reduce_resolved);
        assert_eq!((got.tests_minus, got.minus_primes, got.tests_plus), (27, 3, 3));
        assert_eq!(
            (got.tests_minus, got.minus_primes, got.tests_plus, &got.twins.iter().map(|t| (&t.k, t.index)).collect::<Vec<_>>()),
            (plain.tests_minus, plain.minus_primes, plain.tests_plus, &plain.twins.iter().map(|t| (&t.k, t.index)).collect())
        );
        assert_eq!((got.fermat_prp, got.fermat_pseudoprimes), (3, 0));
        assert_eq!(got.sessions[0].device, "gmp");
        assert_eq!(check_json_twins(&results, "v"), 1);
        std::fs::remove_dir_all(&results).ok();
        std::fs::remove_dir_all(&plain_dir).ok();
    }

    /// Without a device report the same hunt is refused as before, with the present message, before anything is
    /// written; on the processor's own device as on one handed in.
    #[test]
    fn checked_without_vfft_and_report_refused() {
        let results = temp_results("novfft_refused");
        let stop = AtomicBool::new(false);
        let c = no_vfft_config("w", &results);
        let own = hunt(&c, &stop);
        let given = hunt_with(&c, &stop, Some(&Gmp));
        crate::fftsq::force_scalar(false);
        for e in [own.unwrap_err(), given.unwrap_err()] {
            assert!(e.starts_with("--chain checked needs --reduce vfft (the reduction here is "), "{e}");
        }
        assert!(!results.join("w.json").exists());
        assert!(!results.join("sieve").join("w.sieve").exists());
        std::fs::remove_dir_all(&results).ok();
    }

    /// Such a tag resumed on the processor is refused before anything is written, with a message that says the
    /// checked order needs the graphics card at this size; the record file is unchanged. Resumed on the device with
    /// its report, it goes on.
    #[test]
    fn checked_without_vfft_resume_on_processor_refused() {
        let results = temp_results("novfft_resume");
        let stop = AtomicBool::new(false);
        let mut c = no_vfft_config("r", &results);
        c.twins = None;
        c.max_tests = Some(16);
        c.device_report = Some(report(50.0));
        let first = hunt_with(&c, &stop, Some(&Gmp));
        let path = results.join("r.json");
        let before = std::fs::read(&path);
        let mut cpu = no_vfft_config("r", &results);
        cpu.twins = None;
        cpu.max_tests = Some(32);
        let own = hunt(&cpu, &stop);
        let given = hunt_with(&cpu, &stop, Some(&Gmp));
        let after = std::fs::read(&path);
        c.max_tests = Some(32);
        let again = hunt_with(&c, &stop, Some(&Gmp));
        crate::fftsq::force_scalar(false);
        assert_eq!(first.unwrap().tests_minus, 16);
        for e in [own.unwrap_err(), given.unwrap_err()] {
            assert!(e.contains("tag r uses the checked order") && e.contains("graphics card"), "{e}");
            assert!(e.contains("the record is unchanged"), "{e}");
        }
        assert_eq!(before.unwrap(), after.unwrap(), "the record file is unchanged");
        let again = again.unwrap();
        assert_eq!((again.tests_minus, again.sessions.len()), (32, 2));
        std::fs::remove_dir_all(&results).ok();
    }

    // -----------------------------------------------------------------------------------------------------
    // Windows: a record hunt goes on in the next window of K when its window's survivors are all tested.

    /// The odd K of a plan's range.
    fn odd_ks(p: &Plan) -> Vec<u64> {
        (0..p.candidates).map(|i| p.candidate(i)).collect()
    }

    /// The windows of a record plan never overlap, never repeat, and together hold every odd K of its bits once;
    /// the first is the plan itself, and after the last there is none. A range of every odd K has no next window,
    /// and a family plan has no windows.
    #[test]
    fn windows_never_overlap_and_cover_the_bits() {
        for (kb, count) in [(12u32, 100u64), (12, 37), (12, 256), (12, 1000), (14, 1500)] {
            for seed in 0..12 {
                let t = Target { mode: ModeSpec::Record { k_bits: kb, k_count: Some(count), exact: false }, digits: 300, seed };
                let p = plan(&t).unwrap();
                assert_eq!((p.window(0).unwrap().unwrap().lo, p.window(0).unwrap().unwrap().hi), (p.lo, p.hi));
                let mut seen = std::collections::BTreeSet::new();
                let mut w = 0;
                while let Some(q) = p.window(w).unwrap() {
                    assert!(q.candidates >= 1 && q.candidates <= count, "kb {kb} count {count} seed {seed} window {w}");
                    assert_eq!(q.lo % 2, 0);
                    for k in odd_ks(&q) {
                        assert!(k >= 1 << (kb - 1) && k < 1 << kb && k % 2 == 1);
                        assert!(seen.insert(k), "K {k} in two windows (kb {kb}, count {count}, seed {seed}, window {w})");
                    }
                    w += 1;
                }
                assert_eq!(seen.len() as u64, 1 << (kb - 2), "every odd K of {kb} bits is in a window");
                assert!(p.window(w + 1).unwrap().is_none() && p.window(u64::MAX).unwrap().is_none());
            }
        }
        let all = Target { mode: ModeSpec::Record { k_bits: 12, k_count: Some(1 << 10), exact: false }, digits: 300, seed: 5 };
        assert!(plan(&all).unwrap().window(1).unwrap().is_none());
        let fam = Target { mode: ModeSpec::Family { k: Integer::from(3u32), label: "3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 1 };
        assert!(plan(&fam).unwrap().window(1).is_err());
    }

    /// A twin hunt over windows of 200,000 odd K of 21 bits at 300 digits: every odd K of 21 bits in about three
    /// windows. The bits hold three twins; with this seed one is in the first window and two in the second.
    fn windows_target() -> Target {
        Target { mode: ModeSpec::Record { k_bits: 21, k_count: Some(200_000), exact: false }, digits: 300, seed: 2 }
    }

    fn windows_config(tag: &str, results: &Path) -> HuntConfig {
        let mut c = config(windows_target(), tag, results, 4);
        c.depth = DepthRule::Fixed(1 << 16);
        c.twins = None;
        c.next_window = Some(true);
        c
    }

    /// The files in the results folder's sieve folder.
    fn sieve_files(results: &Path) -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(results.join("sieve"))
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    }

    /// The hunt goes on past its window, through every window of its bits, and its finds are exactly the twins
    /// GMP finds among all odd K of 21 bits; the windows are recorded without overlap, positions run on across
    /// them, only the current window's sieve file is kept, and the hunt ends with "no next window".
    #[test]
    fn hunt_goes_on_past_its_window() {
        use rayon::prelude::*;
        let results = temp_results("windows_whole");
        let a = hunt(&windows_config("w", &results), &AtomicBool::new(false)).unwrap();
        assert_eq!(a.status, "no next window");
        assert!(a.windows.len() >= 2, "{} windows after the first", a.windows.len());
        let p = plan(&windows_target()).unwrap();
        let mut first = 0;
        let mut ks = std::collections::BTreeSet::new();
        let mut ranges = vec![(a.settings.range_lo, a.settings.range_hi, a.survivors)];
        ranges.extend(a.windows.iter().map(|w| (w.range_lo, w.range_hi, w.survivors)));
        for (i, w) in a.windows.iter().enumerate() {
            assert_eq!(w.window, i as u64 + 1);
            assert_eq!(w.depth, a.depth, "every window is sieved to the first window's depth");
            assert_eq!(w.sieve_file, format!("sieve/w.w{}.sieve", w.window));
            first += if i == 0 { a.survivors } else { a.windows[i - 1].survivors };
            assert_eq!(w.first_index, first, "positions run on across windows");
            let q = p.window(w.window).unwrap().unwrap();
            assert_eq!((q.lo, q.hi, q.candidates), (w.range_lo, w.range_hi, w.candidates));
        }
        for &(lo, hi, _) in &ranges {
            for k in (lo | 1..hi).step_by(2) {
                assert!(ks.insert(k), "K {k} in two windows");
            }
        }
        assert_eq!(ks.len(), 1 << 19, "every odd K of 21 bits");
        let total: u64 = ranges.iter().map(|r| r.2).sum();
        assert_eq!((a.next_index, a.tests_minus), (total, total), "every survivor of every window tested once");
        assert_eq!(sieve_files(&results), vec![a.windows.last().unwrap().sieve_file.trim_start_matches("sieve/").to_string()]);
        // The independent count: GMP on both sides of every odd K of 21 bits.
        let m = p.form_of(p.candidate(0)).unwrap().m;
        let all: Vec<u64> = ks.iter().copied().collect();
        let expected: std::collections::BTreeSet<String> = all
            .par_iter()
            .filter_map(|&k| {
                let n = Integer::from(k) << m;
                let prime = |x: Integer| x.is_probably_prime(25) != rug::integer::IsPrime::No;
                (prime(n.clone() - 1u32) && prime(n + 1u32)).then(|| k.to_string())
            })
            .collect();
        let found: std::collections::BTreeSet<String> = a.twins.iter().map(|t| t.k.clone()).collect();
        println!("{} twins among {} survivors in {} windows", found.len(), total, ranges.len());
        assert!(!expected.is_empty(), "the bits should hold a twin");
        assert_eq!(found, expected, "the hunt finds what GMP finds");
        let past_first = a.twins.iter().filter(|t| t.index >= a.survivors).count();
        assert_eq!(past_first, 2, "finds past the first window");
        assert_eq!(check_json_twins(&results, "w"), found.len());
        std::fs::remove_dir_all(&results).ok();
    }

    /// Stopped by the test cap at the end of the first window (the next one not yet sieved) and in the middle of
    /// the second, and stopped by the user's request while the second window's sieve runs: each resume ends with
    /// the record of the uninterrupted hunt (times and sessions aside).
    #[test]
    fn window_stops_resume_to_the_same_record() {
        let (ra, rb, rc) = (temp_results("windows_a"), temp_results("windows_b"), temp_results("windows_c"));
        let stop = AtomicBool::new(false);
        let a = hunt(&windows_config("w", &ra), &stop).unwrap();
        let w1 = a.windows[0].first_index;
        // The test cap at the end of the first window: the next window is not begun.
        let mut b = windows_config("w", &rb);
        b.max_tests = Some(w1);
        let b1 = hunt(&b, &stop).unwrap();
        assert_eq!((b1.status.as_str(), b1.next_index, b1.windows.len()), ("test cap", w1, 0));
        assert_eq!(sieve_files(&rb), vec!["w.sieve".to_string()]);
        // In the middle of the second window.
        b.max_tests = Some(w1 + 7);
        let b2 = hunt(&b, &stop).unwrap();
        assert_eq!((b2.status.as_str(), b2.next_index, b2.window()), ("test cap", w1 + 7, 1));
        assert_eq!(sieve_files(&rb), vec!["w.w1.sieve".to_string()], "the first window's file is gone");
        b.max_tests = None;
        let b3 = hunt(&b, &stop).unwrap();
        assert_eq!(b3.sessions.len(), 3);
        assert_eq!(record_core(&b3), record_core(&a));
        assert_eq!(b3.status, a.status);
        // A stop asked for while the second window is sieved: the sieve is kept, the hunt stops before a test.
        let mut c = windows_config("w", &rc);
        c.fault = Some((1, Fault::StopInSieve));
        let c1 = hunt(&c, &stop).unwrap();
        assert_eq!((c1.status.as_str(), c1.next_index, c1.window()), ("interrupted", w1, 1));
        assert_eq!(c1.sessions[0].stop, "interrupted");
        assert_eq!(read_record(&rc.join("w.json")).unwrap(), c1);
        assert_eq!(sieve_files(&rc), vec!["w.w1.sieve".to_string()]);
        c.fault = None;
        stop.store(false, Ordering::SeqCst);
        let c2 = hunt(&c, &stop).unwrap();
        assert_eq!(record_core(&c2), record_core(&a));
        for r in [ra, rb, rc] {
            std::fs::remove_dir_all(&r).ok();
        }
    }

    /// With the user's own --k-count and no choice made, the range is the whole job: "survivors exhausted", and the
    /// record is in the old format (no windows field). That record, resumed with the next window asked for, goes
    /// on to the record of a hunt that went on from the start.
    #[test]
    fn own_range_ends_and_old_record_goes_on() {
        let (ra, rb) = (temp_results("windows_own_a"), temp_results("windows_own_b"));
        let stop = AtomicBool::new(false);
        let a = hunt(&windows_config("w", &ra), &stop).unwrap();
        let mut b = windows_config("w", &rb);
        b.next_window = None;
        let b1 = hunt(&b, &stop).unwrap();
        assert_eq!((b1.status.as_str(), b1.next_index, b1.windows.len()), ("survivors exhausted", a.survivors, 0));
        let text = std::fs::read_to_string(rb.join("w.json")).unwrap();
        assert!(!text.contains("window"), "a record in its first window has no window field");
        b.next_window = Some(false);
        assert_eq!(hunt(&b, &stop).unwrap().status, "survivors exhausted");
        b.next_window = Some(true);
        let b2 = hunt(&b, &stop).unwrap();
        assert_eq!(record_core(&b2), record_core(&a));
        assert_eq!(b2.sessions.len(), 3);
        // A family hunt has one range.
        let fam = Target { mode: ModeSpec::Family { k: Integer::from(3u32), label: "3".into(), c_lo: None, c_hi: None }, digits: 300, seed: 1 };
        let mut f = config(fam, "f", &rb, 2);
        f.next_window = Some(true);
        let err = hunt(&f, &stop).expect_err("no next window for a family hunt");
        assert!(err.contains("one range"), "{err}");
        for r in [ra, rb] {
            std::fs::remove_dir_all(&r).ok();
        }
    }

    /// A riesel hunt crosses its windows (1500 odd K of 14 bits each, at 300 digits) and finds exactly the K for
    /// which GMP calls K*2^m-1 prime among all odd K of 14 bits; stopped in its second window and resumed, it gives
    /// the same record.
    #[test]
    fn riesel_hunt_goes_on_past_its_window() {
        let riesel = crate::kind::by_name("riesel").unwrap();
        let target = Target { mode: ModeSpec::Record { k_bits: 14, k_count: Some(1500), exact: false }, digits: 300, seed: 2 };
        let (ra, rb) = (temp_results("windows_riesel_a"), temp_results("windows_riesel_b"));
        let cfg = |r: &Path| {
            let mut c = config(target.clone(), "r", r, 4);
            c.kind = riesel;
            c.twins = None;
            c.depth = DepthRule::Fixed(1 << 16);
            c.next_window = Some(true);
            c
        };
        let stop = AtomicBool::new(false);
        let a = hunt(&cfg(&ra), &stop).unwrap();
        assert_eq!(a.status, "no next window");
        assert!(a.windows.len() >= 2);
        let p = plan_for(&target, riesel).unwrap();
        let m = p.form_of(p.candidate(0)).unwrap().m;
        let expected: std::collections::BTreeSet<String> = ((1u64 << 13) + 1..1 << 14)
            .step_by(2)
            .filter(|&k| ((Integer::from(k) << m) - 1u32).is_probably_prime(25) != rug::integer::IsPrime::No)
            .map(|k| k.to_string())
            .collect();
        let found: std::collections::BTreeSet<String> = a.twins.iter().map(|t| t.k.clone()).collect();
        println!("riesel: {} primes in {} windows", found.len(), a.windows.len() + 1);
        assert!(a.twins.iter().any(|t| t.index >= a.survivors), "a find past the first window");
        assert_eq!(found, expected);
        assert_eq!(a.next_index, a.tests_minus);
        for t in &a.twins {
            let text = std::fs::read_to_string(ra.join(&t.cert)).unwrap();
            assert!(crate::kind::verify_kind_certificate(&crate::kind::KindCertificate::from_text(&text).unwrap()));
        }
        let mut b = cfg(&rb);
        b.max_tests = Some(a.windows[0].first_index + 5);
        let b1 = hunt(&b, &stop).unwrap();
        assert_eq!((b1.status.as_str(), b1.window()), ("test cap", 1));
        b.max_tests = None;
        let b2 = hunt(&b, &stop).unwrap();
        assert_eq!(record_core(&b2), record_core(&a));
        for r in [ra, rb] {
            std::fs::remove_dir_all(&r).ok();
        }
    }
}
