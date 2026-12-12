//! The hunt of the sparse family ([`crate::kind::sparse`]: `roof`, `gm-norm`, `em-norm`): a window of candidates, sieved by
//! the factor laws, each survivor tested once on the processor with GMP (the test is the proof, under the Gerbicz
//! check: [`crate::kind::sparse_proof`]), every find written as a `kt-sparse-cert-1` certificate and re-checked, and
//! the same resumable record (`<results>/<tag>.json`, format `kt-hunt-2`) as the other hunts. It runs inside
//! [`crate::search::hunt_with`] (the tag's lock, the control file, the progress output) when
//! [`crate::search::HuntConfig::sparse`] is set.
//!
//! **Size rule and windows.**
//!
//! * roof (candidate k at level m): with `--digits D` alone, m is the smallest m >= 2 at which k = 3 gives D digits
//!   (N < 2^(2m), so 2m·log₁₀2 sets the size); with `--m` too, that m. The *band* is the k of the kind (multiples of
//!   3, below 2^m and 2^62) whose N has exactly D digits. The window: about 20 expected primes (20 / (3 / ln N) k),
//!   at most the band and 10^9, placed in the band by the seed; the next windows are runs of as many k above the
//!   first, then below it, inside the band. With `--m`, `--k-lo` and `--k-hi` the window is that range and the band
//!   every k of the kind at that m.
//! * gm-norm (candidate p, one per prime p; the hunt walks p upward): with `--digits D` the first window starts at
//!   the smallest odd p whose norm has at least D digits (N ≈ 2^p, so p ≈ D / log₁₀2) and holds as many odd p as
//!   give about one expected prime by the heuristic (e^γ ≈ 1.78 per doubling of p: the window is a good part of a
//!   doubling); the next windows are runs of as many odd p above it, up to p < 2^31. With `--p-lo` and `--p-hi`
//!   the window is that range. The p that are not prime are removed before the sieve (a necessary condition).
//! * em-norm: as gm-norm, with N ≈ 3^p (p ≈ D / log₁₀3) and p >= 5.
//!
//! **Sieve.** One bit per candidate of the window. Roof: every prime 5 <= q < B clears its one class of k
//! (k ≡ 2^m + 2^(−m) mod q, by Montgomery arithmetic), B at most 2^62 (see [`crate::primes`]). gm-norm: each prime
//! p's norm is trial-divided by q = 4jp + 1 < B only (its factor law); em-norm likewise by q = 6jp + 1 < B; B at most
//! 2^62. The q with a prime factor below 2^16 other than themselves are struck first, and each q left costs one power
//! ([`trial_factor`] says why neither changes what is removed). A candidate whose N equals the prime q is never
//! cleared. **Depth rule** (0.8.0): `--depth auto` is the cost rule of [`crate::costdepth`] (stages doubling from 2^16
//! while a removal costs less than a test; removals from [`window_tests_per_find`]), every window to the depth of the
//! first; `--depth B` sieves to B. The fixed rule of 0.7.0 ([`auto_depth`]) stays for old records and for `kt estimate` without a rate.
//!
//! **Tests and counts.** The survivors in a seeded order, in batches on the hunt's threads, each tested by
//! [`crate::kind::sparse_proof::test_member`]. Counts: `next_index` and `tests_plus` the tests, `fermat_prp` the
//! primes (so `first_primes` is right; there are no pseudoprimes, the test being the proof), `gerbicz_checks` and
//! `gerbicz_failures` the checks of the squarings (cubings for em-norm) and of the multiplication. A find's
//! certificate `certs/<tag>_<k>_<m>.cert` (roof) or `certs/<tag>_<p>.cert` (gm-norm, em-norm) is written, read back and re-checked before
//! it is recorded (`twins`, with `k` holding k or p and `m` holding m or p). Results are applied in test order, so
//! the record does not depend on the threads or the batch. A resume must give the same settings.

use crate::family::Result;
use crate::kind::base::is_prime_u64;
use crate::kind::sparse::{SparseForm, SparseKind, P_MAX, ROOF_K_LIMIT};
use crate::device::{decided_on_device, GeneralDevice};
use crate::device::{card_error_notes, FailureRule, CARD_ERRORS};
use crate::kind::sparse_proof::{proth_base, prove_find, test_member, verify_sparse_certificate, CheckStats, SparseCertificate, Verdict};
use crate::proof::ArithStats;
use rug::Integer;
use crate::search::{
    auto_batch, emit_in, permute, progress_fields, read_record, remove_if_there, say_in, settings_diff,
    sieve_fields, window_seed, window_sieve_file, write_atomic, write_record, DepthRule, HuntConfig, HuntRecord, Rejected,
    Session, Settings, SplitMix64, StageRec, Target, Twin, WindowRec, RANGE_CAP, SEED_OFFSET, TWINS_IN_RANGE,
};
use crate::sieve::{clear_progression, count_ones, for_each_prime, full_bits, set_indices, Mont, StageStats};
use rayon::prelude::*;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;

/// What a hunt of the sparse family is asked for, besides the digits and the seed of its target.
#[derive(Clone, Copy, Debug)]
pub struct SparseSpec {
    pub kind: &'static SparseKind,
    /// The roof's level m (default: the size rule's); None for gm-norm and em-norm.
    pub m: Option<u32>,
    /// The window [lo, hi) of k (roof) or p (gm-norm, em-norm), both or neither.
    pub lo: Option<u64>,
    pub hi: Option<u64>,
}

/// A sized hunt of the sparse family.
#[derive(Clone, Debug)]
pub struct SparsePlan {
    pub kind: &'static SparseKind,
    /// m for the roof, 0 for gm-norm and em-norm.
    pub level: u32,
    pub digits: u64,
    pub seed: u64,
    /// The window [lo, hi) and its candidates (every `kind.step()`-th from lo).
    pub lo: u64,
    pub hi: u64,
    pub candidates: u64,
    /// The candidates the windows go through, [band.0, band.1).
    pub band: (u64, u64),
    pub explicit: bool,
    /// Digits at the first and the last candidate.
    pub digit_range: (u64, u64),
    /// ln N at the middle of the window.
    pub ln_n: f64,
}

/// The roof's least level m whose k = 3 gives `digits` digits.
pub fn roof_level_for(kind: &SparseKind, digits: u64) -> Result<u32> {
    // 2m·log₁₀2 + 1 >= D: start a little below and step up.
    let start = ((digits.saturating_sub(2)) as f64 / (2.0 * std::f64::consts::LOG10_2)).floor().max(2.0) as u32;
    for m in start.max(2)..start.max(2) + 8 {
        if m > crate::kind::sparse::ROOF_M_MAX {
            break;
        }
        let d = kind.digits(m, 3);
        if d == digits {
            return Ok(m);
        }
        if d > digits {
            break;
        }
    }
    Err(format!("kind roof: no level m gives {digits} digits at k = 3 (give --m)"))
}

/// The roof's band at m for `digits` digits: the k of the kind, [3, top), whose N has exactly that many digits.
fn roof_band(kind: &SparseKind, m: u32, digits: u64) -> Result<(u64, u64)> {
    let limit = if m < 63 { (1u64 << m).min(ROOF_K_LIMIT) } else { ROOF_K_LIMIT };
    // Indices j: k = 3 + 3j; the last index with k < limit.
    let last = (limit - 1 - 3) / 3;
    if kind.digits(m, 3) != digits {
        return Err(format!("kind roof: k = 3 at m = {m} does not give {digits} digits"));
    }
    // N falls as k grows: the first index whose digits fall below.
    let (mut lo, mut hi) = (0u64, last + 1);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if kind.digits(m, 3 + 3 * mid) == digits {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    Ok((3, 3 + 3 * lo))
}

/// The smallest odd p >= the kind's least whose norm (gm-norm, em-norm) has at least `digits` digits.
fn first_p(kind: &SparseKind, digits: u64) -> Result<u64> {
    let est = ((digits.saturating_sub(1)) as f64 / f64::from(kind.radix()).log10()).floor() as u64;
    let mut p = est.saturating_sub(10).max(kind.least()) | 1;
    while kind.digits(0, p) < digits {
        p += 2;
        if p >= P_MAX {
            return Err(format!("kind {}: no p below 2^31 gives {digits} digits", kind.name()));
        }
    }
    Ok(p)
}

/// Size the hunt; see the module notes.
pub fn plan_sparse(t: &Target, spec: &SparseSpec) -> Result<SparsePlan> {
    let kind = spec.kind;
    let s = kind.step();
    let roof = kind.form() == SparseForm::Roof;
    if !roof && spec.m.is_some() {
        return Err(format!("kind {} has no level m: give --digits, or --p-lo and --p-hi", kind.name()));
    }
    let (level, lo, hi, band, explicit, digits) = match (spec.lo, spec.hi) {
        (Some(lo), Some(hi)) => {
            if roof {
                let m = spec.m.ok_or("kind roof: --k-lo and --k-hi need --m")?;
                kind.check(m, 3).map_err(|_| format!("kind roof: m must be 2 to 2^30 with k = 3 below 2^m, got {m}"))?;
                let limit = if m < 63 { (1u64 << m).min(ROOF_K_LIMIT) } else { ROOF_K_LIMIT };
                let lo = lo.max(3).div_ceil(3) * 3;
                if hi > limit || lo >= hi {
                    return Err(format!("kind roof: the range of k must hold a multiple of 3 and end at most at {limit} (2^m and 2^62)"));
                }
                (m, lo, hi, (3, limit), true, kind.digits(m, lo))
            } else {
                let least = kind.least();
                let lo = lo.max(least) | 1;
                if hi > P_MAX || lo >= hi {
                    return Err(format!("kind {}: the range of p must hold an odd p >= {least} and end at most at 2^31", kind.name()));
                }
                (0, lo, hi, (3, P_MAX), true, kind.digits(0, lo))
            }
        }
        (None, None) => {
            if t.digits == 0 {
                return Err(format!("kind {}: give --digits, or the range of {}", kind.name(), kind.param()));
            }
            if roof {
                let m = match spec.m {
                    Some(m) => m,
                    None => roof_level_for(kind, t.digits)?,
                };
                kind.check(m, 3)?;
                let (blo, bhi) = roof_band(kind, m, t.digits)?;
                let total = (bhi - blo).div_ceil(s);
                let want = (TWINS_IN_RANGE / kind.prime_chance(m, blo, 3)).ceil();
                let count = if want >= RANGE_CAP as f64 { RANGE_CAP } else { (want as u64).max(1) }.min(total);
                let offset = SplitMix64(t.seed ^ SEED_OFFSET).below(total - count + 1);
                let lo = blo + s * offset;
                (m, lo, lo + s * count, (blo, bhi), false, t.digits)
            } else {
                let lo = first_p(kind, t.digits)?;
                // About one expected prime: odd p from lo until the chances of the prime p add up to 1.
                let (mut p, mut sum) = (lo, 0.0);
                while sum < 1.0 && p + 2 < P_MAX {
                    if is_prime_u64(p) {
                        sum += kind.prime_chance(0, p, 3);
                    }
                    p += 2;
                }
                (0, lo, p, (lo, P_MAX), false, t.digits)
            }
        }
        _ => return Err(format!("give both ends of the range of {}, or neither", kind.param())),
    };
    let candidates = (hi - lo).div_ceil(s);
    let last = lo + (candidates - 1) * s;
    Ok(SparsePlan {
        kind,
        level,
        digits,
        seed: t.seed,
        lo,
        hi,
        candidates,
        band,
        explicit,
        digit_range: (kind.digits(level, lo), kind.digits(level, last)),
        ln_n: kind.ln_value(level, lo + (candidates / 2) * s),
    })
}

/// The fixed rule of `--depth auto` before 0.8.0 (kept for old records and for `kt estimate` without a rate): the base family's, 2^20·(D/100)² within [2^20, 2^62].
pub fn auto_depth(digits: u64) -> u64 {
    crate::basehunt::auto_depth(digits)
}

/// The fixed rule in words, as records written before 0.8.0 have it.
pub const AUTO_DEPTH_RULE: &str = "fixed rule of the sparse family: B = 2^20 x (D/100)^2 within [2^20, 2^62], D the \
digits of the window's first candidate; every window sieved to the first window's depth";

impl SparsePlan {
    /// The i-th candidate of the window.
    pub fn c_of(&self, i: u64) -> u64 {
        self.lo + i * self.kind.step()
    }

    /// The settings a resume must match.
    pub fn settings(&self, depth: &DepthRule) -> Settings {
        Settings {
            mode: "record".into(),
            k: None,
            k_bits: None,
            digits: self.digits,
            m: None,
            e: None,
            range_lo: self.lo,
            range_hi: self.hi,
            seed: self.seed,
            depth: depth.text(),
            reduce: "generic".into(),
            reduce_resolved: "generic".into(),
            exact_digits: false,
            chain: "gmp".into(),
            kind: Some(self.kind.name().into()),
            n: (self.kind.form() == SparseForm::Roof).then_some(self.level),
        }
    }

    /// The hunt's first line.
    pub fn describe(&self) -> String {
        let at = match self.kind.form() {
            SparseForm::Roof => format!(" at m = {}; k in [{}, {}) ({} k, multiples of 3)", self.level, self.lo, self.hi, self.candidates),
            SparseForm::GmNorm | SparseForm::EmNorm => {
                format!("; p in [{}, {}) ({} odd p, the primes among them tested)", self.lo, self.hi, self.candidates)
            }
        };
        format!(
            "kind {}: {}{at}, numbers of {}-{} digits",
            self.kind.name(),
            self.kind.label(),
            self.digit_range.0,
            self.digit_range.1
        )
    }

    /// Window `w` (0: the plan itself): runs of as many candidates above the first window, then below it, inside
    /// the band; None when the band is used up.
    pub fn window(&self, w: u64) -> Option<SparsePlan> {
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
        p.digit_range = (self.kind.digits(self.level, a), self.kind.digits(self.level, p.c_of(p.candidates - 1)));
        Some(p)
    }
}

// ---------------------------------------------------------------------------------------------------------
// The sieve.

/// The trial factors q of gm-norm and em-norm with a prime factor s below this (s ≠ q) are struck before any power.
const PRESIEVE_BELOW: u64 = 1 << 16;
/// Values of j of q = M·j + 1 per segment of the pre-sieve.
const TRIAL_SEG: u64 = 1 << 16;

/// Whether some q = M·j + 1 with from <= q < to (M = 4p for gm-norm, 6p for em-norm: the factor law) divides N of
/// the prime p, `ok(q)` false for a q that must not count (N equal to q). Two cheapenings, each leaving the answer the
/// same:
///
/// * **One power per q.** With h = (p + 1)/2 and r the radix, r^p = (r^h)²·r⁻¹, so N = r^p − s·r^h + 1 ≡ 0 exactly
///   when y² − s·r·y + r ≡ 0 for y = r^h (multiply by r, a unit mod q: q is odd and ≡ 1 mod 3 for em-norm).
/// * **A pre-sieve of the q.** A q with a prime factor s < q is struck: if s ≢ 1 (mod M), s divides no N (the law),
///   so neither does q; if s ≡ 1 (mod M), then s is itself a trial factor below q, and any q it shares with N, s
///   finds first (in this stage, or in an earlier one, which removed the candidate already). The primes s below
///   2^16 (and below the count of j of the stage) strike their one class of j each, j ≡ −M⁻¹ (mod s).
fn trial_factor(kind: &SparseKind, p: u64, from: u64, to: u64, small_primes: &[u64], mut ok: impl FnMut(u64) -> bool) -> bool {
    let m = kind.law_modulus(p);
    let j_lo = (from.max(2) - 1).div_ceil(m).max(1);
    let j_hi = (to - 1).div_ceil(m);
    if j_lo >= j_hi {
        return false;
    }
    let classes: Vec<(u64, u64)> = small_primes
        .iter()
        .copied()
        .take_while(|&s| s < PRESIEVE_BELOW && s <= j_hi - j_lo)
        .filter(|&s| !m.is_multiple_of(s))
        .map(|s| (s, s - crate::modp::inv(m % s, s).expect("s is a prime not dividing M")))
        .collect();
    let (r, sign, h) = (u64::from(kind.radix()), kind.sign(p), p.div_ceil(2));
    let mut seg = vec![true; TRIAL_SEG.min(j_hi - j_lo) as usize];
    let mut j0 = j_lo;
    while j0 < j_hi {
        let len = TRIAL_SEG.min(j_hi - j0) as usize;
        let seg = &mut seg[..len];
        seg.fill(true);
        for &(s, t) in &classes {
            let mut idx = ((t % s + s - j0 % s) % s) as usize;
            while idx < len {
                if (j0 + idx as u64) * m + 1 != s {
                    seg[idx] = false;
                }
                idx += s as usize;
            }
        }
        for (idx, _) in seg.iter().enumerate().filter(|(_, &live)| live) {
            let q = (j0 + idx as u64) * m + 1;
            let mt = Mont::new(q);
            let rm = mt.to_m(r);
            let y = mt.pow_m(rm, h);
            let ry = mt.mul(rm, y);
            let y2r = mt.add(mt.mul(y, y), rm);
            let v = if sign > 0 { mt.sub(y2r, ry) } else { mt.add(y2r, ry) };
            if v == 0 && ok(q) {
                return true;
            }
        }
        j0 += len as u64;
    }
    false
}

/// The sieve of a window: one bit per candidate, set while no prime below the depth is known to divide its number.
#[derive(Clone, Debug, PartialEq)]
pub struct SparseSieve {
    kind: &'static str,
    level: u32,
    lo: u64,
    hi: u64,
    step: u64,
    bits: Vec<u64>,
    depth: u64,
}

const SIEVE_MAGIC: &str = "KTSSIEVE1";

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

impl SparseSieve {
    /// The window's sieve before any prime: every candidate set, but for gm-norm and em-norm the p that are not
    /// candidates (not prime; em-norm: also p = 3) cleared.
    pub fn new(plan: &SparsePlan) -> SparseSieve {
        let mut bits = full_bits(plan.candidates);
        if plan.kind.per_prime() {
            for i in 0..plan.candidates {
                if plan.kind.check(0, plan.c_of(i)).is_err() {
                    bits[(i / 64) as usize] &= !(1u64 << (i % 64));
                }
            }
        }
        SparseSieve {
            kind: plan.kind.name(),
            level: plan.level,
            lo: plan.lo,
            hi: plan.hi,
            step: plan.kind.step(),
            bits,
            depth: 3,
        }
    }

    fn candidates(&self) -> u64 {
        (self.hi - self.lo).div_ceil(self.step)
    }

    /// Clears the roof k whose N has an algebraic factor, and returns how many were still set (none for gm-norm and
    /// em-norm: N is the norm of (1+i)^p − 1 or (1−ω)^p − 1 with p prime, and the only algebraic divisor, from d = 1,
    /// is a unit). Roof N = x² − k·x + 1, x = 2^m: for even m, y = 2^(m/2) and k = c² + 2 (3 ∤ c, so 3 | k),
    /// N = (y² + c·y − 1)(y² − c·y − 1); for odd m, y = 2^((m−1)/2) and k = 2d² − 2 (3 ∤ d),
    /// N = (2y² + 2d·y + 1)(2y² − 2d·y + 1). Taken where the smaller factor exceeds 1 (c < y, d < y), so N is
    /// composite. Done once per window before the sieve.
    pub fn remove_algebraic(&mut self, kind: &SparseKind) -> u64 {
        if kind.form() != SparseForm::Roof || self.level < 4 || self.level > 62 {
            return 0;
        }
        let m = self.level;
        let mut ks = Vec::new();
        if m.is_multiple_of(2) {
            let y = 1u64 << (m / 2);
            let c0 = crate::primes::isqrt(self.lo.saturating_sub(2));
            for c in (c0.max(1)..y).filter(|c| c % 3 != 0) {
                let k = c * c + 2;
                if k >= self.hi {
                    break;
                }
                ks.push(k);
            }
        } else {
            let y = 1u64 << ((m - 1) / 2);
            let d0 = crate::primes::isqrt((self.lo + 2) / 2);
            for d in (d0.max(2)..y).filter(|d| d % 3 != 0) {
                let k = 2 * d * d - 2;
                if k >= self.hi {
                    break;
                }
                ks.push(k);
            }
        }
        let mut removed = 0;
        for k in ks.into_iter().filter(|&k| k >= self.lo && (k - self.lo).is_multiple_of(self.step)) {
            let i = (k - self.lo) / self.step;
            let w = &mut self.bits[(i / 64) as usize];
            if *w >> (i % 64) & 1 == 1 {
                *w &= !(1u64 << (i % 64));
                removed += 1;
            }
        }
        removed
    }

    pub fn depth(&self) -> u64 {
        self.depth
    }

    pub fn bits(&self) -> &[u64] {
        &self.bits
    }

    /// The surviving candidates, increasing.
    pub fn survivors(&self) -> Vec<u64> {
        set_indices(&self.bits).map(|i| self.lo + i * self.step).collect()
    }

    /// Whether the sieve is that of this plan's window.
    pub fn fits(&self, plan: &SparsePlan) -> bool {
        (self.kind, self.level, self.lo, self.hi, self.step) == (plan.kind.name(), plan.level, plan.lo, plan.hi, plan.kind.step())
    }

    /// Applies every prime depth <= q < `to` with `threads` workers (see the module notes), then depth = `to`.
    pub fn sieve_to(&mut self, kind: &SparseKind, to: u64, threads: usize) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        if kind.name() != self.kind {
            return Err(format!("the sieve is of kind {}, not {}", self.kind, kind.name()));
        }
        crate::sieve::check_bound(to)?;
        let n_cand = self.candidates();
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        let (lo, step, level, from) = (self.lo, self.step, self.level, self.depth);
        // A number below `to` may be a sieving prime itself: it is never cleared by its own value.
        let small = |i: u64| -> Option<u64> {
            let c = lo + i * step;
            let v = kind.value(level, c);
            (v < to).then(|| v.to_u64().unwrap_or(u64::MAX))
        };
        let clear = |i: u64| {
            atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
        };
        match kind.form() {
            SparseForm::Roof => {
                // The smallest N of the window is at its last k.
                let any_small = kind.value(level, lo + (n_cand - 1) * step) < to;
                for_each_prime(from.max(5), to, threads, |q| {
                    // k ≡ 2^m + 2^(−m) (mod q) by Montgomery powers of 2 and of 2^(−1) = (q + 1)/2; then
                    // k = lo + 3i: i ≡ (r − lo)·3^(−1), 3^(−1) = (2q + 1)/3 or (q + 1)/3.
                    let mt = Mont::new(q);
                    let e = u64::from(level) % (q - 1);
                    let r = mt.add(mt.pow(2, e), mt.pow(q.div_ceil(2), e));
                    let inv3 = if q % 3 == 1 { (2 * q + 1) / 3 } else { (q + 1) / 3 };
                    let lq = lo % q;
                    let i0 = mt.mul_plain(if r >= lq { r - lq } else { r + q - lq }, inv3);
                    if any_small {
                        let mut i = i0;
                        while i < n_cand {
                            if small(i) != Some(q) {
                                clear(i);
                            }
                            i += q;
                        }
                    } else {
                        clear_progression(&atoms, n_cand, i0, q);
                    }
                })?;
            }
            SparseForm::GmNorm | SparseForm::EmNorm => {
                let pool =
                    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build().map_err(|e| format!("thread pool: {e}"))?;
                let live: Vec<u64> = set_indices(&self.bits).collect();
                let small_primes = crate::primes_in(3, PRESIEVE_BELOW);
                pool.install(|| {
                    live.par_iter().for_each(|&i| {
                        let p = lo + i * step;
                        if trial_factor(kind, p, from, to, &small_primes, |q| small(i) != Some(q)) {
                            clear(i);
                        }
                    })
                });
            }
        }
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        self.depth = to;
        Ok(StageStats { from_p: from, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// The sieve as it was before Montgomery arithmetic and the one-power trial factors (u128 powers, two per q, q
    /// skipped only for a factor 3, 5 or 7): the reference of the equality tests.
    #[cfg(test)]
    fn sieve_to_reference(&mut self, kind: &SparseKind, to: u64, threads: usize) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        if to > 1 << 62 {
            return Err(format!("sieve bound {to} above 2^62"));
        }
        if kind.name() != self.kind {
            return Err(format!("the sieve is of kind {}, not {}", self.kind, kind.name()));
        }
        let n_cand = self.candidates();
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        let (lo, step, level, from) = (self.lo, self.step, self.level, self.depth);
        // A number below `to` may be a sieving prime itself: it is never cleared by its own value.
        let small = |i: u64| -> Option<u64> {
            let c = lo + i * step;
            let v = kind.value(level, c);
            (v < to).then(|| v.to_u64().unwrap_or(u64::MAX))
        };
        match kind.form() {
            SparseForm::Roof => {
                // The smallest N of the window is at its last k.
                let any_small = kind.value(level, lo + (n_cand - 1) * step) < to;
                for_each_prime(from.max(5), to, threads, |q| {
                    let Some(r) = kind.root(q, level) else { return };
                    let inv3 = crate::modp::inv(3, q).expect("q >= 5 is prime to 3");
                    let i0 = crate::modp::mulmod((r + q - lo % q) % q, inv3, q);
                    if any_small {
                        let mut i = i0;
                        while i < n_cand {
                            if small(i) != Some(q) {
                                atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                            }
                            i += q;
                        }
                    } else {
                        clear_progression(&atoms, n_cand, i0, q);
                    }
                })?;
            }
            SparseForm::GmNorm | SparseForm::EmNorm => {
                let pool =
                    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build().map_err(|e| format!("thread pool: {e}"))?;
                let live: Vec<u64> = set_indices(&self.bits).collect();
                pool.install(|| {
                    live.par_iter().for_each(|&i| {
                        let p = lo + i * step;
                        let modulus = kind.law_modulus(p);
                        let h = p.div_ceil(2);
                        let sign = kind.sign(p);
                        let r = u64::from(kind.radix());
                        // q = modulus·j + 1 from the first at or above `from`.
                        let mut q = (from.max(2) - 1).div_ceil(modulus).max(1) * modulus + 1;
                        while q < to {
                            if !q.is_multiple_of(3) && !q.is_multiple_of(5) && !q.is_multiple_of(7) {
                                let top = crate::modp::powmod(r, p, q);
                                let mid = crate::modp::powmod(r, h, q);
                                let v = if sign > 0 { (top + q - mid + 1) % q } else { (top + mid + 1) % q };
                                if v == 0 && small(i) != Some(q) {
                                    atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                                    break;
                                }
                            }
                            q += modulus;
                        }
                    })
                });
            }
        }
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        self.depth = to;
        Ok(StageStats { from_p: from, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// Writes the sieve atomically: a header line with its facts and a checksum, then the words.
    pub fn save(&self, path: &Path) -> Result<()> {
        let head = serde_json::json!({
            "kind": self.kind, "level": self.level, "lo": self.lo, "hi": self.hi, "step": self.step,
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

    /// Reads a sieve written by [`SparseSieve::save`]; refuses a damaged file.
    pub fn load(path: &Path) -> Result<SparseSieve> {
        let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let bad = |why: &str| format!("sieve file {}: {why}", path.display());
        let magic_end = data.iter().position(|&c| c == b'\n').ok_or_else(|| bad("no header"))?;
        if &data[..magic_end] != SIEVE_MAGIC.as_bytes() {
            return Err(bad("not a sieve of the sparse family"));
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
        let kind = crate::kind::sparse::sparse_by_name(name).ok_or_else(|| bad("unknown kind"))?;
        let s = SparseSieve {
            kind: kind.name(),
            level: num("level")? as u32,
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

/// One candidate tested: the base of its proof if it is prime, the checks' counts and the time.
#[derive(Clone, Debug, Default)]
pub struct SparseOutcome {
    pub prime: Option<u32>,
    pub stats: CheckStats,
    pub seconds: f64,
}

/// Tests one candidate (see [`crate::kind::sparse_proof`]).
pub fn test_candidate(kind: &SparseKind, level: u32, c: u64) -> Result<SparseOutcome> {
    let t0 = Instant::now();
    let (v, stats) = test_member(kind, level, c)?;
    Ok(SparseOutcome {
        prime: match v {
            Verdict::Prime { a } => Some(a),
            Verdict::Composite => None,
        },
        stats,
        seconds: t0.elapsed().as_secs_f64(),
    })
}

/// Candidates tested on a general device ([`test_on_device`]): per candidate its outcome, the device's counts,
/// whether the device's answer is the verdict (false: the processor's test gave it), and the powers the device made
/// and decided for it and those it handed to the processor (refused, flagged, a failed check, or a device error),
/// added to the session's counts when the candidate is applied; over the batch, the errors of the device's calls.
pub struct DeviceTested {
    pub outs: Vec<Result<SparseOutcome>>,
    pub arith: Vec<ArithStats>,
    pub on_device: Vec<bool>,
    pub made: Vec<u64>,
    pub handed: Vec<u64>,
    pub errors: Vec<String>,
}

/// The tests of `cs` with the powers on the device: the base chosen on the processor as in
/// [`crate::kind::sparse_proof::test_member`] (roof and gm-norm: a of Jacobi −1, then a^((N−1)/2) on the device;
/// em-norm: the primes from 2 other than 3 in turn, a dividing N found on the processor, a^((N−1)/3) on the device
/// and c = 1 sending the candidate to the next base in the next round). A candidate the device does not take, or
/// whose call fails (an error, or fewer answers than numbers), is tested on the processor from the start; once
/// `errors_left` calls have failed the device is not called again and every open candidate goes to the processor.
/// A composite that the choice of the base decides (a common factor, a square) needs no power and is counted by
/// neither count. The verdicts are those of the processor's test, the same powers being made; a "prime" is
/// confirmed with GMP before it is recorded (in the hunt).
pub fn test_on_device(
    kind: &SparseKind,
    level: u32,
    cs: &[u64],
    dev: &dyn GeneralDevice,
    pool: &rayon::ThreadPool,
    errors_left: usize,
) -> DeviceTested {
    struct Slot {
        n: Integer,
        bits: u64,
        a: u32,
        next: usize,
        stats: ArithStats,
        secs: f64,
        out: Option<Result<SparseOutcome>>,
        cpu: bool,
        made: u64,
        handed: u64,
    }
    let em = kind.form() == SparseForm::EmNorm;
    let bases: Vec<u32> = if em { crate::kind::sparse_proof::em_bases().collect() } else { Vec::new() };
    let mut errors: Vec<String> = Vec::new();
    let done = |prime: Option<u32>, st: &ArithStats, secs: f64| {
        Some(Ok(SparseOutcome { prime, stats: CheckStats { checks: st.gerbicz_checks, failures: st.gerbicz_failures }, seconds: secs }))
    };
    let mut slots: Vec<Slot> = cs
        .iter()
        .map(|&c| {
            let mut s = Slot {
                n: Integer::new(),
                bits: 0,
                a: 0,
                next: 0,
                stats: ArithStats::default(),
                secs: 0.0,
                out: None,
                cpu: false,
                made: 0,
                handed: 0,
            };
            if let Err(e) = kind.check(level, c) {
                s.out = Some(Err(e));
                return s;
            }
            s.n = kind.value(level, c);
            s.bits = u64::from(s.n.significant_bits());
            if !em {
                match proth_base(kind, &s.n) {
                    Err(e) => s.out = Some(Err(e)),
                    Ok(None) => s.out = done(None, &s.stats, 0.0),
                    Ok(Some(a)) => s.a = a,
                }
            }
            s
        })
        .collect();
    loop {
        // This round's powers: each open candidate with its base (em-norm: the next base not dividing N).
        let mut round = Vec::new();
        for (i, s) in slots.iter_mut().enumerate() {
            if s.out.is_some() || s.cpu {
                continue;
            }
            if em {
                let Some(&a) = bases.get(s.next) else {
                    s.out = Some(Err(format!(
                        "every prime base up to {} other than 3 is a cubic residue (c = 1): no verdict",
                        crate::kind::sparse_proof::MAX_BASE
                    )));
                    continue;
                };
                if s.n.is_divisible_u(a) {
                    s.out = done(None, &s.stats, s.secs);
                    continue;
                }
                s.a = a;
            }
            if errors.len() < errors_left && dev.takes(s.bits, u64::from(s.a)) {
                round.push(i);
            } else {
                s.cpu = true;
                s.handed += 1;
            }
        }
        if round.is_empty() {
            break;
        }
        let per = dev.batch(round.iter().map(|&i| slots[i].bits).max().unwrap_or(0)).max(1);
        for chunk in round.chunks(per) {
            let answers = if errors.len() >= errors_left {
                None
            } else {
                let jobs: Vec<(Integer, u64)> = chunk.iter().map(|&i| (slots[i].n.clone(), u64::from(slots[i].a))).collect();
                let t = Instant::now();
                let answers: Result<Vec<(Option<Integer>, bool, ArithStats)>> = if em {
                    dev.third_power(&jobs).map(|v| v.into_iter().map(|(c, st)| (Some(c), false, st)).collect())
                } else {
                    dev.half_power(&jobs).map(|v| v.into_iter().map(|(m1, st)| (None, m1, st)).collect())
                };
                let each = t.elapsed().as_secs_f64() / chunk.len() as f64;
                match answers {
                    Ok(v) if v.len() == chunk.len() => Some((v, each)),
                    // A device error (or a short answer): kept for the hunt to say.
                    Ok(v) => {
                        errors.push(format!("the device gave {} answers for {} numbers", v.len(), chunk.len()));
                        None
                    }
                    Err(e) => {
                        errors.push(e);
                        None
                    }
                }
            };
            let Some((answers, each)) = answers else {
                // These candidates are tested on the processor.
                for &i in chunk {
                    slots[i].cpu = true;
                    slots[i].handed += 1;
                }
                continue;
            };
            for (&i, (c, minus_one, st)) in chunk.iter().zip(answers) {
                let s = &mut slots[i];
                s.stats.add(&st);
                s.secs += each;
                if decided_on_device(&st) {
                    s.made += 1;
                } else {
                    s.handed += 1;
                }
                match c {
                    None => s.out = done(minus_one.then_some(s.a), &s.stats, s.secs),
                    Some(c) if c == 1u32 => s.next += 1,
                    Some(c) => {
                        let cube_root_of_one = (Integer::from(c.square_ref()) + &c + 1u32).is_divisible(&s.n);
                        s.out = done(cube_root_of_one.then_some(s.a), &s.stats, s.secs);
                    }
                }
            }
        }
    }
    // The candidates for the processor, in parallel; the device's checks before a fallback stay counted.
    let cpu: Vec<usize> = (0..slots.len()).filter(|&i| slots[i].cpu && slots[i].out.is_none()).collect();
    let outs: Vec<Result<SparseOutcome>> = pool.install(|| cpu.par_iter().map(|&i| test_candidate(kind, level, cs[i])).collect());
    for (&i, out) in cpu.iter().zip(outs) {
        let s = &mut slots[i];
        s.out = Some(out.map(|mut o| {
            o.stats.add(CheckStats { checks: s.stats.gerbicz_checks, failures: s.stats.gerbicz_failures });
            o
        }));
    }
    let on_device = slots.iter().map(|s| !s.cpu).collect();
    let arith = slots.iter().map(|s| s.stats).collect();
    let made = slots.iter().map(|s| s.made).collect();
    let handed = slots.iter().map(|s| s.handed).collect();
    let outs = slots.into_iter().map(|s| s.out.unwrap_or_else(|| Err("a candidate left without a verdict".into()))).collect();
    DeviceTested { outs, arith, on_device, made, handed, errors }
}

/// The candidates whose test is timed: up to 3 of the kind from the middle of the window on (then before it), so
/// that over a range of p that spans many sizes the time is that of a p inside the range, not of its smallest.
pub fn timed_candidates(plan: &SparsePlan) -> Vec<u64> {
    let mid = plan.candidates / 2;
    (mid..plan.candidates)
        .chain((0..mid).rev())
        .map(|i| plan.c_of(i))
        .filter(|&c| plan.kind.check(plan.level, c).is_ok())
        .take(3)
        .collect()
}

/// Seconds per test on [`timed_candidates`] (one thread; the median taken by the caller): see [`time_tests_timed`];
/// an estimate alone where one was made.
pub fn time_tests(plan: &SparsePlan) -> Vec<f64> {
    time_tests_timed(plan).list()
}

/// The single-thread test times of [`timed_candidates`]: up to 3 whole tests (stopping after one longer than
/// [`crate::autodevice::TIMING_CAP_SECONDS`]) where one is predicted within
/// [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], else an estimate from part of a test ([`estimate_test`]).
pub fn time_tests_timed(plan: &SparsePlan) -> crate::autodevice::TestTimes {
    time_on(plan, &timed_candidates(plan))
}

/// The test times on `cs`, one thread, bounded as [`time_tests_timed`]; [0.0] where there is none.
fn time_on(plan: &SparsePlan, cs: &[u64]) -> crate::autodevice::TestTimes {
    let mut out = crate::autodevice::time_bounded(cs, &|&c| estimate_test(plan, c), &|&c| {
        let _ = test_member(plan.kind, plan.level, c);
    });
    if out.samples.is_empty() && out.estimate.is_none() {
        out.samples.push(0.0);
    }
    out
}

/// The time of one test of candidate c ([`test_member`]) estimated from part of it.
///
/// **Why the scaling holds.** The test is two chains of powering steps, y ↦ y^e mod N (e = 2, em-norm e = 3), of t
/// and s steps ((N − 1)/e = e^s·(e^t + c₀), [`SparseKind::shape`]), each under the Gerbicz check, which adds about
/// 2√k steps to a chain of k (a product per block of √k steps and √k steps of the check per segment, one segment
/// or two); the rest (the base's Jacobi symbols, the multiplication by a^c₀ and its check) is a few operations. Every
/// step is the same GMP arithmetic on operands of N's size (a square, or a square and a product, then a division by
/// N), whose cost does not depend on the values; so the time of some steps of that arithmetic on N, scaled by the
/// steps of the test, is the time of the test. Not counted: for em-norm the further bases a prime may need (a
/// composite is decided by its first base).
fn estimate_test(plan: &SparsePlan, c: u64) -> crate::autodevice::Estimate {
    let kind = plan.kind;
    let n = kind.value(plan.level, c);
    let (t, _, s) = kind.shape(plan.level, c);
    let e: u32 = if kind.form() == crate::kind::sparse::SparseForm::EmNorm { 3 } else { 2 };
    let chain = |k: u32| f64::from(k) + 2.0 * f64::from(k).sqrt();
    // A full-size residue, as in the test after its first steps.
    let mut y = Integer::from(&n >> 1u32) + 7u32;
    crate::autodevice::time_part(chain(t) + chain(s), if e == 3 { "cubings" } else { "squarings" }, &mut || {
        // The test's step ([`crate::kind::sparse_proof`]'s `power_step`).
        if e == 3 {
            let sq = Integer::from(y.square_ref()) % &n;
            y *= sq;
        } else {
            y.square_mut();
        }
        y %= &n;
    })
}

/// The candidates `--device auto` compares the processor on: up to 3 of the kind from the end of the window (its
/// largest numbers), the size the card's trial is made at, so that a wide window does not lean to the processor.
pub fn compared_candidates(plan: &SparsePlan) -> Vec<u64> {
    (0..plan.candidates).rev().map(|i| plan.c_of(i)).filter(|&c| plan.kind.check(plan.level, c).is_ok()).take(3).collect()
}

/// Seconds per test on [`compared_candidates`], one thread, bounded as [`time_tests_timed`] (an estimate alone where
/// one was made).
pub fn time_compared(plan: &SparsePlan) -> Vec<f64> {
    time_compared_timed(plan).list()
}

/// [`time_compared`] with how the time was found (whole tests or an estimate from part of one).
pub fn time_compared_timed(plan: &SparsePlan) -> crate::autodevice::TestTimes {
    time_on(plan, &compared_candidates(plan))
}

/// The processor's tests per second on `threads` threads loaded at once, on [`compared_candidates`] (thread i the
/// i-th of them, round again): the rate `--device auto` compares. From whole tests ([`rate_on_threads_whole`]) where
/// one is predicted within [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], else from parts of tests
/// ([`rate_on_threads_parts`]), bounded at any size.
pub fn rate_on_threads(plan: &SparsePlan, threads: usize) -> f64 {
    let cs = compared_candidates(plan);
    if cs.is_empty() {
        return 0.0;
    }
    if estimate_test(plan, cs[0]).seconds > crate::autodevice::whole_test_budget() {
        rate_on_threads_parts(plan, threads)
    } else {
        rate_on_threads_whole(plan, threads)
    }
}

/// Tests per second with one whole test of [`compared_candidates`] on each of `threads` threads at once, the wall
/// time to the last finish.
fn rate_on_threads_whole(plan: &SparsePlan, threads: usize) -> f64 {
    let cs = compared_candidates(plan);
    if cs.is_empty() {
        return 0.0;
    }
    crate::autodevice::on_threads(threads, &|i| {
        let _ = test_member(plan.kind, plan.level, cs[i % cs.len()]);
        1
    })
}

/// Tests per second on `threads` threads at once from a part of a test of [`compared_candidates`] on each
/// ([`crate::autodevice::parts_on_threads`] with [`estimate_test`]'s steps).
fn rate_on_threads_parts(plan: &SparsePlan, threads: usize) -> f64 {
    let cs = compared_candidates(plan);
    if cs.is_empty() {
        return 0.0;
    }
    crate::autodevice::parts_on_threads(threads, &|i| estimate_test(plan, cs[i % cs.len()]).seconds)
}

/// The sieve of a new tag's first window by `rule` (0.8.0), for a hunt and for `kt estimate` alike: algebraic
/// factors removed, then a fixed depth or the cost rule ([`crate::costdepth`]) with V = `value` (thread-seconds of a
/// test: on the processor the single-thread GMP time, on a card [`crate::costdepth::card_value`]) and the share f
/// from `want`. Returns the sieve, its stages, the record's `depth_rule` and the V weighed (None for a fixed depth).
pub fn sieve_first_window(
    plan: &SparsePlan,
    rule: &DepthRule,
    value: f64,
    threads: usize,
    want: crate::costdepth::Want,
    log: &mut dyn FnMut(&StageRec, Option<&crate::costdepth::Decision>),
) -> Result<(SparseSieve, Vec<StageRec>, String, Option<f64>)> {
    let kind = plan.kind;
    let tpf = |b: u64| window_tests_per_find(plan, b);
    let model = crate::costdepth::CostModel { value, threads, want, tests_per_find: &tpf };
    let mut sieve = SparseSieve::new(plan);
    let algebraic = sieve.remove_algebraic(kind);
    let mut first = true;
    let stages = crate::costdepth::sieve_by_rule(
        rule,
        &model,
        &mut |to| {
            let mut st = sieve.sieve_to(kind, to, threads)?;
            if std::mem::take(&mut first) {
                st.removed += algebraic;
            }
            Ok((st, count_ones(sieve.bits())))
        },
        log,
    )?;
    let (text, v) = match rule {
        DepthRule::Auto => (model.text(), Some(model.value)),
        DepthRule::Fixed(b) => (format!("fixed: sieve straight to B = {b}"), None),
    };
    Ok((sieve, stages, text, v))
}

/// The expected tests per find of a window after a sieve to `depth`, by the heuristic of
/// [`crate::kind::sparse`]. The roof: at the window's middle k (its numbers are all of about one size). gm-norm and
/// em-norm, whose window of p may span many sizes: the expected survivors of the sieve over the expected primes,
/// summed p by p over the prime p of the window, where a prime p survives the sieve with chance
/// chance(p, 3) / chance(p, depth) (the factors q below the depth that the sieve takes away). A window of more than
/// 2^20 odd p is summed over every s-th odd p, each counted s times.
pub fn window_tests_per_find(plan: &SparsePlan, depth: u64) -> f64 {
    let kind = plan.kind;
    if kind.form() == SparseForm::Roof {
        return kind.tests_per_find(plan.level, plan.c_of(plan.candidates / 2), depth);
    }
    use crate::kind::sparse::inverse_product;
    // ∏_(q<y) (1 − 1/q)^(−1) for the growing y = law + 1 of the p in turn, as `inverse_product` gives it (exactly
    // to 2^26, then Mertens's e^γ ln y), kept as a running sum of logarithms.
    const EXACT: u64 = 1 << 26;
    let last_y = kind.law_modulus(plan.c_of(plan.candidates - 1)) + 1;
    let small = crate::primes_in(3, last_y.min(EXACT));
    let (mut at, mut ln_sum) = (0usize, 0.0f64);
    let mut inv = |y: u64| -> f64 {
        if y > EXACT {
            return inverse_product(y);
        }
        while at < small.len() && small[at] < y {
            ln_sum += -(-1.0 / small[at] as f64).ln_1p();
            at += 1;
        }
        2.0 * ln_sum.exp()
    };
    let inv_depth = inverse_product(depth);
    let stride = plan.candidates.div_ceil(1 << 20).max(1);
    let (mut survivors, mut primes) = (0.0, 0.0);
    let mut i = 0;
    while i < plan.candidates {
        let p = plan.c_of(i);
        i += stride;
        if kind.check(0, p).is_err() {
            continue;
        }
        // The chance of p before a sieve (no factor below law + 1 is possible), and of a survivor of the sieve.
        let y = kind.law_modulus(p) + 1;
        let before = inv(y);
        let after = if depth > y { inv_depth } else { before };
        primes += before / kind.ln_value(0, p) * stride as f64;
        survivors += before / after * stride as f64;
    }
    if primes > 0.0 {
        survivors / primes
    } else {
        f64::INFINITY
    }
}

/// A number of finds: "1 prime", "2 primes".
pub fn count_text(kind: &SparseKind, n: u64) -> String {
    let (one, many) = kind.words();
    format!("{n} {}", if n == 1 { one } else { many })
}

/// The line that says plainly where the tests run and how the finds are proved.
pub fn path_line(kind: &SparseKind) -> String {
    format!(
        "kind {} runs on the processor with GMP: one test per candidate, {}, which is also the proof \
         (every {} under the Gerbicz check); every prime gets a certificate that is re-checked by a second \
         route. With --device gpu the graphics card makes the power of each test (under the Gerbicz-Li check, the \
         base chosen on the processor); a prime it reports is recorded only when its certificate is confirmed with \
         GMP, and a number it refuses or fails is tested on the processor",
        kind.name(),
        kind.proof_name(),
        if kind.radix() == 3 { "cubing" } else { "squaring" }
    )
}

/// The certificate's file name of a find.
fn cert_name(tag: &str, kind: &SparseKind, level: u32, c: u64) -> String {
    match kind.form() {
        SparseForm::Roof => format!("{tag}_{c}_{level}.cert"),
        SparseForm::GmNorm | SparseForm::EmNorm => format!("{tag}_{c}.cert"),
    }
}

/// The progress line of a hunt of the sparse family.
fn progress_line(kind: &SparseKind, rec: &HuntRecord, session_tests: u64, secs: f64) -> String {
    let rate = if secs > 0.0 { session_tests as f64 / secs } else { 0.0 };
    let eta = |finds: f64| {
        if rate > 0.0 {
            format!("~{:.1} s", finds * rec.expected_tests_per_twin / rate)
        } else {
            "unknown".into()
        }
    };
    let mut left = format!("expected time to next prime {}", eta(1.0));
    if let Some(t) = rec.twins_target {
        let rem = t.saturating_sub(rec.twins.len() as u64);
        left.push_str(&format!(", to the target of {} {}", count_text(kind, t), eta(rem as f64)));
    }
    let window = match rec.window() {
        0 => String::new(),
        w => format!("window {w}, survivor {} of {}; ", rec.next_index - rec.window_start(), rec.window_survivors()),
    };
    let finds = count_text(kind, rec.twins.len() as u64);
    format!("[{}] {window}tests {}, {rate:.1} tests/s, {finds}, {left}", rec.tag, rec.first_tests())
}

/// The hunt of the sparse family once [`crate::search::hunt_with`] holds the tag's lock; see the module notes.
pub(crate) fn hunt_sparse_locked(
    cfg: &HuntConfig,
    spec: &SparseSpec,
    stop: &AtomicBool,
    by_control: &AtomicBool,
    card: Option<&dyn GeneralDevice>,
) -> Result<HuntRecord> {
    let t0 = Instant::now();
    let started_utc = crate::proof::utc_now();
    let say = |s: &str| say_in(cfg, s);
    let emit = |event: &str, fields: serde_json::Value| emit_in(cfg, event, fields);
    let plan = plan_sparse(&cfg.target, spec)?;
    let kind = plan.kind;
    let level = plan.level;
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
        let sieve = SparseSieve::load(&cfg.results.join(rec.window_sieve_file()))?;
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
        say(&format!("[{}] t_test = {t_test:.6} s ({}, GMP)", cfg.tag, timed.words()));
        // V of the cost rule (0.8.0): on a card its trial's wall seconds per test times the threads, else GMP's.
        let rate = card.and(cfg.device_report.as_ref()).map(|r| r.tests_per_second).filter(|r| *r > 0.0 && r.is_finite());
        let value = rate.map_or(t_test, |r| crate::costdepth::card_value(r, cfg.threads));
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        let ts = Instant::now();
        let want = crate::costdepth::Want { finds: cfg.twins, tests: cfg.max_tests, seconds: cfg.max_seconds };
        let mut count = 0;
        let (sieve, stages, depth_rule, value) = sieve_first_window(&plan, &cfg.depth, value, cfg.threads, want, &mut |s, d| {
            count += 1;
            say(&format!("[{}] {}", cfg.tag, s.line_of(kind.param())));
            if let Some(d) = d {
                say(&format!("[{}] {}", cfg.tag, d.line()));
            }
            emit("sieve", sieve_fields(s, count, &cfg.depth, 0));
        })?;
        let sieve_file = window_sieve_file(&cfg.tag, 0);
        sieve.save(&cfg.results.join(&sieve_file))?;
        let survivors = count_ones(sieve.bits());
        let rec = HuntRecord {
            format: "kt-hunt-2".into(),
            tag: cfg.tag.clone(),
            settings: settings.clone(),
            k_label: None,
            depth_rule,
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
            expected_tests_per_twin: window_tests_per_find(&plan, sieve.depth()),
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
            sieve_value: value,
            device_choice: cfg.device_choice.clone(),
            windows: Vec::new(),
        };
        say(&format!(
            "[{}] depth {}: {survivors} survivors of {}, expected {:.0} tests per prime",
            cfg.tag, rec.depth, plan.candidates, rec.expected_tests_per_twin
        ));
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
    // The powers of this session the card made and decided, and those it handed to the processor.
    let card_made = std::cell::Cell::new(0u64);
    let card_handed = std::cell::Cell::new(0u64);
    // The card's failed calls in this session (each said once); at CARD_ERRORS the rest of the session runs on the
    // processor. The failed checks of the card's powers stop the hunt by the rule of the K*2^m hunts.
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
            let cs = &order[start - base..end - base];
            let tested = card.map(|dev| test_on_device(kind, level, cs, dev, &pool, CARD_ERRORS.saturating_sub(card_errors)));
            if let (Some(t), Some(dev)) = (&tested, card) {
                // Each failed call of the card said once, with its text; its numbers went to the processor.
                for (code, msg) in card_error_notes(&dev.general_name(), &t.errors, &mut card_errors) {
                    eprintln!("[{}] WARNING: {msg}", cfg.tag);
                    emit("warning", serde_json::json!({ "code": code, "message": msg }));
                }
            }
            // On the processor: the same shape, nothing on a device.
            let DeviceTested { outs, arith, on_device, made, handed, .. } = tested.unwrap_or_else(|| DeviceTested {
                outs: pool.install(|| cs.par_iter().map(|&c| test_candidate(kind, level, c)).collect()),
                arith: vec![ArithStats::default(); cs.len()],
                on_device: vec![false; cs.len()],
                made: vec![0; cs.len()],
                handed: vec![0; cs.len()],
                errors: Vec::new(),
            });
            for (j, out) in outs.into_iter().enumerate() {
                let idx = start + j;
                let c = order[idx - base];
                let out = match out {
                    Ok(o) => o,
                    Err(e) => return Err(fail(&mut rec, format!("{} = {c} (position {idx}): {e}", kind.param()))),
                };
                let before = (rec.next_index, rec.tests_plus, rec.fermat_prp, rec.gerbicz_checks, rec.gerbicz_failures, rec.fft_fallbacks, rec.max_fft_error);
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
                let undo = |rec: &mut HuntRecord| {
                    (rec.next_index, rec.tests_plus, rec.fermat_prp, rec.gerbicz_checks, rec.gerbicz_failures, rec.fft_fallbacks, rec.max_fft_error) = before;
                    card_made.set(card_before.0);
                    card_handed.set(card_before.1);
                };
                if let Some(a) = out.prime {
                    rec.fermat_prp += 1;
                    let text = kind.text(level, c);
                    // A "prime" from the device that GMP does not confirm (the certificate's check over the whole
                    // exponent, in memory) is an error of the device: the hunt stops and says so; it is neither
                    // recorded as a find nor dropped. Any later failure (writing or reading back the certificate) is
                    // handled as on the processor.
                    if on_device[j] && !verify_sparse_certificate(&SparseCertificate::new(kind, level, c, a, out.seconds)) {
                        undo(&mut rec);
                        return Err(fail(
                            &mut rec,
                            format!(
                                "the graphics card answered that {text} is prime, and GMP on the processor does not confirm it; \
                                 the card and GMP disagree, so nothing is recorded for {} = {c}; the hunt can go on with --device cpu",
                                kind.param()
                            ),
                        ));
                    }
                    let name = cert_name(&cfg.tag, kind, level, c);
                    match prove_find(kind, level, c, a, out.seconds, &certs.join(&name)) {
                        Ok(()) => {
                            let digits = kind.digits(level, c);
                            say(&format!("[{}] prime proven: {text} ({digits} digits)", cfg.tag));
                            if cfg.progress.as_ref().is_some_and(|p| p.json()) {
                                emit(
                                    "find",
                                    serde_json::json!({
                                        "kind": kind.name(),
                                        kind.param(): c,
                                        "m": (kind.form() == SparseForm::Roof).then_some(level),
                                        "digits": digits,
                                        "index": idx,
                                        "text": text,
                                        "members": [serde_json::json!({
                                            "label": kind.member_label(c),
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
                                k: c.to_string(),
                                m: if kind.form() == SparseForm::Roof { level } else { c as u32 },
                                c: None,
                                digits,
                                cert: format!("certs/{name}"),
                                seconds: out.seconds,
                                index: idx as u64,
                                status: "proven".into(),
                            });
                        }
                        Err(e) if e.contains(crate::progress::DISK_FULL) => {
                            undo(&mut rec);
                            return Err(fail(&mut rec, e));
                        }
                        Err(e) => {
                            eprintln!("[{}] WARNING: prime {text} not recorded as proven: {e}", cfg.tag);
                            emit(
                                "warning",
                                serde_json::json!({ "code": "find_not_proven", "message": format!("prime {text} not recorded as proven: {e}") }),
                            );
                            rec.rejected.push(Rejected { k: c.to_string(), m: level, index: idx as u64, reason: e });
                        }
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
            if let Some(p) = cfg.progress.as_deref().filter(|p| p.progress_due()) {
                p.progress(progress_fields(&rec, rec.first_tests() - tests0, tl0.elapsed().as_secs_f64(), prior_total + t0.elapsed().as_secs_f64()));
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
            say(&format!("[{}] no next window: every {} of the band [{}, {}) has been in a window of this tag", cfg.tag, kind.param(), plan.band.0, plan.band.1));
            break 'windows "no next window";
        };
        say(&format!(
            "[{}] window {next}: {} in [{}, {}) ({} candidates); sieved to the depth of the first window, {}",
            cfg.tag,
            kind.param(),
            np.lo,
            np.hi,
            np.candidates,
            rec.depth
        ));
        emit("window", serde_json::json!({ "window": next, "range_lo": np.lo, "range_hi": np.hi, "candidates": np.candidates, "depth": rec.depth }));
        let ts = Instant::now();
        let mut sieve = SparseSieve::new(&np);
        let algebraic = sieve.remove_algebraic(kind);
        let mut stats = sieve.sieve_to(kind, rec.depth, cfg.threads)?;
        stats.removed += algebraic;
        let stage = StageRec::of(&stats, cfg.threads, count_ones(sieve.bits()));
        say(&format!("[{}] {}", cfg.tag, stage.line_of(kind.param())));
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
                "part_batch": false,
            }),
        );
        p.stopped(reason, false);
    }
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kind::sparse::{EM_NORM, GM_NORM, ROOF};
    use crate::kind::sparse_proof::{verify_sparse_certificate, SparseCertificate};
    use crate::search::{hunt, ModeSpec};
    use rug::integer::IsPrime;
    use rug::Integer;
    use std::path::PathBuf;

    fn temp_results(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_sparse_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    fn target(digits: u64, seed: u64) -> Target {
        Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits, seed }
    }

    fn config(spec: SparseSpec, tag: &str, results: &Path) -> HuntConfig {
        let mut cfg = HuntConfig::new(target(0, 0), tag, results);
        cfg.sparse = Some(spec);
        cfg.threads = 4;
        cfg.twins = None;
        cfg.verbose = false;
        cfg.depth = DepthRule::Fixed(1 << 14);
        cfg
    }

    fn ranged(kind: &'static SparseKind, m: Option<u32>, lo: u64, hi: u64) -> SparseSpec {
        SparseSpec { kind, m, lo: Some(lo), hi: Some(hi) }
    }

    /// The candidates of [lo, hi) whose number GMP calls prime (for gm-norm only prime p).
    fn gmp_finds(kind: &SparseKind, level: u32, lo: u64, hi: u64) -> Vec<u64> {
        (lo..hi)
            .filter(|&c| kind.check(level, c).is_ok())
            .collect::<Vec<u64>>()
            .into_par_iter()
            .filter(|&c| kind.value(level, c).is_probably_prime(30) != IsPrime::No)
            .collect()
    }

    fn repo_root() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
    }

    /// 0.5.0 (T57): over a range of p that spans many sizes, the expected tests per prime are those of the whole
    /// range (expected survivors over expected primes, p by p), not those of its middle p (which gave 4 to 5 times
    /// too many); checked against the survivors of the sieve and the primes GMP finds. The test time is measured
    /// at the middle of the window, not at its smallest candidates.
    #[test]
    fn tests_per_prime_over_a_range_of_p() {
        for (kind, lo, hi) in [(&GM_NORM, 3, 3000), (&EM_NORM, 5, 2100), (&GM_NORM, 3, 400)] {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, None, lo, hi)).unwrap();
            let depth = 1 << 20;
            let mut s = SparseSieve::new(&plan);
            s.sieve_to(kind, depth, 4).unwrap();
            let primes = gmp_finds(kind, 0, lo, hi).len() as f64;
            let actual = count_ones(&s.bits) as f64 / primes;
            let est = window_tests_per_find(&plan, depth);
            println!("{} [{lo}, {hi}): {est:.1} tests per prime expected, {actual:.1} made", kind.name());
            assert!((0.6..1.6).contains(&(est / actual)), "{} [{lo}, {hi}): {est} against {actual}", kind.name());
        }
        // The roof's range is of one size: its middle k is taken, as before.
        let plan = plan_sparse(&target(0, 0), &ranged(&ROOF, Some(100), 3, 30000)).unwrap();
        assert_eq!(window_tests_per_find(&plan, 1 << 14), ROOF.tests_per_find(100, plan.c_of(plan.candidates / 2), 1 << 14));
        // The candidates timed: from the middle of the window.
        let plan = plan_sparse(&target(0, 0), &ranged(&GM_NORM, None, 3, 15000)).unwrap();
        let timed = timed_candidates(&plan);
        assert_eq!(timed.len(), 3);
        assert!(timed.iter().all(|&p| (7000..8000).contains(&p) && is_prime_u64(p)), "{timed:?}");
    }

    /// Runs the Python checker on these files: Ok with its output when it accepts them all.
    fn python_check(files: &[PathBuf]) -> std::result::Result<String, String> {
        let out = std::process::Command::new("python")
            .arg("software/recheck_cert.py")
            .args(files)
            .current_dir(repo_root())
            .output()
            .expect("python runs");
        let text = String::from_utf8_lossy(&out.stdout).to_string();
        if out.status.success() {
            Ok(text)
        } else {
            Err(format!("{text}{}", String::from_utf8_lossy(&out.stderr)))
        }
    }

    /// `--depth auto` (0.8.0, the cost rule from 2^16) and two fixed depths over a whole range find the same: what
    /// GMP finds.
    #[test]
    fn whole_range_finds_at_any_depth() {
        for (kind, m, lo, hi) in [(&ROOF, Some(40u32), 3u64, 6000u64), (&GM_NORM, None, 3, 1400)] {
            let want = gmp_finds(kind, m.unwrap_or(0), lo, hi);
            for (i, depth) in [DepthRule::Auto, DepthRule::Fixed(1 << 10), DepthRule::Fixed(1 << 24)].into_iter().enumerate() {
                let results = temp_results(&format!("depths_{}_{i}", kind.name()));
                let mut cfg = config(ranged(kind, m, lo, hi), "d", &results);
                cfg.depth = depth;
                let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
                if depth == DepthRule::Auto {
                    assert_eq!(rec.sieve_stages[0].to_p, crate::costdepth::COST_START);
                    assert!(rec.depth_rule.starts_with(crate::costdepth::COST_RULE), "{}", rec.depth_rule);
                }
                let mut got: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).collect();
                got.sort_unstable();
                assert_eq!(got, want, "{} {depth:?}", kind.name());
                std::fs::remove_dir_all(&results).ok();
            }
        }
    }

    /// 0.8.0: the survivors each stage records (and the cost rule weighs) are the bits really set. gm-norm and
    /// em-norm clear the p that are not prime before the first stage, so a count from the candidates would be some
    /// three times too high at p up to 1300; roof clears nothing before.
    #[test]
    fn stage_survivors_are_the_bits_set() {
        for (kind, m, lo, hi) in [(&GM_NORM, None, 3u64, 1300u64), (&EM_NORM, None, 3, 1300), (&ROOF, Some(40u32), 3, 6000)] {
            for (i, depth) in [DepthRule::Auto, DepthRule::Fixed(1 << 20)].into_iter().enumerate() {
                let results = temp_results(&format!("bits_{}_{i}", kind.name()));
                let mut cfg = config(ranged(kind, m, lo, hi), "s", &results);
                cfg.depth = depth;
                cfg.max_tests = Some(1);
                let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
                crate::costdepth::assert_stage_survivors(&rec, &format!("{} {depth:?}", kind.name()));
                std::fs::remove_dir_all(&results).ok();
            }
        }
    }

    /// For each kind, a small hunt over a whole range finds exactly the candidates whose number GMP's
    /// `is_probably_prime` calls prime, each proved, with a certificate that the Rust re-check and the Python checker
    /// accept; a spoiled certificate is refused by both.
    #[test]
    fn hunts_find_what_gmp_finds() {
        let cases: [(&'static SparseKind, Option<u32>, u64, u64); 4] =
            [(&ROOF, Some(40), 3, 6000), (&ROOF, Some(9), 3, 512), (&GM_NORM, None, 3, 1400), (&EM_NORM, None, 3, 1300)];
        for (kind, m, lo, hi) in cases {
            let results = temp_results(&format!("{}_{}", kind.name(), m.unwrap_or(0)));
            let cfg = config(ranged(kind, m, lo, hi), "h", &results);
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            let level = m.unwrap_or(0);
            let want = gmp_finds(kind, level, lo, hi);
            let mut got: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).collect();
            got.sort_unstable();
            assert_eq!(got, want, "{}", kind.name());
            assert!(want.len() >= 10, "{}: {} finds is too few a test", kind.name(), want.len());
            assert_eq!(rec.status, "survivors exhausted");
            assert_eq!(rec.kind_name(), kind.name());
            assert_eq!(rec.first_primes(), want.len() as u64);
            assert!(rec.gerbicz_checks > 0 && rec.gerbicz_failures == 0);
            assert!(rec.rejected.is_empty());
            let files: Vec<PathBuf> = rec.twins.iter().map(|t| results.join(&t.cert)).collect();
            for (t, f) in rec.twins.iter().zip(&files) {
                let c = SparseCertificate::from_text(&std::fs::read_to_string(f).unwrap()).unwrap();
                assert!(verify_sparse_certificate(&c), "{}", f.display());
                assert_eq!((c.c.to_string(), c.digits), (t.k.clone(), t.digits));
            }
            python_check(&files).unwrap_or_else(|e| panic!("{}: {e}", kind.name()));
            // Spoiled: another candidate in the first certificate.
            let text = std::fs::read_to_string(&files[0]).unwrap();
            let c = &rec.twins[0].k;
            let key = kind.param();
            let other = c.parse::<u64>().unwrap() + if kind.form() == SparseForm::Roof { 3 } else { 2 };
            let spoiled = text.replace(&format!("{key} = {c}\n"), &format!("{key} = {other}\n"));
            assert_ne!(spoiled, text);
            let bad = results.join("spoiled.cert");
            std::fs::write(&bad, &spoiled).unwrap();
            assert!(SparseCertificate::from_text(&spoiled).map_or(true, |s| !verify_sparse_certificate(&s)));
            let e = python_check(std::slice::from_ref(&bad)).expect_err("the Python checker refuses a spoiled certificate");
            assert!(e.contains("FAIL"), "{e}");
            std::fs::remove_dir_all(&results).ok();
        }
    }

    /// An em-norm certificate spoiled in each field that carries the proof (format, kind, p, the member line's sign,
    /// words, e and a, digits) is refused by the Rust re-check and by the Python checker; the unspoiled one is accepted
    /// by both. (found, seconds and program are records of the run, checked by neither.)
    #[test]
    fn em_norm_spoiled_fields_refused_by_both_checkers() {
        use crate::kind::sparse::EM_NORM;
        let results = temp_results("em_spoiled");
        std::fs::create_dir_all(&results).unwrap();
        let (v, _) = crate::kind::sparse_proof::test_member(&EM_NORM, 0, 239).unwrap();
        let crate::kind::sparse_proof::Verdict::Prime { a } = v else { panic!("p = 239 gives a prime") };
        let good = SparseCertificate::new(&EM_NORM, 0, 239, a, 0.0).to_text();
        assert!(good.contains("member = 3^p-3^((p+1)/2)+1 prime by Pocklington, F = 3^120, a = "), "{good}");
        let n = EM_NORM.value(0, 239);
        let e = Integer::from(&n - 1u32) / 3u32;
        let residue = (2u32..300).find(|&b| b != 3 && Integer::from(b).pow_mod(&e, &n).unwrap() == 1).expect("a cubic residue");
        let ok_path = results.join("good.cert");
        std::fs::write(&ok_path, &good).unwrap();
        python_check(std::slice::from_ref(&ok_path)).unwrap();
        let digits = EM_NORM.digits(0, 239);
        let spoils: Vec<(&str, String)> = vec![
            ("format", good.replace("kt-sparse-cert-1", "kt-sparse-cert-2")),
            ("kind", good.replace("kind = em-norm", "kind = gm-norm")),
            ("p", good.replace("p = 239\n", "p = 241\n")),
            ("p not prime", good.replace("p = 239\n", "p = 237\n")),
            ("sign", good.replace("3^p-3^((p+1)/2)+1", "3^p+3^((p+1)/2)+1")),
            ("words", good.replace("prime by Pocklington, F = 3^", "prime by Proth, F = 3^")),
            ("e", good.replace("F = 3^120,", "F = 3^119,")),
            ("a", good.replace(&format!(", a = {a}\n"), &format!(", a = {residue}\n"))),
            ("a = 3", good.replace(&format!(", a = {a}\n"), ", a = 3\n")),
            ("digits", good.replace(&format!("digits = {digits}\n"), &format!("digits = {}\n", digits + 1))),
        ];
        for (what, text) in &spoils {
            assert_ne!(text, &good, "{what}: nothing spoiled");
            assert!(SparseCertificate::from_text(text).map_or(true, |c| !verify_sparse_certificate(&c)), "Rust accepted spoiled {what}");
            let path = results.join(format!("spoiled_{}.cert", what.replace(' ', "_")));
            std::fs::write(&path, text).unwrap();
            let e = python_check(std::slice::from_ref(&path)).expect_err(&format!("Python accepted spoiled {what}"));
            assert!(e.contains("FAIL"), "{what}: {e}");
        }
        std::fs::remove_dir_all(&results).ok();
    }

    /// The sieve never removes a prime, removes a candidate only for a proper prime factor below the depth, and
    /// (where every number is at least the depth) removes every candidate with such a factor.
    #[test]
    fn sieve_removes_only_composites() {
        let depth = 1u64 << 16;
        let primes = crate::primes_in(3, depth);
        let cases: [(&'static SparseKind, Option<u32>, u64, u64); 5] = [
            (&ROOF, Some(9), 3, 512),
            (&ROOF, Some(14), 3, 9000),
            (&ROOF, Some(40), 3, 9000),
            (&GM_NORM, None, 3, 900),
            (&EM_NORM, None, 3, 900),
        ];
        for (kind, m, lo, hi) in cases {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, m, lo, hi)).unwrap();
            let mut s = SparseSieve::new(&plan);
            s.sieve_to(kind, 1 << 8, 3).unwrap();
            s.sieve_to(kind, depth, 3).unwrap();
            let kept: std::collections::HashSet<u64> = s.survivors().into_iter().collect();
            for i in 0..plan.candidates {
                let c = plan.c_of(i);
                if kind.check(plan.level, c).is_err() {
                    assert!(!kept.contains(&c), "{} {c} is not a candidate", kind.name());
                    continue;
                }
                let v = kind.value(plan.level, c);
                let divided = primes.iter().any(|&q| v.is_divisible_u(q as u32) && v != q);
                let prime = v.is_probably_prime(30) != IsPrime::No;
                assert!(kept.contains(&c) || divided, "{} {c} removed without a factor", kind.name());
                if v >= depth {
                    assert_eq!(kept.contains(&c), !divided, "{} {c}", kind.name());
                }
                assert!(!prime || kept.contains(&c), "{} {c} is prime and was removed", kind.name());
            }
        }
    }

    /// Equality: for each kind over several windows (small numbers, some prime themselves, and large) and stage plans,
    /// the sieve leaves bit for bit what the reference sieve leaves (u128 powers, two per trial factor, no pre-sieve).
    #[test]
    fn sieve_equals_reference() {
        let cases: [(&'static SparseKind, Option<u32>, u64, u64); 9] = [
            (&ROOF, Some(9), 3, 512),
            (&ROOF, Some(14), 3, 9000),
            (&ROOF, Some(40), 3, 30_000),
            (&ROOF, Some(3000), 3_000_000, 3_060_000),
            (&GM_NORM, None, 3, 900),
            (&GM_NORM, None, 5000, 9000),
            (&EM_NORM, None, 3, 900),
            (&EM_NORM, None, 5000, 9000),
            (&GM_NORM, None, 1_000_000, 1_000_600),
        ];
        let mut compared = 0;
        let mut removed = 0;
        for (kind, m, lo, hi) in cases {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, m, lo, hi)).unwrap();
            // Deeper stages only where the trial factors per p stay few (the reference does two u128 powers on each).
            let deep: &[u64] = match (kind.form(), lo) {
                (SparseForm::Roof, _) | (_, 5000) => &[1 << 22],
                (_, 1_000_000) => &[1 << 26, 1 << 30],
                _ => &[1 << 16],
            };
            for stages in [&[1u64 << 12][..], &[1 << 8, 1 << 14, (1 << 14) + 7, 1 << 19][..], deep] {
                let mut r = SparseSieve::new(&plan);
                let mut s = SparseSieve::new(&plan);
                for &d in stages {
                    r.sieve_to_reference(kind, d, 3).unwrap();
                    s.sieve_to(kind, d, 3).unwrap();
                }
                assert_eq!(s, r, "{} [{lo}, {hi}) {stages:?}", kind.name());
                compared += 1;
                removed += count_ones(&SparseSieve::new(&plan).bits) - count_ones(&r.bits);
            }
        }
        assert!(compared >= 27 && removed > 10_000, "{compared} {removed}");
        eprintln!("sparse sieve_equals_reference: {compared} sieves equal, {removed} candidates removed by the references");
    }

    /// The trial factors' two cheapenings on their own: for many p of gm-norm and em-norm and every q = M·j + 1 below
    /// 2^24 (prime or not), the one-power condition agrees with the two-power value; and the pre-sieve strikes only q
    /// that are neither prime nor divide N without a smaller trial factor that also divides N.
    #[test]
    fn one_power_per_trial_factor() {
        let small = crate::primes_in(3, PRESIEVE_BELOW);
        for kind in [&GM_NORM, &EM_NORM] {
            for p in crate::primes_in(kind.least(), 400) {
                let m = kind.law_modulus(p);
                let r = u64::from(kind.radix());
                let (h, sign) = (p.div_ceil(2), kind.sign(p));
                let mut first_old = None;
                for q in (1..(1u64 << 22).div_ceil(m)).map(|j| j * m + 1) {
                    let top = crate::modp::powmod(r, p, q);
                    let mid = crate::modp::powmod(r, h, q);
                    let v = if sign > 0 { (top + q - mid + 1) % q } else { (top + mid + 1) % q };
                    if v == 0 && first_old.is_none() {
                        first_old = Some(q);
                    }
                }
                // The first q found is the same, and it is prime.
                let mut first_new = None;
                trial_factor(kind, p, 3, 1 << 22, &small, |q| {
                    if first_new.is_none() {
                        first_new = Some(q);
                    }
                    true
                });
                assert_eq!(first_new, first_old, "{} p = {p}", kind.name());
                if let Some(q) = first_new {
                    assert!(crate::kind::base::is_prime_u64(q) && kind.value(0, p).is_divisible(&rug::Integer::from(q)), "{} p = {p} q = {q}", kind.name());
                }
            }
        }
    }

    /// Deep stages, above 2^40, 2^56 and 2^61. Roof: a stage removes exactly the k that trial division (GMP) by the
    /// primes of the stage removes; the window is centred on the class of k of the first prime above the depth whose
    /// class (with k ≡ 0 mod 3) lies below the k limit of m = 60 (2^60), and the stage is a span around it, so it removes
    /// something. gm-norm and em-norm (no prime generator): a stage from each depth equals the reference. Above 2^62
    /// is refused.
    #[test]
    fn deep_stages() {
        use crate::kind::base::is_prime_u64;
        let m = 60u32;
        for from in [1u64 << 40, 1 << 56, 1 << 61] {
            let (q0, k0) = (from..)
                .filter(|&q| is_prime_u64(q))
                .find_map(|q| {
                    let r = ROOF.root(q, m)?;
                    // k ≡ r (mod q) and k ≡ 0 (mod 3), with room below the limit.
                    (0..3u64).map(|t| r + t * q).find(|k| k % 3 == 0).filter(|&k| k > 1000 && k < (1u64 << m).min(ROOF_K_LIMIT) - 1000).map(|k| (q, k))
                })
                .unwrap();
            assert!(ROOF.value(m, k0).is_divisible(&rug::Integer::from(q0)));
            let plan = plan_sparse(&target(0, 0), &ranged(&ROOF, Some(m), k0 - 900, k0 + 900)).unwrap();
            let span = 1u64 << 20;
            let lo_q = from.max(q0.saturating_sub(span / 2));
            let mut s = SparseSieve::new(&plan);
            s.depth = lo_q;
            let st = s.sieve_to(&ROOF, lo_q + span, 4).unwrap();
            let qs: Vec<u64> = (lo_q..lo_q + span).into_par_iter().filter(|&q| is_prime_u64(q)).collect();
            assert!(qs.contains(&q0));
            let want: Vec<u64> = (0..plan.candidates)
                .into_par_iter()
                .map(|i| plan.c_of(i))
                .filter(|&k| {
                    let v = ROOF.value(m, k);
                    !qs.iter().any(|&q| v.is_divisible(&rug::Integer::from(q)))
                })
                .collect();
            assert!(st.removed > 0 && !s.survivors().contains(&k0), "roof from {from}");
            assert_eq!(s.survivors(), want, "roof from {from}");
            eprintln!("deep stage roof at {q0}: {} primes, {} of {} removed", qs.len(), st.removed, plan.candidates);
            for kind in [&GM_NORM, &EM_NORM] {
                let plan = plan_sparse(&target(0, 0), &ranged(kind, None, 5000, 5400)).unwrap();
                let mut s = SparseSieve::new(&plan);
                s.depth = from;
                let mut r = s.clone();
                s.sieve_to(kind, from + (1 << 30), 4).unwrap();
                r.sieve_to_reference(kind, from + (1 << 30), 4).unwrap();
                assert_eq!(s, r, "{} from {from}", kind.name());
            }
        }
        let plan = plan_sparse(&target(0, 0), &ranged(&ROOF, Some(m), 3000, 3900)).unwrap();
        let e = SparseSieve::new(&plan).sieve_to(&ROOF, (1 << 62) + 1, 2).unwrap_err();
        assert!(e.contains("above 2^62"), "{e}");
    }

    /// The roof k removed for algebraic factors: exactly the k of the window whose N has a factor by the identities
    /// (found here by testing every k against both factorisations), each N composite by GMP; gm-norm and em-norm
    /// lose nothing.
    #[test]
    fn algebraic_factors_removed() {
        for (m, lo, hi) in [(20u32, 3u64, 1 << 20), (21, 3, 1 << 21), (40, 3, 3_000_000), (41, (1 << 30) - 3_000_000, 1 << 30)] {
            let plan = plan_sparse(&target(0, 0), &ranged(&ROOF, Some(m), lo, hi)).unwrap();
            let mut s = SparseSieve::new(&plan);
            let removed = s.remove_algebraic(&ROOF);
            let kept = s.survivors();
            let gone: Vec<u64> = (0..plan.candidates).map(|i| plan.c_of(i)).filter(|k| kept.binary_search(k).is_err()).collect();
            let want: Vec<u64> = (0..plan.candidates)
                .map(|i| plan.c_of(i))
                .filter(|&k| {
                    let n = ROOF.value(m, k);
                    let y = Integer::from(1) << (m / 2);
                    let y2 = Integer::from(&y * &y);
                    let pair = if m % 2 == 0 {
                        let c = crate::primes::isqrt(k - 2);
                        (c * c + 2 == k).then(|| (y2.clone() + c * y.clone() - 1u32, y2.clone() - c * y.clone() - 1u32))
                    } else {
                        let d = crate::primes::isqrt((k + 2) / 2);
                        (2 * d * d - 2 == k).then(|| (2u32 * y2.clone() + 2 * d * y.clone() + 1u32, 2u32 * y2.clone() - 2 * d * y.clone() + 1u32))
                    };
                    pair.is_some_and(|(f1, f2)| f2 > 1u32 && Integer::from(&f1 * &f2) == n)
                })
                .collect();
            assert_eq!(gone, want, "m = {m}");
            assert_eq!(removed, want.len() as u64);
            assert!(!want.is_empty(), "m = {m}: the window should hold such k");
            for &k in &gone {
                assert_eq!(ROOF.value(m, k).is_probably_prime(20), IsPrime::No, "m = {m} k = {k}");
            }
            eprintln!("roof m = {m}: {removed} of {} k removed for algebraic factors", plan.candidates);
        }
        for kind in [&GM_NORM, &EM_NORM] {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, None, 5, 3000)).unwrap();
            assert_eq!(SparseSieve::new(&plan).remove_algebraic(kind), 0);
        }
    }

    /// Plans by digits: the roof's level and band, a window inside it whose ends have the digits, windows that never
    /// overlap; gm-norm's first p, a window of odd p upward, and its next windows above it.
    #[test]
    fn plans_by_digits_and_windows() {
        let spec = SparseSpec { kind: &ROOF, m: None, lo: None, hi: None };
        let p = plan_sparse(&target(300, 7), &spec).unwrap();
        assert_eq!(p.digit_range, (300, 300));
        assert_eq!(ROOF.digits(p.level - 1, 3), 299.max(ROOF.digits(p.level - 1, 3)));
        assert!(ROOF.digits(p.level - 1, 3) < 300);
        assert!(p.lo.is_multiple_of(3) && p.band.0 <= p.lo && p.hi <= p.band.1);
        assert_ne!(plan_sparse(&target(300, 8), &spec).unwrap().lo, p.lo);
        let mut seen = vec![(p.lo, p.hi)];
        for w in 1..6 {
            let Some(q) = p.window(w) else { break };
            assert!(q.lo.is_multiple_of(3) && q.band.0 <= q.lo && q.hi <= q.band.1);
            assert!(seen.iter().all(|&(a, b)| q.hi <= a || q.lo >= b), "window {w} overlaps");
            assert_eq!(q.digit_range, (300, 300));
            seen.push((q.lo, q.hi));
        }
        let g = plan_sparse(&target(300, 0), &SparseSpec { kind: &GM_NORM, m: None, lo: None, hi: None }).unwrap();
        assert_eq!(g.digit_range.0, 300);
        assert!(GM_NORM.digits(0, g.lo - 2) < 300);
        assert!(g.lo % 2 == 1 && g.hi > g.lo + 100);
        let w1 = g.window(1).unwrap();
        assert_eq!((w1.lo, w1.hi - w1.lo), (g.hi, g.hi - g.lo));
        assert!(plan_sparse(&target(300, 0), &SparseSpec { kind: &GM_NORM, m: Some(4), lo: None, hi: None }).is_err());
        let e = plan_sparse(&target(300, 0), &SparseSpec { kind: &EM_NORM, m: None, lo: None, hi: None }).unwrap();
        assert_eq!(e.digit_range.0, 300);
        assert!(EM_NORM.digits(0, e.lo - 2) < 300);
        assert!(e.lo % 2 == 1 && e.hi > e.lo + 50);
        let w1 = e.window(1).unwrap();
        assert_eq!((w1.lo, w1.hi - w1.lo), (e.hi, e.hi - e.lo));
        // A range that starts below 5 starts at 5 for em-norm.
        assert_eq!(plan_sparse(&target(0, 0), &ranged(&EM_NORM, None, 1, 50)).unwrap().lo, 5);
        assert!(plan_sparse(&target(0, 0), &ranged(&EM_NORM, None, 1, 5)).is_err());
        assert!(plan_sparse(&target(0, 0), &ranged(&ROOF, None, 3, 30)).is_err(), "a roof range needs --m");
        assert!(plan_sparse(&target(0, 0), &ranged(&ROOF, Some(4), 3, 30)).is_err(), "k must stay below 2^m");
    }

    /// A hunt whose test time was estimated from part of a test says so in its record (`t_test_estimated`, no
    /// samples); one timed by whole tests leaves the field out, and a record without it reads as not estimated.
    #[test]
    fn record_says_when_the_test_time_was_estimated() {
        let results = temp_results("estimated_flag");
        for (budget, tag, want) in [(Some(0.0), "e", true), (None, "w", false)] {
            crate::autodevice::set_budget_for_test(budget);
            let mut cfg = config(ranged(&ROOF, Some(40), 3, 300), tag, &results);
            cfg.max_tests = Some(2);
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            crate::autodevice::set_budget_for_test(None);
            let v = serde_json::to_value(&rec).unwrap();
            assert_eq!(v.get("t_test_estimated").and_then(|b| b.as_bool()).unwrap_or(false), want, "{tag}");
            assert_eq!(v.get("t_test_estimated").is_some(), want, "{tag}: the field is left out when false");
            assert_eq!(rec.t_test_samples.is_empty(), want, "{tag}: {:?}", rec.t_test_samples);
            let text = std::fs::read_to_string(results.join(format!("{tag}.json"))).unwrap();
            assert_eq!(text.contains("\"t_test_estimated\": true"), want, "{tag}: the saved record");
        }
        std::fs::remove_dir_all(&results).ok();
    }

    /// A hunt stopped by its test cap resumes to the same record as one run straight through, goes on into its next
    /// window when asked, and refuses a resume with other settings or of another kind.
    #[test]
    fn resume_and_next_window() {
        let results = temp_results("resume");
        let (lo, hi, m) = (3u64, 1500u64, 40u32);
        let in_first = gmp_finds(&ROOF, m, lo, hi).len() as u64;
        let mut cfg = config(ranged(&ROOF, Some(m), lo, hi), "r", &results);
        cfg.next_window = Some(true);
        cfg.twins = Some(in_first + 3);
        cfg.batch = Some(7);
        cfg.max_tests = Some(20);
        let first = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!((first.status.as_str(), first.next_index), ("test cap", 20));
        cfg.max_tests = None;
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.status, "target of finds reached");
        assert_eq!(rec.twins.len() as u64, in_first + 3);
        assert_eq!(rec.windows.len(), 1);
        let mut straight = config(ranged(&ROOF, Some(m), lo, hi), "s", &results);
        straight.next_window = Some(true);
        straight.twins = Some(in_first + 3);
        straight.threads = 2;
        let s = hunt(&straight, &AtomicBool::new(false)).unwrap();
        let key = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.index)).collect::<Vec<_>>();
        assert_eq!(key(&s), key(&rec));
        assert_eq!((s.next_index, s.tests_plus, s.fermat_prp), (rec.next_index, rec.tests_plus, rec.fermat_prp));
        let other = config(ranged(&ROOF, Some(41), lo, hi), "r", &results);
        assert!(hunt(&other, &AtomicBool::new(false)).unwrap_err().contains("other settings"));
        let other = config(ranged(&GM_NORM, None, lo, hi), "r", &results);
        assert!(hunt(&other, &AtomicBool::new(false)).unwrap_err().contains("is a hunt of kind roof"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// Rough timing, not a test of speed: the sieve stage of one window against the reference, survivors compared.
    #[test]
    #[ignore = "timing: cargo test -p kt-core --release -- --ignored --nocapture sieve_timing"]
    fn sieve_timing_sparse() {
        let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
        for (kind, m, lo, hi, depth) in [
            (&GM_NORM, None, 3_300_000u64, 3_340_000u64, 1u64 << 40),
            (&EM_NORM, None, 2_100_000, 2_140_000, 1 << 40),
            (&ROOF, Some(3000), 3_000_000, 3_300_000, 1 << 32),
        ] {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, m, lo, hi)).unwrap();
            let mut r = SparseSieve::new(&plan);
            let tr = r.sieve_to_reference(kind, depth, threads).unwrap().seconds;
            let mut s = SparseSieve::new(&plan);
            let ts = s.sieve_to(kind, depth, threads).unwrap().seconds;
            assert_eq!(s, r);
            eprintln!("timing {} {} candidates to 2^{}: reference {tr:.2} s, new {ts:.2} s, {threads} threads", kind.name(), plan.candidates, depth.ilog2());
        }
    }

    /// The sieve file round-trips, and a damaged one is refused.
    #[test]
    fn sieve_file_round_trip() {
        let results = temp_results("sievefile");
        for (kind, m) in [(&ROOF, Some(40)), (&GM_NORM, None), (&EM_NORM, None)] {
            let plan = plan_sparse(&target(0, 0), &ranged(kind, m, 3, 3000)).unwrap();
            let mut s = SparseSieve::new(&plan);
            s.sieve_to(kind, 1 << 12, 2).unwrap();
            let path = results.join(format!("{}.sieve", kind.name()));
            s.save(&path).unwrap();
            let back = SparseSieve::load(&path).unwrap();
            assert_eq!(back, s);
            assert!(back.fits(&plan));
            let mut bytes = std::fs::read(&path).unwrap();
            let last = bytes.len() - 1;
            bytes[last] ^= 1;
            std::fs::write(&path, &bytes).unwrap();
            assert!(SparseSieve::load(&path).unwrap_err().contains("checksum"));
        }
        std::fs::remove_dir_all(&results).ok();
    }

    use crate::device::gmp_general::{comparable, GmpGeneral};
    use crate::device::FermatDevice;
    use crate::search::HuntConfig;

    /// The lines of a certificate without those of the run (found, seconds, program).
    fn cert_lines(path: &Path) -> Vec<String> {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| !["found", "seconds", "program"].iter().any(|k| l.starts_with(k)))
            .map(String::from)
            .collect()
    }

    /// A hunt of `spec` on the device `dev` (or the processor) under its own tag.
    fn hunt_on(spec: SparseSpec, name: &str, dev: Option<&GmpGeneral>) -> (Result<HuntRecord>, PathBuf) {
        let results = temp_results(name);
        let rec = hunt_in(&config(spec, "h", &results), dev);
        (rec, results)
    }

    /// A hunt (or its resume) of `cfg` on the device `dev`, or on the processor.
    fn hunt_in(cfg: &HuntConfig, dev: Option<&GmpGeneral>) -> Result<HuntRecord> {
        crate::search::hunt_with(cfg, &AtomicBool::new(false), dev.map(|d| d as &dyn FermatDevice))
    }

    /// The same record on the processor and on a device apart from the fields that may differ (the list pinned in
    /// [`comparable`], as the user guide gives it), the same certificates apart from the lines of the run, and what is
    /// known of the fields that differ: no failed check, flagged digit or error of the transform on the processor;
    /// on the device a check per power it made at least, and a failed check or flagged digit only on a power it
    /// handed to the processor. Sessions are compared when both records have as many.
    fn same_hunt(cpu: &HuntRecord, cpu_dir: &Path, dev: &HuntRecord, dev_dir: &Path, what: &str) {
        assert!(!cpu.twins.is_empty(), "{what}: no find to compare");
        let sessions = cpu.sessions.len() == dev.sessions.len();
        assert_eq!(comparable(cpu, sessions), comparable(dev, sessions), "{what}");
        for (a, b) in cpu.twins.iter().zip(&dev.twins) {
            assert_eq!(cert_lines(&cpu_dir.join(&a.cert)), cert_lines(&dev_dir.join(&b.cert)), "{what}");
        }
        assert_eq!((cpu.gerbicz_failures, cpu.fft_fallbacks, cpu.max_fft_error), (0, 0, 0.0), "{what}");
        let made: u64 = dev.sessions.iter().filter_map(|s| s.card_tests).sum();
        let handed: u64 = dev.sessions.iter().filter_map(|s| s.card_to_processor).sum();
        assert!(dev.gerbicz_checks >= made, "{what}: {} checks, {made} powers", dev.gerbicz_checks);
        assert!(dev.gerbicz_failures + dev.fft_fallbacks <= handed, "{what}");
    }
    /// 0.8.0: each sparse kind hunted with its powers on a device (here GMP behind the device's interface, in batches
    /// of 7) finds what the processor finds, with the same certificates and counts; the session says the device and
    /// how many powers it made and handed back. A device that refuses numbers above a size, or fails on some calls,
    /// gives the same record, the numbers it did not decide counted as handed to the processor.
    #[test]
    fn device_hunts_match_the_processor() {
        let cases: [(&'static SparseKind, Option<u32>, u64, u64); 3] =
            [(&ROOF, Some(40), 3, 3000), (&GM_NORM, None, 3, 700), (&EM_NORM, None, 3, 700)];
        for (kind, m, lo, hi) in cases {
            let spec = ranged(kind, m, lo, hi);
            let (cpu, cpu_dir) = hunt_on(spec, &format!("dcpu_{}", kind.name()), None);
            let cpu = cpu.unwrap();
            assert_eq!((cpu.sessions[0].device.as_str(), cpu.sessions[0].card_tests), ("cpu", None));
            // Every power on the device.
            let dev = GmpGeneral::new(7);
            let (got, dir) = hunt_on(spec, &format!("dall_{}", kind.name()), Some(&dev));
            let got = got.unwrap();
            same_hunt(&cpu, &cpu_dir, &got, &dir, kind.name());
            let s = &got.sessions[0];
            assert_eq!((s.device.as_str(), s.simd.as_str(), s.card_to_processor), ("gmp-general", "card", Some(0)), "{}", kind.name());
            assert_eq!(s.card_tests, Some(*dev.asked.lock().unwrap() as u64), "{}", kind.name());
            assert!(s.card_tests.unwrap() >= got.tests_plus, "{}: a power per test at least", kind.name());
            if kind.form() == SparseForm::EmNorm {
                // Every find of this range is decided by base 2, so the next round of bases is shown with a device
                // that answers c = 1 (a cubic residue) for base 2: the same primes, each proved with a later base and
                // its certificate checked again.
                let one = GmpGeneral { one_for_base: Some(2), ..GmpGeneral::new(7) };
                let (later, ldir) = hunt_on(spec, "dlater_em-norm", Some(&one));
                let later = later.unwrap();
                let ks = |r: &HuntRecord| r.twins.iter().map(|t| t.k.clone()).collect::<Vec<_>>();
                assert_eq!(ks(&later), ks(&cpu));
                for t in &later.twins {
                    let c = SparseCertificate::from_text(&std::fs::read_to_string(ldir.join(&t.cert)).unwrap()).unwrap();
                    assert!(c.a > 2 && verify_sparse_certificate(&c), "p = {}: base {}", t.k, c.a);
                }
                assert!(later.sessions[0].card_tests.unwrap() > got.sessions[0].card_tests.unwrap());
                std::fs::remove_dir_all(&ldir).ok();
            }
            std::fs::remove_dir_all(&dir).ok();
            // Refused above a size, and calls 0 and 2 failing: the same record, the rest on the processor.
            let mid_bits = u64::from(kind.value(m.unwrap_or(0), plan_sparse(&target(0, 0), &spec).unwrap().c_of(cpu.candidates / 2)).significant_bits());
            let dev = GmpGeneral { max_bits: Some(mid_bits), fail_calls: [0, 2].into_iter().collect(), ..GmpGeneral::new(7) };
            let (got, dir) = hunt_on(spec, &format!("dpart_{}", kind.name()), Some(&dev));
            let got = got.unwrap();
            same_hunt(&cpu, &cpu_dir, &got, &dir, kind.name());
            let s = &got.sessions[0];
            assert!(s.card_tests.unwrap() > 0 && s.card_to_processor.unwrap() > 0, "{}: {:?} {:?}", kind.name(), s.card_tests, s.card_to_processor);
            assert!(got.gerbicz_failures == 0);
            std::fs::remove_dir_all(&dir).ok();
            std::fs::remove_dir_all(&cpu_dir).ok();
        }
    }

    /// 0.8.0: the processor's rate `--device auto` compares is measured on the window's largest numbers (the size
    /// of the card's trial), and the run on the threads gives a rate.
    #[test]
    fn rate_on_threads_measures() {
        let spec = ranged(&GM_NORM, None, 3, 700);
        let plan = plan_sparse(&target(0, 0), &spec).unwrap();
        let r = rate_on_threads(&plan, 2);
        assert!(r > 0.0 && r.is_finite(), "{r}");
        let top: Vec<u64> = (3..700).rev().filter(|&p| GM_NORM.check(0, p).is_ok()).take(3).collect();
        assert_eq!(compared_candidates(&plan), top);
        assert!(time_compared(&plan).iter().all(|t| *t > 0.0));
    }

    /// Record sizes: the start-up timing of a hunt (`time_tests`), of `--device auto` and `kt estimate`
    /// (`time_compared`, then the processor's rate on the threads by [`crate::autodevice::measure_cpu`]) returns in
    /// seconds at about 300,000 digits, where one whole test takes about an hour; the time is then an estimate, said
    /// so. A watchdog stops the test process if the timing runs on.
    #[test]
    fn startup_timing_is_bounded_at_record_size() {
        use crate::autodevice::{measure_cpu, watchdog, Work};
        let _dog = watchdog(120.0, "the sparse family's start-up timing at 300,000 digits");
        // The roof at m = 500,000 (about 301,000 digits), gm-norm and em-norm at about the same size.
        for spec in [ranged(&ROOF, Some(500_000), 1, 400), ranged(&GM_NORM, None, 1_000_000, 1_000_400), ranged(&EM_NORM, None, 630_000, 630_400)] {
            let plan = plan_sparse(&target(0, 0), &spec).unwrap();
            let t0 = Instant::now();
            let t = crate::search::median(&time_tests(&plan));
            let tc = crate::search::median(&time_compared(&plan));
            let cpu = measure_cpu(tc, 1.0, 4, Work { tests: Some(1 << 20), seconds: None }, &mut || rate_on_threads(&plan, 4));
            let secs = t0.elapsed().as_secs_f64();
            let name = spec.kind.name();
            assert!(secs < 20.0, "{name}: the start-up timing took {secs:.1} s");
            assert!(t > 60.0 && tc > 60.0, "{name}: a whole test at {} digits takes minutes, not {t} s / {tc} s", plan.digit_range.0);
            assert!(cpu.source().contains("estimated"), "{name}: {cpu:?}");
        }
    }

    /// Record sizes: the processor's rate on all the hunt's threads (`rate_on_threads`, what `--device auto` compares)
    /// returns in seconds at about 300,000 digits, measured from parts of tests run on every thread at once. A
    /// watchdog stops the test process if it runs on.
    #[test]
    fn rate_on_threads_is_bounded_at_record_size() {
        let _dog = crate::autodevice::watchdog(120.0, "the sparse family's rate on the threads at 300,000 digits");
        for spec in [ranged(&ROOF, Some(500_000), 1, 400), ranged(&GM_NORM, None, 1_000_000, 1_000_400), ranged(&EM_NORM, None, 630_000, 630_400)] {
            let plan = plan_sparse(&target(0, 0), &spec).unwrap();
            let t0 = Instant::now();
            let r = rate_on_threads(&plan, 4);
            let secs = t0.elapsed().as_secs_f64();
            let name = spec.kind.name();
            assert!(secs < 20.0, "{name}: the rate on the threads took {secs:.1} s");
            assert!(r > 0.0 && r < 4.0 / 60.0, "{name}: 4 threads make far less than a test a minute at this size: {r}");
        }
    }

    /// Where both are cheap (about 3,600 digits), the rate on 4 threads from parts of tests is within a factor of 2
    /// either way of the rate from whole tests on 4 threads (the best of two of each, as another program may share
    /// the processor).
    #[test]
    fn rate_from_parts_matches_whole_tests_on_threads() {
        for spec in [ranged(&ROOF, Some(6_000), 1, 400), ranged(&GM_NORM, None, 12_000, 12_400), ranged(&EM_NORM, None, 7_600, 8_000)] {
            let plan = plan_sparse(&target(0, 0), &spec).unwrap();
            let best = |f: &dyn Fn() -> f64| f().max(f());
            let whole = best(&|| rate_on_threads_whole(&plan, 4));
            let parts = best(&|| rate_on_threads_parts(&plan, 4));
            let r = parts / whole;
            assert!((0.5..=2.0).contains(&r), "{}: {parts:.3} tests/s from parts against {whole:.3} from whole tests", spec.kind.name());
        }
    }

    /// The estimate from part of a test against a whole test where both are cheap (about 3,600 to 3,700 digits, a
    /// whole test under a second): the least of three estimates within a factor of 2 either way of the least of two
    /// whole tests (the least of each, as another program may share the processor).
    #[test]
    fn estimate_matches_a_whole_test() {
        for spec in [ranged(&ROOF, Some(6_000), 1, 400), ranged(&GM_NORM, None, 12_000, 12_400), ranged(&EM_NORM, None, 7_600, 8_000)] {
            let plan = plan_sparse(&target(0, 0), &spec).unwrap();
            let c = timed_candidates(&plan)[0];
            let whole = (0..2)
                .map(|_| {
                    let t = Instant::now();
                    test_member(plan.kind, plan.level, c).unwrap();
                    t.elapsed().as_secs_f64()
                })
                .fold(f64::INFINITY, f64::min);
            let est = (0..3).map(|_| estimate_test(&plan, c)).min_by(|a, b| a.seconds.total_cmp(&b.seconds)).unwrap();
            let r = est.seconds / whole;
            assert!((0.5..=2.0).contains(&r), "{}: estimate {:.4} s ({}) against a whole test of {whole:.4} s", spec.kind.name(), est.seconds, est.words());
        }
    }

    /// 0.8.0, `--device auto`: the choice handed in by `kt hunt` (the card, by injected rates that favour it; then
    /// the processor, by rates that favour it) goes into the session and into the record of the tag it made; a resume
    /// with another choice adds it to its own session and leaves the record's. The finds are the processor's whatever
    /// was chosen.
    #[test]
    fn auto_choice_is_recorded() {
        let spec = ranged(&GM_NORM, None, 3, 700);
        let (cpu, cpu_dir) = hunt_on(spec, "acpu", None);
        let cpu = cpu.unwrap();
        assert_eq!((cpu.device_choice.as_ref(), cpu.sessions[0].device_choice.as_ref()), (None, None));
        // Card chosen: the device runs the hunt.
        let card = crate::autodevice::test_choice(500.0, 20.0);
        assert!(card.card());
        let results = temp_results("acard");
        let mut cfg = config(spec, "h", &results);
        cfg.max_tests = Some(cpu.first_tests() / 2);
        cfg.device_choice = Some(card.clone());
        let dev = GmpGeneral::new(7);
        let first = hunt_in(&cfg, Some(&dev)).unwrap();
        assert_eq!((first.device_choice.as_ref(), first.sessions[0].device_choice.as_ref()), (Some(&card), Some(&card)));
        // The rest on the processor, by a choice that favours it: its session says so, the record keeps the first.
        let proc = crate::autodevice::test_choice(1.0, 700.0);
        assert!(!proc.card());
        cfg.max_tests = None;
        cfg.device_choice = Some(proc.clone());
        let done = hunt_in(&cfg, None).unwrap();
        assert_eq!(done.device_choice.as_ref(), Some(&card));
        assert_eq!(done.sessions[1].device_choice.as_ref(), Some(&proc));
        assert_eq!(done.sessions[1].device, "cpu");
        let ks = |r: &HuntRecord| r.twins.iter().map(|t| t.k.clone()).collect::<Vec<_>>();
        assert_eq!(ks(&done), ks(&cpu));
        assert_eq!((done.tests_plus, done.rejected.len()), (cpu.tests_plus, cpu.rejected.len()));
        // Read back from the file.
        assert_eq!(read_record(&results.join("h.json")).unwrap(), done);
        std::fs::remove_dir_all(&results).ok();
        std::fs::remove_dir_all(&cpu_dir).ok();
    }

    /// 0.8.0: a device that answers "prime" for a composite number stops the hunt with an error that says the card
    /// and GMP disagree; the number is not recorded as a find, and every find recorded before it is a prime. (A device
    /// that answers "composite" for a prime cannot be caught by the hunt: the Gerbicz-Li check on the device is what
    /// guards that answer, as on the processor.)
    #[test]
    fn a_wrong_prime_of_the_device_is_an_error() {
        for (kind, m, lo, hi) in [(&ROOF, Some(40), 3, 3000), (&GM_NORM, None, 3, 700)] {
            let dev = GmpGeneral { wrong_prime: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(7) };
            let (got, dir) = hunt_on(ranged(kind, m, lo, hi), &format!("dwrong_{}", kind.name()), Some(&dev));
            let e = got.expect_err("a wrong prime is an error");
            assert!(e.contains("does not confirm") && e.contains("disagree"), "{e}");
            let rec = read_record(&dir.join("h.json")).unwrap();
            assert!(rec.status.starts_with("error"), "{}", rec.status);
            for t in &rec.twins {
                let c: u64 = t.k.parse().unwrap();
                assert_ne!(kind.value(m.unwrap_or(0), c).is_probably_prime(30), IsPrime::No, "{}: {c}", kind.name());
            }
            assert!(rec.rejected.is_empty(), "{:?}", rec.rejected);
            std::fs::remove_dir_all(&dir).ok();
        }
    }

    /// A report of the device, as `kt hunt --device gpu` gives the hunt.
    fn report() -> crate::device::DeviceReport {
        crate::device::DeviceReport { name: "gmp-general".into(), batch: 7, arith: String::new(), trial: Vec::new(), tests_per_second: 0.0 }
    }

    /// 0.8.0 review: the notes of the card's failed calls: each said once with its text, and one line more when the
    /// session's count reaches three.
    #[test]
    fn card_error_notes_say_each_error_once() {
        let mut n = 0;
        let a = card_error_notes("c", &["e1".into(), "e2".into()], &mut n);
        assert_eq!(a.iter().map(|x| x.0).collect::<Vec<_>>(), ["card_error", "card_error"]);
        assert!(a[0].1.contains("(e1)") && a[1].1.contains("(e2)") && a[0].1.contains("tested on the processor"), "{a:?}");
        let b = card_error_notes("c", &["e3".into()], &mut n);
        assert_eq!(b.iter().map(|x| x.0).collect::<Vec<_>>(), ["card_error", "card_off"]);
        assert!(b[1].1.contains("the rest of this session runs on the processor"), "{b:?}");
        assert_eq!(n, 3);
        assert!(card_error_notes("c", &[], &mut n).is_empty());
    }

    /// 0.8.0 review: a card whose calls fail (an error, or a short answer) is called no more after three failures in
    /// a session; the record is the processor's, every power of the session handed to the processor.
    #[test]
    fn three_card_errors_leave_the_card_for_the_session() {
        let spec = ranged(&GM_NORM, None, 3, 700);
        let (cpu, cpu_dir) = hunt_on(spec, "eccpu", None);
        let cpu = cpu.unwrap();
        let all = GmpGeneral::new(7);
        let (got, dir) = hunt_on(spec, "ecall", Some(&all));
        let powers = got.unwrap().sessions[0].card_tests.unwrap();
        std::fs::remove_dir_all(&dir).ok();
        // A short answer alone: its numbers on the processor, the rest on the card.
        let short = GmpGeneral { short_calls: [1].into_iter().collect(), ..GmpGeneral::new(7) };
        let (got, dir) = hunt_on(spec, "ecshort", Some(&short));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, "a short answer");
        let s = &got.sessions[0];
        assert_eq!((s.card_tests.unwrap() + s.card_to_processor.unwrap(), s.card_to_processor.unwrap() > 0), (powers, true));
        std::fs::remove_dir_all(&dir).ok();
        // Calls 0 and 2 fail and call 1 answers short: three failures, then no call more.
        let dev = GmpGeneral { fail_calls: [0, 2, 3, 4].into_iter().collect(), short_calls: [1].into_iter().collect(), ..GmpGeneral::new(7) };
        let (got, dir) = hunt_on(spec, "ecdev", Some(&dev));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, "three errors");
        assert_eq!(*dev.calls.lock().unwrap(), 3);
        assert_eq!((got.sessions[0].card_tests, got.sessions[0].card_to_processor), (Some(0), Some(powers)));
        std::fs::remove_dir_all(&dir).ok();
        std::fs::remove_dir_all(&cpu_dir).ok();
    }

    /// 0.8.0 review: the card's counts are those of the candidates applied. A target of finds reached inside a batch
    /// of 32 gives the counts and the position of a hunt in batches of 1, and its resume to the next find counts each
    /// power once.
    #[test]
    fn counts_of_a_batch_cut_by_the_target() {
        let spec = ranged(&GM_NORM, None, 3, 1300);
        let run = |name: &str, batch: usize| {
            let results = temp_results(name);
            let mut cfg = config(spec, "h", &results);
            cfg.batch = Some(batch);
            cfg.twins = Some(1);
            let dev = GmpGeneral::new(batch);
            let one = hunt_in(&cfg, Some(&dev)).unwrap();
            cfg.twins = Some(2);
            let two = hunt_in(&cfg, Some(&dev)).unwrap();
            std::fs::remove_dir_all(&results).ok();
            (one, two)
        };
        let key = |r: &HuntRecord| {
            (r.next_index, r.tests_plus, r.twins.len(), r.sessions.iter().map(|s| (s.card_tests, s.card_to_processor)).collect::<Vec<_>>())
        };
        let (one32, two32) = run("cut32", 32);
        let (one1, two1) = run("cut1", 1);
        assert!(one32.next_index % 32 != 0 && one32.twins.len() == 1, "the target is reached inside a batch: {}", one32.next_index);
        assert_eq!(key(&one32), key(&one1));
        assert_eq!(key(&two32), key(&two1));
    }

    /// 0.8.0 review: an answer with a failed check or a flagged digit is counted as handed to the processor (the
    /// card's lane tested again with GMP) and the record is the processor's; three failed checks in a row stop the
    /// hunt by the rule of the K*2^m hunts, every find recorded before it a prime.
    #[test]
    fn failed_checks_on_the_card() {
        let spec = ranged(&GM_NORM, None, 3, 700);
        let (cpu, cpu_dir) = hunt_on(spec, "fccpu", None);
        let cpu = cpu.unwrap();
        let all = GmpGeneral::new(7);
        let (got, dir) = hunt_on(spec, "fcall", Some(&all));
        let powers = got.unwrap().sessions[0].card_tests.unwrap();
        std::fs::remove_dir_all(&dir).ok();
        // The first find's number with a failed check.
        let first = GM_NORM.value(0, cpu.twins[0].k.parse().unwrap()).to_string();
        let one = GmpGeneral { failed_check: [first].into_iter().collect(), ..GmpGeneral::new(7) };
        let (got, dir) = hunt_on(spec, "fcone", Some(&one));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, "one failed check");
        let s = &got.sessions[0];
        assert_eq!((s.card_tests, s.card_to_processor, got.gerbicz_failures), (Some(powers - 1), Some(1), 1));
        std::fs::remove_dir_all(&dir).ok();
        // Every number flagged.
        let flag = GmpGeneral { flagged: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(7) };
        let (got, dir) = hunt_on(spec, "fcflag", Some(&flag));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, "flagged");
        let s = &got.sessions[0];
        assert_eq!((s.card_tests, s.card_to_processor, got.fft_fallbacks), (Some(0), Some(powers), powers));
        std::fs::remove_dir_all(&dir).ok();
        // Every check failing: the hunt stops after three numbers in a row.
        let bad = GmpGeneral { failed_check: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(7) };
        let (got, dir) = hunt_on(spec, "fcbad", Some(&bad));
        let e = got.expect_err("three failed checks in a row stop the hunt");
        assert!(e.contains("3 numbers in a row") && e.contains("not reliable"), "{e}");
        let rec = read_record(&dir.join("h.json")).unwrap();
        assert!(rec.status.starts_with("error") && rec.next_index >= 3 && rec.next_index < cpu.next_index, "{} {}", rec.status, rec.next_index);
        for t in &rec.twins {
            assert_ne!(GM_NORM.value(0, t.k.parse().unwrap()).is_probably_prime(30), IsPrime::No);
        }
        std::fs::remove_dir_all(&dir).ok();
        std::fs::remove_dir_all(&cpu_dir).ok();
    }

    /// 0.8.0 review: a device's "prime" for an em-norm number that is composite (a cube root of one modulo
    /// N = 3^41 + 3^21 + 1 = 2337001 · 15606752580607, made from those of its two factors) stops the hunt with the
    /// error that the card and GMP disagree; resumed on the processor the hunt ends as the processor's own.
    #[test]
    fn a_wrong_em_norm_prime_of_the_device_is_an_error() {
        use rug::ops::RemRounding;
        let n = EM_NORM.value(0, 41);
        let (q1, q2) = (Integer::from(2_337_001u32), Integer::from(15_606_752_580_607u64));
        assert_eq!(Integer::from(&q1 * &q2), n);
        let root = |q: &Integer| {
            (2u32..).map(|g| Integer::from(g).pow_mod(&(Integer::from(q - 1u32) / 3u32), q).unwrap()).find(|r| *r != 1u32).unwrap()
        };
        let (r1, r2) = (root(&q1), root(&q2));
        let t = (Integer::from(&r2 - &r1) * q1.clone().invert(&q2).unwrap()).rem_euc(&q2);
        let c = (r1 + Integer::from(&q1 * &t)).rem_euc(&n);
        assert!((Integer::from(c.square_ref()) + &c + 1u32).is_divisible(&n));
        let spec = ranged(&EM_NORM, None, 3, 200);
        let (cpu, cpu_dir) = hunt_on(spec, "wemcpu", None);
        let cpu = cpu.unwrap();
        let dev = GmpGeneral { roots: [(n.to_string(), c)].into_iter().collect(), ..GmpGeneral::new(7) };
        let results = temp_results("wemdev");
        let cfg = config(spec, "h", &results);
        let e = hunt_in(&cfg, Some(&dev)).expect_err("a wrong prime is an error");
        assert!(e.contains("does not confirm") && e.contains("disagree") && e.contains("p = 41"), "{e}");
        let rec = read_record(&results.join("h.json")).unwrap();
        assert!(!rec.twins.iter().any(|t| t.k == "41") && rec.rejected.is_empty());
        // Resumed on the processor: the processor's record.
        let rec = hunt_in(&cfg, None).unwrap();
        same_hunt(&cpu, &cpu_dir, &rec, &results, "em-norm resumed after a disagreement");
        std::fs::remove_dir_all(&results).ok();
        // The same for gm-norm, its wrong "prime" through the half power.
        let spec = ranged(&GM_NORM, None, 3, 700);
        let (cpu, gcpu_dir) = hunt_on(spec, "wgmcpu", None);
        let cpu = cpu.unwrap();
        let wrong = GmpGeneral { wrong_prime: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(7) };
        let results = temp_results("wgmdev");
        let cfg = config(spec, "h", &results);
        assert!(hunt_in(&cfg, Some(&wrong)).unwrap_err().contains("disagree"));
        let rec = hunt_in(&cfg, None).unwrap();
        same_hunt(&cpu, &gcpu_dir, &rec, &results, "gm-norm resumed after a disagreement");
        for d in [results, gcpu_dir, cpu_dir] {
            std::fs::remove_dir_all(&d).ok();
        }
    }

    /// 0.8.0 review: a certificate that cannot be written (a folder in its place) for a card's prime that GMP
    /// confirms is handled as on the processor: the find is not recorded as proven, the hunt goes on, and nothing
    /// says the card and GMP disagree.
    #[test]
    fn a_certificate_failure_of_a_card_prime_is_not_a_disagreement() {
        let spec = ranged(&GM_NORM, None, 3, 700);
        let (cpu, cpu_dir) = hunt_on(spec, "iocpu", None);
        let c: u64 = cpu.unwrap().twins[0].k.parse().unwrap();
        std::fs::remove_dir_all(&cpu_dir).ok();
        let blocked = |name: &str| {
            let results = temp_results(name);
            std::fs::create_dir_all(results.join("certs").join(cert_name("h", &GM_NORM, 0, c))).unwrap();
            results
        };
        let (a_dir, b_dir) = (blocked("ioblockcpu"), blocked("ioblockdev"));
        let mut a = hunt_in(&config(spec, "h", &a_dir), None).unwrap();
        let dev = GmpGeneral::new(7);
        let mut b = hunt_in(&config(spec, "h", &b_dir), Some(&dev)).unwrap();
        assert_eq!(b.rejected.len(), 1);
        assert!(b.rejected[0].k == c.to_string() && !b.rejected[0].reason.contains("disagree"), "{:?}", b.rejected);
        // The reasons name each hunt's own folder.
        for r in a.rejected.iter_mut().chain(b.rejected.iter_mut()) {
            r.reason.clear();
        }
        assert_eq!(comparable(&a, true), comparable(&b, true));
        std::fs::remove_dir_all(&a_dir).ok();
        std::fs::remove_dir_all(&b_dir).ok();
    }

    /// 0.8.0 review: a card hunt stopped inside (its test cap) and resumed on the card or on the processor, and a
    /// processor's hunt resumed on the card, give the record of the processor's hunt run straight through apart from
    /// the pinned fields; the record keeps the device the hunt was made on (as for the base kinds).
    #[test]
    fn stopped_card_hunts_resume_on_either_device() {
        let cases: [(&'static SparseKind, Option<u32>, u64, u64); 3] =
            [(&ROOF, Some(40), 3, 3000), (&GM_NORM, None, 3, 700), (&EM_NORM, None, 3, 700)];
        for (kind, m, lo, hi) in cases {
            let spec = ranged(kind, m, lo, hi);
            let (cpu, cpu_dir) = hunt_on(spec, &format!("rcpu_{}", kind.name()), None);
            let cpu = cpu.unwrap();
            for (first_card, second_card) in [(true, true), (true, false), (false, true)] {
                let what = format!("{} {first_card} {second_card}", kind.name());
                let results = temp_results(&format!("r{first_card}{second_card}_{}", kind.name()));
                let mut cfg = config(spec, "h", &results);
                cfg.batch = Some(7);
                cfg.max_tests = Some(cpu.tests_plus / 2);
                let dev = GmpGeneral::new(7);
                cfg.device_report = first_card.then(report);
                let first = hunt_in(&cfg, first_card.then_some(&dev)).unwrap();
                assert_eq!(first.status, "test cap", "{what}");
                cfg.max_tests = None;
                cfg.device_report = second_card.then(report);
                let rec = hunt_in(&cfg, second_card.then_some(&dev)).unwrap();
                same_hunt(&cpu, &cpu_dir, &rec, &results, &what);
                assert_eq!(rec.device.as_ref().map(|d| d.name.as_str()), first_card.then_some("gmp-general"), "{what}");
                let devices: Vec<&str> = rec.sessions.iter().map(|s| s.device.as_str()).collect();
                let name = |card: bool| if card { "gmp-general" } else { "cpu" };
                assert_eq!(devices, [name(first_card), name(second_card)], "{what}");
                std::fs::remove_dir_all(&results).ok();
            }
            std::fs::remove_dir_all(&cpu_dir).ok();
        }
    }
}
