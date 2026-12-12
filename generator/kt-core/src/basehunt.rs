//! The hunt of the base family ([`crate::kind::base`]: `gfermat`, `cyclo-plus`, `cyclo-minus`, `cyclo`): a window
//! of b at a fixed level n, sieved by the primes the factor laws admit, tested on the processor, every find
//! proved with a `kt-base-cert-1` certificate, and the same resumable record (`<results>/<tag>.json`, format
//! `kt-hunt-2`) as the hunts of K·2^m ± 1. It runs inside [`crate::search::hunt_with`] (the tag's lock, the control
//! file, the progress output) when [`crate::search::HuntConfig::base`] is set.
//!
//! **Size rule.** With `--digits D` alone: n is the smallest level at which some b below 2^31 gives D digits
//! ([`crate::kind::base::level_for`]: the b as large as the cap allows), and the *band* is the b of the kind (even for
//! `gfermat`) whose largest member has exactly D digits ([`crate::kind::base::band`]). With `--n` too, that level.
//! The window: about 20 expected finds (20 / finds per b, by the heuristic of [`BaseKind::constant`]), at most the
//! whole band and 10^9; the seed picks where in the band it starts, as in record hunts of K. With `--b-lo` and
//! `--b-hi` (and `--n`) the window is that range of b and the band is every b of the kind below 2^31.
//!
//! **Sieve.** One bit per b of the window. For each prime 3 <= p < B and each member, the b with p | member are the
//! member's roots mod p ([`crate::kind::base::BaseMember::roots`]; none unless p meets the factor law), and each root
//! clears every p-th b. A b whose smallest member is below B is never cleared (the guard: no sieving prime may equal
//! a member). For `gfermat` and `cyclo-plus` only the primes of the law's progression are generated
//! ([`crate::primes::Progression`]); the roots come by Montgomery arithmetic without a list
//! ([`crate::kind::base::BaseMember::for_each_root`]); and where the window above the guard is small against the
//! roots, each of its b is tested against p directly instead ([`direct_is_cheaper`]). Bounds up to 2^62 are taken
//! for every kind, in bounded memory (see [`crate::primes`]); deeper ones are refused (the trial factors' arithmetic
//! needs primes below 2^63). **Depth rule** (0.8.0): `--depth auto` is the cost rule of [`crate::costdepth`]: stages
//! doubling from 2^16, each run only while its predicted cost per removed b (time measured, removals from
//! [`BaseKind::tests_per_find`], since a window of a few hundred b gives counts too small to measure) is below the
//! value of a test; on a card that value is its seconds per test times the threads. The fixed rule of 0.7.0
//! ([`auto_depth`], B = 2^20·(D/100)²) stays for the records written under it and for `kt estimate` without a rate.
//! `--depth B` sieves to B. Every window is sieved to the depth of the first.
//!
//! **Tests.** The survivors in a seeded order (the record hunts' shuffle), in batches on the hunt's threads: the
//! first member gets a Fermat test to base 3, with GMP or with the checked chain of [`crate::vsq::base`] (the +1
//! members b^(2^n) + 1 and N₊ where it takes n and b; [`choose_path`] from `--reduce`: generic GMP, vfft the chain,
//! auto the faster on the window's first b; the chain's failed checks are tested again with GMP and counted in
//! `fft_fallbacks` and `gerbicz_failures`, its checks in `gerbicz_checks`, its round-off in `max_fft_error`); the
//! verdicts are the same on either path, so the record's finds and counts of tests are too; a probable prime is proved ([`crate::kind::base_proof`]); a
//! later member is tested and proved only while those before it are prime. A first member that passes the Fermat test
//! and fails its proof is counted as a pseudoprime. Results are applied in test order, so the record does not depend
//! on the threads or the batch. Counts: `tests_plus` the tests of +1 members (b^(2^n) + 1, N₊), `tests_minus` those
//! of N₋ (with `minus_primes`), `next_index` the first-member tests; `fermat_prp` and `fermat_pseudoprimes` as in the
//! checked order of K·2^m.
//!
//! **Finds.** The certificate `certs/<tag>_<b>_<n>.cert` is written, read back and re-checked before the find is
//! recorded (`twins`, with `k` holding b and `m` holding n).
//!
//! **Windows and resume** as for record hunts of K (see [`crate::search`]): the next window is the next run of as many
//! b above the first window, then below it, inside the band; on by default when the program chose the window, off
//! when `--b-lo/--b-hi` gave it. A resume must give the same settings (kind, n, digits, range, seed, depth rule).

use crate::family::Result;
use crate::kind::base::{band, level_for, ln_member, BaseKind, BaseMember, B_LIMIT};
use crate::kind::base_proof::{prove_find_with, prove_member, prp, MemberProof, Verdict};
use crate::proof::{ArithStats, Reduce};
use crate::vsq;
use crate::vsq::base::{fast_takes, fermat_checked};
use crate::search::{
    auto_batch, emit_in, median, permute, progress_fields, read_record, remove_if_there, say_in, settings_diff,
    sieve_fields, window_seed, window_sieve_file, write_atomic, write_record, DepthRule, HuntConfig, HuntRecord, Rejected,
    Session, Settings, SplitMix64, StageRec, Target, Twin, WindowRec, RANGE_CAP, SEED_OFFSET, TWINS_IN_RANGE,
};
use crate::sieve::{clear_progression, count_ones, for_each_prime, full_bits, set_indices, StageStats};
use rayon::prelude::*;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;
use crate::autodevice::TestTimes;
use rug::Integer;

/// What a hunt of the base family is asked for, besides the digits and the seed of its target.
#[derive(Clone, Copy, Debug)]
pub struct BaseSpec {
    pub kind: &'static BaseKind,
    /// The level n (default: the size rule's).
    pub n: Option<u32>,
    /// The window of b, [b_lo, b_hi), given both or neither (default: the size rule's).
    pub b_lo: Option<u64>,
    pub b_hi: Option<u64>,
}

/// A sized hunt of the base family: the kind, the level, the window of b and the band the windows go through.
#[derive(Clone, Debug)]
pub struct BasePlan {
    pub kind: &'static BaseKind,
    pub n: u32,
    /// The digits asked for, or with a range given those of its first b.
    pub digits: u64,
    pub seed: u64,
    /// The window [lo, hi) and its b (every `kind.step()`-th from lo).
    pub lo: u64,
    pub hi: u64,
    pub candidates: u64,
    /// The b the windows go through, [band.0, band.1).
    pub band: (u64, u64),
    /// The window was given (`--b-lo/--b-hi`).
    pub explicit: bool,
    /// Digits of the largest member at the first and the last b.
    pub digit_range: (u64, u64),
    /// ln N at the middle of the first window.
    pub ln_n: f64,
}

/// Size the hunt; see the module notes.
pub fn plan_base(t: &Target, spec: &BaseSpec) -> Result<BasePlan> {
    let kind = spec.kind;
    let s = kind.step();
    let (n, lo, hi, band_range, explicit, digits) = match (spec.b_lo, spec.b_hi) {
        (Some(lo), Some(hi)) => {
            let n = spec.n.ok_or("--b-lo and --b-hi need --n")?;
            kind.check_n(n)?;
            // The first b of the kind at or above b_lo (even for gfermat).
            let lo = lo.max(kind.first_b());
            let lo = lo + (s - (lo - kind.first_b()) % s) % s;
            if hi > B_LIMIT || lo >= hi {
                return Err(format!("the range of b must hold a b of kind {} and end at most at 2^31", kind.name()));
            }
            let band_hi = kind.first_b() + (B_LIMIT - kind.first_b()).div_ceil(s) * s;
            (n, lo, hi, (kind.first_b(), band_hi.min(B_LIMIT)), true, kind.digits(lo, n))
        }
        (None, None) => {
            if t.digits == 0 {
                return Err(format!("kind {}: give --digits, or --n with --b-lo and --b-hi", kind.name()));
            }
            let n = match spec.n {
                Some(n) => n,
                None => level_for(kind, t.digits)?,
            };
            let (blo, bhi) = band(kind, n, t.digits)?;
            let total = (bhi - blo).div_ceil(s);
            let mid = blo + (total / 2) * s;
            let want = (TWINS_IN_RANGE / kind.finds_per_b(n, ln_member(mid, n))).ceil();
            let count = if want >= RANGE_CAP as f64 { RANGE_CAP } else { (want as u64).max(1) }.min(total);
            let offset = SplitMix64(t.seed ^ SEED_OFFSET).below(total - count + 1);
            let lo = blo + s * offset;
            (n, lo, lo + s * count, (blo, bhi), false, t.digits)
        }
        _ => return Err("give both --b-lo and --b-hi, or neither".into()),
    };
    let candidates = (hi - lo).div_ceil(s);
    let last = lo + (candidates - 1) * s;
    Ok(BasePlan {
        kind,
        n,
        digits,
        seed: t.seed,
        lo,
        hi,
        candidates,
        band: band_range,
        explicit,
        digit_range: (kind.digits(lo, n), kind.digits(last, n)),
        ln_n: ln_member(lo + (candidates / 2) * s, n),
    })
}

/// The fixed rule of `--depth auto` before 0.8.0 (kept for old records and for `kt estimate` without a rate): 2^20·(D/100)², within [2^20, 2^62] (see the module notes; 2^62 is the deepest bound
/// the sieves take, [`crate::primes::SIEVE_LIMIT`]).
pub fn auto_depth(digits: u64) -> u64 {
    let d = digits as f64 / 100.0;
    ((1u64 << 20) as f64 * d * d).clamp((1u64 << 20) as f64, crate::primes::SIEVE_LIMIT as f64) as u64
}

/// A new tag's first window, sieved by [`sieve_first_window`].
pub struct FirstSieve {
    pub sieve: BaseSieve,
    pub stages: Vec<StageRec>,
    /// The record's `depth_rule`.
    pub rule: String,
    /// The V the cost rule weighed a removal at (thread-seconds); None for a fixed depth.
    pub value: Option<f64>,
}

/// The sieve of a new tag's first window by `rule` (0.8.0), for a hunt and for `kt estimate` alike: algebraic
/// factors removed, then a fixed depth or the cost rule ([`crate::costdepth`]) with V = `first_value` (thread-seconds
/// of a test of the first member: on the processor the single-thread time of the path taken, on a card
/// [`crate::costdepth::card_value`]) plus the later member's test weighted by the chance it is reached, and the
/// share f from `want`. `log` sees each stage.
pub fn sieve_first_window(
    plan: &BasePlan,
    rule: &DepthRule,
    first_value: f64,
    threads: usize,
    want: crate::costdepth::Want,
    log: &mut dyn FnMut(&StageRec, Option<&crate::costdepth::Decision>),
) -> Result<FirstSieve> {
    let kind = plan.kind;
    // The later member of cyclo is tested only after a prime first member.
    let later = if kind.members().len() > 1 {
        (crate::search::EULER_GAMMA.exp() * ((1u64 << 20) as f64).ln() / plan.ln_n.max(1.0)).min(1.0)
    } else {
        0.0
    };
    let tpf = |b: u64| kind.tests_per_find(plan.n, plan.ln_n, b);
    let model = crate::costdepth::CostModel { value: first_value * (1.0 + later), threads, want, tests_per_find: &tpf };
    let mut sieve = BaseSieve::new(plan);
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
            Ok((st, count_ones(&sieve.bits)))
        },
        log,
    )?;
    let (rule, value) = match rule {
        DepthRule::Auto => (model.text(), Some(model.value)),
        DepthRule::Fixed(b) => (format!("fixed: sieve straight to B = {b}"), None),
    };
    Ok(FirstSieve { sieve, stages, rule, value })
}

/// The most first-member tests a new hunt of `plan` can make, for the card's batch trial: the window's b, at most
/// `max_tests`, and with a target of finds at most that many times the expected tests per find after a sieve to
/// 2^16 (more than after the real sieve, so the figure is high, never low).
pub fn tests_ahead(plan: &BasePlan, finds: Option<u64>, max_tests: Option<u64>) -> u64 {
    let mut most = plan.candidates;
    if let Some(t) = max_tests {
        most = most.min(t);
    }
    if let Some(r) = finds {
        let per = plan.kind.tests_per_find(plan.n, plan.ln_n, crate::costdepth::COST_START).ceil();
        if per.is_finite() && per >= 0.0 {
            most = most.min((r as f64 * per).min(u64::MAX as f64) as u64);
        }
    }
    most.max(1)
}

/// The fixed rule in words, as records written before 0.8.0 have it.
pub const AUTO_DEPTH_RULE: &str = "fixed rule of the base family: B = 2^20 x (D/100)^2 within [2^20, 2^62], D the \
digits of the window's first b; every window sieved to the first window's depth";

impl BasePlan {
    /// The i-th b of the window.
    pub fn b_of(&self, i: u64) -> u64 {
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
            n: Some(self.n),
        }
    }

    /// The hunt's first line.
    pub fn describe(&self) -> String {
        let members: Vec<&str> = self.kind.members().iter().map(|m| m.label()).collect();
        format!(
            "kind {}: {} at n = {}; b in [{}, {}) ({} b{}), numbers of {}-{} digits",
            self.kind.name(),
            members.join(", "),
            self.n,
            self.lo,
            self.hi,
            self.candidates,
            if self.kind.step() == 2 { ", even only" } else { "" },
            self.digit_range.0,
            self.digit_range.1
        )
    }

    /// Window `w` of the hunt (0: the plan itself), as for record hunts of K: runs of as many b above the first
    /// window, then below it, inside the band; None when the band is used up.
    pub fn window(&self, w: u64) -> Option<BasePlan> {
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
        p.digit_range = (self.kind.digits(a, self.n), self.kind.digits(p.b_of(p.candidates - 1), self.n));
        Some(p)
    }
}

// ---------------------------------------------------------------------------------------------------------
// The sieve.

/// How an admitted prime finds the b it removes: by its roots mod p, or by testing each b of the window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RootPath {
    /// The cheaper of the two by [`direct_is_cheaper`].
    Auto,
    #[cfg_attr(not(test), allow(dead_code))]
    Roots,
    #[cfg_attr(not(test), allow(dead_code))]
    Direct,
}

/// The cost rule (in multiplications mod p) between the two ways for one admitted prime and member, `live` the b of
/// the window above the guard: testing each b costs about live·(n + 1); the roots of b^(2^n) + 1 and N₊ cost 2^n
/// to list and 2^n to clear, plus about 300 to find an element of the right order; those of N₋ a square root of 5,
/// a power test and about 200 per level for the square roots.
fn direct_is_cheaper(m: BaseMember, n: u32, live: u64, path: RootPath) -> bool {
    match path {
        RootPath::Roots => false,
        RootPath::Direct => true,
        RootPath::Auto => {
            let direct = live.saturating_mul(u64::from(n) + 1);
            let roots = match m {
                BaseMember::CycloMinus => 300 + 200 * u64::from(n),
                _ => 300 + (2u64 << n),
            };
            direct < roots
        }
    }
}

/// The sieve of a window: one bit per b, set while no prime below the depth is known to divide a member.
#[derive(Clone, Debug, PartialEq)]
pub struct BaseSieve {
    kind: &'static str,
    n: u32,
    lo: u64,
    hi: u64,
    step: u64,
    bits: Vec<u64>,
    depth: u64,
}

const SIEVE_MAGIC: &str = "KTBSIEVE1";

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

impl BaseSieve {
    pub fn new(plan: &BasePlan) -> BaseSieve {
        BaseSieve {
            kind: plan.kind.name(),
            n: plan.n,
            lo: plan.lo,
            hi: plan.hi,
            step: plan.kind.step(),
            bits: full_bits(plan.candidates),
            depth: 3,
        }
    }

    fn candidates(&self) -> u64 {
        (self.hi - self.lo).div_ceil(self.step)
    }

    /// Clears the b whose member has an algebraic factor, and returns how many were still set. b^(2^n) + 1 with
    /// b = c^k, k odd >= 3, is divisible by c^(2^n) + 1 (y^k + 1 by y + 1); N₊ = Φ(3·2^n, b) with b = c^k, k prime to
    /// 6 and >= 5, is divisible by Φ(3·2^n, c) (Φ(m, c^k) is the product of Φ(m·d, c) over d | k when k is prime to
    /// m). Both factors lie strictly between 1 and the member (c >= 2), so the member is composite. N₋ = x² − x − 1
    /// has none: y^(2k) − y^k − 1 is irreducible (checked for odd k up to 15), and b = c^2 is only the next level.
    /// Done once per window before the sieve; the stages leave these b alone (they are composite either way).
    pub fn remove_algebraic(&mut self, kind: &BaseKind) -> u64 {
        let mut removed = 0;
        for &m in kind.members() {
            let takes = |k: u32| match m {
                BaseMember::GFermat => k % 2 == 1,
                BaseMember::CycloPlus => k % 2 == 1 && !k.is_multiple_of(3),
                BaseMember::CycloMinus => false,
            };
            for k in (3..32u32).filter(|&k| takes(k)) {
                for c in 2u64.. {
                    let Some(b) = c.checked_pow(k).filter(|&b| b < self.hi) else { break };
                    if b >= self.lo && (b - self.lo).is_multiple_of(self.step) {
                        let i = (b - self.lo) / self.step;
                        let w = &mut self.bits[(i / 64) as usize];
                        if *w >> (i % 64) & 1 == 1 {
                            *w &= !(1u64 << (i % 64));
                            removed += 1;
                        }
                    }
                }
            }
        }
        removed
    }

    pub fn depth(&self) -> u64 {
        self.depth
    }

    /// The surviving b, increasing.
    pub fn survivors(&self) -> Vec<u64> {
        set_indices(&self.bits).map(|i| self.lo + i * self.step).collect()
    }

    /// Whether the sieve is that of this plan's window.
    pub fn fits(&self, plan: &BasePlan) -> bool {
        (self.kind, self.n, self.lo, self.hi, self.step) == (plan.kind.name(), plan.n, plan.lo, plan.hi, plan.kind.step())
    }

    /// Applies every prime depth <= p < `to` with `threads` workers (see the module notes), then depth = `to`.
    pub fn sieve_to(&mut self, kind: &BaseKind, to: u64, threads: usize) -> Result<StageStats> {
        self.sieve_with(kind, to, threads, RootPath::Auto)
    }

    /// [`BaseSieve::sieve_to`] with the way each admitted prime finds its b chosen (`Auto`: by the cost rule of the
    /// module notes; the others force one way, for the tests).
    fn sieve_with(&mut self, kind: &BaseKind, to: u64, threads: usize, path: RootPath) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        if kind.name() != self.kind {
            return Err(format!("the sieve is of kind {}, not {}", self.kind, kind.name()));
        }
        // One progression when every member has a law of the form p ≡ 1 (mod M) with the same M (a kind of one
        // member, b^(2^n) + 1 or N₊), else every prime (N₋ admits half of all primes).
        let law = kind.members()[0].law_modulus(self.n).filter(|&m| kind.members().iter().all(|x| x.law_modulus(self.n) == Some(m)));
        crate::sieve::check_bound(to)?;
        let n_cand = self.candidates();
        // The guard: indices below g have a member below `to`, and are left alone.
        let g = self.guard(kind, to);
        let (lo, step, n) = (self.lo, self.step, self.n);
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        let live = n_cand.saturating_sub(g);
        let per_prime = |p: u64| {
            if live == 0 {
                return;
            }
            for &m in kind.members() {
                if !m.admits(p, n) {
                    continue;
                }
                if direct_is_cheaper(m, n, live, path) {
                    // Each b of the window above the guard, tested by the definition.
                    let mt = crate::sieve::Mont::new(p);
                    for i in g..n_cand {
                        if m.divides_at(&mt, (lo + i * step) % p, n) {
                            atoms[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
                        }
                    }
                    continue;
                }
                let lp = lo % p;
                m.for_each_root(p, n, |r| {
                    // b = lo + step·i ≡ r (mod p): i ≡ (r − lo)·step^(−1), step 1 or 2 (2^(−1) = (p + 1)/2).
                    let x = if r >= lp { r - lp } else { r + p - lp };
                    let i0 = if step == 1 || x % 2 == 0 { x / step } else { (x + p) / 2 };
                    let first = if i0 >= g { i0 } else { i0 + (g - i0).div_ceil(p) * p };
                    clear_progression(&atoms, n_cand, first, p);
                });
            }
        };
        match law {
            Some(m) => crate::sieve::for_each_prime_1_mod(m, self.depth.max(3), to, threads, per_prime)?,
            None => for_each_prime(self.depth.max(3), to, threads, per_prime)?,
        }
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        let from_p = self.depth;
        self.depth = to;
        Ok(StageStats { from_p, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// The sieve as it was before the progression generator, Montgomery roots and the per-candidate test (u128
    /// arithmetic, every prime generated and filtered, the roots listed and sorted): the reference of the equality
    /// tests.
    #[cfg(test)]
    fn sieve_to_reference(&mut self, kind: &BaseKind, to: u64, threads: usize) -> Result<StageStats> {
        let t0 = Instant::now();
        if to <= self.depth {
            return Ok(StageStats { from_p: self.depth, to_p: self.depth, removed: 0, seconds: 0.0 });
        }
        let n_cand = self.candidates();
        let g = self.guard(kind, to);
        let (lo, step, n) = (self.lo, self.step, self.n);
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        for_each_prime(self.depth.max(3), to, threads, |p| {
            for m in kind.members() {
                if !m.admits(p, n) {
                    continue;
                }
                let inv_step = if step == 2 { p.div_ceil(2) } else { 1 };
                for r in m.roots(p, n) {
                    let i0 = crate::modp::mulmod((r + p - lo % p) % p, inv_step, p);
                    let first = if i0 >= g { i0 } else { i0 + (g - i0).div_ceil(p) * p };
                    clear_progression(&atoms, n_cand, first, p);
                }
            }
        })?;
        self.bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
        let from_p = self.depth;
        self.depth = to;
        Ok(StageStats { from_p, to_p: to, removed: before - count_ones(&self.bits), seconds: t0.elapsed().as_secs_f64() })
    }

    /// The first index whose b has every member at least `to` (so no prime below `to` equals a member).
    fn guard(&self, kind: &BaseKind, to: u64) -> u64 {
        let smallest = if kind.members().contains(&BaseMember::CycloMinus) {
            BaseMember::CycloMinus
        } else {
            kind.members()[0]
        };
        let big = |i: u64| {
            let b = self.lo + i * self.step;
            // Far above 2^64 by the logarithm: no need to build the number.
            (b as f64).log2() * (1u64 << self.n) as f64 > 80.0 || smallest.value(b, self.n) >= to
        };
        let (mut a, mut z) = (0u64, self.candidates());
        while a < z {
            let mid = a + (z - a) / 2;
            if big(mid) {
                z = mid;
            } else {
                a = mid + 1;
            }
        }
        a
    }

    /// Writes the sieve atomically: a header line with its facts and a checksum, then the words.
    pub fn save(&self, path: &Path) -> Result<()> {
        let head = serde_json::json!({
            "kind": self.kind, "n": self.n, "lo": self.lo, "hi": self.hi, "step": self.step,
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

    /// Reads a sieve written by [`BaseSieve::save`]; refuses a damaged file.
    pub fn load(path: &Path) -> Result<BaseSieve> {
        let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let bad = |why: &str| format!("sieve file {}: {why}", path.display());
        let magic_end = data.iter().position(|&c| c == b'\n').ok_or_else(|| bad("no header"))?;
        if &data[..magic_end] != SIEVE_MAGIC.as_bytes() {
            return Err(bad("not a sieve of the base family"));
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
        let kind = crate::kind::base::base_by_name(name).ok_or_else(|| bad("unknown kind"))?;
        let s = BaseSieve {
            kind: kind.name(),
            n: num("n")? as u32,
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

/// The members of one b tested, in order, with their verdicts; the proofs of those found prime.
#[derive(Clone, Debug, Default)]
pub struct BaseOutcome {
    pub tested: Vec<(BaseMember, bool)>,
    pub proofs: Vec<MemberProof>,
    /// The first member passed the Fermat test.
    pub prp: bool,
    pub seconds: f64,
    /// Counts of the program's own checked Fermat test of the first member (all zero with GMP).
    pub stats: ArithStats,
    /// With a device for the later members (a card): the later members' Fermat tests it made and decided, and
    /// those that ran on the processor (outside its bound, its check failed and GMP decided, or the device gave an
    /// error and GMP tested the number).
    pub later_on_device: u64,
    pub later_to_processor: u64,
    /// Counts of the device's checked tests of the later members (added to the record with `stats`).
    pub later_stats: ArithStats,
}

/// Where the Fermat tests of the first member run: GMP, or the checked chain of [`crate::vsq::base`] for every b
/// it takes ([`crate::vsq::base::fast_takes`]; GMP for the others).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BasePath {
    Gmp,
    Fast,
}

/// Tests the members of b in order (Fermat to base 3, then the proof of a probable prime), stopping at the first
/// composite; GMP throughout.
pub fn test_candidate(kind: &BaseKind, b: u64, n: u32) -> Result<BaseOutcome> {
    Ok(test_group(kind, &[b], n, BasePath::Gmp)?.pop().expect("one outcome"))
}

/// [`test_candidate`] for several b at once: with [`BasePath::Fast`] the first members the chain takes get its
/// checked Fermat test, as many side by side as the vector lanes (a failed check falls back to GMP inside it), the
/// others GMP's; everything after the first Fermat test as in [`test_candidate`]. The verdicts are GMP's or those
/// of a checked chain, so the outcomes do not depend on the path. The group's time is shared equally.
pub fn test_group(kind: &BaseKind, bs: &[u64], n: u32, path: BasePath) -> Result<Vec<BaseOutcome>> {
    test_group_given(kind, bs, n, path, &vec![None; bs.len()], 0.0, None)
}

/// [`test_group`] where some first members' Fermat tests are already made (`given`, by a device: a card), whose time
/// (`given_secs` in all) is shared among them; the others as [`test_group`] does with `path`. With `later` (the
/// card) the Fermat tests of the later members (the −1 member of `cyclo`) run on it where it takes them (its
/// checked test, a failed check tested again with GMP), else with GMP.
pub fn test_group_given(
    kind: &BaseKind,
    bs: &[u64],
    n: u32,
    path: BasePath,
    given: &[Option<(bool, ArithStats)>],
    given_secs: f64,
    later: Option<&dyn crate::device::BaseDevice>,
) -> Result<Vec<BaseOutcome>> {
    let t0 = Instant::now();
    let first = kind.members()[0];
    let mut fermat: Vec<Option<(bool, ArithStats)>> = given.to_vec();
    if path == BasePath::Fast {
        let w = vsq::lanes(crate::fftsq::simd_in_use()).unwrap_or(1);
        let taken: Vec<usize> = (0..bs.len()).filter(|&i| fermat[i].is_none() && fast_takes(first, bs[i], n)).collect();
        for group in taken.chunks(w) {
            let gb: Vec<u64> = group.iter().map(|&i| bs[i]).collect();
            for (&i, r) in group.iter().zip(fermat_checked(first, &gb, n)?) {
                fermat[i] = Some(r);
            }
        }
    }
    let mut outs = Vec::with_capacity(bs.len());
    for (&b, f) in bs.iter().zip(fermat) {
        let mut out = BaseOutcome::default();
        for (j, &m) in kind.members().iter().enumerate() {
            let probable = match (j, f) {
                (0, Some((p, stats))) => {
                    out.stats = stats;
                    p
                }
                (0, None) => prp(&m.value(b, n)),
                _ => match later {
                    Some(d) if d.takes(m, b, n) => match d.fermat(m, &[b], n).map(|mut v| v.pop()) {
                        Ok(Some((p, st))) => {
                            if st.gerbicz_failures == 0 && st.fft_fallbacks == 0 {
                                out.later_on_device += 1;
                            } else {
                                out.later_to_processor += 1;
                            }
                            out.later_stats.gerbicz_checks += st.gerbicz_checks;
                            out.later_stats.gerbicz_failures += st.gerbicz_failures;
                            out.later_stats.fft_fallbacks += st.fft_fallbacks;
                            out.later_stats.max_error = out.later_stats.max_error.max(st.max_error);
                            p
                        }
                        // An error of the device (or no verdict): this number is tested with GMP, as any other the
                        // device hands back.
                        _ => {
                            out.later_to_processor += 1;
                            prp(&m.value(b, n))
                        }
                    },
                    Some(_) => {
                        out.later_to_processor += 1;
                        prp(&m.value(b, n))
                    }
                    None => prp(&m.value(b, n)),
                },
            };
            if j == 0 {
                out.prp = probable;
            }
            let verdict = if probable { prove_member(m, b, n)? } else { Verdict::Composite };
            match verdict {
                Verdict::Prime(p) => {
                    out.tested.push((m, true));
                    out.proofs.push(p);
                }
                Verdict::Composite => {
                    out.tested.push((m, false));
                    break;
                }
            }
        }
        outs.push(out);
    }
    let share = t0.elapsed().as_secs_f64() / bs.len().max(1) as f64;
    let given_count = given.iter().filter(|g| g.is_some()).count().max(1) as f64;
    for (o, g) in outs.iter_mut().zip(given) {
        o.seconds = share + if g.is_some() { given_secs / given_count } else { 0.0 };
    }
    Ok(outs)
}

/// Seconds per Fermat test of the first member on the window's first b (one thread): see [`time_tests_timed`]; an
/// estimate alone where one was made.
pub fn time_tests(plan: &BasePlan, path: BasePath) -> Vec<f64> {
    time_tests_timed(plan, path).list()
}

/// The single-thread times of the first member's Fermat test on the window's first b: with GMP whole tests on each
/// of the first 3 b (stopping after one longer than [`crate::autodevice::TIMING_CAP_SECONDS`]); with the fast path
/// one group of as many b as the lanes, its time divided among them. Where one test (with the fast path: the group's
/// time per test) is predicted to take longer than [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], an estimate from
/// part of one instead
/// ([`estimate_gmp`], [`estimate_fast`]).
pub fn time_tests_timed(plan: &BasePlan, path: BasePath) -> crate::autodevice::TestTimes {
    use crate::autodevice::{note_estimated, time_bounded, whole_test_budget, TestTimes};
    let m = plan.kind.members()[0];
    let count = match path {
        BasePath::Gmp => 3,
        BasePath::Fast => vsq::lanes(crate::fftsq::simd_in_use()).unwrap_or(1) as u64,
    };
    let bs: Vec<u64> = (0..plan.candidates.min(count)).map(|i| plan.b_of(i)).collect();
    match path {
        BasePath::Gmp => time_bounded(&bs, &|&b| estimate_gmp(&m.value(b, plan.n)), &|&b| {
            let _ = prp(&m.value(b, plan.n));
        }),
        BasePath::Fast => {
            let group = bs.len().max(1) as f64;
            // The budget is per test: a group of w tests is timed whole where it is predicted within w budgets.
            let out = match estimate_fast(m, &bs, plan.n) {
                Some(e) if e.seconds / group > whole_test_budget() => {
                    TestTimes { samples: Vec::new(), estimate: Some(crate::autodevice::Estimate { seconds: e.seconds / group, ..e }) }
                }
                _ => {
                    let t = Instant::now();
                    let _ = fermat_checked(m, &bs, plan.n);
                    TestTimes::whole(vec![t.elapsed().as_secs_f64() / group])
                }
            };
            note_estimated(out.estimate.is_some());
            out
        }
    }
}

/// The time of GMP's Fermat test of v ([`prp`]: 3^(v−1) mod v by `pow_mod`) estimated from part of it.
///
/// **Why the scaling holds.** GMP's `pow_mod` costs a small fixed set-up (the residues of the base's window powers)
/// plus, per bit of the exponent, a square and a share of a product modulo v (by REDC), each on operands of v's size
/// and of a cost that does not depend on the values. So `pow_mod` with the top s bits of v − 1, over s, times the
/// bits of v − 1, is the whole test. s starts at 8 and doubles until a call takes
/// [`crate::autodevice::PART_SECONDS`] (or the calls [`crate::autodevice::PART_MAX_SECONDS`]), stopping early where
/// the whole test is clearly within the budget. The set-up, and the smaller window GMP takes for a short exponent (a
/// little more product per bit), make the estimate lean high, by little once s is some hundreds of bits.
fn estimate_gmp(v: &Integer) -> crate::autodevice::Estimate {
    use crate::autodevice::{Estimate, PART_MAX_SECONDS, PART_SECONDS, WHOLE_TEST_BUDGET_SECONDS};
    let e = Integer::from(v - 1u32);
    let bits = e.significant_bits().max(1);
    let three = Integer::from(3u32);
    let time_top = |s: u32| -> f64 {
        let top = Integer::from(&e >> (bits - s.min(bits)));
        let t = Instant::now();
        let _ = three.clone().pow_mod(&top, v);
        t.elapsed().as_secs_f64()
    };
    let mut s: u32 = 8.min(bits);
    let (mut spent, mut timed) = (0.0, 0u64);
    loop {
        let secs = time_top(s);
        spent += secs;
        timed += u64::from(s);
        let projected = secs / f64::from(s) * f64::from(bits);
        let clearly_small = !crate::autodevice::in_parts_run() && s >= 256 && spent >= PART_SECONDS / 10.0 && projected <= WHOLE_TEST_BUDGET_SECONDS / 2.0;
        if secs >= PART_SECONDS || spent >= PART_MAX_SECONDS || 2 * u64::from(s) > u64::from(bits) || clearly_small {
            return Estimate { seconds: projected, steps_timed: timed, steps_whole: f64::from(bits), what: "exponent bits" };
        }
        s *= 2;
    }
}

/// The checkpoint product's cost in steps of the chain, as [`crate::vsq::base`] chooses its blocks by it.
const FAST_PRODUCT_COST: f64 = 10.0;

/// The time of one group of the program's own checked test ([`fermat_checked`] on `bs`) estimated from part of it;
/// None where the chain does not take them.
///
/// **Why the scaling holds.** The group's test is one chain step (a negacyclic square of every lane by FFT and the
/// carries) per bit of the longest exponent, T, plus the Gerbicz–Li check's t products (each about
/// [`FAST_PRODUCT_COST`] steps) and L more steps, (t, L) = [`crate::vsq::base::blocks`]`(T)`. A step's cost is that
/// of its transforms, fixed by the length and not by the values; so the time of some steps of the same chain on the
/// same numbers, scaled by those steps, is the group's time.
fn estimate_fast(m: BaseMember, bs: &[u64], n: u32) -> Option<crate::autodevice::Estimate> {
    let mut ch = vsq::base::BaseChain::new(m, bs, n, crate::fftsq::simd_in_use()).ok()?;
    for lane in 0..bs.len() {
        let x = Integer::from(ch.modulus(lane) >> 1u32) + 7u32;
        ch.set(lane, &x);
    }
    let bits = bs.iter().map(|&b| (m.value(b, n) - 1u32).significant_bits()).max().unwrap_or(1);
    let (t, l) = vsq::base::blocks(u64::from(bits));
    let whole = (t * l + l) as f64 + FAST_PRODUCT_COST * t as f64;
    let mut times3: Vec<bool> = (0..bs.len()).map(|i| i % 2 == 0).collect();
    Some(crate::autodevice::time_part(whole, "steps", &mut || {
        ch.step(&times3);
        times3.iter_mut().for_each(|x| *x = !*x);
    }))
}

/// The numbers one run of `path` tests on one thread, as [`time_tests`] times it: 1 with GMP, a group of as many b as
/// the lanes (at most the window's) with the fast path.
pub fn run_size(plan: &BasePlan, path: BasePath) -> u64 {
    match path {
        BasePath::Gmp => 1,
        BasePath::Fast => plan.candidates.min(vsq::lanes(crate::fftsq::simd_in_use()).unwrap_or(1) as u64).max(1),
    }
}

/// Tests per second of the first member's Fermat test on `path` with one whole run (one number with GMP, a group with
/// the fast path, as [`time_tests`] times them) on each of `threads` threads at once, the wall time to the last
/// finish: the processor's rate `--device auto` compares.
/// Where one test (with the fast path: the group's time per test) is predicted above
/// [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`], from parts of tests on every thread at once instead
/// ([`rate_on_threads_parts`]), bounded at any size.
pub fn rate_on_threads(plan: &BasePlan, path: BasePath, threads: usize) -> f64 {
    let m = plan.kind.members()[0];
    let per_test = match path {
        BasePath::Gmp if plan.candidates > 0 => estimate_gmp(&m.value(plan.b_of(0), plan.n)).seconds,
        BasePath::Fast => {
            let bs = fast_group(plan);
            estimate_fast(m, &bs, plan.n).map_or(0.0, |e| e.seconds / bs.len().max(1) as f64)
        }
        _ => 0.0,
    };
    if per_test > crate::autodevice::whole_test_budget() {
        rate_on_threads_parts(plan, path, threads)
    } else {
        rate_on_threads_whole(plan, path, threads)
    }
}

/// The b of one group of the fast path, as [`time_tests_timed`] and the runs on the threads take them.
fn fast_group(plan: &BasePlan) -> Vec<u64> {
    (0..run_size(plan, BasePath::Fast).min(plan.candidates)).map(|i| plan.b_of(i)).collect()
}

/// Tests per second on `threads` threads at once from a part of a test on each: with GMP a part of `pow_mod`
/// ([`estimate_gmp`]) on the window's first b (round again), with the fast path a part of the group's chain
/// ([`estimate_fast`], its own steps, the group's time shared among its tests) on each thread.
fn rate_on_threads_parts(plan: &BasePlan, path: BasePath, threads: usize) -> f64 {
    let m = plan.kind.members()[0];
    match path {
        BasePath::Gmp => {
            let vs: Vec<_> = (0..plan.candidates.min(3)).map(|i| m.value(plan.b_of(i), plan.n)).collect();
            if vs.is_empty() {
                return 0.0;
            }
            crate::autodevice::parts_on_threads(threads, &|i| estimate_gmp(&vs[i % vs.len()]).seconds)
        }
        BasePath::Fast => {
            let bs = fast_group(plan);
            if bs.is_empty() {
                return 0.0;
            }
            crate::autodevice::parts_on_threads(threads, &|_| estimate_fast(m, &bs, plan.n).map_or(f64::NAN, |e| e.seconds / bs.len() as f64))
        }
    }
}

/// [`rate_on_threads`] from whole tests (one number with GMP, a group with the fast path) on each thread at once,
/// the wall time to the last finish.
fn rate_on_threads_whole(plan: &BasePlan, path: BasePath, threads: usize) -> f64 {
    let m = plan.kind.members()[0];
    match path {
        BasePath::Gmp => {
            let vs: Vec<_> = (0..plan.candidates.min(3)).map(|i| m.value(plan.b_of(i), plan.n)).collect();
            if vs.is_empty() {
                return 0.0;
            }
            crate::autodevice::on_threads(threads, &|i| {
                let _ = prp(&vs[i % vs.len()]);
                1
            })
        }
        BasePath::Fast => {
            let bs: Vec<u64> = (0..run_size(plan, path).min(plan.candidates)).map(|i| plan.b_of(i)).collect();
            if bs.is_empty() {
                return 0.0;
            }
            crate::autodevice::on_threads(threads, &|_| {
                let _ = fermat_checked(m, &bs, plan.n);
                bs.len() as u64
            })
        }
    }
}

/// Whether the fast path takes the first member of every b of the window (both ends: the limit is on b).
pub fn fast_takes_plan(plan: &BasePlan) -> bool {
    let m = plan.kind.members()[0];
    let last = plan.b_of(plan.candidates - 1);
    fast_takes(m, plan.lo, plan.n) && fast_takes(m, last, plan.n)
}

/// The path of a hunt from `--reduce` (`generic`: GMP; `vfft`: the fast path where it takes the window, else GMP;
/// `auto`, and `special`, the default of a hunt made in code: the faster of the two on the window's first b,
/// timed once, where the fast path takes the window) and the line that says why.
pub fn choose_path(plan: &BasePlan, reduce: Reduce, gmp_seconds: f64) -> Result<(BasePath, String)> {
    choose_path_timed(plan, reduce, gmp_seconds).map(|(p, why, _)| (p, why))
}

/// The processor's single-thread test times of a new tag's first window, as a hunt takes them: the GMP times of
/// [`time_tests`] and, where `--reduce` may take the program's own checked test and it takes the window, that path's
/// time per test. Made once by `--device auto` and handed to the hunt ([`crate::search::HuntConfig::base_timed`]).
/// Where a time was estimated from part of a test (above [`crate::autodevice::WHOLE_TEST_BUDGET_SECONDS`]): `gmp`
/// then holds the estimate alone, `gmp_estimate` says how it was made, and `fast_estimated` says the same of `fast`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BaseTimed {
    pub gmp: Vec<f64>,
    pub fast: Option<f64>,
    pub gmp_estimate: Option<crate::autodevice::Estimate>,
    pub fast_estimated: bool,
}

impl BaseTimed {
    /// Whether the time of `path` was estimated from part of a test (not timed on whole tests).
    pub fn estimated_on(&self, path: BasePath) -> bool {
        match path {
            BasePath::Gmp => self.gmp_estimate.is_some(),
            BasePath::Fast => self.fast_estimated,
        }
    }

    /// The GMP times as [`time_tests_timed`] gave them.
    pub fn gmp_times(&self) -> crate::autodevice::TestTimes {
        match self.gmp_estimate {
            Some(e) => crate::autodevice::TestTimes { samples: Vec::new(), estimate: Some(e) },
            None => crate::autodevice::TestTimes::whole(self.gmp.clone()),
        }
    }
}

/// The times a new tag's hunt on the processor takes ([`BaseTimed`]): the GMP tests, and the fast path's group where
/// [`choose_path_timed`] would time it. Notes for [`crate::autodevice::measure_cpu`] whether the time of the path a
/// hunt would take ([`processor_path`]) is an estimate.
pub fn time_processor(plan: &BasePlan, reduce: Reduce) -> BaseTimed {
    let gmp = time_tests_timed(plan, BasePath::Gmp);
    let fast = (matches!(reduce, Reduce::Vfft | Reduce::Auto | Reduce::Special) && fast_takes_plan(plan)).then(|| time_tests_timed(plan, BasePath::Fast));
    let timed = BaseTimed {
        gmp: gmp.list(),
        fast: fast.as_ref().map(crate::autodevice::TestTimes::seconds),
        gmp_estimate: gmp.estimate,
        fast_estimated: fast.as_ref().is_some_and(|f| f.estimate.is_some()),
    };
    let on_fast = matches!(processor_path(plan, reduce, &timed), Ok((BasePath::Fast, _, _)));
    crate::autodevice::note_estimated(if on_fast { timed.fast_estimated } else { timed.gmp_estimate.is_some() });
    timed
}

/// The path a hunt on the processor takes, why, and its seconds per test, from times already taken: the one rule
/// of [`choose_path_timed`] for the hunt and for `--device auto`'s comparison.
pub fn processor_path(plan: &BasePlan, reduce: Reduce, timed: &BaseTimed) -> Result<(BasePath, String, f64)> {
    choose_path_given(plan, reduce, median(&timed.gmp), timed.fast)
}

/// [`choose_path`] with the seconds per test of the path taken (GMP's as given; the fast path's timed on the
/// window's first b), for the cost rule of `--depth auto`.
pub fn choose_path_timed(plan: &BasePlan, reduce: Reduce, gmp_seconds: f64) -> Result<(BasePath, String, f64)> {
    choose_path_given(plan, reduce, gmp_seconds, None)
}

/// [`choose_path_timed`] with the fast path's seconds per test given where it was timed already (None: timed here).
fn choose_path_given(plan: &BasePlan, reduce: Reduce, gmp_seconds: f64, fast_given: Option<f64>) -> Result<(BasePath, String, f64)> {
    let fast_time = || fast_given.unwrap_or_else(|| median(&time_tests(plan, BasePath::Fast)));
    let m = plan.kind.members()[0];
    let takes = fast_takes_plan(plan);
    let limit = || match crate::vsq::base::fast_limit(m, plan.n) {
        Some(l) => format!("this window (it takes b up to {l} at n = {})", plan.n),
        None => format!("n = {} (it takes n from {} to {})", plan.n, crate::vsq::base::N_FAST_MIN, crate::vsq::base::N_FAST_MAX),
    };
    let no_fast = || {
        if m == BaseMember::CycloMinus {
            "the program's own checked test does not take N- (no wrap reduces modulo it); GMP".to_string()
        } else if vsq::lanes(crate::fftsq::simd_in_use()).is_none() {
            "the program's own checked test needs AVX2 with FMA, or AVX-512; GMP".to_string()
        } else {
            format!("the program's own checked test does not take {}; GMP", limit())
        }
    };
    match reduce {
        Reduce::Generic => Ok((BasePath::Gmp, "GMP, as asked (--reduce generic)".into(), gmp_seconds)),
        Reduce::Fft => Err(format!("kind {}: --reduce takes auto, vfft (the program's own checked test) or generic (GMP)", plan.kind.name())),
        _ if !takes => Ok((BasePath::Gmp, no_fast(), gmp_seconds)),
        Reduce::Vfft => {
            let fast = fast_time();
            Ok((BasePath::Fast, "the program's own checked test, as asked (--reduce vfft)".into(), fast))
        }
        _ => {
            let fast = fast_time();
            Ok(if fast < gmp_seconds {
                (BasePath::Fast, format!("the program's own checked test: {fast:.6} s per test against {gmp_seconds:.6} s with GMP"), fast)
            } else {
                (BasePath::Gmp, format!("GMP: {gmp_seconds:.6} s per test against {fast:.6} s with the program's own checked test"), gmp_seconds)
            })
        }
    }
}

/// A number of finds of `kind` in its own word: "1 prime", "2 twins".
pub fn count_text(kind: &BaseKind, n: u64) -> String {
    let (one, many) = kind.words();
    format!("{n} {}", if n == 1 { one } else { many })
}

/// The progress line of a hunt of the base family.
fn progress_line(kind: &BaseKind, rec: &HuntRecord, session_tests: u64, secs: f64) -> String {
    let rate = if secs > 0.0 { session_tests as f64 / secs } else { 0.0 };
    let eta = |finds: f64| {
        if rate > 0.0 {
            format!("~{:.1} s", finds * rec.expected_tests_per_twin / rate)
        } else {
            "unknown".into()
        }
    };
    let mut left = format!("expected time to next {} {}", kind.words().0, eta(1.0));
    if let Some(t) = rec.twins_target {
        let rem = t.saturating_sub(rec.twins.len() as u64);
        left.push_str(&format!(", to the target of {} {}", count_text(kind, t), eta(rem as f64)));
    }
    let window = match rec.window() {
        0 => String::new(),
        w => format!("window {w}, survivor {} of {}; ", rec.next_index - rec.window_start(), rec.window_survivors()),
    };
    let first = kind.members()[0].label();
    let finds = count_text(kind, rec.twins.len() as u64);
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

/// The line of a hunt whose Fermat tests of the first member run on a card (`name`).
pub fn card_path_line(kind: &BaseKind, name: &str) -> String {
    let labels: Vec<&str> = kind.members().iter().map(|m| m.label()).collect();
    format!(
        "kind {}: the Fermat tests to base 3 of {} run on the graphics card {name} (its own checked test, exact \
         arithmetic, where it takes n and b; any failed check, and every b it does not take, on the processor), then \
         each probable prime proved on the processor with GMP by {}, and every {} gets a certificate that is re-checked",
        kind.name(),
        labels.join(" and "),
        kind.proofs_text(),
        kind.words().0
    )
}

/// The line that says plainly where the tests run and how the finds are proved, for a hunt on the processor and
/// for `kt prove` (GMP throughout): both run on the processor, and in hunts with `--device gpu` the card makes the
/// Fermat tests of every kind of the base family.
pub fn path_line(kind: &BaseKind) -> String {
    format!(
        "kind {}: a Fermat test to base 3 of {} on the processor (with GMP, or in a hunt with the program's own \
         checked test where it takes the size, any failed check repeated with GMP), then each probable prime proved \
         on the processor with GMP by {}, and every {} gets a certificate that is re-checked; in hunts with \
         --device gpu the graphics card makes the Fermat tests of this kind at n = 11 to 23 within its limits on b",
        kind.name(),
        kind.members()[0].label(),
        kind.proofs_text(),
        kind.words().0
    )
}

// ---------------------------------------------------------------------------------------------------------
// The hunt.

/// The hunt of the base family once [`crate::search::hunt_with`] holds the tag's lock; see the module notes.
pub(crate) fn hunt_base_locked(
    cfg: &HuntConfig,
    spec: &BaseSpec,
    stop: &AtomicBool,
    by_control: &AtomicBool,
    card: Option<&dyn crate::device::BaseDevice>,
) -> Result<HuntRecord> {
    let t0 = Instant::now();
    let started_utc = crate::proof::utc_now();
    let say = |s: &str| say_in(cfg, s);
    let emit = |event: &str, fields: serde_json::Value| emit_in(cfg, event, fields);
    let plan = plan_base(&cfg.target, spec)?;
    let kind = plan.kind;
    let one = kind.words().0;
    if let Some(d) = card {
        let m = kind.members()[0];
        let last = plan.b_of(plan.candidates - 1);
        if cfg.reduce == Reduce::Generic {
            return Err(format!("kind {}: --reduce generic runs GMP on the processor; give --device cpu with it", kind.name()));
        }
        if !d.takes(m, plan.lo, plan.n) && !d.takes(m, last, plan.n) {
            return Err(format!(
                "kind {}: the graphics card {} does not take {} at n = {} for b in [{}, {}); use --device cpu",
                kind.name(),
                d.base_name(),
                m.label(),
                plan.n,
                plan.lo,
                plan.hi
            ));
        }
    }
    let line = || match card {
        Some(d) => card_path_line(kind, &d.base_name()),
        None => path_line(kind),
    };
    let next_window = cfg.next_window.unwrap_or(!plan.explicit);
    let json_path = cfg.results.join(format!("{}.json", cfg.tag));
    let certs = cfg.results.join("certs");
    let settings = plan.settings(&cfg.depth);
    // The processor's path, when a new tag has chosen it already (the cost rule needs its test time).
    let mut chosen: Option<(BasePath, String)> = None;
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
        // The path of the tests (reduce, reduce_resolved, chain) is chosen again in each session, so it is not
        // compared; records before 0.5.0 say "generic" and "gmp" there whatever ran.
        let mut asked = settings.clone();
        (asked.reduce, asked.reduce_resolved, asked.chain) =
            (rec.settings.reduce.clone(), rec.settings.reduce_resolved.clone(), rec.settings.chain.clone());
        if rec.settings != asked {
            return Err(format!(
                "tag {} exists with other settings ({}); use another tag",
                cfg.tag,
                settings_diff(&rec.settings, &asked)
            ));
        }
        let wplan = match rec.windows.last() {
            None => plan.clone(),
            Some(w) => plan
                .window(w.window)
                .filter(|p| (p.lo, p.hi) == (w.range_lo, w.range_hi))
                .ok_or_else(|| format!("window {} of the record is not a window of this hunt", w.window))?,
        };
        let sieve = BaseSieve::load(&cfg.results.join(rec.window_sieve_file()))?;
        if !sieve.fits(&wplan) || sieve.depth() != rec.window_depth() {
            return Err(format!("sieve file {} is for another window or depth", rec.window_sieve_file()));
        }
        let w = rec.window();
        if w > 0 {
            let before = rec.windows.len().checked_sub(2).map_or(&rec.sieve_file, |i| &rec.windows[i].sieve_file);
            remove_if_there(&cfg.results.join(before))?;
        }
        say(&format!(
            "[{}] resuming{} at survivor {} of {} ({} tests of the first member, {} so far)",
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
        say(&format!("[{}] {}", cfg.tag, line()));
        let prior = rec.total_seconds;
        (rec, sieve, prior)
    } else {
        for d in [cfg.results.clone(), cfg.results.join("sieve"), certs.clone()] {
            std::fs::create_dir_all(&d).map_err(|e| format!("{}: {e}", d.display()))?;
        }
        say(&format!("[{}] {}", cfg.tag, plan.describe()));
        say(&format!("[{}] {}", cfg.tag, line()));
        // The test time of a new tag: on a card the rate of its batch trial (0.8.0: no batch of real tests is made
        // and thrown away to time it), or without a trial one small group of the card's tests, timed after a first call of
        // the same group has built its kernels; else three GMP tests.
        let m = kind.members()[0];
        let rate = card.and(cfg.device_report.as_ref()).map(|r| r.tests_per_second).filter(|r| *r > 0.0 && r.is_finite());
        let on_card: Vec<u64> = match (card, rate) {
            (Some(d), None) => (0..plan.candidates.min(d.batch(m, plan.n).min(crate::costdepth::CARD_TIMING) as u64))
                .map(|i| plan.b_of(i))
                .filter(|&b| d.takes(m, b, plan.n))
                .collect(),
            _ => Vec::new(),
        };
        let (timed, timed_on) = match (card, rate) {
            (Some(_), Some(r)) => (TestTimes::whole(vec![1.0 / r]), "the card's batch trial, wall seconds per test"),
            (Some(d), None) if !on_card.is_empty() => {
                // The first call builds the kernels for the group's lanes (seconds on a card); time the second.
                d.fermat(m, &on_card, plan.n).map_err(|e| format!("graphics card {}: {e}", d.base_name()))?;
                let t = Instant::now();
                d.fermat(m, &on_card, plan.n).map_err(|e| format!("graphics card {}: {e}", d.base_name()))?;
                (TestTimes::whole(vec![t.elapsed().as_secs_f64() / on_card.len() as f64]), "the card, per test of a group")
            }
            // 0.8.0: the times `--device auto` took for this tag, where it took them (nothing timed twice). Whole
            // tests where one fits the budget, else an estimate from part of a test (said, and no samples kept).
            _ => match &cfg.base_timed {
                Some(t) => (t.gmp_times(), "GMP, timed for --device auto"),
                None => (time_tests_timed(&plan, BasePath::Gmp), "GMP"),
            },
        };
        let (t_samples, t_test, t_estimated) = (timed.samples.clone(), timed.seconds(), timed.estimate.is_some());
        say(&format!("[{}] t_test = {t_test:.6} s ({}, {timed_on})", cfg.tag, timed.words()));
        // V of the cost rule: on a card its wall seconds per test times the threads; on the processor the test of
        // the path this session will take. The later member of cyclo is tested only after a prime first member.
        let first_value = match card {
            Some(_) if !on_card.is_empty() || rate.is_some() => crate::costdepth::card_value(1.0 / t_test.max(1e-12), cfg.threads),
            _ => {
                let (p, why, secs) = match &cfg.base_timed {
                    Some(t) => processor_path(&plan, cfg.reduce, t)?,
                    None => choose_path_timed(&plan, cfg.reduce, t_test)?,
                };
                chosen = Some((p, why));
                secs
            }
        };
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        let ts = Instant::now();
        let want = crate::costdepth::Want { finds: cfg.twins, tests: cfg.max_tests, seconds: cfg.max_seconds };
        let mut count = 0;
        let first_sieve = sieve_first_window(&plan, &cfg.depth, first_value, cfg.threads, want, &mut |s, d| {
            count += 1;
            say(&format!("[{}] {}", cfg.tag, s.line_of("b")));
            if let Some(d) = d {
                say(&format!("[{}] {}", cfg.tag, d.line()));
            }
            emit("sieve", sieve_fields(s, count, &cfg.depth, 0));
        })?;
        let FirstSieve { sieve, stages, rule: depth_rule, value } = first_sieve;
        let sieve_file = window_sieve_file(&cfg.tag, 0);
        sieve.save(&cfg.results.join(&sieve_file))?;
        let survivors = count_ones(&sieve.bits);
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
            expected_tests_per_twin: kind.tests_per_find(plan.n, plan.ln_n, sieve.depth()),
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
            device: card.and(cfg.device_report.clone()),
            sieve_value: value,
            device_choice: cfg.device_choice.clone(),
            windows: Vec::new(),
        };
        say(&format!(
            "[{}] depth {}: {survivors} survivors of {}, expected {:.0} tests per {one}",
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
    // The path of this session (the record does not depend on it: see `test_group`). On a card the b it does not
    // take go to the processor's checked test where that takes them, else to GMP.
    let (path, why) = match (card, chosen) {
        (Some(d), _) => (
            BasePath::Fast,
            format!("the graphics card {} (exact arithmetic, checked), the b it does not take on the processor", d.base_name()),
        ),
        (None, Some(c)) => c,
        (None, None) => choose_path(&plan, cfg.reduce, rec.t_test)?,
    };
    say(&format!("[{}] Fermat tests of {}: {why}", cfg.tag, kind.members()[0].label()));
    // 0.5.0 (T57): the record says what this session runs: the reduction asked for, the path taken ("vfft", the
    // program's own checked test, or "generic", GMP) and its order ("checked": each test under the Gerbicz check).
    // On a card it says "vfft" (the processor's path for the b the card hands over) until the card has made a test
    // of this run, then "card".
    let (resolved, chain) = match (card, path) {
        (Some(_), _) => ("vfft", "checked"),
        (None, BasePath::Fast) => ("vfft", "checked"),
        (None, BasePath::Gmp) => ("generic", "gmp"),
    };
    (rec.settings.reduce, rec.settings.reduce_resolved, rec.settings.chain) = (cfg.reduce.name().into(), resolved.into(), chain.into());
    let group = match path {
        BasePath::Fast => vsq::lanes(crate::fftsq::simd_in_use()).unwrap_or(1),
        BasePath::Gmp => 1,
    };
    let mut survivors = sieve.survivors();
    drop(sieve);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(cfg.threads).build().map_err(|e| format!("thread pool: {e}"))?;
    let batch = cfg.batch.unwrap_or_else(|| {
        let b = auto_batch(cfg.threads, rec.t_test).max(cfg.threads * group);
        card.map_or(b, |d| b.max(d.batch(kind.members()[0], plan.n)))
    });
    if let Some(p) = &cfg.progress {
        p.stage("testing");
    }
    let tl0 = Instant::now();
    let prior_test = rec.test_seconds;
    let tests0 = rec.first_tests();
    let (mut last_ckpt, mut last_prog) = (Instant::now(), Instant::now());
    let mut printed_at = None;
    let save = |rec: &mut HuntRecord, status: &str| -> Result<()> {
        rec.status = status.to_string();
        rec.test_seconds = prior_test + tl0.elapsed().as_secs_f64();
        rec.total_seconds = prior_total + t0.elapsed().as_secs_f64();
        write_record(&json_path, rec)
    };
    // On a card: this session's first-member tests the card made, and those it handed to the processor.
    let card_made = std::cell::Cell::new(0u64);
    let card_handed = std::cell::Cell::new(0u64);
    // The card's failed checks stop the hunt by the rule of the K*2^m hunts (0.8.0).
    let mut rule = crate::device::FailureRule::new();
    let session = |rec: &HuntRecord, stop: String| Session {
        started_utc: started_utc.clone(),
        threads: cfg.threads,
        tests_minus: rec.first_tests() - tests0,
        batch,
        seconds: t0.elapsed().as_secs_f64(),
        stop,
        spot_check: 0,
        simd: match (card, path) {
            (Some(_), _) => "card".into(),
            (None, BasePath::Fast) => format!("vfft {}", crate::fftsq::simd_name(crate::fftsq::simd_in_use())),
            (None, BasePath::Gmp) => String::new(),
        },
        device: card.map_or_else(|| "cpu".into(), |d| d.base_name()),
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
            let slice = &order[start - base..end - base];
            // On a card: the Fermat tests of the b it takes, in one call, before the rest on the processor's threads.
            let mut given: Vec<Option<(bool, ArithStats)>> = vec![None; slice.len()];
            let mut given_secs = 0.0;
            if let Some(d) = card {
                let m = kind.members()[0];
                let idx: Vec<usize> = (0..slice.len()).filter(|&i| d.takes(m, slice[i], plan.n)).collect();
                let bs: Vec<u64> = idx.iter().map(|&i| slice[i]).collect();
                let tc = Instant::now();
                let got = match d.fermat(m, &bs, plan.n) {
                    Ok(g) => g,
                    Err(e) => return Err(fail(&mut rec, format!("graphics card {}: {e}", d.base_name()))),
                };
                given_secs = tc.elapsed().as_secs_f64();
                for (&i, r) in idx.iter().zip(got) {
                    given[i] = Some(r);
                }
            }
            // The card decided a test when it made it and its check passed with no flag.
            let decided: Vec<bool> =
                given.iter().map(|g| g.as_ref().is_some_and(|(_, st)| st.gerbicz_failures == 0 && st.fft_fallbacks == 0)).collect();
            let given = &given;
            let outs: Vec<Result<BaseOutcome>> = pool.install(|| {
                slice
                    .par_chunks(group)
                    .zip(given.par_chunks(group))
                    .map(|(bs, g)| test_group_given(kind, bs, plan.n, path, g, given_secs * g.len() as f64 / given.len().max(1) as f64, card))
                    .collect::<Vec<_>>()
                    .into_iter()
                    .flat_map(|r| match r {
                        Ok(v) => v.into_iter().map(Ok).collect::<Vec<_>>(),
                        Err(e) => vec![Err(e)],
                    })
                    .collect()
            });
            for (j, out) in outs.into_iter().enumerate() {
                let idx = start + j;
                let b = order[idx - base];
                let out = match out {
                    Ok(o) => o,
                    Err(e) => return Err(fail(&mut rec, format!("b = {b} (position {idx}): {e}"))),
                };
                let card_before = (card_made.get(), card_handed.get());
                if card.is_some() {
                    if decided[j] {
                        card_made.set(card_made.get() + 1);
                        rec.settings.reduce_resolved = "card".into();
                    } else {
                        card_handed.set(card_handed.get() + 1);
                    }
                    // The later members' tests (the −1 member of cyclo) count as well.
                    card_made.set(card_made.get() + out.later_on_device);
                    card_handed.set(card_handed.get() + out.later_to_processor);
                }
                let before = (rec.next_index, rec.tests_minus, rec.tests_plus, rec.minus_primes, rec.fermat_prp, rec.fermat_pseudoprimes);
                let counts = (rec.gerbicz_checks, rec.gerbicz_failures, rec.fft_fallbacks, rec.max_fft_error);
                rec.gerbicz_checks += out.stats.gerbicz_checks;
                rec.gerbicz_failures += out.stats.gerbicz_failures;
                rec.fft_fallbacks += out.stats.fft_fallbacks;
                rec.max_fft_error = rec.max_fft_error.max(out.stats.max_error);
                // The later members' checked tests on the device (the −1 member of cyclo).
                rec.gerbicz_checks += out.later_stats.gerbicz_checks;
                rec.gerbicz_failures += out.later_stats.gerbicz_failures;
                rec.fft_fallbacks += out.later_stats.fft_fallbacks;
                rec.max_fft_error = rec.max_fft_error.max(out.later_stats.max_error);
                for &(m, prime) in &out.tested {
                    if m == BaseMember::CycloMinus {
                        rec.tests_minus += 1;
                        rec.minus_primes += u64::from(prime);
                    } else {
                        rec.tests_plus += 1;
                    }
                }
                let first_prime = out.tested.first().is_some_and(|t| t.1);
                rec.next_index = idx as u64 + 1;
                rec.fermat_prp += u64::from(out.prp);
                rec.fermat_pseudoprimes += u64::from(out.prp && !first_prime);
                // The card's failed checks (its stats only, with a card), by the rule of the K*2^m hunts; the number
                // itself is applied, having been tested again on the processor.
                let rule_fed = |rule: &mut crate::device::FailureRule| match card {
                    Some(d) => rule.feed(out.stats.gerbicz_failures + out.later_stats.gerbicz_failures, &d.base_name()),
                    None => Ok(()),
                };
                if out.proofs.len() < kind.members().len() {
                    if let Err(e) = rule_fed(&mut rule) {
                        return Err(fail(&mut rec, e));
                    }
                    continue;
                }
                let name = format!("{}_{b}_{}.cert", cfg.tag, plan.n);
                match prove_find_with(kind, b, plan.n, &out.proofs, out.seconds, &certs.join(&name), cfg.threads) {
                    Ok(()) => {
                        let digits = kind.digits(b, plan.n);
                        say(&format!("[{}] {one} proven: {} ({digits} digits)", cfg.tag, kind.find_text(b, plan.n)));
                        if cfg.progress.as_ref().is_some_and(|p| p.json()) {
                            let members: Vec<serde_json::Value> = kind
                                .members()
                                .iter()
                                .map(|m| {
                                    serde_json::json!({
                                        "label": m.label(),
                                        "text": m.text(b, plan.n),
                                        "digits": crate::kind::base::digits_of(&m.value(b, plan.n)),
                                        "proof": m.proof_name(),
                                    })
                                })
                                .collect();
                            emit(
                                "find",
                                serde_json::json!({
                                    "kind": kind.name(),
                                    "b": b,
                                    "n": plan.n,
                                    "digits": digits,
                                    "index": idx,
                                    "text": kind.find_text(b, plan.n),
                                    "members": members,
                                    "certificate": format!("certs/{name}"),
                                    "certificate_path": certs.join(&name).display().to_string(),
                                    "rechecked": true,
                                    "seconds": out.seconds,
                                    "finds": rec.twins.len() + 1,
                                }),
                            );
                        }
                        rec.twins.push(Twin {
                            k: b.to_string(),
                            m: plan.n,
                            c: None,
                            digits,
                            cert: format!("certs/{name}"),
                            seconds: out.seconds,
                            index: idx as u64,
                            status: "proven".into(),
                        });
                    }
                    Err(e) if e.contains(crate::progress::DISK_FULL) => {
                        (rec.next_index, rec.tests_minus, rec.tests_plus, rec.minus_primes, rec.fermat_prp, rec.fermat_pseudoprimes) =
                            before;
                        (rec.gerbicz_checks, rec.gerbicz_failures, rec.fft_fallbacks, rec.max_fft_error) = counts;
                        card_made.set(card_before.0);
                        card_handed.set(card_before.1);
                        return Err(fail(&mut rec, e));
                    }
                    Err(e) => {
                        eprintln!("[{}] WARNING: {one} b = {b}, n = {} not recorded as proven: {e}", cfg.tag, plan.n);
                        emit(
                            "warning",
                            serde_json::json!({
                                "code": "find_not_proven",
                                "message": format!("{one} b = {b}, n = {} not recorded as proven: {e}", plan.n),
                            }),
                        );
                        rec.rejected.push(Rejected { k: b.to_string(), m: plan.n, index: idx as u64, reason: e });
                    }
                }
                if let Err(e) = rule_fed(&mut rule) {
                    return Err(fail(&mut rec, e));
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
            say(&format!(
                "[{}] no next window: every b of the band [{}, {}) at n = {} has been in a window of this tag",
                cfg.tag, plan.band.0, plan.band.1, plan.n
            ));
            break 'windows "no next window";
        };
        say(&format!(
            "[{}] window {next}: b in [{}, {}) ({} b); sieved to the depth of the first window, {}",
            cfg.tag, np.lo, np.hi, np.candidates, rec.depth
        ));
        emit(
            "window",
            serde_json::json!({ "window": next, "range_lo": np.lo, "range_hi": np.hi, "candidates": np.candidates, "depth": rec.depth }),
        );
        let ts = Instant::now();
        let mut sieve = BaseSieve::new(&np);
        let algebraic = sieve.remove_algebraic(kind);
        let mut stats = sieve.sieve_to(kind, rec.depth, cfg.threads)?;
        stats.removed += algebraic;
        let stage = StageRec::of(&stats, cfg.threads, count_ones(&sieve.bits));
        say(&format!("[{}] {}", cfg.tag, stage.line_of("b")));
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
    use crate::kind::base::{BASE_KINDS, CYCLO, GFERMAT};
    use crate::kind::base_proof::{verify_base_certificate, BaseCertificate};
    use crate::search::{hunt, ModeSpec};
    use rug::integer::IsPrime;
    use rug::Integer;
    use std::path::PathBuf;

    fn temp_results(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_base_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    fn target(digits: u64, seed: u64) -> Target {
        Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: false }, digits, seed }
    }

    fn config(spec: BaseSpec, digits: u64, tag: &str, results: &Path) -> HuntConfig {
        let mut cfg = HuntConfig::new(target(digits, 0), tag, results);
        cfg.base = Some(spec);
        cfg.threads = 4;
        cfg.twins = None;
        cfg.verbose = false;
        cfg.depth = DepthRule::Fixed(1 << 14);
        cfg
    }

    fn ranged(kind: &'static BaseKind, n: u32, lo: u64, hi: u64) -> BaseSpec {
        BaseSpec { kind, n: Some(n), b_lo: Some(lo), b_hi: Some(hi) }
    }

    /// The finds of `kind` over the b of [lo, hi) at n by GMP alone: every member a probable prime.
    fn gmp_finds(kind: &BaseKind, n: u32, lo: u64, hi: u64) -> Vec<u64> {
        let s = kind.step();
        let lo = lo + (s - lo % s) % s;
        (lo..hi)
            .step_by(s as usize)
            .collect::<Vec<u64>>()
            .into_par_iter()
            .filter(|&b| kind.members().iter().all(|m| m.value(b, n).is_probably_prime(30) != IsPrime::No))
            .collect()
    }

    fn repo_root() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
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

    /// For each kind, a small hunt over a whole range of b finds exactly the b whose members GMP's
    /// `is_probably_prime` all calls prime, each proved, with a certificate that the Rust re-check and the Python
    /// checker accept; a spoiled certificate is refused by both. The record carries the kind, its level and range.
    #[test]
    fn hunts_find_what_gmp_finds() {
        let cases: [(&'static BaseKind, u32, u64, u64); 4] = [
            (&GFERMAT, 3, 2, 3000),
            (&crate::kind::base::CYCLO_PLUS, 4, 2, 1500),
            (&crate::kind::base::CYCLO_MINUS, 4, 2, 1500),
            (&CYCLO, 3, 2, 3000),
        ];
        for (kind, n, lo, hi) in cases {
            let results = temp_results(kind.name());
            let cfg = config(ranged(kind, n, lo, hi), 0, "h", &results);
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            let want = gmp_finds(kind, n, lo, hi);
            let mut got: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).collect();
            got.sort_unstable();
            assert_eq!(got, want, "{}", kind.name());
            assert!(want.len() >= 10, "{}: {} finds is too few a test", kind.name(), want.len());
            assert_eq!(rec.status, "survivors exhausted");
            assert_eq!(rec.kind_name(), kind.name());
            assert_eq!((rec.settings.n, rec.settings.range_lo, rec.settings.range_hi), (Some(n), lo, hi));
            assert_eq!(rec.next_index, rec.survivors);
            assert!(rec.rejected.is_empty());
            let files: Vec<PathBuf> = rec.twins.iter().map(|t| results.join(&t.cert)).collect();
            for (t, f) in rec.twins.iter().zip(&files) {
                let c = BaseCertificate::from_text(&std::fs::read_to_string(f).unwrap()).unwrap();
                assert!(verify_base_certificate(&c), "{}", f.display());
                assert_eq!((c.b.to_string(), c.n, c.digits), (t.k.clone(), t.m, t.digits));
            }
            python_check(&files).unwrap_or_else(|e| panic!("{}: {e}", kind.name()));
            // Spoiled: another b in the first certificate.
            let text = std::fs::read_to_string(&files[0]).unwrap();
            let b = &rec.twins[0].k;
            let spoiled = text.replace(&format!("b = {b}\n"), &format!("b = {}\n", b.parse::<u64>().unwrap() + kind.step()));
            let bad = results.join("spoiled.cert");
            std::fs::write(&bad, &spoiled).unwrap();
            assert!(!verify_base_certificate(&BaseCertificate::from_text(&spoiled).unwrap()));
            let e = python_check(std::slice::from_ref(&bad)).expect_err("the Python checker refuses a spoiled certificate");
            assert!(e.contains("FAIL"), "{e}");
            std::fs::remove_dir_all(&results).ok();
        }
    }

    /// The sieve never removes a find, removes a b only for a proper prime factor of a member below the depth, and
    /// above the guard (every member at least the depth) removes every such b.
    #[test]
    fn sieve_removes_only_composites() {
        let depth = 1u64 << 16;
        let primes = crate::primes_in(3, depth);
        for kind in BASE_KINDS {
            for n in kind.min_n()..=4 {
                let plan = plan_base(&target(0, 0), &ranged(kind, n, 2, 4000)).unwrap();
                let mut s = BaseSieve::new(&plan);
                s.sieve_to(kind, 1 << 8, 3).unwrap();
                s.sieve_to(kind, depth, 3).unwrap();
                let kept: std::collections::HashSet<u64> = s.survivors().into_iter().collect();
                for i in 0..plan.candidates {
                    let b = plan.b_of(i);
                    let values: Vec<Integer> = kind.members().iter().map(|m| m.value(b, n)).collect();
                    let divided = values.iter().any(|v| primes.iter().any(|&p| v.is_divisible_u(p as u32) && *v != p));
                    let all_prime = values.iter().all(|v| v.is_probably_prime(30) != IsPrime::No);
                    // A removed b always has a member with a proper prime factor below the depth; above the guard
                    // (every member at least the depth) every such b is removed.
                    assert!(kept.contains(&b) || divided, "{} n={n} b={b} removed without a factor", kind.name());
                    if values.iter().all(|v| *v >= depth) {
                        assert_eq!(kept.contains(&b), !divided, "{} n={n} b={b}", kind.name());
                    }
                    assert!(!all_prime || kept.contains(&b), "{} n={n} b={b} is a find", kind.name());
                }
            }
        }
    }

    /// Equality: for every kind, several levels, windows (from b = 2, where the guard keeps small members, to the top
    /// of the b range) and stage plans, the sieve leaves bit for bit the b the reference sieve leaves (u128
    /// arithmetic, every prime filtered, roots listed and sorted), with each way of finding the b forced and with the
    /// cost rule.
    #[test]
    fn sieve_equals_reference() {
        let mut compared = 0;
        let mut removed = 0;
        for kind in BASE_KINDS {
            let one_law = kind.members().iter().all(|m| m.law_modulus(3).is_some());
            let mut levels = vec![kind.min_n(), 3, 6, 9];
            if one_law {
                levels.push(12);
            }
            levels.dedup();
            for n in levels {
                for (lo, hi) in [(2u64, 400u64), (2, 3000), (1_000_000, 1_002_000), (B_LIMIT - 1000, B_LIMIT)] {
                    let plan = plan_base(&target(0, 0), &ranged(kind, n, lo, hi)).unwrap();
                    let deep: &[u64] = if n >= 9 && one_law { &[1 << 26] } else { &[1 << 18] };
                    for stages in [&[1u64 << 12][..], &[1 << 8, 1 << 14, 1 << 17][..], deep] {
                        let mut r = BaseSieve::new(&plan);
                        for &d in stages {
                            r.sieve_to_reference(kind, d, 3).unwrap();
                        }
                        for path in [RootPath::Auto, RootPath::Roots, RootPath::Direct] {
                            let mut s = BaseSieve::new(&plan);
                            for &d in stages {
                                s.sieve_with(kind, d, 3, path).unwrap();
                            }
                            assert_eq!(s, r, "{} n={n} [{lo}, {hi}) {stages:?} {path:?}", kind.name());
                            compared += 1;
                        }
                        removed += plan.candidates - count_ones(&r.bits);
                    }
                }
            }
        }
        assert!(compared >= 400 && removed > 100_000, "{compared} sieves, {removed} removed");
        eprintln!("sieve_equals_reference: {compared} sieves equal, {removed} b removed by the references");
    }

    /// Known primes survive: in a window of each kind at n = 5 and 6, every b whose members GMP calls prime is kept by
    /// a sieve far deeper than the members' small factors (2^30 where the law is one progression, else 2^24); and
    /// with a window from b = 2 at depth 2^20, the members that are themselves primes below the depth (257, 65537,
    /// 11 and 13, 239 and 241) keep their b.
    #[test]
    fn known_primes_survive() {
        let mut seen = 0;
        for kind in BASE_KINDS {
            let one_law = kind.members().iter().all(|m| m.law_modulus(3).is_some());
            for n in [5u32, 6] {
                let plan = plan_base(&target(0, 0), &ranged(kind, n, 1_000_000, 1_006_000)).unwrap();
                let mut s = BaseSieve::new(&plan);
                s.sieve_to(kind, if one_law { 1 << 30 } else { 1 << 24 }, 4).unwrap();
                let kept: std::collections::HashSet<u64> = s.survivors().into_iter().collect();
                for b in gmp_finds(kind, n, plan.lo, plan.hi) {
                    assert!(kept.contains(&b), "{} n={n} b={b} is a find and was removed", kind.name());
                    seen += 1;
                }
            }
            for n in kind.min_n()..=4 {
                let plan = plan_base(&target(0, 0), &ranged(kind, n, 2, 40)).unwrap();
                let mut s = BaseSieve::new(&plan);
                s.sieve_to(kind, 1 << 20, 2).unwrap();
                for b in gmp_finds(kind, n, 2, 40) {
                    assert!(s.survivors().contains(&b), "{} n={n} b={b}", kind.name());
                }
            }
        }
        assert!(seen >= 20, "{seen} known primes is too few");
        let plan = plan_base(&target(0, 0), &ranged(&GFERMAT, 3, 2, 10)).unwrap();
        let mut s = BaseSieve::new(&plan);
        s.sieve_to(&GFERMAT, 1 << 20, 2).unwrap();
        assert!(s.survivors().contains(&2), "257 = 2^8 + 1 is its own factor and keeps b = 2");
    }

    /// Whether the prime p divides the member at b and n, by GMP: x = b^(2^(n−1)) mod p, then the member from x.
    fn divides_by_gmp(m: BaseMember, b: u64, n: u32, p: u64) -> bool {
        let pz = Integer::from(p);
        let x = Integer::from(b).pow_mod(&(Integer::from(1) << (n - 1)), &pz).unwrap();
        let x2 = Integer::from(x.square_ref());
        let v = match m {
            BaseMember::GFermat => x2 + 1u32,
            BaseMember::CycloPlus => x2 - x + 1u32,
            BaseMember::CycloMinus => x2 - x - 1u32,
        };
        v.is_divisible(&pz)
    }

    /// Deep stages, above 2^40, 2^56 and 2^61: a stage removes exactly the b that trial division (GMP's powers mod p)
    /// by the primes of the stage removes; those primes are found here independently (every k·M + 1, or every odd
    /// number for the cyclo twins, tested by Miller–Rabin). Each window is centred on a root below 2^31 of the first
    /// prime of the law above the depth that has one (the roots of each prime listed by Montgomery arithmetic, the one
    /// taken checked by GMP), and the stage is a span around that prime, so it has something to remove. The levels
    /// above 2^40 are n = 20, whose primes have 2^20 roots or more, so such a prime is near. Above 2^62 is refused.
    #[test]
    fn deep_stages() {
        use crate::kind::base::{is_prime_u64, CYCLO_PLUS};
        let cases: [(u64, &'static BaseKind, u32, u64, u64); 9] = [
            (1 << 40, &GFERMAT, 16, 3000, 1 << 30),
            (1 << 40, &CYCLO_PLUS, 15, 1500, 1 << 30),
            (1 << 40, &CYCLO, 9, 10, 1 << 22),
            (1 << 56, &GFERMAT, 20, 3000, 1 << 32),
            (1 << 56, &CYCLO_PLUS, 20, 1500, 1 << 32),
            (1 << 56, &CYCLO, 20, 10, 1 << 22),
            (1 << 61, &GFERMAT, 20, 3000, 1 << 32),
            (1 << 61, &CYCLO_PLUS, 20, 1500, 1 << 32),
            (1 << 61, &CYCLO, 20, 10, 1 << 22),
        ];
        for (from, kind, n, half, span) in cases {
            let m0 = kind.members()[0];
            let lm = m0.law_modulus(n).unwrap();
            let step = kind.step();
            // The first prime of the law above `from` with a root b of the kind in the b range.
            let mut k = from.div_ceil(lm);
            let (p0, r) = loop {
                let found = (k..k + 4096).into_par_iter().map(|k| k * lm + 1).filter(|&p| is_prime_u64(p)).find_map_first(|p| {
                    let mut hit = None;
                    m0.for_each_root(p, n, |r| {
                        if hit.is_none() && r % step == 0 && (4000..B_LIMIT - 4000).contains(&r) {
                            hit = Some(r);
                        }
                    });
                    hit.map(|r| (p, r))
                });
                if let Some(x) = found {
                    break x;
                }
                k += 4096;
            };
            assert!(divides_by_gmp(m0, r, n, p0), "{} the root found", kind.name());
            let lo_p = from.max(p0.saturating_sub(span / 2));
            let hi_p = lo_p + span;
            let (lo, hi) = (r - half * step, r + half * step);
            let plan = plan_base(&target(0, 0), &ranged(kind, n, lo, hi)).unwrap();
            let mut s = BaseSieve::new(&plan);
            s.depth = lo_p;
            let st = s.sieve_to(kind, hi_p, 4).unwrap();
            let primes: Vec<u64> = if kind.members().len() == 1 {
                (lo_p.div_ceil(lm)..hi_p.div_ceil(lm)).into_par_iter().map(|k| k * lm + 1).filter(|&p| p >= lo_p && is_prime_u64(p)).collect()
            } else {
                (0..span / 2).into_par_iter().map(|i| (lo_p | 1) + 2 * i).filter(|&p| p < hi_p && is_prime_u64(p)).collect()
            };
            assert!(primes.contains(&p0) && primes.len() > 20, "{} {}", kind.name(), primes.len());
            let want: Vec<u64> = (0..plan.candidates)
                .into_par_iter()
                .map(|i| plan.b_of(i))
                .filter(|&b| !kind.members().iter().any(|&m| primes.iter().any(|&p| divides_by_gmp(m, b, n, p))))
                .collect();
            assert!(st.removed > 0 && !s.survivors().contains(&r), "{} from {from}: the stage removed nothing", kind.name());
            assert_eq!(s.survivors(), want, "{} from {from}", kind.name());
            let mut by_roots = BaseSieve::new(&plan);
            by_roots.depth = lo_p;
            by_roots.sieve_with(kind, hi_p, 4, RootPath::Roots).unwrap();
            assert_eq!(by_roots, s, "{} from {from}: the roots way", kind.name());
            eprintln!("deep stage {} n = {n} at {p0}: {} primes, {} of {} b removed", kind.name(), primes.len(), st.removed, plan.candidates);
        }
        let plan = plan_base(&target(0, 0), &ranged(&CYCLO, 6, 1_000_000, 1_000_400)).unwrap();
        let e = BaseSieve::new(&plan).sieve_to(&CYCLO, (1 << 62) + 1, 2).unwrap_err();
        assert!(e.contains("above 2^62"), "{e}");
    }

    /// The b removed for algebraic factors are exactly the odd perfect powers (gfermat; for cyclo-plus and the twin,
    /// powers c^k with k prime to 6), each member removed is composite by GMP, and a window without such b is
    /// untouched; a window of N₋ alone loses nothing.
    #[test]
    fn algebraic_factors_removed() {
        use crate::kind::base::{CYCLO_MINUS, CYCLO_PLUS};
        let is_power = |b: u64, ok: &dyn Fn(u32) -> bool| {
            (3..32u32).filter(|&k| ok(k)).any(|k| {
                let r = (b as f64).powf(1.0 / f64::from(k)).round() as u64;
                (r.saturating_sub(1)..=r + 1).any(|c| c >= 2 && c.checked_pow(k) == Some(b))
            })
        };
        let odd = |k: u32| k % 2 == 1;
        let prime6 = |k: u32| k % 2 == 1 && !k.is_multiple_of(3);
        for (kind, n, ok, lo, hi) in [
            (&GFERMAT, 3u32, &odd as &dyn Fn(u32) -> bool, 2u64, 400_000u64),
            (&CYCLO_PLUS, 3, &prime6, 2, 400_000),
            (&CYCLO, 3, &prime6, 2, 400_000),
            (&GFERMAT, 5, &odd, (1 << 30) - 2_000_000, 1 << 30),
        ] {
            let plan = plan_base(&target(0, 0), &ranged(kind, n, lo, hi)).unwrap();
            let mut s = BaseSieve::new(&plan);
            let removed = s.remove_algebraic(kind);
            let kept = s.survivors();
            let gone: Vec<u64> = (0..plan.candidates).map(|i| plan.b_of(i)).filter(|b| kept.binary_search(b).is_err()).collect();
            let want: Vec<u64> = (0..plan.candidates).map(|i| plan.b_of(i)).filter(|&b| is_power(b, ok)).collect();
            assert_eq!(gone, want, "{}", kind.name());
            assert_eq!(removed, want.len() as u64);
            assert!(!want.is_empty() || lo > 2, "{}", kind.name());
            for &b in &gone {
                let v = kind.members()[0].value(b, n);
                assert!(v.is_probably_prime(20) == rug::integer::IsPrime::No, "{} b = {b}", kind.name());
            }
            eprintln!("{} n = {n}: {} of {} b removed for algebraic factors", kind.name(), removed, plan.candidates);
        }
        let plan = plan_base(&target(0, 0), &ranged(&CYCLO_MINUS, 3, 2, 400_000)).unwrap();
        assert_eq!(BaseSieve::new(&plan).remove_algebraic(&CYCLO_MINUS), 0);
    }

    /// A sized plan: the level and band of a digit count, a window inside the band whose ends have those digits, and
    /// windows that never overlap and stay in the band.
    #[test]
    fn plans_by_digits_and_windows() {
        let spec = BaseSpec { kind: &GFERMAT, n: None, b_lo: None, b_hi: None };
        let p = plan_base(&target(40, 7), &spec).unwrap();
        assert_eq!(p.n, crate::kind::base::level_for(&GFERMAT, 40).unwrap());
        assert_eq!(p.digit_range, (40, 40));
        assert!(p.lo.is_multiple_of(2) && p.band.0 <= p.lo && p.hi <= p.band.1);
        assert_ne!(plan_base(&target(40, 8), &spec).unwrap().lo, p.lo);
        let mut seen = vec![(p.lo, p.hi)];
        for w in 1..6 {
            let Some(q) = p.window(w) else { break };
            assert!(q.lo.is_multiple_of(2) && q.band.0 <= q.lo && q.hi <= q.band.1);
            assert!(seen.iter().all(|&(a, b)| q.hi <= a || q.lo >= b), "window {w} overlaps");
            seen.push((q.lo, q.hi));
        }
        // With --n: that level.
        let q = plan_base(&target(60, 1), &BaseSpec { kind: &CYCLO, n: Some(5), b_lo: None, b_hi: None }).unwrap();
        assert_eq!((q.n, q.digit_range), (5, (60, 60)));
        assert!(plan_base(&target(0, 0), &BaseSpec { kind: &CYCLO, n: Some(5), b_lo: Some(10), b_hi: None }).is_err());
        assert!(plan_base(&target(0, 0), &ranged(&CYCLO, 1, 10, 20)).is_err(), "n = 1 is below the cyclotomic forms' least");
        assert_eq!(auto_depth(100), 1 << 20);
        // The ceiling is the sieves' limit, 2^62 (it was 2^40, reached at 102,400 digits).
        assert_eq!(auto_depth(204_800), 1 << 42);
        assert_eq!(auto_depth(1_000_000_000), 1 << 62);
    }

    /// A hunt whose test time was estimated from part of a test says so in its record (`t_test_estimated`, no
    /// samples); one timed by whole tests leaves the field out.
    #[test]
    fn record_says_when_the_test_time_was_estimated() {
        let results = temp_results("estimated_flag");
        for (budget, tag, want) in [(Some(0.0), "e", true), (None, "w", false)] {
            crate::autodevice::set_budget_for_test(budget);
            let mut cfg = config(ranged(&GFERMAT, 3, 2, 600), 0, tag, &results);
            cfg.max_tests = Some(2);
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            crate::autodevice::set_budget_for_test(None);
            let v = serde_json::to_value(&rec).unwrap();
            assert_eq!(v.get("t_test_estimated").and_then(|b| b.as_bool()).unwrap_or(false), want, "{tag}");
            assert_eq!(v.get("t_test_estimated").is_some(), want, "{tag}: the field is left out when false");
            assert_eq!(rec.t_test_samples.is_empty(), want, "{tag}: {:?}", rec.t_test_samples);
        }
        std::fs::remove_dir_all(&results).ok();
    }

    /// A hunt stopped by its test cap resumes to the same record as one run straight through, goes on into its next
    /// window when asked, and refuses a resume with other settings.
    #[test]
    fn resume_and_next_window() {
        let results = temp_results("resume");
        let (lo, hi, n) = (2u64, 600u64, 3u32);
        let in_first = gmp_finds(&GFERMAT, n, lo, hi).len() as u64;
        let mut cfg = config(ranged(&GFERMAT, n, lo, hi), 0, "r", &results);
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
        let w = &rec.windows[0];
        assert_eq!((w.range_lo, w.range_hi), (hi, hi + (hi - lo)));
        assert!(!results.join(&rec.sieve_file).exists(), "the first window's sieve file is removed");
        let later: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).filter(|&b| b >= hi).collect();
        let window_finds = gmp_finds(&GFERMAT, n, w.range_lo, w.range_hi);
        assert!(later.len() == 3 && later.iter().all(|b| window_finds.contains(b)), "{later:?}");
        // Straight through, with other threads and batch: the same finds at the same positions.
        let mut straight = config(ranged(&GFERMAT, n, lo, hi), 0, "s", &results);
        straight.next_window = Some(true);
        straight.twins = Some(in_first + 3);
        straight.threads = 2;
        let s = hunt(&straight, &AtomicBool::new(false)).unwrap();
        let key = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.index)).collect::<Vec<_>>();
        assert_eq!(key(&s), key(&rec));
        assert_eq!((s.next_index, s.tests_plus, s.fermat_prp), (rec.next_index, rec.tests_plus, rec.fermat_prp));
        // Another level on the same tag is refused, and so is another kind.
        let other = config(ranged(&GFERMAT, 4, lo, hi), 0, "r", &results);
        let e = hunt(&other, &AtomicBool::new(false)).unwrap_err();
        assert!(e.contains("other settings") && e.contains("n:"), "{e}");
        let other = config(ranged(&CYCLO, 3, lo, hi), 0, "r", &results);
        assert!(hunt(&other, &AtomicBool::new(false)).unwrap_err().contains("is a hunt of kind gfermat"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// For each kind, a hunt on the fast path (`--reduce vfft`) and one forced onto GMP (`--reduce generic`) give the
    /// same record (finds, their positions, digits and certificates, every count of tests) apart from times and the
    /// chain's own counts; on the fast path every first-member test of the +1 kinds ran in the chain and passed its
    /// Gerbicz check. The cyclo-minus kind has no fast path and stays on GMP.
    #[test]
    fn fast_and_gmp_hunts_agree() {
        if vsq::lanes(crate::fftsq::simd_in_use()).is_none() {
            eprintln!("fast_and_gmp_hunts_agree: no vector level here; skipped");
            return;
        }
        let cases: [(&'static BaseKind, u32, u64, u64); 4] = [
            (&GFERMAT, 7, 2, 6000),
            (&crate::kind::base::CYCLO_PLUS, 7, 2, 3000),
            (&crate::kind::base::CYCLO_MINUS, 7, 2, 1500),
            (&CYCLO, 7, 2, 40000),
        ];
        // The record without what may differ: times, threads' sessions, the chain's counts and the path that ran.
        let key = |r: &HuntRecord| {
            let mut v = serde_json::to_value(r).unwrap();
            let s = v["settings"].as_object_mut().unwrap();
            for f in ["reduce", "reduce_resolved", "chain"] {
                s.remove(f);
            }
            let o = v.as_object_mut().unwrap();
            for f in ["sessions", "test_seconds", "total_seconds", "sieve_seconds", "t_test", "t_test_samples", "gerbicz_checks",
                "gerbicz_failures", "fft_fallbacks", "max_fft_error", "sieve_stages"] {
                o.remove(f);
            }
            for t in o["twins"].as_array_mut().unwrap() {
                t.as_object_mut().unwrap().remove("seconds");
            }
            v
        };
        // A certificate without its time lines (found, seconds).
        let cert = |dir: &Path, name: &str| -> String {
            std::fs::read_to_string(dir.join(name)).unwrap().lines().filter(|l| !l.contains("seconds") && !l.starts_with("found =")).collect::<Vec<_>>().join("\n")
        };
        for (kind, n, lo, hi) in cases {
            let mut recs = Vec::new();
            for (tag, reduce) in [("gmp", Reduce::Generic), ("fast", Reduce::Vfft)] {
                let results = temp_results(&format!("agree_{}_{tag}", kind.name()));
                let mut cfg = config(ranged(kind, n, lo, hi), 0, "a", &results);
                cfg.reduce = reduce;
                let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
                recs.push((rec, results));
            }
            let ((g, gdir), (f, fdir)) = (&recs[0], &recs[1]);
            assert_eq!(key(g), key(f), "{}", kind.name());
            // Twins are rare: for cyclo, its N+ primes (tests of N-) show the fast verdicts at work.
            let enough = if kind.name() == "cyclo" { !g.twins.is_empty() && g.tests_minus >= 10 } else { g.twins.len() >= 3 };
            assert!(enough, "{}: {} finds, {} tests of N- is too few a test", kind.name(), g.twins.len(), g.tests_minus);
            for t in &g.twins {
                assert_eq!(cert(gdir, &t.cert), cert(fdir, &t.cert), "{} {}", kind.name(), t.cert);
            }
            assert_eq!((g.gerbicz_checks, g.fft_fallbacks), (0, 0));
            let fast = kind.members()[0] != BaseMember::CycloMinus;
            let want = if fast { f.first_tests() } else { 0 };
            assert_eq!((f.gerbicz_checks, f.gerbicz_failures, f.fft_fallbacks), (want, 0, 0), "{}", kind.name());
            assert_eq!(f.sessions[0].simd.starts_with("vfft"), fast, "{}", kind.name());
            // 0.5.0 (T57): the record says what ran: the reduction asked for, the path taken and its order of tests.
            let said = |r: &HuntRecord| (r.settings.reduce.clone(), r.settings.reduce_resolved.clone(), r.settings.chain.clone());
            let s = |a: &str, b: &str, c: &str| (a.to_string(), b.to_string(), c.to_string());
            assert_eq!(said(g), s("generic", "generic", "gmp"), "{}", kind.name());
            let want = if fast { s("vfft", "vfft", "checked") } else { s("vfft", "generic", "gmp") };
            assert_eq!(said(f), want, "{}", kind.name());
            for (_, d) in &recs {
                std::fs::remove_dir_all(d).ok();
            }
        }
    }

    /// A base device for the tests: GMP's Fermat test of every member, b and n it is asked, each call noted. With
    /// `minus_fails` every test of the −1 member of cyclo is an error (as a card that stops on a driver error).
    struct GmpDevice {
        calls: std::sync::Mutex<Vec<(BaseMember, usize)>>,
        minus_fails: bool,
        /// The device does not take the −1 member (as the card for b = 3 at n = 11).
        minus_refused: bool,
        /// Every test comes with a failed check (its verdict right, as a card that tested it again with GMP).
        failed_checks: bool,
    }

    impl crate::device::FermatDevice for GmpDevice {
        fn name(&self) -> String {
            "gmp-device".into()
        }
        fn accepts(&self, _form: &crate::family::Form) -> bool {
            false
        }
        fn fermat(&self, _forms: &[crate::family::Form]) -> Result<Vec<(crate::proof::FermatResult, ArithStats)>> {
            Err("not for K*2^m".into())
        }
        fn base(&self) -> Option<&dyn crate::device::BaseDevice> {
            Some(self)
        }
    }

    impl crate::device::BaseDevice for GmpDevice {
        fn base_name(&self) -> String {
            "gmp-device".into()
        }
        fn takes(&self, member: BaseMember, _b: u64, _n: u32) -> bool {
            !(self.minus_refused && member == BaseMember::CycloMinus)
        }
        fn batch(&self, _member: BaseMember, _n: u32) -> usize {
            8
        }
        fn fermat(&self, member: BaseMember, bs: &[u64], n: u32) -> Result<Vec<(bool, ArithStats)>> {
            self.calls.lock().unwrap().push((member, bs.len()));
            if self.minus_fails && member == BaseMember::CycloMinus && bs.len() == 1 {
                return Err("an injected error of the device".into());
            }
            let st = ArithStats { gerbicz_checks: 1, gerbicz_failures: u64::from(self.failed_checks), ..ArithStats::default() };
            Ok(bs.iter().map(|&b| (prp(&member.value(b, n)), st)).collect())
        }
    }

    /// On a device that takes every member (a card made for the base family), both members of cyclo and the one of
    /// cyclo-minus have their Fermat tests made there: the first members of every survivor, and the −1 member of
    /// cyclo after each proved +1 member. The finds, positions and counts are those of the processor's hunt with
    /// GMP, and the session counts every test the device made.
    #[test]
    fn device_takes_every_member() {
        let key = |r: &HuntRecord| {
            let mut v = serde_json::to_value(r).unwrap();
            let s = v["settings"].as_object_mut().unwrap();
            for f in ["reduce", "reduce_resolved", "chain"] {
                s.remove(f);
            }
            let o = v.as_object_mut().unwrap();
            for f in ["sessions", "test_seconds", "total_seconds", "sieve_seconds", "t_test", "t_test_samples", "gerbicz_checks",
                "gerbicz_failures", "fft_fallbacks", "max_fft_error", "sieve_stages", "device"] {
                o.remove(f);
            }
            for t in o["twins"].as_array_mut().unwrap() {
                t.as_object_mut().unwrap().remove("seconds");
            }
            v
        };
        for (kind, n, lo, hi) in [(&CYCLO, 7u32, 2u64, 20000u64), (&crate::kind::base::CYCLO_MINUS, 7, 2, 1500)] {
            let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: false };
            let rd = temp_results(&format!("dev_{}", kind.name()));
            let rg = temp_results(&format!("devgmp_{}", kind.name()));
            let on_dev = crate::search::hunt_with(&config(ranged(kind, n, lo, hi), 0, "d", &rd), &AtomicBool::new(false), Some(&dev)).unwrap();
            let mut cfg = config(ranged(kind, n, lo, hi), 0, "d", &rg);
            cfg.reduce = Reduce::Generic;
            let on_gmp = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            assert_eq!(key(&on_dev), key(&on_gmp), "{}", kind.name());
            let s = &on_dev.sessions[0];
            let later = if kind.members().len() == 2 { on_dev.tests_minus } else { 0 };
            // Every test of every member made on the device: the first members' and the later ones'.
            assert_eq!((s.card_tests, s.card_to_processor), (Some(on_dev.first_tests() + later), Some(0)), "{}", kind.name());
            // The record's check counts hold every member's tests (the device makes one check per test).
            assert_eq!(on_dev.gerbicz_checks, on_dev.first_tests() + later, "{}", kind.name());
            let calls = dev.calls.lock().unwrap();
            let of = |m: BaseMember| calls.iter().filter(|c| c.0 == m).map(|c| c.1 as u64).sum::<u64>();
            if kind.members().len() == 2 {
                assert!(later >= 10, "cyclo: {later} tests of N- is too few a test");
                // The trial batch of the new tag is one more call of the first member.
                assert!(of(BaseMember::CycloPlus) >= on_dev.first_tests());
                assert_eq!(of(BaseMember::CycloMinus), later);
            } else {
                assert!(on_dev.twins.len() >= 3);
                assert!(of(BaseMember::CycloMinus) >= on_dev.first_tests());
            }
            assert_eq!(on_gmp.sessions[0].card_tests, None);
            std::fs::remove_dir_all(&rd).ok();
            std::fs::remove_dir_all(&rg).ok();
        }
    }

    /// Record sizes: the start-up timing of a hunt (`time_tests` with GMP), of `--device auto` and `kt estimate`
    /// (`time_processor`, the path, then the processor's rate on the threads by
    /// [`crate::autodevice::measure_cpu`]) returns in seconds at about 300,000 digits (n = 16), where one whole test
    /// takes many minutes with GMP and with the program's own checked test; the times are then estimates, said so.
    /// A watchdog stops the test process if the timing runs on.
    #[test]
    fn startup_timing_is_bounded_at_record_size() {
        use crate::autodevice::{measure_cpu, watchdog, Work};
        let _dog = watchdog(120.0, "the base family's start-up timing at 300,000 digits");
        for kind in BASE_KINDS {
            let plan = plan_base(&target(0, 0), &ranged(kind, 16, 38_000, 38_400)).unwrap();
            let t0 = Instant::now();
            let gmp = median(&time_tests(&plan, BasePath::Gmp));
            let timed = time_processor(&plan, Reduce::Auto);
            let (path, _, per_test) = processor_path(&plan, Reduce::Auto, &timed).unwrap();
            let size = run_size(&plan, path) as f64;
            let cpu = measure_cpu(per_test * size, size, 4, Work { tests: Some(1 << 20), seconds: None }, &mut || rate_on_threads(&plan, path, 4));
            let secs = t0.elapsed().as_secs_f64();
            let name = kind.name();
            assert!(secs < 20.0, "{name}: the start-up timing took {secs:.1} s");
            assert!(gmp > 60.0, "{name}: a whole GMP test at {} digits takes minutes, not {gmp} s", plan.digit_range.0);
            assert!(per_test > 10.0, "{name}: {path:?} {per_test} s");
            assert!(cpu.source().contains("estimated"), "{name}: {cpu:?}");
        }
    }

    /// Record sizes: the processor's rate on all the hunt's threads (`rate_on_threads`, GMP and, where this processor
    /// runs it, the program's own checked test) returns in seconds at about 300,000 digits (n = 16), measured from
    /// parts of tests run on every thread at once. A watchdog stops the test process if it runs on.
    #[test]
    fn rate_on_threads_is_bounded_at_record_size() {
        let _dog = crate::autodevice::watchdog(150.0, "the base family's rate on the threads at 300,000 digits");
        for kind in BASE_KINDS {
            let plan = plan_base(&target(0, 0), &ranged(kind, 16, 38_000, 38_400)).unwrap();
            let paths = if fast_takes_plan(&plan) { vec![BasePath::Gmp, BasePath::Fast] } else { vec![BasePath::Gmp] };
            for path in paths {
                let t0 = Instant::now();
                let r = rate_on_threads(&plan, path, 4);
                let secs = t0.elapsed().as_secs_f64();
                assert!(secs < 20.0, "{} {path:?}: the rate on the threads took {secs:.1} s", kind.name());
                assert!(r > 0.0 && r < 4.0 / 10.0, "{} {path:?}: 4 threads make far less than a test in 10 s at this size: {r}", kind.name());
            }
        }
    }

    /// Where both are cheap (n = 10, about 3,400 digits), the rate on 4 threads from parts of tests is within a
    /// factor of 2 either way of the rate from whole tests (or groups) on 4 threads, for GMP and the program's own
    /// checked test (the best of two of each, as another program may share the processor).
    #[test]
    fn rate_from_parts_matches_whole_tests_on_threads() {
        for kind in BASE_KINDS {
            let plan = plan_base(&target(0, 0), &ranged(kind, 10, 2000, 2100)).unwrap();
            let paths = if fast_takes_plan(&plan) { vec![BasePath::Gmp, BasePath::Fast] } else { vec![BasePath::Gmp] };
            for path in paths {
                let best = |f: &dyn Fn() -> f64| f().max(f());
                let whole = best(&|| rate_on_threads_whole(&plan, path, 4));
                let parts = best(&|| rate_on_threads_parts(&plan, path, 4));
                let r = parts / whole;
                assert!((0.5..=2.0).contains(&r), "{} {path:?}: {parts:.3} tests/s from parts against {whole:.3} from whole tests", kind.name());
            }
        }
    }

    /// The estimates from part of a test against whole tests where both are cheap (n = 10, about 3,400 digits, a
    /// whole test or group under a second): for GMP's test and the program's own checked test (where this processor
    /// runs it) the least of three estimates within a factor of 2 either way of the least of two whole runs (the least
    /// of each, as another program may share the processor).
    #[test]
    fn estimate_matches_a_whole_test() {
        let least = |f: &dyn Fn()| {
            (0..2)
                .map(|_| {
                    let t = Instant::now();
                    f();
                    t.elapsed().as_secs_f64()
                })
                .fold(f64::INFINITY, f64::min)
        };
        for kind in BASE_KINDS {
            let plan = plan_base(&target(0, 0), &ranged(kind, 10, 2000, 2100)).unwrap();
            let m = kind.members()[0];
            let v = m.value(plan.b_of(0), plan.n);
            let whole = least(&|| {
                let _ = prp(&v);
            });
            let est = (0..3).map(|_| estimate_gmp(&v)).min_by(|a, b| a.seconds.total_cmp(&b.seconds)).unwrap();
            let r = est.seconds / whole;
            assert!((0.5..=2.0).contains(&r), "{} GMP: estimate {:.4} s ({}) against a whole test of {whole:.4} s", kind.name(), est.seconds, est.words());
            if fast_takes_plan(&plan) {
                let bs: Vec<u64> = (0..run_size(&plan, BasePath::Fast)).map(|i| plan.b_of(i)).collect();
                let whole = least(&|| {
                    fermat_checked(m, &bs, plan.n).unwrap();
                });
                let est = (0..3).map(|_| estimate_fast(m, &bs, plan.n).unwrap()).min_by(|a, b| a.seconds.total_cmp(&b.seconds)).unwrap();
                let r = est.seconds / whole;
                assert!((0.5..=2.0).contains(&r), "{} fast: estimate {:.4} s ({}) against a whole group of {whole:.4} s", kind.name(), est.seconds, est.words());
            }
        }
    }

    /// 0.8.0, `--device auto`: the choice handed in by `kt hunt` goes into the session and into the record of the tag it
    /// made (the card's, with the device; then a resume on the processor by its own choice, which only its session
    /// keeps); the finds are those of the processor's hunt with GMP.
    /// 0.8.0: the processor's times `--device auto` took are used by the hunt, not taken again: its `t_test` is
    /// their median, its path the one [`processor_path`] gives from them (GMP or the program's own checked test), and
    /// the cost rule's V that path's time.
    #[test]
    fn handed_times_are_used() {
        let plan = plan_base(&target(0, 0), &ranged(&GFERMAT, 7, 2, 400)).unwrap();
        let mut cases = vec![(Some(1.0), "generic", 0.0005)];
        if fast_takes_plan(&plan) {
            cases.push((Some(0.000001), "vfft", 0.000001));
        }
        for (i, (fast, path, v)) in cases.into_iter().enumerate() {
            let rd = temp_results(&format!("handed{i}"));
            let mut cfg = config(ranged(&GFERMAT, 7, 2, 400), 0, "t", &rd);
            cfg.depth = DepthRule::Auto;
            cfg.base_timed = Some(BaseTimed { gmp: vec![0.0004, 0.0005, 0.0006], fast, ..Default::default() });
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            assert_eq!((rec.t_test, rec.sieve_value, rec.settings.reduce_resolved.as_str()), (0.0005, Some(v), path), "{fast:?}");
            assert_eq!(processor_path(&plan, Reduce::Special, cfg.base_timed.as_ref().unwrap()).unwrap().2, v);
            std::fs::remove_dir_all(&rd).ok();
        }
    }

    #[test]
    fn auto_choice_is_recorded() {
        let kind = &crate::kind::base::CYCLO_MINUS;
        let rg = temp_results("autogmp");
        let mut g = config(ranged(kind, 7, 2, 1500), 0, "d", &rg);
        g.reduce = Reduce::Generic;
        let on_gmp = hunt(&g, &AtomicBool::new(false)).unwrap();
        assert_eq!((on_gmp.device_choice.as_ref(), on_gmp.sessions[0].device_choice.as_ref()), (None, None));
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: false };
        let rd = temp_results("autodev");
        let mut cfg = config(ranged(kind, 7, 2, 1500), 0, "d", &rd);
        let card = crate::autodevice::test_choice(500.0, 20.0);
        cfg.max_tests = Some(on_gmp.first_tests() / 2);
        cfg.device_choice = Some(card.clone());
        let first = crate::search::hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!((first.device_choice.as_ref(), first.sessions[0].device_choice.as_ref()), (Some(&card), Some(&card)));
        let proc = crate::autodevice::test_choice(1.0, 700.0);
        cfg.max_tests = None;
        cfg.device_choice = Some(proc.clone());
        let done = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!((done.device_choice.as_ref(), done.sessions[1].device_choice.as_ref()), (Some(&card), Some(&proc)));
        let ks = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.m)).collect::<Vec<_>>();
        assert_eq!(ks(&done), ks(&on_gmp));
        assert_eq!((done.tests_minus, done.tests_plus), (on_gmp.tests_minus, on_gmp.tests_plus));
        std::fs::remove_dir_all(&rd).ok();
        std::fs::remove_dir_all(&rg).ok();
    }

    /// 0.8.0: with the card's batch trial in the config, a new tag takes its test time from the trial's rate and makes
    /// no batch of real tests to time it (0.7.0 made one more call of the first member, up to a whole batch, whose
    /// results were thrown away).
    #[test]
    fn card_test_time_from_the_trial() {
        let kind = &crate::kind::base::CYCLO_MINUS;
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: false };
        let rd = temp_results("trialrate");
        let mut cfg = config(ranged(kind, 7, 2, 1500), 0, "d", &rd);
        cfg.depth = DepthRule::Auto;
        cfg.device_report =
            Some(crate::device::DeviceReport { name: "gmp-device".into(), batch: 8, arith: String::new(), trial: vec![(8, 50.0)], tests_per_second: 50.0 });
        let rec = crate::search::hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!(rec.t_test, 1.0 / 50.0);
        assert_eq!(rec.sieve_value, Some(crate::costdepth::card_value(50.0, cfg.threads)), "V: the card's seconds per test times the threads");
        let made: u64 = dev.calls.lock().unwrap().iter().map(|c| c.1 as u64).sum();
        assert_eq!(made, rec.first_tests(), "only the hunt's own tests are made");
        std::fs::remove_dir_all(&rd).ok();
    }

    /// The test time the cost rule weighs is that of the path that will run: with `--reduce vfft` the fast path's,
    /// timed, not GMP's (given here as an impossible 1000 s); with `--reduce generic` GMP's as given.
    #[test]
    fn the_value_is_the_time_of_the_path_taken() {
        let plan = plan_base(&target(0, 0), &ranged(&GFERMAT, 10, 1000, 1200)).unwrap();
        if !fast_takes_plan(&plan) {
            eprintln!("skipped: the fast path does not take the window on this processor");
            return;
        }
        let (p, _, secs) = choose_path_timed(&plan, Reduce::Vfft, 1000.0).unwrap();
        assert_eq!(p, BasePath::Fast);
        assert!(secs > 0.0 && secs < 1.0, "{secs}");
        let (p, _, secs) = choose_path_timed(&plan, Reduce::Generic, 1000.0).unwrap();
        assert_eq!((p, secs), (BasePath::Gmp, 1000.0));
    }

    /// A card without a trial's rate is timed on one group of its tests, called twice: the first call builds the
    /// kernels for the group's lanes (seconds on a real card), only the second is timed. So the hunt makes its own
    /// tests and two groups more, the groups of the window's first b.
    #[test]
    fn card_timing_leaves_out_the_build() {
        let kind = &crate::kind::base::CYCLO_MINUS;
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: false };
        let rd = temp_results("cardwarm");
        let cfg = config(ranged(kind, 7, 2, 1500), 0, "d", &rd);
        assert!(cfg.device_report.is_none());
        let rec = crate::search::hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        let calls = dev.calls.lock().unwrap().clone();
        let group = 8.min(crate::costdepth::CARD_TIMING);
        assert_eq!(&calls[..2], &[(BaseMember::CycloMinus, group), (BaseMember::CycloMinus, group)], "{calls:?}");
        let made: u64 = calls.iter().map(|c| c.1 as u64).sum();
        assert_eq!(made, rec.first_tests() + 2 * group as u64);
        std::fs::remove_dir_all(&rd).ok();
    }

    /// The most tests the card's trial is sized for: the window, a cap on tests, a target of finds.
    #[test]
    fn tests_ahead_of_a_hunt() {
        let plan = plan_base(&target(0, 0), &ranged(&CYCLO, 11, 20_000, 21_000)).unwrap();
        assert_eq!(tests_ahead(&plan, None, None), 1000);
        assert_eq!(tests_ahead(&plan, Some(1), Some(40)), 40);
        let small = plan_base(&target(0, 0), &ranged(&GFERMAT, 3, 2, 600)).unwrap();
        let per = GFERMAT.tests_per_find(3, small.ln_n, 1 << 16).ceil() as u64;
        assert_eq!(tests_ahead(&small, Some(1), None), per.min(small.candidates));
        assert!(tests_ahead(&small, Some(1), None) < small.candidates);
    }

    /// `--depth auto` (0.8.0) runs the cost rule's stages from 2^16, doubling, says so in the record, and finds what
    /// GMP finds over the whole range; two fixed depths over the whole range find the same.
    #[test]
    fn cost_rule_and_whole_range_finds() {
        for (kind, n, lo, hi) in [(&crate::kind::base::CYCLO_MINUS, 7u32, 2u64, 1500u64), (&GFERMAT, 4, 2, 4000)] {
            let want = gmp_finds(kind, n, lo, hi);
            let mut finds = Vec::new();
            for (i, depth) in [DepthRule::Auto, DepthRule::Fixed(1 << 12), DepthRule::Fixed(1 << 24)].into_iter().enumerate() {
                let rd = temp_results(&format!("cost_{}_{i}", kind.name()));
                let mut cfg = config(ranged(kind, n, lo, hi), 0, "c", &rd);
                cfg.depth = depth;
                let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
                crate::costdepth::assert_stage_survivors(&rec, &format!("{} {depth:?}", kind.name()));
                if depth == DepthRule::Auto {
                    assert_eq!(rec.sieve_stages[0].to_p, crate::costdepth::COST_START);
                    for w in rec.sieve_stages.windows(2) {
                        assert_eq!(w[1].to_p, 2 * w[0].to_p);
                    }
                    assert!(rec.depth_rule.starts_with(crate::costdepth::COST_RULE), "{}", rec.depth_rule);
                    assert!(rec.sieve_stages.iter().all(|s| s.value_factor.is_some()));
                    assert!(rec.sieve_value.is_some_and(|v| v > 0.0 && v == rec.t_test), "{:?} against {}", rec.sieve_value, rec.t_test);
                } else {
                    assert_eq!(rec.sieve_stages.len(), 1);
                    assert_eq!(rec.sieve_value, None);
                }
                let mut got: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).collect();
                got.sort_unstable();
                finds.push(got);
                std::fs::remove_dir_all(&rd).ok();
            }
            assert!(want.len() >= 3, "{}: {} finds is too few a test", kind.name(), want.len());
            for f in &finds {
                assert_eq!(f, &want, "{}", kind.name());
            }
        }
    }

    /// A record written under the fixed rule of 0.7.0 (`--depth auto`, depth 2^20) resumes with that depth, and its
    /// next window is sieved to it: the cost rule is not applied to it.
    #[test]
    fn old_record_resumes_unchanged() {
        let results = temp_results("oldrule");
        let (lo, hi, n) = (2u64, 600u64, 3u32);
        let in_first = gmp_finds(&GFERMAT, n, lo, hi).len() as u64;
        let mut cfg = config(ranged(&GFERMAT, n, lo, hi), 0, "o", &results);
        cfg.depth = DepthRule::Fixed(auto_depth(plan_base(&target(0, 0), &ranged(&GFERMAT, n, lo, hi)).unwrap().digit_range.0));
        cfg.max_tests = Some(5);
        let first = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(first.depth, 1 << 20);
        // Made into a record of 0.7.0's `--depth auto`.
        let path = results.join("o.json");
        let mut v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        v["settings"]["depth"] = "auto".into();
        v["depth_rule"] = AUTO_DEPTH_RULE.into();
        std::fs::write(&path, serde_json::to_string_pretty(&v).unwrap()).unwrap();
        cfg.depth = DepthRule::Auto;
        cfg.max_tests = None;
        cfg.next_window = Some(true);
        cfg.twins = Some(in_first + 1);
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!(rec.depth_rule, AUTO_DEPTH_RULE);
        assert!(crate::costdepth::is_old_rule(&rec.depth_rule));
        assert_eq!((rec.depth, rec.sieve_stages.len()), (1 << 20, 1));
        assert_eq!(rec.windows.len(), 1);
        assert_eq!(rec.windows[0].depth, 1 << 20);
        std::fs::remove_dir_all(&results).ok();
    }

    /// A record made under the cost rule (on a mock card whose trial gives 50 tests/s, so V is set, not timed)
    /// resumes with its depth, its stages, its rule and its V, sieves nothing again for its first window, and
    /// sieves its next window to the first window's depth.
    #[test]
    fn cost_rule_record_resumes_and_goes_on() {
        let results = temp_results("newrule");
        let (lo, hi, n) = (2u64, 600u64, 3u32);
        let in_first = gmp_finds(&GFERMAT, n, lo, hi).len() as u64;
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: false };
        let mut cfg = config(ranged(&GFERMAT, n, lo, hi), 0, "c", &results);
        cfg.depth = DepthRule::Auto;
        cfg.device_report =
            Some(crate::device::DeviceReport { name: "gmp-device".into(), batch: 8, arith: String::new(), trial: vec![(8, 50.0)], tests_per_second: 50.0 });
        cfg.max_tests = Some(5);
        let first = crate::search::hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert!(first.depth_rule.starts_with(crate::costdepth::COST_RULE));
        assert_eq!(first.sieve_value, Some(crate::costdepth::card_value(50.0, cfg.threads)));
        assert!(first.depth >= crate::costdepth::COST_START && first.first_tests() == 5);
        cfg.max_tests = None;
        cfg.next_window = Some(true);
        cfg.twins = Some(in_first + 1);
        let rec = crate::search::hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!((&rec.depth_rule, rec.depth, &rec.sieve_stages, rec.sieve_value), (&first.depth_rule, first.depth, &first.sieve_stages, first.sieve_value));
        assert!(rec.first_tests() > first.first_tests(), "the tests went on");
        assert_eq!(rec.windows.len(), 1, "a next window was begun");
        assert_eq!(rec.windows[0].depth, first.depth, "sieved to the first window's depth");
        std::fs::remove_dir_all(&results).ok();
    }

    /// A device error on a test of the −1 member of cyclo (one b per call) does not stop the hunt: that number is
    /// tested with GMP and counted as handed to the processor. The finds and counts are the processor's hunt's.
    #[test]
    fn device_error_on_the_minus_member_falls_back_to_gmp() {
        let (n, lo, hi) = (7u32, 2u64, 20000u64);
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: true, minus_refused: false, failed_checks: false };
        let rd = temp_results("devfail_cyclo");
        let rg = temp_results("devfailgmp_cyclo");
        let on_dev = crate::search::hunt_with(&config(ranged(&CYCLO, n, lo, hi), 0, "d", &rd), &AtomicBool::new(false), Some(&dev))
            .expect("the hunt goes on after the device's error");
        let mut cfg = config(ranged(&CYCLO, n, lo, hi), 0, "d", &rg);
        cfg.reduce = Reduce::Generic;
        let on_gmp = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        assert_eq!((on_dev.twins.len(), on_dev.tests_minus, on_dev.minus_primes), (on_gmp.twins.len(), on_gmp.tests_minus, on_gmp.minus_primes));
        let later = on_dev.tests_minus;
        assert!(later >= 10, "{later}");
        let s = &on_dev.sessions[0];
        assert_eq!((s.card_tests, s.card_to_processor), (Some(on_dev.first_tests()), Some(later)));
        assert_eq!(on_dev.gerbicz_checks, on_dev.first_tests(), "no checks counted for the failed calls");
        std::fs::remove_dir_all(&rd).ok();
        std::fs::remove_dir_all(&rg).ok();
    }

    /// A device that takes the +1 member of cyclo but not the −1 member (the card at b = 3, n = 11): each −1 test
    /// after a proved +1 member runs with GMP and counts as handed to the processor; the finds are GMP's.
    #[test]
    fn device_refusing_the_minus_member() {
        let (n, lo, hi) = (7u32, 2u64, 20000u64);
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: true, failed_checks: false };
        let rd = temp_results("devrefuse_cyclo");
        let on_dev = crate::search::hunt_with(&config(ranged(&CYCLO, n, lo, hi), 0, "d", &rd), &AtomicBool::new(false), Some(&dev)).unwrap();
        let later = on_dev.tests_minus;
        assert!(later >= 10, "{later}");
        let s = &on_dev.sessions[0];
        assert_eq!((s.card_tests, s.card_to_processor), (Some(on_dev.first_tests()), Some(later)));
        assert!(dev.calls.lock().unwrap().iter().all(|c| c.0 == BaseMember::CycloPlus));
        assert_eq!(on_dev.gerbicz_checks, on_dev.first_tests());
        std::fs::remove_dir_all(&rd).ok();
    }

    /// 0.5.0 (T57): the path of the tests is chosen again in every session, so a record made with GMP (as every
    /// record before 0.5.0 says, "generic" and "gmp") resumes with the program's own checked test and then says so;
    /// a resume with GMP says GMP again. The other settings are still compared.
    #[test]
    fn base_record_says_the_path_of_its_last_session() {
        if vsq::lanes(crate::fftsq::simd_in_use()).is_none() {
            eprintln!("base_record_says_the_path_of_its_last_session: no vector level here; skipped");
            return;
        }
        let results = temp_results("path_resume");
        let said = |r: &HuntRecord| (r.settings.reduce.clone(), r.settings.reduce_resolved.clone(), r.settings.chain.clone());
        let s = |a: &str, b: &str, c: &str| (a.to_string(), b.to_string(), c.to_string());
        let run = |reduce: Reduce, finds: u64| {
            let mut cfg = config(ranged(&GFERMAT, 7, 2, 6000), 0, "p", &results);
            cfg.reduce = reduce;
            cfg.twins = Some(finds);
            hunt(&cfg, &AtomicBool::new(false))
        };
        let a = run(Reduce::Generic, 1).unwrap();
        assert_eq!(said(&a), s("generic", "generic", "gmp"));
        let b = run(Reduce::Vfft, 2).unwrap();
        assert_eq!((b.twins.len(), said(&b)), (2, s("vfft", "vfft", "checked")));
        assert!(b.sessions[1].simd.starts_with("vfft"), "{:?}", b.sessions);
        let c = run(Reduce::Generic, 3).unwrap();
        assert_eq!((c.twins.len(), said(&c)), (3, s("generic", "generic", "gmp")));
        // Another range under the same tag is still refused.
        let mut cfg = config(ranged(&GFERMAT, 7, 2, 7000), 0, "p", &results);
        cfg.twins = Some(4);
        assert!(hunt(&cfg, &AtomicBool::new(false)).unwrap_err().contains("other settings"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// Rough timing, not a test of speed: the sieve stage of one window against the reference, survivors compared.
    #[test]
    #[ignore = "timing: cargo test -p kt-core --release -- --ignored --nocapture sieve_timing"]
    fn sieve_timing_base() {
        let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
        for (kind, n, lo, hi, depth) in [
            (&GFERMAT, 17u32, 43_000_000u64, 43_000_760u64, 1u64 << 34),
            (&CYCLO, 13, 100_000_000, 100_002_000, 1 << 32),
        ] {
            let plan = plan_base(&target(0, 0), &ranged(kind, n, lo, hi)).unwrap();
            let mut r = BaseSieve::new(&plan);
            let tr = r.sieve_to_reference(kind, depth, threads).unwrap().seconds;
            let mut s = BaseSieve::new(&plan);
            let ts = s.sieve_to(kind, depth, threads).unwrap().seconds;
            assert_eq!(s, r);
            eprintln!("timing {} n={n} {} b to 2^{}: reference {tr:.2} s, new {ts:.2} s, {threads} threads", kind.name(), plan.candidates, depth.ilog2());
        }
    }

    /// The sieve file round-trips, and a damaged one is refused.
    #[test]
    fn sieve_file_round_trip() {
        let results = temp_results("sievefile");
        let plan = plan_base(&target(0, 0), &ranged(&CYCLO, 3, 2, 5000)).unwrap();
        let mut s = BaseSieve::new(&plan);
        s.sieve_to(&CYCLO, 1 << 12, 2).unwrap();
        let path = results.join("x.sieve");
        s.save(&path).unwrap();
        let back = BaseSieve::load(&path).unwrap();
        assert_eq!(back, s);
        assert!(back.fits(&plan));
        let mut bytes = std::fs::read(&path).unwrap();
        let last = bytes.len() - 1;
        bytes[last] ^= 1;
        std::fs::write(&path, &bytes).unwrap();
        assert!(BaseSieve::load(&path).unwrap_err().contains("checksum"));
        std::fs::remove_dir_all(&results).ok();
    }

    /// 0.8.0 review: a card whose checks fail on every test stops the hunt by the rule of the K*2^m hunts (three
    /// numbers in a row) with an error that says the device is not reliable; every find recorded before it is proved.
    #[test]
    fn failed_checks_of_the_card_stop_the_hunt() {
        let kind = &crate::kind::base::CYCLO_MINUS;
        let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()), minus_fails: false, minus_refused: false, failed_checks: true };
        let rd = temp_results("devchecks");
        let e = crate::search::hunt_with(&config(ranged(kind, 7, 2, 1500), 0, "d", &rd), &AtomicBool::new(false), Some(&dev))
            .expect_err("failed checks stop the hunt");
        assert!(e.contains("3 numbers in a row") && e.contains("not reliable"), "{e}");
        let rec = read_record(&rd.join("d.json")).unwrap();
        assert!(rec.status.starts_with("error") && rec.next_index >= 3, "{} {}", rec.status, rec.next_index);
        assert!(rec.twins.iter().all(|t| t.status == "proven"));
        std::fs::remove_dir_all(&rd).ok();
    }
}
