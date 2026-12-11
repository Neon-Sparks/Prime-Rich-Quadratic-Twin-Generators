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
//! a member). **Depth rule** (a simple fixed rule, not the measured cost rule of K·2^m hunts, which needs the fast
//! arithmetic's timing to be worth its while): `--depth auto` sieves to B = 2^20·(D/100)², kept within [2^20, 2^40]
//! (D the digits of the window's first b); GMP's test time grows about as D², and so does the depth at which a removed
//! b saves what the sieve spends on it. `--depth B` sieves to B. Every window is sieved to the depth of the first.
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
use crate::kind::base_proof::{prove_find, prove_member, prp, MemberProof, Verdict};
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

/// The depth of `--depth auto`: 2^20·(D/100)², within [2^20, 2^40] (see the module notes).
pub fn auto_depth(digits: u64) -> u64 {
    let d = digits as f64 / 100.0;
    ((1u64 << 20) as f64 * d * d).clamp((1u64 << 20) as f64, (1u64 << 40) as f64) as u64
}

/// The rule of `--depth auto` in words, for the record.
pub const AUTO_DEPTH_RULE: &str = "fixed rule of the base family: B = 2^20 x (D/100)^2 within [2^20, 2^40], D the \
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
        // The guard: indices below g have a member below `to`, and are left alone.
        let g = self.guard(kind, to);
        let (lo, step, n) = (self.lo, self.step, self.n);
        let before = count_ones(&self.bits);
        let atoms: Vec<AtomicU64> = self.bits.iter().map(|&w| AtomicU64::new(w)).collect();
        for_each_prime(self.depth.max(3), to, threads, |p| {
            for m in kind.members() {
                if !m.admits(p, n) {
                    continue;
                }
                // b = lo + step·i ≡ r (mod p): i ≡ (r − lo)·step^(−1).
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
    /// those that ran on the processor (outside its bound, or its check failed and GMP decided).
    pub later_on_device: u64,
    pub later_to_processor: u64,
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
                    Some(d) if d.takes(m, b, n) => {
                        let (p, st) = d.fermat(m, &[b], n)?.pop().ok_or("the device gave no verdict")?;
                        if st.gerbicz_failures == 0 && st.fft_fallbacks == 0 {
                            out.later_on_device += 1;
                        } else {
                            out.later_to_processor += 1;
                        }
                        p
                    }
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

/// Seconds per Fermat test of the first member on the window's first b (one thread): with GMP on each of the
/// first 3 b; with the fast path one group of as many b as the lanes, its time divided among them.
pub fn time_tests(plan: &BasePlan, path: BasePath) -> Vec<f64> {
    let m = plan.kind.members()[0];
    let count = match path {
        BasePath::Gmp => 3,
        BasePath::Fast => vsq::lanes(crate::fftsq::simd_in_use()).unwrap_or(1) as u64,
    };
    let bs: Vec<u64> = (0..plan.candidates.min(count)).map(|i| plan.b_of(i)).collect();
    match path {
        BasePath::Gmp => bs
            .iter()
            .map(|&b| {
                let v = m.value(b, plan.n);
                let t = Instant::now();
                let _ = prp(&v);
                t.elapsed().as_secs_f64()
            })
            .collect(),
        BasePath::Fast => {
            let t = Instant::now();
            let _ = fermat_checked(m, &bs, plan.n);
            vec![t.elapsed().as_secs_f64() / bs.len() as f64]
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
        Reduce::Generic => Ok((BasePath::Gmp, "GMP, as asked (--reduce generic)".into())),
        Reduce::Fft => Err(format!("kind {}: --reduce takes auto, vfft (the program's own checked test) or generic (GMP)", plan.kind.name())),
        _ if !takes => Ok((BasePath::Gmp, no_fast())),
        Reduce::Vfft => Ok((BasePath::Fast, "the program's own checked test, as asked (--reduce vfft)".into())),
        _ => {
            let fast = median(&time_tests(plan, BasePath::Fast));
            Ok(if fast < gmp_seconds {
                (BasePath::Fast, format!("the program's own checked test: {fast:.6} s per test against {gmp_seconds:.6} s with GMP"))
            } else {
                (BasePath::Gmp, format!("GMP: {gmp_seconds:.6} s per test against {fast:.6} s with the program's own checked test"))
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

/// The line that says plainly where the tests run and how the finds are proved (`kt prove` uses GMP throughout).
pub fn path_line(kind: &BaseKind) -> String {
    format!(
        "kind {} runs on the processor only: a Fermat test to base 3 of {} (with GMP, or in a hunt with the \
         program's own checked test where it takes the size, any failed check repeated with GMP), then each probable prime proved \
         with GMP by {}, and every {} gets a certificate that is re-checked",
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
        // The test time of a new tag: three GMP tests, or on a card one batch of the card's tests (whose first b it
        // takes) per test, so that a card hunt does not wait minutes on GMP at large n before it starts.
        let m = kind.members()[0];
        let on_card: Vec<u64> = card.map_or_else(Vec::new, |d| {
            (0..plan.candidates.min(d.batch(m, plan.n) as u64)).map(|i| plan.b_of(i)).filter(|&b| d.takes(m, b, plan.n)).collect()
        });
        let (t_samples, timed_on) = match card {
            Some(d) if !on_card.is_empty() => {
                let t = Instant::now();
                d.fermat(m, &on_card, plan.n).map_err(|e| format!("graphics card {}: {e}", d.base_name()))?;
                (vec![t.elapsed().as_secs_f64() / on_card.len() as f64], "the card, per test of a batch")
            }
            _ => (time_tests(&plan, BasePath::Gmp), "GMP"),
        };
        let t_test = median(&t_samples);
        say(&format!("[{}] t_test = {t_test:.6} s (median of {t_samples:?}, {timed_on})", cfg.tag));
        let depth = match cfg.depth {
            DepthRule::Fixed(b) => b,
            DepthRule::Auto => auto_depth(plan.digit_range.0),
        };
        if let Some(p) = &cfg.progress {
            p.stage("sieving");
        }
        let ts = Instant::now();
        let mut sieve = BaseSieve::new(&plan);
        let stats = sieve.sieve_to(kind, depth, cfg.threads)?;
        let stage = StageRec::of(&stats, cfg.threads, count_ones(&sieve.bits));
        say(&format!("[{}] {}", cfg.tag, stage.line_of("b")));
        emit("sieve", sieve_fields(&stage, 1, &DepthRule::Fixed(depth), 0));
        let sieve_file = window_sieve_file(&cfg.tag, 0);
        sieve.save(&cfg.results.join(&sieve_file))?;
        let survivors = count_ones(&sieve.bits);
        let rec = HuntRecord {
            format: "kt-hunt-2".into(),
            tag: cfg.tag.clone(),
            settings: settings.clone(),
            k_label: None,
            depth_rule: match cfg.depth {
                DepthRule::Auto => AUTO_DEPTH_RULE.into(),
                DepthRule::Fixed(b) => format!("fixed: sieve straight to B = {b}"),
            },
            threads: cfg.threads,
            twins_target: cfg.twins,
            pair_digits: [plan.digit_range.0, plan.digit_range.1],
            candidates: plan.candidates,
            sieve_file,
            sieve_stages: vec![stage],
            depth: sieve.depth(),
            sieve_seconds: ts.elapsed().as_secs_f64(),
            t_test,
            t_test_samples: t_samples,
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
            windows: Vec::new(),
        };
        say(&format!(
            "[{}] depth {}: {survivors} survivors of {}, expected {:.0} tests per {one}",
            cfg.tag, rec.depth, plan.candidates, rec.expected_tests_per_twin
        ));
        emit(
            "sieve_done",
            serde_json::json!({
                "window": 0,
                "depth": rec.depth,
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
    // The path of this session (the record does not depend on it: see `test_group`). On a card the b it does not
    // take go to the processor's checked test where that takes them, else to GMP.
    let (path, why) = match card {
        Some(d) => (
            BasePath::Fast,
            format!("the graphics card {} (exact arithmetic, checked), the b it does not take on the processor", d.base_name()),
        ),
        None => choose_path(&plan, cfg.reduce, rec.t_test)?,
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
                if out.proofs.len() < kind.members().len() {
                    continue;
                }
                let name = format!("{}_{b}_{}.cert", cfg.tag, plan.n);
                match prove_find(kind, b, plan.n, &out.proofs, out.seconds, &certs.join(&name)) {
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
        let stats = sieve.sieve_to(kind, rec.depth, cfg.threads)?;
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
        assert_eq!(auto_depth(1_000_000_000), 1 << 40);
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

    /// A base device for the tests: GMP's Fermat test of every member, b and n it is asked, each call noted.
    struct GmpDevice {
        calls: std::sync::Mutex<Vec<(BaseMember, usize)>>,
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
        fn takes(&self, _member: BaseMember, _b: u64, _n: u32) -> bool {
            true
        }
        fn batch(&self, _member: BaseMember, _n: u32) -> usize {
            8
        }
        fn fermat(&self, member: BaseMember, bs: &[u64], n: u32) -> Result<Vec<(bool, ArithStats)>> {
            self.calls.lock().unwrap().push((member, bs.len()));
            Ok(bs.iter().map(|&b| (prp(&member.value(b, n)), ArithStats { gerbicz_checks: 1, ..ArithStats::default() })).collect())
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
            let dev = GmpDevice { calls: std::sync::Mutex::new(Vec::new()) };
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
}
