//! The card's pre-hunt check, its rate trial and the words of its arithmetic for a hunt of the sparse or spiral
//! family, on the path each of the hunt's numbers really takes: the three-term path (`crate::sparse`) for the sparse
//! kinds' numbers inside its bound, the base-z path (`crate::spiral`) for the spiral kinds' numbers it takes, and the
//! general engine (`crate::general`) for the rest. The numbers are routed exactly as
//! [`crate::general::GeneralCardDevice`] routes them ([`crate::general::fermat3_routed`],
//! [`crate::general::half_power_routed`], [`crate::general::third_power_routed`]).

use crate::card::Card;
use crate::general::{
    against_gmp, choose, fermat3_routed, general_batch, half_power_routed, third_power_routed, DigitFault, GeneralChain, PowerChain, D_MIN,
    GENERAL_WHOLE_TEST_FACTOR, HUNT_BASE_MAX, W_MAX,
};
use crate::{sparse, spiral};
use kt_core::device::DeviceReport;
use rug::Integer;
use std::collections::BTreeMap;

pub type Result<T> = std::result::Result<T, String>;

/// The test a hunt makes on the card: the spiral kinds' Fermat test to base 3 (`fermat3`), the roof's and gm-norm's
/// a^((N−1)/2) (`half_power`), em-norm's a^((N−1)/3) (`third_power`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HuntTest {
    Fermat3,
    HalfPower,
    ThirdPower,
}

impl HuntTest {
    /// The exponent of the test's power for N.
    fn exponent(self, n: &Integer) -> Integer {
        let m = Integer::from(n - 1u32);
        match self {
            HuntTest::Fermat3 => m,
            HuntTest::HalfPower => m >> 1u32,
            HuntTest::ThirdPower => m / 3u32,
        }
    }

    /// The base the device uses for a number given with base `a` (the spiral kinds' test is to base 3 always).
    fn base(self, a: u64) -> u64 {
        if self == HuntTest::Fermat3 {
            3
        } else {
            a
        }
    }
}

/// A path of the card's arithmetic.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Path {
    /// `crate::sparse`: modulo a multiple B^D − t·B^Q + u of N (roof, gm-norm, em-norm).
    ThreeTerm,
    /// `crate::spiral`: in base z (gspiral, gspiral-mirror, espiral).
    BaseZ,
    /// `crate::general`: Montgomery multiplication for any odd N, the fallback of the others.
    General,
}

impl Path {
    /// The path in plain words.
    pub fn name(self) -> &'static str {
        match self {
            Path::ThreeTerm => "three-term path",
            Path::BaseZ => "base-z path",
            Path::General => "general engine",
        }
    }
}

/// The paths in plain words, joined by "and" ("three-term path", "base-z path and general engine").
pub fn paths_words(paths: &[Path]) -> String {
    paths.iter().map(|p| p.name()).collect::<Vec<_>>().join(" and ")
}

/// What the pre-hunt check compared with GMP, in words for "passed its check of …": the general engine alone, or
/// the paths made for the form and the general engine as their fallback.
pub fn checked_words(paths: &[Path]) -> String {
    let made: Vec<&str> = paths.iter().filter(|&&p| p != Path::General).map(|p| p.name()).collect();
    if made.is_empty() {
        "the general engine".into()
    } else {
        format!("the {} and of the general engine (its fallback)", made.join(" and of the "))
    }
}

/// Where one number goes, with its lane on a path made for its form.
enum Way {
    Three(Box<sparse::Lane>),
    Z(Box<spiral::Lane>),
    General,
}

impl Way {
    fn path(&self) -> Path {
        match self {
            Way::Three(_) => Path::ThreeTerm,
            Way::Z(_) => Path::BaseZ,
            Way::General => Path::General,
        }
    }
}

/// The ways of the numbers (each with the base the device uses), as the device routes them: for the sparse kinds'
/// tests `sparse::takes` (a sparse shape inside the bound) or the general engine; for the spiral kinds'
/// `spiral::routes` with base 3 (a lane, else the general engine), a lane whose batch of one does not fit the card's
/// memory going to the general engine as the device sends it there.
fn ways(card: &Card, jobs: &[(Integer, u64)], test: HuntTest) -> Vec<Way> {
    match test {
        HuntTest::Fermat3 => {
            let ns: Vec<Integer> = jobs.iter().map(|(n, _)| n.clone()).collect();
            spiral::routes(&ns, 3)
                .into_iter()
                .zip(&ns)
                .map(|(r, n)| match r {
                    spiral::Route::Lane(l) if spiral::spiral_batch(card, l.transform_len(), u64::from(n.significant_bits()), l.step().k as usize) > 0 => Way::Z(l),
                    _ => Way::General,
                })
                .collect()
        }
        _ => jobs
            .iter()
            .map(|(n, a)| match sparse::Shape::of(n).and_then(|s| sparse::plan(s, *a).ok()) {
                Some(l) => Way::Three(Box::new(l)),
                None => Way::General,
            })
            .collect(),
    }
}

/// The batch groups of a call, as the paths make them: the three-term path by (β, length, w) of each number's own
/// plan, the base-z path by transform length, the general engine one group.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Three(u32, usize, u32),
    Z(usize),
    General,
}

fn key(w: &Way) -> Key {
    match w {
        Way::Three(l) => Key::Three(l.beta, l.transform_len(), l.w),
        Way::Z(l) => Key::Z(l.transform_len()),
        Way::General => Key::General,
    }
}

/// The paths the numbers use, the paths made for the form first, each once.
fn used(ws: &[Way]) -> Vec<Path> {
    let mut p: Vec<Path> = ws.iter().map(Way::path).collect();
    p.sort();
    p.dedup();
    p
}

/// The jobs with the base the device uses.
fn device_jobs(sample: &[(Integer, u64)], test: HuntTest) -> Vec<(Integer, u64)> {
    sample.iter().map(|(n, a)| (n.clone(), test.base(*a))).collect()
}

/// A chain of `path` for the group's numbers (`idx` into `jobs`, their ways in `ws`), its kernels for `batch` lanes
/// and calls of up to `block` steps, with a test fault where one is given.
fn chain_for<'c>(card: &'c Card, path: Path, jobs: &[(Integer, u64)], ws: &[&Way], batch: usize, block: u64, fault: Option<DigitFault>) -> Result<Box<dyn PowerChain + 'c>> {
    let ns: Vec<Integer> = jobs.iter().map(|(n, _)| n.clone()).collect();
    let bases: Vec<u64> = jobs.iter().map(|&(_, a)| a).collect();
    match path {
        Path::ThreeTerm => {
            let mut ch = sparse::SparseChain::new(card, &ns, &bases, batch, block)?;
            if let Some(f) = fault {
                ch.inject(f);
            }
            Ok(Box::new(ch))
        }
        Path::BaseZ => {
            let lanes: Vec<spiral::Lane> = ws
                .iter()
                .map(|w| match w {
                    Way::Z(l) => Ok((**l).clone()),
                    _ => Err("graphics card: a number of another path in a base-z batch (a fault of the program)".to_string()),
                })
                .collect::<Result<_>>()?;
            let len = lanes.iter().map(spiral::Lane::transform_len).max().ok_or("graphics card: an empty base-z batch")?;
            let mut ch = spiral::SpiralChain::with_lanes(card, lanes, len, batch, block)?;
            if let Some(f) = fault {
                ch.inject(f);
            }
            Ok(Box::new(ch))
        }
        Path::General => {
            let mut ch = GeneralChain::new_bases(card, &ns, &bases, batch, block)?;
            if let Some(f) = fault {
                ch.inject(f);
            }
            Ok(Box::new(ch))
        }
    }
}

/// The pre-hunt check: each path the hunt's numbers `sample` (with their bases) take for `test` is compared with GMP
/// at the hunt's size, `steps` steps of a chain per batch group (random starts and bits, see `general::check_general`),
/// and the general engine on all of them too (it is the fallback of every path). The paths checked, those made for
/// the form first, the general engine last; an error in plain words naming the path where a lane differs or is
/// flagged: the card's arithmetic at this size is not to be trusted.
pub fn check_hunt(card: &Card, sample: &[(Integer, u64)], test: HuntTest, steps: u64) -> Result<Vec<Path>> {
    check_hunt_with(card, sample, test, steps, None)
}

/// [`check_hunt`] with a test fault in the first chain of the path given.
#[doc(hidden)]
pub fn check_hunt_with(card: &Card, sample: &[(Integer, u64)], test: HuntTest, steps: u64, fault: Option<(Path, DigitFault)>) -> Result<Vec<Path>> {
    if sample.is_empty() {
        return Err("graphics card: the pre-hunt check needs a number".into());
    }
    let jobs = device_jobs(sample, test);
    let ws = ways(card, &jobs, test);
    let mut groups: BTreeMap<Key, Vec<usize>> = BTreeMap::new();
    for (i, w) in ws.iter().enumerate() {
        if w.path() != Path::General {
            groups.entry(key(w)).or_default().push(i);
        }
    }
    let mut fault = fault;
    let mut take_fault = |p: Path| match fault {
        Some((q, f)) if q == p => {
            fault = None;
            Some(f)
        }
        _ => None,
    };
    for idx in groups.values() {
        let path = ws[idx[0]].path();
        let gj: Vec<(Integer, u64)> = idx.iter().map(|&i| jobs[i].clone()).collect();
        let gw: Vec<&Way> = idx.iter().map(|&i| &ws[i]).collect();
        let mut ch = chain_for(card, path, &gj, &gw, gj.len(), steps.max(1), take_fault(path))?;
        let ns: Vec<Integer> = gj.iter().map(|(n, _)| n.clone()).collect();
        let bases: Vec<u64> = gj.iter().map(|&(_, a)| a).collect();
        against_gmp(ch.as_mut(), &ns, &bases, steps, &format!("the {}", path.name()))?;
    }
    let all: Vec<&Way> = vec![&Way::General; jobs.len()];
    let mut ch = chain_for(card, Path::General, &jobs, &all, jobs.len(), steps.max(1), take_fault(Path::General))?;
    let ns: Vec<Integer> = jobs.iter().map(|(n, _)| n.clone()).collect();
    let bases: Vec<u64> = jobs.iter().map(|&(_, a)| a).collect();
    against_gmp(ch.as_mut(), &ns, &bases, steps, "the general engine")?;
    let mut paths = used(&ws);
    if !paths.contains(&Path::General) {
        paths.push(Path::General);
    }
    Ok(paths)
}

/// The card's arithmetic at the sample's size in plain words, one part per path the sample uses (for each, the
/// sizes of its largest number): "three-term path, D = … digits of … bits, three-prime transform of length …",
/// "base-z path, n = … digits of about … bits (β = z^m), …", and the general engine's "D = … digits of 30 bits, …",
/// said as the one "for the numbers outside its bound" where a path made for the form takes the others.
fn arith_words(jobs: &[(Integer, u64)], ws: &[Way]) -> Result<String> {
    let largest = |p: Path| -> Option<usize> { (0..jobs.len()).filter(|&i| ws[i].path() == p).max_by_key(|&i| jobs[i].0.significant_bits()) };
    let mut parts = Vec::new();
    if let Some(i) = largest(Path::ThreeTerm) {
        if let Way::Three(l) = &ws[i] {
            let digit = if l.beta == 2 { format!("{} bits", l.w) } else { format!("base {}^{} (about {:.1} bits)", l.beta, l.w, f64::from(l.w) * f64::from(l.beta).log2()) };
            parts.push(format!("three-term path, D = {} digits of {digit}, three-prime transform of length {}", l.d, l.transform_len()));
        }
    }
    if let Some(i) = largest(Path::BaseZ) {
        if let Way::Z(l) = &ws[i] {
            let (x, y) = (l.step().beta.0 as f64, l.step().beta.1 as f64);
            let norm = if l.step().kind.eis() { x * x - x * y + y * y } else { x * x + y * y };
            parts.push(format!(
                "base-z path, n = {} digits of about {:.1} bits (β = z^{}), three-prime transform of length {}",
                l.n(),
                norm.log2() / 2.0,
                l.m,
                l.transform_len()
            ));
        }
    }
    let gi: Vec<usize> = (0..jobs.len()).filter(|&i| ws[i].path() == Path::General).collect();
    if !gi.is_empty() {
        let amax = gi.iter().map(|&i| jobs[i].1).max().unwrap_or(2);
        let mut d = D_MIN;
        for &i in &gi {
            d = d.max(choose(&jobs[i].0, amax, W_MAX)?.d);
        }
        let sizes = format!("D = {d} digits of 30 bits, three-prime transform of length {}", 2 * d);
        if parts.is_empty() {
            parts.push(format!("general engine, {sizes}"));
        } else {
            parts.push(format!("general engine for the numbers outside its bound, {sizes}"));
        }
    }
    Ok(parts.join("; "))
}

/// The card's rate from [`hunt_trial`]: its report, whether the rate is from whole tests (false: from part of a test,
/// an estimate), and the paths the sample's numbers take (those made for the form first).
pub struct GeneralTrial {
    pub report: DeviceReport,
    pub whole: bool,
    pub paths: Vec<Path>,
}

/// A short trial of the card's rate for a hunt whose numbers are like `sample` (a few of the hunt's, each with its
/// base) and whose test is `test`, on a call of [`general_batch`] numbers (the device's batch: the given ones
/// repeated), routed as the device routes them. A few steps of each batch group's own chain (the path that takes its
/// numbers, at the batch the path makes) are timed first; when the call's whole tests fit in about 3 × `secs` seconds
/// they are made through the device's own routing, each result compared with GMP, and the rate is the call over
/// their time, measured. Otherwise each group's chain makes steps for its share of about `secs` seconds (two runs, so
/// the cost of reading the residue back cancels out of the seconds per step), its last state checked against GMP,
/// and the call's time is the sum over the groups of their batches × the seconds per step × the bits of the exponent
/// / [`GENERAL_WHOLE_TEST_FACTOR`]: an estimate from part of a test.
pub fn hunt_trial(card: &Card, sample: &[(Integer, u64)], test: HuntTest, secs: f64) -> Result<GeneralTrial> {
    let bits = sample.iter().map(|(n, _)| u64::from(n.significant_bits())).max().ok_or("graphics card: no number for the trial")?;
    let batch = general_batch(card, bits, HUNT_BASE_MAX);
    let jobs = device_jobs(sample, test);
    let ws = ways(card, &jobs, test);
    let paths = used(&ws);
    let arith = arith_words(&jobs, &ws)?;
    let report = |rate: f64| DeviceReport { name: card.info().name.clone(), batch, arith: arith.clone(), trial: vec![(batch, rate)], tests_per_second: rate };
    // The call: lane i is sample number i mod the sample's count.
    let mut groups: BTreeMap<Key, Vec<usize>> = BTreeMap::new();
    for i in 0..batch {
        groups.entry(key(&ws[i % jobs.len()])).or_default().push(i);
    }
    // Each group: its chain at the batch the path makes, its count of batches and its exponent's bits.
    struct Group {
        path: Path,
        jobs: Vec<(Integer, u64)>,
        ways: Vec<usize>,
        size: usize,
        calls: usize,
        ebits: u64,
        per: f64,
    }
    let mut gs = Vec::new();
    for (k, idx) in &groups {
        let gj: Vec<(Integer, u64)> = idx.iter().map(|&i| jobs[i % jobs.len()].clone()).collect();
        let ebits = gj.iter().map(|(n, _)| u64::from(test.exponent(n).significant_bits())).max().unwrap_or(1);
        let nbits = gj.iter().map(|(n, _)| u64::from(n.significant_bits())).max().unwrap_or(2);
        let size = match (k, &ws[idx[0] % jobs.len()]) {
            (Key::Three(_, len, _), _) => {
                let taps = idx.iter().filter_map(|&i| if let Way::Three(l) = &ws[i % jobs.len()] { Some(l.taps.len()) } else { None }).max().unwrap_or(1);
                sparse::sparse_batch(card, *len, ebits, taps)
            }
            (Key::Z(len), Way::Z(l)) => spiral::spiral_batch(card, *len, nbits, l.step().k as usize),
            _ => general_batch(card, nbits, gj.iter().map(|&(_, a)| a).max().unwrap_or(2)),
        }
        .max(1);
        let s = size.min(gj.len());
        gs.push(Group {
            path: k_path(*k),
            jobs: gj[..s].to_vec(),
            ways: idx[..s].iter().map(|&i| i % jobs.len()).collect(),
            size,
            calls: gj.len().div_ceil(size),
            ebits,
            per: 0.0,
        });
    }
    let starts = |g: &Group| -> Vec<Integer> { g.jobs.iter().map(|(n, _)| Integer::from(n / 3u32) + 7u32).collect() };
    // The seconds per step of a chain: two runs of n1 and n2 steps, each followed by a reading (which waits for the
    // card), so the reading's own cost (large on the base-z path, whose conversion is by binary splitting) cancels:
    // (T2 − T1) / (n2 − n1); T2 / n2 where the difference is lost in the noise. The steps are counted from `from`.
    fn per_step(ch: &mut dyn PowerChain, from: u64, n1: u64, n2: u64, last: usize) -> Result<(f64, Integer)> {
        let no = |_: usize, _: u64| false;
        let t = std::time::Instant::now();
        ch.steps(from..from + n1, &no)?;
        ch.get(last)?;
        let t1 = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        ch.steps(from + n1..from + n1 + n2, &no)?;
        let x = ch.get(last)?;
        let t2 = t.elapsed().as_secs_f64();
        let per = if t2 > t1 { (t2 - t1) / (n2 - n1) as f64 } else { t2 / n2 as f64 };
        Ok((per.max(1e-12), x))
    }
    let mut predicted = 0.0;
    for g in &mut gs {
        let gw: Vec<&Way> = g.ways.iter().map(|&i| &ws[i]).collect();
        let mut ch = chain_for(card, g.path, &g.jobs, &gw, g.size, 64, None)?;
        for (l, x) in starts(g).iter().enumerate() {
            ch.set(l, x)?;
        }
        g.per = per_step(ch.as_mut(), 0, 4, 16, 0)?.0;
        predicted += g.calls as f64 * g.per * g.ebits as f64;
    }
    if predicted <= 3.0 * secs {
        // Whole tests: the call's checked tests through the device's routing, each sample number's result compared
        // with GMP's residue, and no failed check.
        let lanes: Vec<(Integer, u64)> = (0..batch).map(|i| jobs[i % jobs.len()].clone()).collect();
        let t = std::time::Instant::now();
        let got: Vec<(Integer, kt_core::proof::ArithStats)> = match test {
            HuntTest::Fermat3 => {
                let ns: Vec<Integer> = lanes.iter().map(|(n, _)| n.clone()).collect();
                fermat3_routed(card, &ns)?.into_iter().map(|o| (o.residue, o.stats)).collect()
            }
            HuntTest::HalfPower => half_power_routed(card, &lanes)?.into_iter().map(|o| (o.residue, o.stats)).collect(),
            HuntTest::ThirdPower => third_power_routed(card, &lanes)?.into_iter().map(|o| (o.residue, o.stats)).collect(),
        };
        let seconds = t.elapsed().as_secs_f64().max(1e-9);
        for ((n, a), (r, _)) in lanes.iter().zip(&got).take(jobs.len()) {
            let want = Integer::from(*a).pow_mod(&test.exponent(n), n).map_err(|_| "graphics card: no residue for the trial".to_string())?;
            if *r != want {
                return Err(format!(
                    "graphics card: the trial test of a number of {} bits on the {} differs from GMP; the card's \
                     arithmetic is not to be trusted",
                    n.significant_bits(),
                    paths_words(&paths)
                ));
            }
        }
        if got.iter().any(|(_, st)| st.gerbicz_failures > 0) {
            return Err(format!("graphics card: a trial test on the {} failed its check; the card's arithmetic is not to be trusted", paths_words(&paths)));
        }
        return Ok(GeneralTrial { report: report(batch as f64 / seconds), whole: true, paths });
    }
    let share = secs / gs.len() as f64;
    let mut total = 0.0;
    for g in &gs {
        let gw: Vec<&Way> = g.ways.iter().map(|&i| &ws[i]).collect();
        let mut ch = chain_for(card, g.path, &g.jobs, &gw, g.size, 64, None)?;
        let xs = starts(g);
        for (l, x) in xs.iter().enumerate() {
            ch.set(l, x)?;
        }
        let n2 = ((share / g.per) as u64).clamp(16, 1_000_000);
        let n1 = n2 / 4;
        let steps = n1 + n2;
        let last = g.jobs.len() - 1;
        let (per, got) = per_step(ch.as_mut(), 0, n1, n2, last)?;
        let n = &g.jobs[last].0;
        let want = xs[last].clone().pow_mod(&(Integer::from(1) << steps as u32), n).map_err(|_| "graphics card: no residue for the trial".to_string())?;
        if ch.failed(last)? || got != want {
            return Err(format!(
                "graphics card: the {}'s trial differs from GMP after {steps} steps (batch {}, {} bits); the card's \
                 arithmetic is not to be trusted",
                g.path.name(),
                g.jobs.len(),
                n.significant_bits()
            ));
        }
        total += g.calls as f64 * per * g.ebits as f64 / GENERAL_WHOLE_TEST_FACTOR;
    }
    Ok(GeneralTrial { report: report(batch as f64 / total.max(1e-9)), whole: false, paths })
}

fn k_path(k: Key) -> Path {
    match k {
        Key::Three(..) => Path::ThreeTerm,
        Key::Z(_) => Path::BaseZ,
        Key::General => Path::General,
    }
}
