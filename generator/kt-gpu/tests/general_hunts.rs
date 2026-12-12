//! The hunts of the sparse and spiral kinds on the card's general engine (0.8.0): for each of the seven kinds a small
//! hunt on the card and on the processor over a range with known primes gives the same record apart from the times
//! and the device's fields (finds, positions, digits, certificates apart from the lines of the run, "not proved"
//! lines, counts of tests and primes); the pre-hunt check against GMP; numbers the card refuses, tested on the
//! processor and counted. The tests need a card and skip themselves with a printed line when none is found; they
//! run one at a time.

use kt_core::device::{FermatDevice, GeneralDevice};
use kt_core::family::{Form, Result};
use kt_core::kind::sparse::{SparseKind, EM_NORM, GM_NORM, ROOF};
use kt_core::kind::spiral::{SpiralKind, SpiralParams, ESPIRAL, GMULT, GSPIRAL, GSPIRAL_MIRROR};
use kt_core::proof::{ArithStats, FermatResult};
use kt_core::search::{hunt_with, DepthRule, HuntConfig, HuntRecord, ModeSpec, Target};
use kt_core::sparsehunt::SparseSpec;
use kt_core::spiralhunt::SpiralSpec;
use kt_gpu::card::{devices, Card};
use kt_gpu::general::{check_general, largest_bits, GeneralCardDevice, HUNT_BASE_MAX, MIN_BITS, W_MAX};
use kt_gpu::sparse::sparse_numbers_run;
use kt_gpu::spiral::spiral_numbers_run;
use rug::Integer;
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::Mutex;

static ONE: Mutex<()> = Mutex::new(());

fn lock() -> std::sync::MutexGuard<'static, ()> {
    ONE.lock().unwrap_or_else(|e| e.into_inner())
}

fn card() -> Option<Card> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(Card::open(0).expect("a card was found, so it opens"))
}

fn results(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("general_hunts_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn config(tag: &str, dir: &Path) -> HuntConfig {
    let mut cfg = HuntConfig::new(Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: 0, seed: 0 }, tag, dir);
    cfg.threads = 4;
    cfg.twins = None;
    cfg.verbose = false;
    cfg.depth = DepthRule::Fixed(1 << 14);
    cfg
}

/// The lines of a certificate without those of the run (found, seconds, program).
fn cert_lines(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !["found", "seconds", "program"].iter().any(|k| l.starts_with(k)))
        .map(String::from)
        .collect()
}

/// The same record apart from times and the device's fields.
fn same(cpu: &HuntRecord, cdir: &Path, dev: &HuntRecord, ddir: &Path, what: &str) {
    let finds = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.m, t.index, t.digits, t.status.clone())).collect::<Vec<_>>();
    assert_eq!(finds(cpu), finds(dev), "{what}");
    assert!(!cpu.twins.is_empty(), "{what}: no find to compare");
    for (a, b) in cpu.twins.iter().zip(&dev.twins) {
        assert_eq!(cert_lines(&cdir.join(&a.cert)), cert_lines(&ddir.join(&b.cert)), "{what}");
    }
    let rej = |r: &HuntRecord| r.rejected.iter().map(|x| (x.k.clone(), x.index, x.reason.clone())).collect::<Vec<_>>();
    assert_eq!(rej(cpu), rej(dev), "{what}");
    assert_eq!(
        (cpu.tests_plus, cpu.fermat_prp, cpu.fermat_pseudoprimes, cpu.next_index, cpu.survivors, cpu.status.clone()),
        (dev.tests_plus, dev.fermat_prp, dev.fermat_pseudoprimes, dev.next_index, dev.survivors, dev.status.clone()),
        "{what}"
    );
    assert_eq!(dev.gerbicz_failures, 0, "{what}");
}

/// The card's device that refuses numbers above `max_bits` (they go to the processor), for the test of a refusal.
struct Refusing<'a> {
    inner: &'a GeneralCardDevice,
    max_bits: u64,
}

impl FermatDevice for Refusing<'_> {
    fn name(&self) -> String {
        self.inner.name()
    }
    fn accepts(&self, _form: &Form) -> bool {
        false
    }
    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        self.inner.fermat(forms)
    }
    fn general(&self) -> Option<&dyn GeneralDevice> {
        Some(self)
    }
}

impl GeneralDevice for Refusing<'_> {
    fn general_name(&self) -> String {
        self.inner.general_name()
    }
    fn takes(&self, bits: u64, a: u64) -> bool {
        bits <= self.max_bits && self.inner.takes(bits, a)
    }
    fn batch(&self, bits: u64) -> usize {
        self.inner.batch(bits)
    }
    fn fermat3(&self, ns: &[Integer]) -> Result<Vec<(bool, ArithStats)>> {
        self.inner.fermat3(ns)
    }
    fn half_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(bool, ArithStats)>> {
        self.inner.half_power(jobs)
    }
    fn third_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(Integer, ArithStats)>> {
        self.inner.third_power(jobs)
    }
}

enum Spec {
    Sparse(SparseSpec),
    Spiral(SpiralSpec),
}

fn sparse(kind: &'static SparseKind, m: Option<u32>, lo: u64, hi: u64) -> Spec {
    Spec::Sparse(SparseSpec { kind, m, lo: Some(lo), hi: Some(hi) })
}

fn spiral(kind: &'static SpiralKind, l: u32, b: i64, j: Option<u32>, lo: u64, hi: u64) -> Spec {
    Spec::Spiral(SpiralSpec { kind, l: Some(l), b: Some(b), j, lo: Some(lo), hi: Some(hi) })
}

/// The smallest number of a row's window (the numbers grow with k, p or a there).
fn smallest(spec: &Spec) -> Integer {
    match spec {
        Spec::Sparse(s) => match s.m {
            Some(m) => s.kind.value(m, s.hi.unwrap() - 1),
            None => s.kind.value(0, s.lo.unwrap()),
        },
        Spec::Spiral(s) => s.kind.value(&SpiralParams { l: s.l.unwrap(), a: s.lo.unwrap() as i64, b: s.b.unwrap(), j: s.j.unwrap_or(0) }),
    }
}

fn run(spec: &Spec, name: &str, dev: Option<&dyn FermatDevice>) -> (HuntRecord, PathBuf) {
    let dir = results(name);
    let mut cfg = config("h", &dir);
    match spec {
        Spec::Sparse(s) => cfg.sparse = Some(*s),
        Spec::Spiral(s) => cfg.spiral = Some(*s),
    }
    let rec = hunt_with(&cfg, &AtomicBool::new(false), dev).unwrap_or_else(|e| panic!("{name}: {e}"));
    (rec, dir)
}

/// For each of the seven kinds, a small hunt on the card and on the processor give the same record apart from the
/// times and the device's fields; the session names the card, every test made on it and decided there (none handed
/// back). The largest find of each row is printed.
#[test]
fn seven_kinds_on_the_card_as_on_the_processor() {
    let _g = lock();
    let Some(c) = card() else { return };
    let name = c.info().name.clone();
    let dev = GeneralCardDevice::new(c);
    // Every row's numbers are of 64 bits or more (the card's floor, `general::MIN_BITS`), so the card tests them
    // all: the smallest of each row is checked below.
    let rows: Vec<(&str, Spec)> = vec![
        ("roof", sparse(&ROOF, Some(40), 3, 3000)),
        ("gm-norm", sparse(&GM_NORM, None, 67, 1300)),
        ("em-norm", sparse(&EM_NORM, None, 41, 1300)),
        ("gspiral", spiral(&GSPIRAL, 4, 118, None, 250, 1500)),
        ("gspiral-mirror", spiral(&GSPIRAL_MIRROR, 4, 118, None, 250, 1500)),
        ("gmult", spiral(&GMULT, 4, 104, Some(4), 250, 800)),
        ("espiral", spiral(&ESPIRAL, 4, 100, None, 320, 800)),
    ];
    for (what, spec) in &rows {
        assert!(smallest(spec).significant_bits() >= MIN_BITS, "{what}: {} bits", smallest(spec).significant_bits());
    }
    for (what, spec) in &rows {
        let (cpu, cdir) = run(spec, &format!("cpu_{what}"), None);
        let (got, ddir) = run(spec, &format!("card_{what}"), Some(&dev));
        same(&cpu, &cdir, &got, &ddir, what);
        let s = &got.sessions[0];
        assert_eq!((s.device.as_str(), s.simd.as_str()), (name.as_str(), "card"), "{what}");
        assert!(s.card_tests.unwrap() >= got.tests_plus && s.card_to_processor == Some(0), "{what}: {:?} {:?}", s.card_tests, s.card_to_processor);
        println!(
            "{what}: {} finds, the largest {} digits; {} tests on the card",
            got.twins.len(),
            got.twins.iter().map(|t| t.digits).max().unwrap_or(0),
            s.card_tests.unwrap()
        );
        std::fs::remove_dir_all(&cdir).ok();
        std::fs::remove_dir_all(&ddir).ok();
    }
}

/// The sparse kinds' hunts on the card go through the three-term path (`kt_gpu::sparse`): a gm-norm, an em-norm and
/// a roof hunt (sizes from about 100 to 2,000 bits, several lengths) give the same record as on the processor, and
/// every number the card was asked for ran on the three-term path (its counter rose by the session's card tests).
#[test]
fn sparse_hunts_take_the_three_term_path() {
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let rows: Vec<(&str, Spec)> = vec![
        ("gm-norm", sparse(&GM_NORM, None, 89, 1400)),
        ("em-norm", sparse(&EM_NORM, None, 61, 1300)),
        ("roof", sparse(&ROOF, Some(300), 3, 4000)),
    ];
    for (what, spec) in &rows {
        assert!(smallest(spec).significant_bits() >= MIN_BITS, "{what}");
        let (cpu, cdir) = run(spec, &format!("tcpu_{what}"), None);
        let before = sparse_numbers_run();
        let (got, ddir) = run(spec, &format!("tcard_{what}"), Some(&dev));
        let ran = sparse_numbers_run() - before;
        same(&cpu, &cdir, &got, &ddir, what);
        let s = &got.sessions[0];
        assert_eq!(s.card_to_processor, Some(0), "{what}");
        assert_eq!(Some(ran), s.card_tests, "{what}: every card test on the three-term path");
        println!(
            "{what}: {} finds, the largest {} digits; {ran} numbers on the three-term path",
            got.twins.len(),
            got.twins.iter().map(|t| t.digits).max().unwrap_or(0)
        );
        std::fs::remove_dir_all(&cdir).ok();
        std::fs::remove_dir_all(&ddir).ok();
    }
}

/// The spiral kinds' hunts on the card go through the base-z path (`kt_gpu::spiral`): a gspiral, a gspiral-mirror and
/// two espiral hunts (L = 2^k and 3·2^k) give the same record as on the processor, and every number the card was asked
/// for ran on the base-z path (its counter rose by the session's card tests); a gmult hunt with j = 3 stays on the
/// general engine (the counter does not move). A gmult hunt with j = 4 and L = 4 is a gspiral hunt in disguise
/// ((1 + i)^4·z^4 = ((1 + i)·z)^4): its numbers are found to be gspiral numbers and go to the base-z path.
#[test]
fn spiral_hunts_take_the_base_z_path() {
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let rows: Vec<(&str, Spec, bool)> = vec![
        ("gspiral", spiral(&GSPIRAL, 16, 118, None, 250, 1500), true),
        ("gspiral-mirror", spiral(&GSPIRAL_MIRROR, 64, 118, None, 250, 900), true),
        ("espiral", spiral(&ESPIRAL, 16, 100, None, 320, 1500), true),
        ("espiral 3·2^k", spiral(&ESPIRAL, 48, 100, None, 320, 900), true),
        ("gmult j=4", spiral(&GMULT, 4, 104, Some(4), 250, 800), true),
        ("gmult", spiral(&GMULT, 4, 104, Some(3), 250, 800), false),
    ];
    for (what, spec, base_z) in &rows {
        assert!(smallest(spec).significant_bits() >= MIN_BITS, "{what}");
        let (cpu, cdir) = run(spec, &format!("zcpu_{what}"), None);
        let before = spiral_numbers_run();
        let (got, ddir) = run(spec, &format!("zcard_{what}"), Some(&dev));
        let ran = spiral_numbers_run() - before;
        same(&cpu, &cdir, &got, &ddir, what);
        let s = &got.sessions[0];
        assert_eq!(s.card_to_processor, Some(0), "{what}");
        if *base_z {
            assert_eq!(Some(ran), s.card_tests, "{what}: every card test on the base-z path");
        } else {
            assert_eq!(ran, 0, "{what}: gmult stays on the general engine");
        }
        println!(
            "{what}: {} finds, the largest {} digits; {ran} numbers on the base-z path of {:?} card tests",
            got.twins.len(),
            got.twins.iter().map(|t| t.digits).max().unwrap_or(0),
            s.card_tests
        );
        std::fs::remove_dir_all(&cdir).ok();
        std::fs::remove_dir_all(&ddir).ok();
    }
}

/// Numbers the card refuses (here those above the middle size of the range) are tested on the processor and counted
/// as handed to it; the record is the processor's. The card's own limit: sizes above the general engine's largest
/// number are refused, sizes inside it taken.
#[test]
fn numbers_the_card_refuses_go_to_the_processor() {
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let top = largest_bits(HUNT_BASE_MAX, W_MAX);
    assert!(top > 3_000_000, "{top}");
    assert!(dev.takes(top, 3) && dev.takes(64, 997) && !dev.takes(top + 1, 3) && !dev.takes(64, 1 << 32) && !dev.takes(64, 1));
    assert!(!dev.takes(63, 3) && !dev.takes(2, 3), "below the floor of {MIN_BITS} bits: the processor's");
    for (what, spec, mid) in [("gm-norm", sparse(&GM_NORM, None, 3, 1300), 700u64), ("gspiral", spiral(&GSPIRAL, 4, 118, None, 0, 1500), 70)] {
        let refusing = Refusing { inner: &dev, max_bits: mid };
        let (cpu, cdir) = run(&spec, &format!("rcpu_{what}"), None);
        let (got, ddir) = run(&spec, &format!("rcard_{what}"), Some(&refusing));
        same(&cpu, &cdir, &got, &ddir, what);
        let s = &got.sessions[0];
        assert!(s.card_tests.unwrap() > 0 && s.card_to_processor.unwrap() > 0, "{what}: {:?} {:?}", s.card_tests, s.card_to_processor);
        std::fs::remove_dir_all(&cdir).ok();
        std::fs::remove_dir_all(&ddir).ok();
    }
}

/// The pre-hunt check passes on the numbers of a hunt (each kind's, with its base) at a few sizes up to about
/// 10,000 digits, and a check with a number above the engine's bound is refused before anything runs.
#[test]
fn the_pre_hunt_check() {
    let _g = lock();
    let Some(c) = card() else { return };
    let roof = ROOF.value(5000, 3);
    let gm = GM_NORM.value(0, 33_219);
    let em = EM_NORM.value(0, 20_959);
    check_general(&c, &[roof.clone(), gm.clone()], &[3, 5], 48).unwrap();
    check_general(&c, std::slice::from_ref(&em), &[2], 48).unwrap();
    // An odd number of the row (the sieve keeps only those).
    let sp = (7_777..)
        .map(|a| GSPIRAL.value(&kt_core::kind::spiral::SpiralParams { l: 1024, a, b: 118, j: 0 }))
        .find(|n| n.is_odd())
        .unwrap();
    check_general(&c, &[sp], &[3], 48).unwrap();
    let huge = (Integer::from(1) << (largest_bits(HUNT_BASE_MAX, W_MAX) as u32 + 8)) - 1u32;
    assert!(check_general(&c, &[huge], &[3], 4).is_err());
    assert!(check_general(&c, &[gm], &[], 4).is_err(), "one base per number");
}

// ---------------------------------------------------------------------------------------------------------------
// The pre-hunt check and the trial on the path the hunt's tests take (`kt_gpu::huntcard`).

use kt_gpu::general::DigitFault;
use kt_gpu::huntcard::{check_hunt, check_hunt_with, hunt_trial, HuntTest, Path as CardPath};

/// The first base from 3 of Jacobi symbol −1 for N (the roof's and gm-norm's base).
fn jacobi_base(n: &Integer) -> u64 {
    (3u64..).find(|&a| Integer::from(a).jacobi(n) == -1).unwrap()
}

/// Up to four roof numbers at m (k from 3 upwards, multiples of 3), each with its base.
fn roof_sample(m: u32) -> Vec<(Integer, u64)> {
    (1..)
        .map(|i| 3 * i)
        .filter(|&k| ROOF.check(m, k).is_ok())
        .take(4)
        .map(|k| ROOF.value(m, k))
        .map(|n| {
            let a = jacobi_base(&n);
            (n, a)
        })
        .collect()
}

/// Up to four odd numbers of a spiral kind's row (L, b, j), a from `a0` upwards, each with base 3.
fn spiral_sample(kind: &SpiralKind, l: u32, b: i64, j: u32, a0: i64) -> Vec<(Integer, u64)> {
    (a0..)
        .map(|a| SpiralParams { l, a, b, j })
        .filter(|p| kind.check(p).is_ok())
        .map(|p| kind.value(&p))
        .filter(|n| n.is_odd())
        .take(4)
        .map(|n| (n, 3))
        .collect()
}

/// The trial of a sparse kind (roof, em-norm) and a spiral kind (gspiral) runs the hunt's own test on the path made
/// for their form: the path named is the three-term or base-z path, the arithmetic line names it with its sizes, and
/// every number of the trial's whole tests went through that path (its counter rose by the batch). A trial too short
/// for a whole test estimates from part of a test on the same path (no checked test is made, so neither counter
/// moves).
#[test]
fn the_trial_runs_the_hunts_path() {
    let _g = lock();
    let Some(c) = card() else { return };
    let em: Vec<(Integer, u64)> = [3_001u64, 3_011, 3_019].iter().map(|&p| (EM_NORM.value(0, p), 2)).collect();
    type Row = (&'static str, Vec<(Integer, u64)>, HuntTest, CardPath, &'static str);
    let rows: Vec<Row> = vec![
        ("roof", roof_sample(3000), HuntTest::HalfPower, CardPath::ThreeTerm, "three-term path, D = "),
        ("em-norm", em, HuntTest::ThirdPower, CardPath::ThreeTerm, "three-term path, D = "),
        ("gspiral", spiral_sample(&GSPIRAL, 256, 118, 0, 7_777), HuntTest::Fermat3, CardPath::BaseZ, "base-z path, n = "),
    ];
    for (what, sample, test, path, words) in rows {
        let bits = sample.iter().map(|(n, _)| n.significant_bits()).max().unwrap();
        let (s0, z0) = (sparse_numbers_run(), spiral_numbers_run());
        let t = hunt_trial(&c, &sample, test, 1.0).unwrap_or_else(|e| panic!("{what}: {e}"));
        let (ds, dz) = (sparse_numbers_run() - s0, spiral_numbers_run() - z0);
        println!("{what} ({bits} bits): {} | batch {} | {:.2} tests/s | whole {}", t.report.arith, t.report.batch, t.report.tests_per_second, t.whole);
        assert!(t.whole, "{what}: a whole test of {bits} bits fits in the trial");
        assert_eq!(t.paths, vec![path], "{what}");
        assert!(t.report.arith.starts_with(words) && !t.report.arith.contains("general engine"), "{what}: {}", t.report.arith);
        let ran = if path == CardPath::ThreeTerm { (ds, dz) } else { (dz, ds) };
        assert_eq!(ran, (t.report.batch as u64, 0), "{what}: every whole test of the trial on the {path:?} path");
        assert!(t.report.tests_per_second > 0.0);
        // Too short for a whole test: an estimate, made on the same path.
        let (s0, z0) = (sparse_numbers_run(), spiral_numbers_run());
        let e = hunt_trial(&c, &sample, test, 1e-4).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(!e.whole, "{what}");
        assert_eq!((e.paths.clone(), e.report.arith.clone()), (t.paths.clone(), t.report.arith.clone()), "{what}");
        assert_eq!((sparse_numbers_run() - s0, spiral_numbers_run() - z0), (0, 0), "{what}: no checked test in an estimate");
        assert!(e.report.tests_per_second > 0.0);
        println!("{what}: estimated {:.2} tests/s", e.report.tests_per_second);
    }
}

/// gmult (j = 3, no spiral shape) and a roof number outside the three-term path's bound go to the general engine, and
/// the trial says so; a sample mixing numbers the three-term path takes with one it does not names both, the general
/// engine as the one for the numbers outside the path's bound.
#[test]
fn the_trial_names_the_general_engine_where_it_runs() {
    let _g = lock();
    let Some(c) = card() else { return };
    let gm = spiral_sample(&GMULT, 64, 104, 3, 7_777);
    let z0 = spiral_numbers_run();
    let t = hunt_trial(&c, &gm, HuntTest::Fermat3, 1.0).unwrap();
    println!("gmult: {}", t.report.arith);
    assert_eq!(t.paths, vec![CardPath::General]);
    assert!(t.report.arith.starts_with("general engine, D = ") && !t.report.arith.contains("path"), "{}", t.report.arith);
    assert_eq!(spiral_numbers_run(), z0, "gmult: nothing on the base-z path");
    // A roof number of k near 2^50 at m = 50: outside the three-term path's bound.
    let k = ((1u64 << 50) - (1 << 30) - 3) / 3 * 3;
    let out = ROOF.value(50, k);
    assert!(!kt_gpu::sparse::takes(&out, jacobi_base(&out)), "outside the bound");
    let outside = vec![(out.clone(), jacobi_base(&out))];
    let t = hunt_trial(&c, &outside, HuntTest::HalfPower, 1.0).unwrap();
    println!("roof outside the bound: {}", t.report.arith);
    assert_eq!(t.paths, vec![CardPath::General]);
    assert!(t.report.arith.starts_with("general engine, D = "), "{}", t.report.arith);
    let mut mixed = roof_sample(3000);
    mixed.truncate(3);
    mixed.push(outside[0].clone());
    let t = hunt_trial(&c, &mixed, HuntTest::HalfPower, 1.0).unwrap();
    println!("mixed: {}", t.report.arith);
    assert_eq!(t.paths, vec![CardPath::ThreeTerm, CardPath::General]);
    assert!(t.report.arith.starts_with("three-term path, D = "), "{}", t.report.arith);
    assert!(t.report.arith.contains("; general engine for the numbers outside its bound, D = "), "{}", t.report.arith);
}

/// The pre-hunt check compares each path the sample uses with GMP and the general engine (the fallback) too, and
/// says which it checked; a wrong digit planted in the three-term or base-z path's chain (or the general engine's)
/// makes it fail with a plain message naming the path.
#[test]
fn the_pre_hunt_check_covers_each_path() {
    let _g = lock();
    let Some(c) = card() else { return };
    let roof = roof_sample(5000);
    let sp = spiral_sample(&GSPIRAL, 1024, 118, 0, 7_777);
    let gm = spiral_sample(&GMULT, 64, 104, 3, 7_777);
    assert_eq!(check_hunt(&c, &roof, HuntTest::HalfPower, 48).unwrap(), vec![CardPath::ThreeTerm, CardPath::General]);
    assert_eq!(check_hunt(&c, &sp, HuntTest::Fermat3, 48).unwrap(), vec![CardPath::BaseZ, CardPath::General]);
    assert_eq!(check_hunt(&c, &gm, HuntTest::Fermat3, 48).unwrap(), vec![CardPath::General]);
    let fault = DigitFault { lane: 0, step: 20, digit: 3, delta: 1 };
    for (sample, test, path, words) in [
        (&roof, HuntTest::HalfPower, CardPath::ThreeTerm, "the three-term path differs from GMP"),
        (&sp, HuntTest::Fermat3, CardPath::BaseZ, "the base-z path differs from GMP"),
        (&roof, HuntTest::HalfPower, CardPath::General, "the general engine differs from GMP"),
    ] {
        let e = check_hunt_with(&c, sample, test, 48, Some((path, fault))).unwrap_err();
        println!("{path:?}: {e}");
        assert!(e.contains(words) && e.contains("not to be trusted"), "{e}");
    }
}
