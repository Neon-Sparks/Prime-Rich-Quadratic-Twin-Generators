//! Hunts on both devices (check 5 of the spec): the same seed on the card and on the processor gives the same
//! record (tests, −1 primes, twins, next index and every candidate's verdict), and a hunt stopped on one device
//! resumes on the other with the record of the uninterrupted hunt. Every test skips itself with a printed line when
//! no graphics card is found. The tests run one at a time (one card, and every hunt uses all the threads).

use kt_core::device::{CpuDevice, FermatDevice, PartFile, StagedDevice};
use kt_core::family::{Form, Result};
use kt_core::fftsq::simd_in_use;
use kt_core::proof::{ArithStats, FermatResult, Reduce};
use kt_core::search::{hunt_with, read_record, Chain, DepthRule, HuntConfig, HuntRecord, ModeSpec, Target};
use kt_gpu::batch::CardDevice;
use kt_gpu::card::{devices, Card};
use std::any::Any;
use std::collections::{BTreeMap, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

/// One hunt at a time.
static ONE: Mutex<()> = Mutex::new(());

fn threads() -> usize {
    std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
}

fn cpu() -> CpuDevice {
    CpuDevice::new(threads(), simd_in_use()).unwrap()
}

/// The card device on the first card, or None after printing the skip line.
fn card() -> Option<CardDevice> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(CardDevice::new(Card::open(0).expect("a card was found, so it opens"), cpu()))
}

/// A results folder of its own under the build's temporary folder, empty.
fn results(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("kt_gpu_hunts_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// A checked record hunt at `digits` digits over a million K, sieved to a fixed depth (so that the card's hunt and
/// the processor's sieve alike), with no twin target: it stops at `max` tests.
fn config(digits: u64, seed: u64, results: &Path, max: u64) -> HuntConfig {
    let target = Target { mode: ModeSpec::Record { k_bits: 40, k_count: Some(1_000_000), exact: false }, digits, seed };
    let mut c = HuntConfig::new(target, "h", results);
    c.threads = threads();
    c.depth = DepthRule::Fixed(1_000_000);
    c.reduce = Reduce::Vfft;
    c.chain = Chain::Checked;
    c.twins = None;
    c.max_tests = Some(max);
    c.verbose = false;
    c
}

/// A device that writes down the verdict of every form it judged (by K), around another device; staged where that
/// one is. The forms of each prepared batch wait in a queue for its judging (the stages keep test order). With
/// `plus` it records the tests of the +1 sides (its stages are the inner device's +1 stages), else those of the −1
/// sides.
struct Recording<'a> {
    inner: &'a dyn FermatDevice,
    plus: bool,
    queue: Mutex<VecDeque<Vec<Form>>>,
    verdicts: Mutex<BTreeMap<String, bool>>,
}

impl<'a> Recording<'a> {
    fn new(inner: &'a dyn FermatDevice) -> Self {
        Self::signed(inner, false)
    }

    fn signed(inner: &'a dyn FermatDevice, plus: bool) -> Self {
        Recording { inner, plus, queue: Mutex::new(VecDeque::new()), verdicts: Mutex::new(BTreeMap::new()) }
    }

    /// The inner device's stages of this recording's sign.
    fn stages(&self) -> &dyn StagedDevice {
        if self.plus { self.inner.staged_plus() } else { self.inner.staged() }.expect("staged")
    }

    fn note(&self, forms: &[Form], r: &[(FermatResult, ArithStats)]) {
        let mut v = self.verdicts.lock().unwrap();
        for (f, (res, _)) in forms.iter().zip(r) {
            v.insert(f.k.to_string(), res.probable_prime);
        }
    }

    fn verdicts(&self) -> BTreeMap<String, bool> {
        self.verdicts.lock().unwrap().clone()
    }
}

impl FermatDevice for Recording<'_> {
    fn name(&self) -> String {
        self.inner.name()
    }
    fn accepts(&self, form: &Form) -> bool {
        self.inner.accepts(form)
    }
    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        let r = self.inner.fermat(forms)?;
        self.note(forms, &r);
        Ok(r)
    }
    fn staged(&self) -> Option<&dyn StagedDevice> {
        self.inner.staged().filter(|_| !self.plus).map(|_| self as &dyn StagedDevice)
    }
    fn takes_plus(&self) -> bool {
        self.inner.takes_plus()
    }
    fn fermat_plus(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        let r = self.inner.fermat_plus(forms)?;
        self.note(forms, &r);
        Ok(r)
    }
    fn staged_plus(&self) -> Option<&dyn StagedDevice> {
        self.inner.staged_plus().filter(|_| self.plus).map(|_| self as &dyn StagedDevice)
    }
}

impl StagedDevice for Recording<'_> {
    fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>> {
        let p = self.stages().prepare(forms)?;
        self.queue.lock().unwrap().push_back(forms.to_vec());
        Ok(p)
    }
    fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>> {
        self.stages().run(prepared)
    }
    fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>> {
        let forms = self.queue.lock().unwrap().pop_front().expect("a prepared batch");
        let r = self.stages().judge(ran)?;
        self.note(&forms, &r);
        Ok(r)
    }
    fn batch(&self, form: &Form) -> usize {
        self.stages().batch(form)
    }
}

/// What must not depend on the device: the counts, the next index, the −1 primes, the twins (K, m, position), the
/// sieve and the survivors.
fn core(r: &HuntRecord) -> String {
    let twins: Vec<(String, u32, u64)> = r.twins.iter().map(|t| (t.k.clone(), t.m, t.index)).collect();
    format!(
        "tests {} / {}, -1 primes {}, prp {} ({} pseudoprimes), checks {}, next {}, survivors {}, depth {}, twins {twins:?}, rejected {}",
        r.tests_minus,
        r.tests_plus,
        r.minus_primes,
        r.fermat_prp,
        r.fermat_pseudoprimes,
        r.gerbicz_checks,
        r.next_index,
        r.survivors,
        r.depth,
        r.rejected.len()
    )
}

/// Prints the probable primes among the verdicts (K and m), so that any find is seen.
fn print_primes(what: &str, m: u32, v: &BTreeMap<String, bool>) {
    let ks: Vec<&String> = v.iter().filter(|x| *x.1).map(|x| x.0).collect();
    println!("{what}: {} verdicts, probable primes K*2^{m}-1 for K in {ks:?}", v.len());
}

/// The test phase's rate of a hunt's last session, whole tests per second.
fn session_rate(r: &HuntRecord) -> f64 {
    let s = r.sessions.last().unwrap();
    s.tests_minus as f64 / r.test_seconds
}

/// The same seed on the card and on the processor: the same record and the same verdict for every candidate.
fn same_seed_same_record(digits: u64, tests: u64) {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let (ra, rb) = (results(&format!("same_{digits}_cpu")), results(&format!("same_{digits}_card")));
    let cpu = cpu();
    let on_cpu = Recording::new(&cpu);
    let a = hunt_with(&config(digits, 5, &ra, tests), &AtomicBool::new(false), Some(&on_cpu)).unwrap();
    let on_card = Recording::new(&dev);
    let b = hunt_with(&config(digits, 5, &rb, tests), &AtomicBool::new(false), Some(&on_card)).unwrap();
    let plan = kt_core::search::plan(&config(digits, 5, &ra, tests).target).unwrap();
    let m = plan.form_of(plan.candidate(0)).unwrap().m;
    println!("processor: {} ({:.2} tests/s)", core(&a), session_rate(&a));
    println!("card:      {} ({:.2} tests/s, batch {})", core(&b), session_rate(&b), b.sessions[0].batch);
    print_primes("processor", m, &on_cpu.verdicts());
    print_primes("card", m, &on_card.verdicts());
    assert_eq!(a.tests_minus, tests);
    assert_eq!(core(&b), core(&a));
    assert_eq!(on_card.verdicts(), on_cpu.verdicts(), "every candidate's verdict");
    assert_eq!(on_card.verdicts().len() as u64, tests);
    assert_eq!((a.sessions[0].device.as_str(), b.sessions[0].device.as_str()), ("cpu", dev.name().as_str()));
    std::fs::remove_dir_all(&ra).ok();
    std::fs::remove_dir_all(&rb).ok();
}

#[test]
fn same_seed_same_record_5000() {
    same_seed_same_record(5000, 2048);
}

/// A hunt of kind riesel (single primes K*2^m-1) at 5000 digits: the card's record is the processor's (counts,
/// primes found and proved, every candidate's verdict), and the record carries the kind.
#[test]
fn riesel_on_card_same_record_5000() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let riesel = kt_core::kind::by_name("riesel").unwrap();
    let (ra, rb) = (results("riesel_cpu"), results("riesel_card"));
    let cfg = |r: &Path| {
        let mut c = config(5000, 5, r, 1024);
        c.kind = riesel;
        c
    };
    let cpu = cpu();
    let on_cpu = Recording::new(&cpu);
    let a = hunt_with(&cfg(&ra), &AtomicBool::new(false), Some(&on_cpu)).unwrap();
    let on_card = Recording::new(&dev);
    let b = hunt_with(&cfg(&rb), &AtomicBool::new(false), Some(&on_card)).unwrap();
    println!("processor: {} ({:.2} tests/s)", core(&a), session_rate(&a));
    println!("card:      {} ({:.2} tests/s, batch {})", core(&b), session_rate(&b), b.sessions[0].batch);
    let plan = kt_core::search::plan_for(&cfg(&ra).target, riesel).unwrap();
    print_primes("processor", plan.form_of(plan.candidate(0)).unwrap().m, &on_cpu.verdicts());
    assert_eq!((a.tests_minus, a.tests_plus), (1024, 0));
    assert_eq!(a.twins.len() as u64, a.minus_primes, "every prime found is proved");
    assert_eq!(core(&b), core(&a));
    assert_eq!(on_card.verdicts(), on_cpu.verdicts(), "every candidate's verdict");
    assert_eq!((a.settings.kind.as_deref(), b.settings.kind.as_deref()), (Some("riesel"), Some("riesel")));
    assert_eq!((a.sessions[0].device.as_str(), b.sessions[0].device.as_str()), ("cpu", dev.name().as_str()));
    for t in &b.twins {
        let text = std::fs::read_to_string(rb.join(&t.cert)).unwrap();
        assert!(kt_core::kind::verify_kind_certificate(&kt_core::kind::KindCertificate::from_text(&text).unwrap()));
    }
    for d in [ra, rb] {
        std::fs::remove_dir_all(&d).ok();
    }
}

/// A hunt of kind proth (single primes K*2^m+1) at 5000 digits on the card's +1 side: its record is the
/// processor's (counts, primes found and proved, every candidate's verdict), every test of it ran on the +1 side,
/// and the record carries the kind.
#[test]
fn proth_on_card_same_record_5000() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let proth = kt_core::kind::by_name("proth").unwrap();
    let (ra, rb) = (results("proth_cpu"), results("proth_card"));
    let cfg = |r: &Path| {
        let mut c = config(5000, 5, r, 1024);
        c.kind = proth;
        c
    };
    let cpu = cpu();
    let on_cpu = Recording::signed(&cpu, true);
    let a = hunt_with(&cfg(&ra), &AtomicBool::new(false), Some(&on_cpu)).unwrap();
    let on_card = Recording::signed(&dev, true);
    let before = dev.card_calls();
    let b = hunt_with(&cfg(&rb), &AtomicBool::new(false), Some(&on_card)).unwrap();
    assert!(dev.card_calls() > before, "the hunt worked on the card");
    println!("processor: {} ({:.2} tests/s)", core(&a), session_rate(&a));
    println!("card:      {} ({:.2} tests/s, batch {})", core(&b), session_rate(&b), b.sessions[0].batch);
    let plan = kt_core::search::plan_for(&cfg(&ra).target, proth).unwrap();
    assert!(!plan.first().is_minus(), "kind proth tests K*2^m+1 first");
    let m = plan.form_of(plan.candidate(0)).unwrap().m;
    let ks: Vec<String> = on_cpu.verdicts().into_iter().filter(|x| x.1).map(|x| x.0).collect();
    println!("processor: probable primes K*2^{m}+1 for K in {ks:?}");
    assert_eq!(a.tests_minus + a.tests_plus, 1024);
    assert_eq!(core(&b), core(&a));
    assert_eq!(on_card.verdicts(), on_cpu.verdicts(), "every candidate's verdict");
    assert_eq!((a.settings.kind.as_deref(), b.settings.kind.as_deref()), (Some("proth"), Some("proth")));
    assert_eq!((a.sessions[0].device.as_str(), b.sessions[0].device.as_str()), ("cpu", dev.name().as_str()));
    for t in &b.twins {
        let text = std::fs::read_to_string(rb.join(&t.cert)).unwrap();
        assert!(kt_core::kind::verify_kind_certificate(&kt_core::kind::KindCertificate::from_text(&text).unwrap()));
    }
    for d in [ra, rb] {
        std::fs::remove_dir_all(&d).ok();
    }
}

/// A riesel hunt at 5000 digits in windows of 1000 odd K that goes on past them (about 80 survivors each), stopped
/// by its test cap in its third window: the card's record is the processor's, windows included, every candidate's
/// verdict is the same, and only the current window's sieve file is kept.
#[test]
fn riesel_on_card_crosses_windows_5000() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let riesel = kt_core::kind::by_name("riesel").unwrap();
    let (ra, rb) = (results("windows_cpu"), results("windows_card"));
    let cfg = |r: &Path| {
        let mut c = config(5000, 6, r, 200);
        c.target.mode = ModeSpec::Record { k_bits: 40, k_count: Some(1000), exact: false };
        c.kind = riesel;
        c.next_window = Some(true);
        c
    };
    let windows = |r: &HuntRecord| -> Vec<(u64, u64, u64, u64, u64)> {
        r.windows.iter().map(|w| (w.window, w.range_lo, w.range_hi, w.first_index, w.survivors)).collect()
    };
    let cpu = cpu();
    let on_cpu = Recording::new(&cpu);
    let a = hunt_with(&cfg(&ra), &AtomicBool::new(false), Some(&on_cpu)).unwrap();
    let on_card = Recording::new(&dev);
    let b = hunt_with(&cfg(&rb), &AtomicBool::new(false), Some(&on_card)).unwrap();
    println!("processor: {} windows {:?}", core(&a), windows(&a));
    println!("card:      {} windows {:?} (batch {})", core(&b), windows(&b), b.sessions[0].batch);
    assert_eq!((a.status.as_str(), a.next_index), ("test cap", 200));
    assert!(a.window() >= 2, "the hunt is past its second window");
    assert_eq!(core(&b), core(&a));
    assert_eq!(windows(&b), windows(&a));
    assert_eq!(on_card.verdicts(), on_cpu.verdicts(), "every candidate's verdict");
    assert_eq!(on_card.verdicts().len(), 200);
    let files: Vec<String> =
        std::fs::read_dir(rb.join("sieve")).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    assert_eq!(files, vec![format!("h.w{}.sieve", b.window())]);
    for d in [ra, rb] {
        std::fs::remove_dir_all(&d).ok();
    }
}

/// A hunt of kind sophie (pairs K*2^m-1, K*2^(m+1)-1) at 5000 digits: the card tests the first member in its
/// batches, the second member of each probable prime is tested with GMP on the processor, and the card's record is
/// the processor's (counts, finds, every candidate's verdict). The pair kind with +1 members (cunningham2) runs
/// on the card too, its first member on the +1 side of the card's arithmetic, and gives the processor's record.
#[test]
fn sophie_on_card_same_record_5000() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let sophie = kt_core::kind::by_name("sophie").unwrap();
    let (ra, rb) = (results("sophie_cpu"), results("sophie_card"));
    let cfg = |r: &Path| {
        let mut c = config(5000, 5, r, 1024);
        c.kind = sophie;
        c
    };
    let cpu = cpu();
    let on_cpu = Recording::new(&cpu);
    let a = hunt_with(&cfg(&ra), &AtomicBool::new(false), Some(&on_cpu)).unwrap();
    let on_card = Recording::new(&dev);
    let b = hunt_with(&cfg(&rb), &AtomicBool::new(false), Some(&on_card)).unwrap();
    println!("processor: {} ({:.2} tests/s)", core(&a), session_rate(&a));
    println!("card:      {} ({:.2} tests/s, batch {})", core(&b), session_rate(&b), b.sessions[0].batch);
    let plan = kt_core::search::plan_for(&cfg(&ra).target, sophie).unwrap();
    print_primes("processor", plan.form_of(plan.candidate(0)).unwrap().m, &on_cpu.verdicts());
    // Every position tests the first member; each first member found prime adds a test of the second.
    assert_eq!((a.next_index, a.tests_plus), (1024, 0));
    assert_eq!(a.tests_minus, 1024 + (a.minus_primes - a.twins.len() as u64));
    assert_eq!(core(&b), core(&a));
    assert_eq!(on_card.verdicts(), on_cpu.verdicts(), "every candidate's verdict");
    assert_eq!(on_card.verdicts().len(), 1024);
    assert_eq!((a.settings.kind.as_deref(), b.settings.kind.as_deref()), (Some("sophie"), Some("sophie")));
    assert_eq!((a.sessions[0].device.as_str(), b.sessions[0].device.as_str()), ("cpu", dev.name().as_str()));
    for t in &b.twins {
        let text = std::fs::read_to_string(rb.join(&t.cert)).unwrap();
        assert!(kt_core::kind::verify_kind_certificate(&kt_core::kind::KindCertificate::from_text(&text).unwrap()));
    }
    let (rc, rd) = (results("cunningham2_cpu"), results("cunningham2_card"));
    let cfg2 = |r: &Path| {
        let mut c = config(5000, 5, r, 512);
        c.kind = kt_core::kind::by_name("cunningham2").unwrap();
        c
    };
    let c_cpu = hunt_with(&cfg2(&rc), &AtomicBool::new(false), Some(&cpu)).unwrap();
    let c_card = hunt_with(&cfg2(&rd), &AtomicBool::new(false), Some(&dev)).unwrap();
    assert_eq!(core(&c_card), core(&c_cpu));
    assert_eq!(c_card.next_index, 512);
    assert_eq!((c_cpu.sessions[0].device.as_str(), c_card.sessions[0].device.as_str()), ("cpu", dev.name().as_str()));
    for d in [ra, rb, rc, rd] {
        std::fs::remove_dir_all(&d).ok();
    }
}

/// Run once by the builder (about ten minutes on the processor).
#[test]
#[ignore]
fn same_seed_same_record_10000() {
    same_seed_same_record(10_000, 4096);
}

/// A hunt stopped by its test cap halfway on `first`, resumed on `second` to the end: the record of the
/// uninterrupted hunt on the processor, with one session per device.
fn stop_and_resume(first_on_card: bool) {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let name = if first_on_card { "card_cpu" } else { "cpu_card" };
    let (ra, rb) = (results(&format!("whole_{name}")), results(&format!("split_{name}")));
    let cpu = cpu();
    let whole = hunt_with(&config(5000, 9, &ra, 1024), &AtomicBool::new(false), Some(&cpu)).unwrap();
    let (first, second): (&dyn FermatDevice, &dyn FermatDevice) = if first_on_card { (&dev, &cpu) } else { (&cpu, &dev) };
    let half = hunt_with(&config(5000, 9, &rb, 512), &AtomicBool::new(false), Some(first)).unwrap();
    assert_eq!((half.tests_minus, half.status.as_str()), (512, "test cap"));
    let end = hunt_with(&config(5000, 9, &rb, 1024), &AtomicBool::new(false), Some(second)).unwrap();
    println!("whole: {}\nsplit: {}", core(&whole), core(&end));
    assert_eq!(core(&end), core(&whole));
    assert_eq!(end.settings, whole.settings);
    let devices: Vec<String> = end.sessions.iter().map(|s| s.device.clone()).collect();
    assert_eq!(devices, [first.name(), second.name()]);
    assert_eq!(read_record(&rb.join("h.json")).unwrap(), end);
    std::fs::remove_dir_all(&ra).ok();
    std::fs::remove_dir_all(&rb).ok();
}

#[test]
fn stop_on_card_resume_on_cpu() {
    stop_and_resume(true);
}

#[test]
fn stop_on_cpu_resume_on_card() {
    stop_and_resume(false);
}

// The save in the middle of a batch (Task 4 of card path part 3), at 5,000 digits with the limit lowered to it.

/// The record without what depends on the time, the session or the device: seconds, the processor's test times,
/// the sessions, and the largest error of the processor's transform (the card reports none).
fn without_times(r: &HuntRecord) -> HuntRecord {
    let mut r = r.clone();
    (r.sieve_seconds, r.t_test, r.test_seconds, r.total_seconds, r.max_fft_error) = (0.0, 0.0, 0.0, 0.0, 0.0);
    r.t_test_samples.clear();
    r.sessions.clear();
    for s in &mut r.sieve_stages {
        (s.seconds, s.thread_seconds_per_removed) = (0.0, None);
    }
    for t in &mut r.twins {
        t.seconds = 0.0;
    }
    r
}

/// The hunt of the save tests: 64 tests in batches of 16; with `saves`, the batches are saved in their middle from
/// 5,000 digits at every passed check.
fn part_config(results: &Path, saves: bool) -> HuntConfig {
    let mut c = config(5000, 13, results, 64);
    c.batch = Some(16);
    if saves {
        (c.part_digits, c.part_secs) = (5000, 0.0);
    }
    c
}

/// Blocks of L squarings per card batch at the save tests' size (blocks 1 to t − 1; the last is not counted).
fn blocks_per_batch(results: &Path) -> u64 {
    let plan = kt_core::search::plan(&part_config(results, true).target).unwrap();
    u64::from(kt_gpu::batch::blocks(plan.form_of(plan.candidate(0)).unwrap().m).1 - 1)
}

/// The hunt run whole on the card (no saves), and the same hunt in `dir` stopped in the third batch after a save at
/// its block 40: the record holds two whole batches and `h.batch` the part of the third.
fn stopped_hunt(dev: &CardDevice, name: &str) -> (HuntRecord, PathBuf) {
    let (ra, rb) = (results(&format!("{name}_whole")), results(&format!("{name}_part")));
    let whole = hunt_with(&part_config(&ra, false), &AtomicBool::new(false), Some(dev)).unwrap();
    assert_eq!(whole.tests_minus, 64);
    let stop = Arc::new(AtomicBool::new(false));
    dev.stop_after_blocks(Some((2 * blocks_per_batch(&rb) + 40, Arc::clone(&stop))));
    let half = hunt_with(&part_config(&rb, true), &stop, Some(dev)).unwrap();
    dev.stop_after_blocks(None);
    assert_eq!((half.next_index, half.tests_minus, half.status.as_str()), (32, 32, "interrupted"));
    let file = PartFile::from_bytes(&std::fs::read(rb.join("h.batch")).unwrap()).unwrap();
    assert_eq!((file.tag.as_str(), file.start, file.forms.len()), ("h", 32, 16));
    std::fs::remove_dir_all(&ra).ok();
    (whole, rb)
}

/// A copy of a results folder.
fn copy_dir(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        if e.file_type().unwrap().is_dir() {
            copy_dir(&e.path(), &to.join(e.file_name()));
        } else {
            std::fs::copy(e.path(), to.join(e.file_name())).unwrap();
        }
    }
}

/// Resumes the stopped hunt in `dir` on `dev` to its end: the record of the hunt run whole (times apart), the save
/// file and its temporary name gone; the blocks the card ran. Its lines are printed (with `--nocapture`).
fn resume_to_end(dev: &dyn FermatDevice, card: &CardDevice, dir: &Path, whole: &HuntRecord) -> u64 {
    let b0 = card.blocks_run();
    let mut c = part_config(dir, true);
    c.verbose = true;
    let end = hunt_with(&c, &AtomicBool::new(false), Some(dev)).unwrap();
    assert_eq!(without_times(&end), without_times(whole));
    assert_eq!(read_record(&dir.join("h.json")).unwrap(), end);
    assert!(!dir.join("h.batch").exists() && !dir.join("h.batch.tmp").exists(), "the save file is removed");
    card.blocks_run() - b0
}

/// (b): a hunt stopped in the middle of a batch after a save keeps whole batches in its record and the part in
/// `h.batch`; resumed on the card, it goes on from the saved point (the card runs only the rest of that batch) and
/// ends with the record of the hunt never stopped; the file is gone at the end.
#[test]
fn part_batch_saved_and_continued_in_a_hunt() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(16);
    let (whole, dir) = stopped_hunt(&dev, "part_b");
    let per = blocks_per_batch(&dir);
    let ran = resume_to_end(&dev, &dev, &dir, &whole);
    assert_eq!(ran, (per - 40) + per, "the rest of the third batch and the whole fourth");
    std::fs::remove_dir_all(&dir).ok();
}

/// (c): a damaged save file, one of another tag and one for another position are each refused, removed, and the
/// batch starts from its beginning, with the record of the hunt never stopped.
#[test]
fn bad_part_files_are_refused() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(16);
    let (whole, dir) = stopped_hunt(&dev, "part_c");
    let per = blocks_per_batch(&dir);
    let good = std::fs::read(dir.join("h.batch")).unwrap();
    let file = PartFile::from_bytes(&good).unwrap();
    let mut damaged = good.clone();
    damaged[good.len() / 2] ^= 1;
    let other_tag = PartFile { tag: "g".into(), ..file.clone() }.bytes();
    let other_place = PartFile { start: 16, ..file.clone() }.bytes();
    for (what, bytes) in [("damaged", damaged), ("other tag", other_tag), ("other position", other_place)] {
        let d = results(&format!("part_c_{}", what.replace(' ', "_")));
        copy_dir(&dir, &d);
        std::fs::write(d.join("h.batch"), bytes).unwrap();
        let ran = resume_to_end(&dev, &dev, &d, &whole);
        assert_eq!(ran, 2 * per, "{what}: the third batch from its beginning, then the fourth");
        std::fs::remove_dir_all(&d).ok();
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// (d): a crash while a save was written (the temporary name left behind, half written; the earlier save whole):
/// the hunt goes on from the earlier save.
#[test]
fn crash_during_a_save_keeps_the_earlier_one() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(16);
    let (whole, dir) = stopped_hunt(&dev, "part_d");
    let per = blocks_per_batch(&dir);
    let good = std::fs::read(dir.join("h.batch")).unwrap();
    std::fs::write(dir.join("h.batch.tmp"), &good[..good.len() / 2]).unwrap();
    let ran = resume_to_end(&dev, &dev, &dir, &whole);
    assert_eq!(ran, (per - 40) + per, "from the earlier save");
    std::fs::remove_dir_all(&dir).ok();
}

/// (e): below the size limit (the default, 200,000 digits) a stop in the middle of a batch lets the batch finish, as
/// before, and writes no save file.
#[test]
fn below_the_limit_a_stop_finishes_the_batch() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(16);
    let dir = results("part_e");
    let stop = Arc::new(AtomicBool::new(false));
    dev.stop_after_blocks(Some((2 * blocks_per_batch(&dir) + 40, Arc::clone(&stop))));
    let r = hunt_with(&part_config(&dir, false), &stop, Some(&dev)).unwrap();
    dev.stop_after_blocks(None);
    assert_eq!((r.next_index, r.status.as_str()), (48, "interrupted"), "the third batch was finished");
    assert!(!dir.join("h.batch").exists() && !dir.join("h.batch.tmp").exists());
    std::fs::remove_dir_all(&dir).ok();
}

/// (g): a hunt resumed on the processor does not go on from the save file: it starts that batch again, gives the
/// record of the hunt never stopped and removes the file.
#[test]
fn resume_on_the_processor_ignores_the_part() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(16);
    let (whole, dir) = stopped_hunt(&dev, "part_g");
    let cpu = cpu();
    assert_eq!(resume_to_end(&cpu, &dev, &dir, &whole), 0, "nothing ran on the card");
    std::fs::remove_dir_all(&dir).ok();
}

/// A part batch saved in one arithmetic and gone on with in the other (as when a tag saved before T55's rows is
/// resumed at a size that now takes three primes, or the reverse): the file holds residues as numbers, so the
/// batch goes on from the saved point (the card runs only the rest of it) and the record is that of the hunt run
/// whole. Here two primes and three at 5,000 digits through the hidden setting, both ways.
#[test]
fn part_batch_continues_in_the_other_arithmetic() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    for (saved, resumed) in [(2, 3), (3, 2)] {
        let first = CardDevice::new(Card::open(0).expect("a card was found, so it opens"), cpu()).with_primes(saved).with_batch(16);
        let (whole, dir) = stopped_hunt(&first, &format!("part_arith_{saved}{resumed}"));
        drop(first);
        let second = CardDevice::new(Card::open(0).expect("a card was found, so it opens"), cpu()).with_primes(resumed).with_batch(16);
        let per = blocks_per_batch(&dir);
        let ran = resume_to_end(&second, &second, &dir, &whole);
        assert_eq!(ran, (per - 40) + per, "saved with {saved} primes, resumed with {resumed}: from the saved point");
        std::fs::remove_dir_all(&dir).ok();
    }
    drop(dev);
}
