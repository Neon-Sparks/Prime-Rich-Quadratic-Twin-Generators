//! Hunts on both devices (check 5 of the spec): the same seed on the card and on the processor gives the same
//! record (tests, −1 primes, twins, next index and every candidate's verdict), and a hunt stopped on one device
//! resumes on the other with the record of the uninterrupted hunt. Every test skips itself with a printed line when
//! no graphics card is found. The tests run one at a time (one card, and every hunt uses all the threads).

use kt_core::device::{CpuDevice, FermatDevice, StagedDevice};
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
use std::sync::Mutex;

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
/// one is. The forms of each prepared batch wait in a queue for its judging (the stages keep test order).
struct Recording<'a> {
    inner: &'a dyn FermatDevice,
    queue: Mutex<VecDeque<Vec<Form>>>,
    verdicts: Mutex<BTreeMap<String, bool>>,
}

impl<'a> Recording<'a> {
    fn new(inner: &'a dyn FermatDevice) -> Self {
        Recording { inner, queue: Mutex::new(VecDeque::new()), verdicts: Mutex::new(BTreeMap::new()) }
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
        self.inner.staged().map(|_| self as &dyn StagedDevice)
    }
}

impl StagedDevice for Recording<'_> {
    fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>> {
        let p = self.inner.staged().unwrap().prepare(forms)?;
        self.queue.lock().unwrap().push_back(forms.to_vec());
        Ok(p)
    }
    fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>> {
        self.inner.staged().unwrap().run(prepared)
    }
    fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>> {
        let forms = self.queue.lock().unwrap().pop_front().expect("a prepared batch");
        let r = self.inner.staged().unwrap().judge(ran)?;
        self.note(&forms, &r);
        Ok(r)
    }
    fn batch(&self, form: &Form) -> usize {
        self.inner.staged().unwrap().batch(form)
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
