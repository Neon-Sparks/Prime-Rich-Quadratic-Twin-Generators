//! Hunts of the base family with the card (`kt_gpu::base::BaseCardDevice`): the same finds, certificates and counts
//! as the processor's hunt (`--reduce vfft`), apart from the fields of time, device and path; a hunt stopped by its
//! test cap resumes to the record of one run straight through. The tests skip themselves with a printed line when
//! no graphics card is found, and run one at a time.

use kt_core::basehunt::BaseSpec;
use kt_core::kind::base::{BaseKind, CYCLO, CYCLO_MINUS, GFERMAT};
use kt_core::proof::Reduce;
use kt_core::search::{hunt_with, Chain, DepthRule, HuntConfig, HuntRecord, ModeSpec, Target};
use kt_gpu::base::BaseCardDevice;
use kt_gpu::card::{devices, Card};
use serde_json::Value;
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::Mutex;

static ONE: Mutex<()> = Mutex::new(());

fn card() -> Option<BaseCardDevice> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(BaseCardDevice::new(Card::open(0).expect("a card was found, so it opens")))
}

fn results(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("kt_gpu_base_hunts_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn config(kind: &'static BaseKind, n: u32, lo: u64, hi: u64, results: &Path) -> HuntConfig {
    let target = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: false }, digits: 0, seed: 0 };
    let mut c = HuntConfig::new(target, "h", results);
    c.base = Some(BaseSpec { kind, n: Some(n), b_lo: Some(lo), b_hi: Some(hi) });
    c.threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4);
    c.twins = None;
    c.verbose = false;
    c.depth = DepthRule::Fixed(1 << 16);
    c.reduce = Reduce::Vfft;
    c.chain = Chain::Checked;
    c
}

/// The record as JSON without the fields of time, device and path (they differ between the devices by design).
fn comparable(r: &HuntRecord) -> Value {
    const DROP: [&str; 14] = [
        "t_test",
        "t_test_samples",
        "test_seconds",
        "total_seconds",
        "sieve_seconds",
        "sessions",
        "device",
        "trial",
        "reduce_resolved",
        "max_fft_error",
        "seconds",
        "found",
        "found_utc",
        "thread_seconds_per_removed",
    ];
    fn strip(v: &mut Value) {
        match v {
            Value::Object(m) => {
                m.retain(|k, _| !DROP.contains(&k.as_str()));
                m.values_mut().for_each(strip);
            }
            Value::Array(a) => a.iter_mut().for_each(strip),
            _ => {}
        }
    }
    let mut v = serde_json::to_value(r).unwrap();
    strip(&mut v);
    v
}

/// A certificate without its lines of time (`found`, `seconds`): the rest must be the same byte for byte.
fn cert_body(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("found = ") && !l.starts_with("seconds = "))
        .collect::<Vec<_>>()
        .join("\n")
}

/// gfermat and cyclo (whose −1 member stays on the processor) at n = 11: the card's hunt and the processor's give
/// the same record apart from time, device and path, and the same certificates apart from their time lines; the
/// card's record says where its tests ran.
#[test]
fn card_hunt_equals_processor_hunt() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    for (kind, n, lo, hi) in [(&GFERMAT, 11, 2, 1200), (&CYCLO, 11, 3, 400)] {
        let (rc, rp) = (results(&format!("{}_card", kind.name())), results(&format!("{}_cpu", kind.name())));
        let on_card = hunt_with(&config(kind, n, lo, hi, &rc), &AtomicBool::new(false), Some(&dev)).unwrap();
        let on_cpu = hunt_with(&config(kind, n, lo, hi, &rp), &AtomicBool::new(false), None).unwrap();
        assert_eq!(comparable(&on_card), comparable(&on_cpu), "{}", kind.name());
        assert!(on_card.minus_primes + on_card.tests_minus + on_card.tests_plus > 0);
        assert_eq!(on_card.status, "survivors exhausted");
        assert_eq!((on_card.settings.reduce_resolved.as_str(), on_card.settings.chain.as_str()), ("card", "checked"));
        assert_eq!(on_card.sessions[0].device, dev_name(&dev));
        assert_eq!(on_cpu.sessions[0].device, "cpu");
        assert_eq!((on_card.gerbicz_failures, on_card.fft_fallbacks), (0, 0));
        // The card made the test of every survivor inside its bound; the others (b = 2 for gfermat, which survives
        // the sieve) went to the processor.
        let m = kind.members()[0];
        let left = survivors(&rc, &on_card);
        let taken = left.iter().filter(|&&b| kt_gpu::base::card_takes(m, b, n)).count() as u64;
        assert_eq!(card_counts(&on_card), (taken, left.len() as u64 - taken), "{}", kind.name());
        assert!(taken + 1 >= left.len() as u64, "{}: at most one b outside the bound", kind.name());
        assert_eq!((on_cpu.sessions[0].card_tests, on_cpu.sessions[0].card_to_processor), (None, None));
        for (a, b) in on_card.twins.iter().zip(&on_cpu.twins) {
            assert_eq!(cert_body(&rc, &a.cert), cert_body(&rp, &b.cert), "{}", a.cert);
        }
        println!("{}: {} finds, {} first-member tests, equal on both devices", kind.name(), on_card.twins.len(), on_card.next_index);
        std::fs::remove_dir_all(&rc).ok();
        std::fs::remove_dir_all(&rp).ok();
    }
}

/// The card's counts of the record's sessions: tests it made, tests it handed to the processor.
fn card_counts(r: &HuntRecord) -> (u64, u64) {
    r.sessions.iter().fold((0, 0), |(a, b), s| (a + s.card_tests.expect("a card session counts"), b + s.card_to_processor.expect("counted")))
}

/// The survivors of the hunt's sieve (its first window), as the hunt tests them.
fn survivors(dir: &Path, r: &HuntRecord) -> Vec<u64> {
    kt_core::basehunt::BaseSieve::load(&dir.join(r.window_sieve_file())).unwrap().survivors()
}

/// Ranges at n = 11 across the card's two-prime limit (the b above it on three primes) and at the top of the kinds'
/// range of b (2^31 − 1, three primes): every survivor is tested on the card under a passed check, none handed to
/// the processor. (The processor's own hunt of the same ranges is not run here: at b this large it is all GMP and
/// takes minutes; the records of the two devices are compared at smaller b above.)
#[test]
fn card_hunt_across_the_limit() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let m = GFERMAT.members()[0];
    let two = kt_gpu::base::two_prime_limit(m, 11).unwrap();
    let top = kt_core::kind::base::B_LIMIT - 1;
    assert_eq!(kt_gpu::base::card_limit(m, 11), Some(top));
    for (lo, hi) in [(two - 16, two + 8), (top - 40, top)] {
        let rc = results("across_card");
        let on_card = hunt_with(&config(&GFERMAT, 11, lo, hi, &rc), &AtomicBool::new(false), Some(&dev)).unwrap();
        let left = survivors(&rc, &on_card);
        let three = left.iter().filter(|&&b| kt_gpu::base::card_primes(m, b, 11) == Some(3)).count() as u64;
        let all = left.len() as u64;
        assert!(three > 0, "survivors on three primes");
        if lo < two {
            assert!(three < all, "survivors on both sides of the two-prime limit");
        }
        assert_eq!(on_card.next_index, all);
        assert_eq!(card_counts(&on_card), (all, 0));
        assert_eq!((on_card.gerbicz_checks, on_card.gerbicz_failures, on_card.fft_fallbacks), (all, 0, 0), "one check per test");
        assert_eq!(on_card.settings.reduce_resolved, "card");
        println!("b in [{lo}, {hi}): {all} tests on the card, {three} of them with b needing three primes");
        std::fs::remove_dir_all(&rc).ok();
    }
}

/// A short hunt at n = 13 with b in the millions: 16 tests, every one made on the card under a passed check. Then a
/// resumed run that makes no test (its test cap already reached) says `vfft`, not `card`.
#[test]
fn card_hunt_at_n13() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let dev = dev.with_batch(13, 16);
    let r = results("n13");
    let mut cfg = config(&GFERMAT, 13, 3_000_000, 3_000_400, &r);
    cfg.max_tests = Some(16);
    cfg.batch = Some(16);
    let rec = hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
    assert_eq!((rec.status.as_str(), rec.next_index), ("test cap", 16));
    assert_eq!(card_counts(&rec), (16, 0));
    assert_eq!((rec.gerbicz_checks, rec.gerbicz_failures, rec.fft_fallbacks), (16, 0, 0));
    assert_eq!(rec.settings.reduce_resolved, "card");
    let again = hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
    assert_eq!(again.sessions.len(), 2);
    let last = again.sessions.last().unwrap();
    assert_eq!((last.card_tests, last.card_to_processor), (Some(0), Some(0)));
    assert_eq!(again.settings.reduce_resolved, "vfft", "no test on the card in the last run");
    std::fs::remove_dir_all(&r).ok();
}

fn dev_name(d: &BaseCardDevice) -> String {
    use kt_core::device::BaseDevice;
    d.base_name()
}

/// Stopped by its test cap on the card, resumed on the card: the record of one run straight through (apart from
/// time, device and path); resumed on the processor instead: the same again.
#[test]
fn card_hunt_stops_and_resumes() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let (n, lo, hi) = (11, 2, 1200);
    let rs = results("straight");
    let straight = hunt_with(&config(&GFERMAT, n, lo, hi, &rs), &AtomicBool::new(false), Some(&dev)).unwrap();
    for resume_on_card in [true, false] {
        let rr = results(&format!("resume_{resume_on_card}"));
        let mut cfg = config(&GFERMAT, n, lo, hi, &rr);
        cfg.max_tests = Some(30);
        let first = hunt_with(&cfg, &AtomicBool::new(false), Some(&dev)).unwrap();
        assert_eq!(first.status, "test cap");
        assert!(first.next_index >= 30 && first.next_index < straight.next_index);
        cfg.max_tests = None;
        let rec = hunt_with(&cfg, &AtomicBool::new(false), if resume_on_card { Some(&dev) } else { None }).unwrap();
        assert_eq!(comparable(&rec), comparable(&straight), "resumed on the card: {resume_on_card}");
        std::fs::remove_dir_all(&rr).ok();
    }
    std::fs::remove_dir_all(&rs).ok();
}

/// The device refuses the −1 cyclotomic kind, and a level the card does not take, with a plain reason.
#[test]
fn card_hunt_refusals() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(dev) = card() else { return };
    let r = results("refused");
    let e = hunt_with(&config(&CYCLO_MINUS, 11, 3, 100, &r), &AtomicBool::new(false), Some(&dev)).unwrap_err();
    assert!(e.contains("processor only"), "{e}");
    let e = hunt_with(&config(&GFERMAT, 8, 2, 100, &r), &AtomicBool::new(false), Some(&dev)).unwrap_err();
    assert!(e.contains("does not take") && e.contains("--device cpu"), "{e}");
    std::fs::remove_dir_all(&r).ok();
}
