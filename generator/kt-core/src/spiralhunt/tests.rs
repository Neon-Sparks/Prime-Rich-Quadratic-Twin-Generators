//! Tests of the spiral family's hunt: every probable prime found and either proved or reported "not proved" exactly
//! where the coverage rule says, the sieve, plans and windows, resume, and the sieve file.

use super::*;
use crate::kind::cm_proof::{check_text, CmCertificate};
use crate::kind::spiral::{ESPIRAL, GMULT, GSPIRAL, GSPIRAL_MIRROR, RULE_FROM, SPIRAL_KINDS};
use crate::search::{hunt, ModeSpec};
use rug::integer::IsPrime;
use std::path::PathBuf;

fn temp_results(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("kt_spiral_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn target(digits: u64, seed: u64) -> Target {
    Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits, seed }
}

fn config(spec: SpiralSpec, tag: &str, results: &Path) -> HuntConfig {
    let mut cfg = HuntConfig::new(target(0, 0), tag, results);
    cfg.spiral = Some(spec);
    cfg.threads = 4;
    cfg.twins = None;
    cfg.verbose = false;
    cfg.depth = DepthRule::Fixed(1 << 14);
    cfg
}

fn ranged(kind: &'static SpiralKind, l: u32, b: i64, j: Option<u32>, lo: u64, hi: u64) -> SpiralSpec {
    SpiralSpec { kind, l: Some(l), b: Some(b), j, lo: Some(lo), hi: Some(hi) }
}

/// The a of the plan's window whose N GMP calls prime (an independent count: GMP's own test on N computed afresh).
fn gmp_primes(plan: &SpiralPlan) -> Vec<u64> {
    (0..plan.candidates)
        .map(|i| plan.a_of(i))
        .filter(|&a| plan.kind.check(&plan.params(a)).is_ok())
        .collect::<Vec<u64>>()
        .into_par_iter()
        .filter(|&a| plan.kind.value(&plan.params(a)).is_probably_prime(30) != IsPrime::No)
        .collect()
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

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

/// The rows of the hunt tests: each holds the rule's lines (the axis a = 0 and a diagonal; for espiral a = b/2, b,
/// 2b) and many primes; all but one row (gmult with j odd, which has no line) hold a prime on a line.
fn rows() -> Vec<SpiralSpec> {
    vec![
        ranged(&GSPIRAL, 4, 118, None, 0, 3000),
        ranged(&GSPIRAL, 8, 104, None, 0, 3000),
        ranged(&GSPIRAL_MIRROR, 4, 118, None, 0, 3000),
        ranged(&GMULT, 4, 104, Some(4), 0, 1500),
        ranged(&GMULT, 2, 300, Some(1), 0, 1200),
        ranged(&ESPIRAL, 4, 100, None, 50, 1300),
        ranged(&ESPIRAL, 6, 110, None, 55, 1500),
    ]
}

/// For each kind, a small hunt over a whole row finds every number GMP calls prime: each proved, with a certificate
/// the Rust checker and the Python checker accept, or (exactly those on the coverage rule's lines) recorded "not
/// proved" and not as a find.
#[test]
fn hunts_find_what_gmp_finds() {
    let mut lines = 0;
    for (r, spec) in rows().into_iter().enumerate() {
        let kind = spec.kind;
        let results = temp_results(&format!("{}_{r}", kind.name()));
        let cfg = config(spec, "h", &results);
        let plan = plan_spiral(&cfg.target, &spec).unwrap();
        let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
        let want = gmp_primes(&plan);
        let proved: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).collect();
        let refused: Vec<u64> = rec.rejected.iter().filter(|x| x.reason.starts_with("not proved")).map(|x| x.k.parse().unwrap()).collect();
        let mut got: Vec<u64> = proved.iter().chain(&refused).copied().collect();
        got.sort_unstable();
        assert_eq!(got, want, "{} row {r}", kind.name());
        assert!(proved.len() >= 15, "{} row {r}: {} proved is too few a test", kind.name(), proved.len());
        // Not proved: exactly the rule's (every N here is above RULE_FROM).
        let rule: Vec<u64> = want.iter().copied().filter(|&a| kind.coverage_fails(&plan.params(a))).collect();
        let mut refused_sorted = refused.clone();
        refused_sorted.sort_unstable();
        assert_eq!(refused_sorted, rule, "{} row {r}: not proved", kind.name());
        eprintln!("{} row {r}: {} probable primes, {} proved, {} not proved, {} base-3 pseudoprimes", kind.name(), want.len(), proved.len(), refused.len(), rec.fermat_pseudoprimes);
        assert!(want.iter().all(|&a| kind.value(&plan.params(a)) >= RULE_FROM));
        assert_eq!(rec.status, "survivors exhausted");
        assert_eq!(rec.kind_name(), kind.name());
        assert_eq!(rec.first_primes(), want.len() as u64, "{} row {r}: base-3 pseudoprimes are told apart", kind.name());
        assert!(rec.gerbicz_checks > 0 && rec.gerbicz_failures == 0);
        assert_eq!(rec.rejected.len(), refused.len());
        let files: Vec<PathBuf> = rec.twins.iter().map(|t| results.join(&t.cert)).collect();
        for (t, f) in rec.twins.iter().zip(&files) {
            let c: CmCertificate = check_text(&std::fs::read_to_string(f).unwrap()).unwrap();
            assert_eq!((c.params.a.to_string(), c.params.l, c.digits), (t.k.clone(), t.m, t.digits));
        }
        python_check(&files).unwrap_or_else(|e| panic!("{}: {e}", kind.name()));
        lines += usize::from(!refused.is_empty());
        std::fs::remove_dir_all(&results).ok();
    }
    assert_eq!(lines, 6, "rows with a probable prime on a line");
}

/// `--depth auto` (0.8.0, the cost rule from 2^16) and two fixed depths over a whole row find the same probable
/// primes (proved and not proved): what GMP finds.
#[test]
fn whole_row_finds_at_any_depth() {
    for spec in [ranged(&GMULT, 4, 104, Some(4), 0, 1500), ranged(&GSPIRAL, 4, 118, None, 0, 3000)] {
        let kind = spec.kind;
        for (i, depth) in [DepthRule::Auto, DepthRule::Fixed(1 << 10), DepthRule::Fixed(1 << 24)].into_iter().enumerate() {
            let results = temp_results(&format!("depths_{}_{i}", kind.name()));
            let mut cfg = config(spec, "d", &results);
            cfg.depth = depth;
            let plan = plan_spiral(&cfg.target, &spec).unwrap();
            let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
            crate::costdepth::assert_stage_survivors(&rec, &format!("{} {depth:?}", kind.name()));
            if depth == DepthRule::Auto {
                assert_eq!(rec.sieve_stages[0].to_p, crate::costdepth::COST_START);
                assert!(rec.depth_rule.starts_with(crate::costdepth::COST_RULE), "{}", rec.depth_rule);
            }
            let mut got: Vec<u64> = rec.twins.iter().map(|t| t.k.parse().unwrap()).chain(rec.rejected.iter().map(|x| x.k.parse().unwrap())).collect();
            got.sort_unstable();
            assert_eq!(got, gmp_primes(&plan), "{} {depth:?}", kind.name());
            std::fs::remove_dir_all(&results).ok();
        }
    }
}

/// The cost rule's survivor model of the family: flat below the law's modulus (no prime below it divides), then
/// falling as 1/ln B; gmult has no law.
#[test]
fn survivor_model_of_the_family() {
    let law = GSPIRAL.law_modulus(16).unwrap();
    assert_eq!(survivor_model(&GSPIRAL, 16, 3), survivor_model(&GSPIRAL, 16, law));
    assert!(survivor_model(&GSPIRAL, 16, 1 << 20) < survivor_model(&GSPIRAL, 16, law));
    assert!(survivor_model(&GMULT, 16, 1 << 17) < survivor_model(&GMULT, 16, 1 << 16));
}

/// The sieve never removes a prime, removes a candidate only for a proper prime factor below the depth, and (where
/// every number is at least the depth) removes every candidate with a split prime factor of the law, or any factor
/// below 2^11.
#[test]
fn sieve_removes_only_composites() {
    let depth = 1u64 << 16;
    let primes = crate::primes_in(2, depth);
    let mut specs = rows();
    // Rows of small numbers, some below the depth and prime themselves.
    specs.push(ranged(&GSPIRAL, 1, 2, None, 0, 600));
    specs.push(ranged(&GSPIRAL_MIRROR, 2, 3, None, 1, 300));
    specs.push(ranged(&GMULT, 1, 5, Some(1), 0, 600));
    specs.push(ranged(&ESPIRAL, 1, 4, None, 2, 600));
    specs.push(ranged(&ESPIRAL, 3, 7, None, 4, 300));
    for spec in specs {
        let kind = spec.kind;
        let plan = plan_spiral(&target(0, 0), &spec).unwrap();
        let mut s = SpiralSieve::new(&plan);
        s.sieve_to(kind, 1 << 8, 3).unwrap();
        s.sieve_to(kind, depth, 3).unwrap();
        let kept: std::collections::HashSet<u64> = s.survivors().into_iter().collect();
        let mut removed = 0;
        for i in 0..plan.candidates {
            let a = plan.a_of(i);
            let p = plan.params(a);
            if kind.check(&p).is_err() {
                assert!(!kept.contains(&a), "{} a = {a} is not a candidate", kind.name());
                continue;
            }
            let v = kind.value(&p);
            let factors: Vec<u64> = primes.iter().copied().filter(|&q| v.is_divisible_u(q as u32) && v != q).collect();
            let prime = v.is_probably_prime(30) != IsPrime::No;
            assert!(kept.contains(&a) || !factors.is_empty(), "{} a = {a} removed without a factor", kind.name());
            assert!(!prime || kept.contains(&a), "{} a = {a}: prime {v} removed", kind.name());
            if v >= depth {
                let law = kind.law_modulus(plan.l).unwrap_or(4);
                let catchable = factors.iter().any(|&q| q < BRUTE_BELOW || ((q - 1) % law == 0 && kind.splits(q)));
                assert_eq!(kept.contains(&a), !catchable, "{} a = {a}: factors {factors:?}", kind.name());
            }
            removed += usize::from(!kept.contains(&a));
        }
        assert!(removed > 0, "{}: the sieve removed nothing", kind.name());
    }
}

/// Equality: for every row of the tests above (each kind, small and large numbers, a's of both signs) and several
/// stage plans, the sieve leaves bit for bit what the reference sieve leaves (every prime filtered, u128 arithmetic,
/// classes listed and sorted).
#[test]
fn sieve_equals_reference() {
    let mut specs = rows();
    specs.push(ranged(&GSPIRAL, 1, 2, None, 0, 600));
    specs.push(ranged(&GSPIRAL_MIRROR, 2, 3, None, 1, 300));
    specs.push(ranged(&GMULT, 1, 5, Some(1), 0, 600));
    specs.push(ranged(&ESPIRAL, 1, 4, None, 2, 600));
    specs.push(ranged(&ESPIRAL, 3, 7, None, 4, 300));
    specs.push(ranged(&GSPIRAL, 64, 1001, None, 1, 20_001));
    specs.push(ranged(&ESPIRAL, 96, 1000, None, 0, 10_000));
    specs.push(ranged(&GMULT, 32, 999, Some(7), 0, 10_000));
    let mut compared = 0;
    let mut removed = 0;
    for spec in specs {
        let kind = spec.kind;
        let plan = plan_spiral(&target(0, 0), &spec).unwrap();
        for stages in [&[1u64 << 12][..], &[1 << 8, 1 << 11, (1 << 11) + 1, 1 << 15, 1 << 20][..], &[1 << 22][..]] {
            let mut r = SpiralSieve::new(&plan);
            let mut s = SpiralSieve::new(&plan);
            for &d in stages {
                r.sieve_to_reference(kind, d, 3).unwrap();
                s.sieve_to(kind, d, 3).unwrap();
            }
            assert_eq!(s, r, "{} L = {} b = {} {stages:?}", kind.name(), plan.l, plan.b);
            compared += 1;
            removed += count_ones(&SpiralSieve::new(&plan).bits) - count_ones(&r.bits);
        }
    }
    assert!(compared >= 36 && removed > 10_000, "{compared} {removed}");
    eprintln!("spiral sieve_equals_reference: {compared} sieves equal, {removed} candidates removed by the references");
}

/// Deep stages, above 2^40 (the old limit), 2^56 and 2^61: a stage removes exactly the candidates that trial division
/// by its primes removes (N mod q by the ring arithmetic of [`SpiralKind::value_mod`], for every split q of the stage
/// found here by Miller–Rabin). Each window is centred on a class below 2^31 of the first prime above the depth that
/// has one (searched among q ≡ 1 mod 4L or 6L, which have the most classes), and the stage is a span around that
/// prime, so it removes something (gmult above 2^40: a fixed window, see below). The old sieve refused these bounds; above 2^62 is refused.
#[test]
fn deep_stages() {
    use crate::kind::base::is_prime_u64;
    use rayon::prelude::*;
    let cases: [(u64, &'static SpiralKind, u32, i64, u32, u64, u64); 9] = [
        (1 << 40, &GSPIRAL, 1 << 10, 118, 0, 400, 1 << 26),
        (1 << 40, &ESPIRAL, 3 << 8, 1001, 0, 200, 1 << 26),
        (1 << 40, &GMULT, 64, 1001, 3, 20, 1 << 22),
        (1 << 56, &GSPIRAL, 1 << 16, 118, 0, 400, 1 << 30),
        (1 << 56, &ESPIRAL, 3 << 14, 1001, 0, 200, 1 << 30),
        (1 << 56, &GMULT, 1 << 16, 1001, 3, 20, 1 << 22),
        (1 << 61, &GSPIRAL, 1 << 16, 118, 0, 400, 1 << 30),
        (1 << 61, &ESPIRAL, 3 << 14, 1001, 0, 200, 1 << 30),
        (1 << 61, &GMULT, 1 << 16, 1001, 3, 20, 1 << 22),
    ];
    for (from, kind, l, b, j, half, span) in cases {
        let t0 = std::time::Instant::now();
        let law = kind.law_modulus(l);
        let m = law.unwrap_or(4 * u64::from(l));
        let bq = b as u64;
        let step = kind.step();
        // gmult has no law: a prime has on average two classes, so one below 2^31 is about q/2^32 primes away, out of
        // reach above 2^40; there the window is fixed and the stage only compared with trial division.
        let centred = law.is_some() || from == 1 << 40;
        let mut k = from.div_ceil(m);
        let (q0, a0) = if !centred { (0, 1_000_000_000) } else { loop {
            let found = (k..k + 4096).into_par_iter().map(|k| k * m + 1).filter(|&q| is_prime_u64(q)).find_map_first(|q| {
                let mut hit = None;
                kind.for_each_a_class(q, bq % q, l, j, |a| {
                    if hit.is_none() && (a as i64 - b) % step as i64 == 0 && (1000..(1 << 31) - 1000).contains(&a) {
                        hit = Some(a);
                    }
                });
                hit.map(|a| (q, a))
            });
            if let Some(x) = found {
                break x;
            }
            k += 4096;
        } };
        assert!(!centred || kind.value_mod(q0, a0 % q0, bq % q0, l, j) == 0, "{} the class found", kind.name());
        let t_search = t0.elapsed().as_secs_f64();
        let lo_q = from.max(q0.saturating_sub(span / 2));
        let hi_q = lo_q + span;
        let spec = ranged(kind, l, b, (j > 0).then_some(j), a0 - half * step, a0 + half * step);
        let plan = plan_spiral(&target(0, 0), &spec).unwrap();
        let mut s = SpiralSieve::new(&plan);
        s.depth = lo_q;
        if from == 1 << 40 {
            let mut old = s.clone();
            assert!(old.sieve_to_reference(kind, hi_q, 4).is_err(), "the old sieve refused bounds above 2^40");
        }
        let st = s.sieve_to(kind, hi_q, 4).unwrap();
        let qs: Vec<u64> = match law {
            Some(m) => (lo_q.div_ceil(m)..hi_q.div_ceil(m)).into_par_iter().map(|k| k * m + 1).filter(|&q| q >= lo_q && is_prime_u64(q)).collect(),
            None => (0..span / 2).into_par_iter().map(|i| (lo_q | 1) + 2 * i).filter(|&q| q < hi_q && is_prime_u64(q) && kind.splits(q)).collect(),
        };
        assert!((!centred || qs.contains(&q0)) && qs.len() > 20, "{} {}", kind.name(), qs.len());
        let want: Vec<u64> = (0..plan.candidates)
            .into_par_iter()
            .map(|i| plan.a_of(i))
            .filter(|&a| plan.kind.check(&plan.params(a)).is_ok())
            .filter(|&a| !qs.iter().any(|&q| kind.value_mod(q, a % q, bq % q, l, j) == 0))
            .collect();
        assert!(!centred || (st.removed > 0 && !s.survivors().contains(&a0)), "{} from {from}: the stage removed nothing", kind.name());
        assert_eq!(s.survivors(), want, "{} from {from}", kind.name());
        eprintln!("deep stage {} L = {l} at {q0}: {} primes, {} of {} removed; search {t_search:.1} s, stage {:.1} s, all {:.1} s", kind.name(), qs.len(), st.removed, plan.candidates, st.seconds, t0.elapsed().as_secs_f64());
    }
    let plan = plan_spiral(&target(0, 0), &ranged(&GMULT, 64, 1001, Some(3), 0, 400)).unwrap();
    let e = SpiralSieve::new(&plan).sieve_to(&GMULT, (1 << 62) + 1, 2).unwrap_err();
    assert!(e.contains("above 2^62"), "{e}");
}

/// Plans by digits: L and b by the size rule, a window whose ends have the digits, windows that never overlap, the
/// seed moving the window; explicit ranges keep their parity; bad requests refused.
#[test]
fn plans_by_digits_and_windows() {
    for kind in SPIRAL_KINDS {
        let spec = SpiralSpec { kind, l: None, b: None, j: None, lo: None, hi: None };
        let p = plan_spiral(&target(80, 7), &spec).unwrap();
        assert_eq!(p.l, kind.default_l(80));
        assert_eq!(p.digit_range, (80, 80), "{}", kind.name());
        assert!(p.band.0 <= p.lo && p.hi <= p.band.1);
        assert!(p.candidates > 100, "{}", kind.name());
        if kind.step() == 2 {
            assert_eq!(p.lo % 2, (p.b % 2) as u64);
        }
        let mut seen = vec![(p.lo, p.hi)];
        for w in 1..6 {
            let Some(q) = p.window(w) else { break };
            assert!(q.band.0 <= q.lo && q.hi <= q.band.1);
            assert!(seen.iter().all(|&(a, b)| q.hi <= a || q.lo >= b), "window {w} overlaps");
            assert_eq!(q.digit_range, (80, 80), "{} window {w}", kind.name());
            seen.push((q.lo, q.hi));
        }
        let p2 = plan_spiral(&target(80, 8), &spec).unwrap();
        assert!(p2.lo != p.lo || p.band.1 - p.band.0 <= p.hi - p.lo);
    }
    // Explicit: parity kept, range checks.
    let p = plan_spiral(&target(0, 0), &ranged(&GSPIRAL, 4, 7, None, 0, 100)).unwrap();
    assert_eq!((p.lo, p.candidates), (1, 50));
    assert!(plan_spiral(&target(0, 0), &ranged(&GSPIRAL, 3, 7, None, 0, 100)).is_err(), "L = 3 is not a power of 2");
    assert!(plan_spiral(&target(0, 0), &SpiralSpec { kind: &GSPIRAL, l: Some(4), b: None, j: None, lo: Some(0), hi: Some(10) }).is_err());
    assert!(plan_spiral(&target(0, 0), &ranged(&GSPIRAL, 4, 7, Some(1), 0, 100)).is_err(), "no j for gspiral");
    assert!(plan_spiral(&target(0, 0), &ranged(&GMULT, 4, 7, Some(65), 0, 100)).is_err());
    assert!(plan_spiral(&target(0, 0), &ranged(&GSPIRAL, 4, 0, None, 0, 100)).is_err(), "b >= 1");
    assert!(plan_spiral(&target(0, 0), &ranged(&GSPIRAL, 4, 7, None, 0, 1 << 32)).is_err());
    assert!(plan_spiral(&target(0, 0), &ranged(&ESPIRAL, 12, 7, None, 0, 100)).unwrap().lo == 4);
}

/// Record sizes: the start-up timing of a hunt (`time_tests`), of `--device auto` and `kt estimate` (`time_compared`,
/// then the processor's rate on the threads by [`crate::autodevice::measure_cpu`]) returns in seconds at 300,000
/// digits, where one whole probable-prime test takes about an hour; the time is then an estimate, said so. A watchdog
/// stops the test process if the timing runs on.
#[test]
fn startup_timing_is_bounded_at_record_size() {
    use crate::autodevice::{measure_cpu, watchdog, Work};
    let _dog = watchdog(120.0, "the spiral family's start-up timing at 300,000 digits");
    for kind in SPIRAL_KINDS {
        let plan = plan_spiral(&target(300_000, 1), &SpiralSpec { kind, l: None, b: None, j: None, lo: None, hi: None }).unwrap();
        let t0 = Instant::now();
        let t = crate::search::median(&time_tests(&plan));
        let tc = crate::search::median(&time_compared(&plan));
        let cpu = measure_cpu(tc, 1.0, 4, Work { tests: Some(1 << 20), seconds: None }, &mut || rate_on_threads(&plan, 4));
        let secs = t0.elapsed().as_secs_f64();
        let name = kind.name();
        assert!(secs < 20.0, "{name}: the start-up timing took {secs:.1} s");
        assert!(t > 60.0 && tc > 60.0, "{name}: a whole test at {} digits takes minutes, not {t} s / {tc} s", plan.digit_range.0);
        assert!(cpu.source().contains("estimated"), "{name}: {cpu:?}");
    }
}

/// Record sizes: the processor's rate on all the hunt's threads (`rate_on_threads`) returns in seconds at 300,000
/// digits, measured from parts of tests run on every thread at once. A watchdog stops the test process if it runs on.
#[test]
fn rate_on_threads_is_bounded_at_record_size() {
    let _dog = crate::autodevice::watchdog(120.0, "the spiral family's rate on the threads at 300,000 digits");
    for kind in SPIRAL_KINDS {
        let plan = plan_spiral(&target(300_000, 1), &SpiralSpec { kind, l: None, b: None, j: None, lo: None, hi: None }).unwrap();
        let t0 = Instant::now();
        let r = rate_on_threads(&plan, 4);
        let secs = t0.elapsed().as_secs_f64();
        assert!(secs < 20.0, "{}: the rate on the threads took {secs:.1} s", kind.name());
        assert!(r > 0.0 && r < 4.0 / 60.0, "{}: 4 threads make far less than a test a minute at this size: {r}", kind.name());
    }
}

/// Where both are cheap (about 3,500 digits), the rate on 4 threads from parts of tests is within a factor of 2
/// either way of the rate from whole tests on 4 threads (the best of two of each, as another program may share the
/// processor).
#[test]
fn rate_from_parts_matches_whole_tests_on_threads() {
    for kind in SPIRAL_KINDS {
        let plan = plan_spiral(&target(3_500, 1), &SpiralSpec { kind, l: None, b: None, j: None, lo: None, hi: None }).unwrap();
        let best = |f: &dyn Fn() -> f64| f().max(f());
        let whole = best(&|| rate_on_threads_whole(&plan, 4));
        let parts = best(&|| rate_on_threads_parts(&plan, 4));
        let r = parts / whole;
        assert!((0.5..=2.0).contains(&r), "{}: {parts:.3} tests/s from parts against {whole:.3} from whole tests", kind.name());
    }
}

/// The estimate from part of a probable-prime test against a whole test where both are cheap (about 3,500 digits, a
/// whole test under a second): the least of three estimates within a factor of 2 either way of the least of two whole
/// tests (the least of each, as another program may share the processor).
#[test]
fn estimate_matches_a_whole_test() {
    for kind in SPIRAL_KINDS {
        let plan = plan_spiral(&target(3_500, 1),&SpiralSpec { kind, l: None, b: None, j: None, lo: None, hi: None }).unwrap();
        let n = timed_values(&plan, false).remove(0);
        let whole = (0..2)
            .map(|_| {
                let t = Instant::now();
                prp_checked(&n, None).unwrap();
                t.elapsed().as_secs_f64()
            })
            .fold(f64::INFINITY, f64::min);
        let est = (0..3).map(|_| estimate_prp(&n)).min_by(|a, b| a.seconds.total_cmp(&b.seconds)).unwrap();
        let r = est.seconds / whole;
        assert!((0.5..=2.0).contains(&r), "{}: estimate {:.4} s ({}) against a whole test of {whole:.4} s", kind.name(), est.seconds, est.words());
    }
}

/// A hunt whose test time was estimated from part of a test says so in its record (`t_test_estimated`, no samples);
/// one timed by whole tests leaves the field out.
#[test]
fn record_says_when_the_test_time_was_estimated() {
    let results = temp_results("estimated_flag");
    for (budget, tag, want) in [(Some(0.0), "e", true), (None, "w", false)] {
        crate::autodevice::set_budget_for_test(budget);
        let mut cfg = config(ranged(&GSPIRAL, 4, 1000, None, 0, 1200), tag, &results);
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
/// window when asked, and refuses a resume with other settings or of another kind.
#[test]
fn resume_and_next_window() {
    let results = temp_results("resume");
    let spec = ranged(&GSPIRAL, 4, 1000, None, 0, 1200);
    let in_first = gmp_primes(&plan_spiral(&target(0, 0), &spec).unwrap()).len() as u64;
    let mut cfg = config(spec, "r", &results);
    cfg.next_window = Some(true);
    cfg.twins = Some(in_first + 2);
    cfg.batch = Some(7);
    cfg.max_tests = Some(20);
    let first = hunt(&cfg, &AtomicBool::new(false)).unwrap();
    assert_eq!((first.status.as_str(), first.next_index), ("test cap", 20));
    cfg.max_tests = None;
    let rec = hunt(&cfg, &AtomicBool::new(false)).unwrap();
    assert_eq!(rec.status, "target of finds reached");
    assert_eq!(rec.twins.len() as u64, in_first + 2);
    assert_eq!(rec.windows.len(), 1);
    let mut straight = config(spec, "s", &results);
    straight.next_window = Some(true);
    straight.twins = Some(in_first + 2);
    straight.threads = 2;
    let s = hunt(&straight, &AtomicBool::new(false)).unwrap();
    let key = |r: &HuntRecord| r.twins.iter().map(|t| (t.k.clone(), t.index)).collect::<Vec<_>>();
    assert_eq!(key(&s), key(&rec));
    assert_eq!((s.next_index, s.tests_plus, s.fermat_prp), (rec.next_index, rec.tests_plus, rec.fermat_prp));
    let other = config(ranged(&GSPIRAL, 4, 1002, None, 0, 1200), "r", &results);
    assert!(hunt(&other, &AtomicBool::new(false)).unwrap_err().contains("other settings"));
    let other = config(ranged(&GSPIRAL_MIRROR, 4, 1000, None, 0, 1200), "r", &results);
    assert!(hunt(&other, &AtomicBool::new(false)).unwrap_err().contains("is a hunt of kind gspiral"));
    std::fs::remove_dir_all(&results).ok();
}

/// The sieve file round-trips, and a damaged one is refused.
#[test]
fn sieve_file_round_trip() {
    let results = temp_results("sievefile");
    for spec in rows() {
        let plan = plan_spiral(&target(0, 0), &spec).unwrap();
        let mut s = SpiralSieve::new(&plan);
        s.sieve_to(spec.kind, 1 << 12, 2).unwrap();
        let path = results.join(format!("{}.sieve", spec.kind.name()));
        s.save(&path).unwrap();
        let back = SpiralSieve::load(&path).unwrap();
        assert_eq!(back, s);
        assert!(back.fits(&plan));
        let mut bytes = std::fs::read(&path).unwrap();
        let last = bytes.len() - 1;
        bytes[last] ^= 1;
        std::fs::write(&path, &bytes).unwrap();
        assert!(SpiralSieve::load(&path).unwrap_err().contains("checksum"));
    }
    std::fs::remove_dir_all(&results).ok();
}

/// 0.5.0 (T57): another kind is named for a number not proved only when the number is of that kind's form, read
/// from the number itself: B^(2^k) + 1 with B < 2^32 for gfermat, W² − W + 1 with W = B^(2^(k−1)) for cyclo-plus.
#[test]
fn other_kind_only_for_its_form() {
    use rug::ops::Pow;
    let gf = |b: u64, k: u32| Integer::from(b).pow(1u32 << k) + 1u32;
    // 242^4 + 1 = |(11 + 11i)^4 − i|²; 17 = 2^4 + 1 (the least B: 2 at k = 2, not 4 at k = 1).
    assert_eq!(other_kind(&gf(242, 2)), Some(("gfermat", 242, 2)));
    assert_eq!(GSPIRAL.value(&SpiralParams { l: 4, a: 11, b: 11, j: 0 }), gf(242, 2));
    assert_eq!(other_kind(&Integer::from(17)), Some(("gfermat", 2, 2)));
    assert_eq!(other_kind(&gf(30, 5)), Some(("gfermat", 30, 5)));
    // The gmult (j = 4) diagonal 2^20·85^32 + 1 = (2^5·85^8)^4 + 1: B is above 2^32, so no kind.
    let n = GMULT.value(&SpiralParams { l: 16, a: 85, b: 85, j: 4 });
    assert_eq!(n, Integer::from(2).pow(20u32) * Integer::from(85).pow(32u32) + 1u32);
    assert_eq!(other_kind(&n), None);
    assert_eq!(other_kind_text(&n), "no kind in this program proves it");
    // B below 2^32 only: (2^32 + 2)^2 + 1 is of no kind; 2^64 + 1 is gfermat with its least B, 2 at k = 6.
    assert_eq!(other_kind(&gf((1 << 32) + 2, 1)), None);
    assert_eq!(other_kind(&gf((1 << 32) - 2, 1)), Some(("gfermat", (1 << 32) - 2, 1)));
    assert_eq!(other_kind(&gf(1 << 32, 1)), Some(("gfermat", 2, 6)));
    // cyclo-plus: b^(2^n) − b^(2^(n−1)) + 1 with W = b^(2^(n−1)); and W² + W + 1 = (W + 1)² − (W + 1) + 1.
    let cp = |b: u64, n: u32| {
        let w = Integer::from(b).pow(1u32 << (n - 1));
        Integer::from(w.square_ref()) - &w + 1u32
    };
    assert_eq!(other_kind(&cp(1432, 2)), Some(("cyclo-plus", 1432, 2)));
    assert_eq!(other_kind(&cp(3, 3)), Some(("cyclo-plus", 3, 3)));
    // 73 = 9² − 9 + 1 = 8² + 8 + 1 with 9 = 3²; 43 = 7² − 7 + 1, but 7 is not a power B^(2^(n−1)) with n >= 2.
    assert_eq!(other_kind(&Integer::from(73)), Some(("cyclo-plus", 3, 2)));
    assert_eq!(other_kind(&Integer::from(43)), None);
    assert_eq!(other_kind(&Integer::from(101)), Some(("gfermat", 10, 1)));
    assert_eq!(other_kind(&Integer::from(103)), None);
}

/// Rough timing, not a test of speed: the sieve stage of one window against the reference, survivors compared.
#[test]
#[ignore = "timing: cargo test -p kt-core --release -- --ignored --nocapture sieve_timing"]
fn sieve_timing_spiral() {
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let spec = ranged(&GSPIRAL, 1 << 16, 1000, None, 1_000_000, 1_004_000);
    let depth = 1u64 << 34;
    let plan = plan_spiral(&target(0, 0), &spec).unwrap();
    let mut r = SpiralSieve::new(&plan);
    let tr = r.sieve_to_reference(&GSPIRAL, depth, threads).unwrap().seconds;
    let mut s = SpiralSieve::new(&plan);
    let ts = s.sieve_to(&GSPIRAL, depth, threads).unwrap().seconds;
    assert_eq!(s, r);
    eprintln!("timing gspiral L=2^16 {} a to 2^34: reference {tr:.2} s, new {ts:.2} s, {threads} threads", plan.candidates);
}

use crate::device::gmp_general::{comparable, GmpGeneral};
use crate::device::FermatDevice;

/// A hunt of `spec` on the device `dev` (or the processor) under its own tag.
fn hunt_on(spec: SpiralSpec, name: &str, dev: Option<&GmpGeneral>) -> (Result<HuntRecord>, PathBuf) {
    let results = temp_results(name);
    let rec = hunt_in(&config(spec, "h", &results), dev);
    (rec, results)
}

/// A hunt (or its resume) of `cfg` on the device `dev`, or on the processor.
fn hunt_in(cfg: &HuntConfig, dev: Option<&GmpGeneral>) -> Result<HuntRecord> {
    crate::search::hunt_with(cfg, &AtomicBool::new(false), dev.map(|d| d as &dyn FermatDevice))
}

/// 0.8.0, `--device auto`: the choice handed in by `kt hunt` goes into the session and into the record of the tag it
/// made, the card's (injected rates favour it) with the device, the processor's (rates favour it) without; a resume
/// with another choice keeps the record's. The finds and "not proved" lines are those of the processor's hunt.
#[test]
fn auto_choice_is_recorded() {
    let spec = ranged(&GSPIRAL, 4, 118, None, 0, 1200);
    let (cpu, cpu_dir) = hunt_on(spec, "acpu", None);
    let cpu = cpu.unwrap();
    assert_eq!((cpu.device_choice.as_ref(), cpu.sessions[0].device_choice.as_ref()), (None, None));
    let card = crate::autodevice::test_choice(500.0, 20.0);
    let results = temp_results("acard");
    let mut cfg = config(spec, "h", &results);
    cfg.max_tests = Some(cpu.first_tests() / 2);
    cfg.device_choice = Some(card.clone());
    let first = hunt_in(&cfg, Some(&GmpGeneral::new(9))).unwrap();
    assert_eq!((first.device_choice.as_ref(), first.sessions[0].device_choice.as_ref()), (Some(&card), Some(&card)));
    let proc = crate::autodevice::test_choice(1.0, 700.0);
    cfg.max_tests = None;
    cfg.device_choice = Some(proc.clone());
    let done = hunt_in(&cfg, None).unwrap();
    assert_eq!((done.device_choice.as_ref(), done.sessions[1].device_choice.as_ref()), (Some(&card), Some(&proc)));
    let ks = |r: &HuntRecord| r.twins.iter().map(|t| t.k.clone()).collect::<Vec<_>>();
    assert_eq!(ks(&done), ks(&cpu));
    assert_eq!((done.tests_plus, &done.rejected), (cpu.tests_plus, &cpu.rejected));
    std::fs::remove_dir_all(&results).ok();
    std::fs::remove_dir_all(&cpu_dir).ok();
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

/// The same record on the processor and on a device apart from the fields that may differ (the list pinned in
/// [`comparable`], as the user guide gives it), the same certificates apart from the lines of the run, and what is
/// known of the fields that differ: no failed check, flagged digit or error of the transform on the processor; on
/// the device a check per test it made at least, and a failed check or flagged digit only on a test it handed to the
/// processor. Sessions are compared when both records have as many.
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
    assert!(dev.gerbicz_checks >= made, "{what}: {} checks, {made} tests", dev.gerbicz_checks);
    assert!(dev.gerbicz_failures + dev.fft_fallbacks <= handed, "{what}");
}

// 0.8.0: each spiral kind hunted with its probable-prime tests on a device (GMP behind the device's interface, in
/// batches of 9) finds and proves what the processor does, with the same certificates, "not proved" lines and
/// counts; the session names the device and its counts. A device that refuses numbers above a size or fails on some
/// calls gives the same record, the rest counted as handed to the processor.
#[test]
fn device_hunts_match_the_processor() {
    let rows = [
        ranged(&GSPIRAL, 4, 118, None, 0, 1200),
        ranged(&GSPIRAL_MIRROR, 4, 118, None, 0, 1200),
        ranged(&GMULT, 4, 104, Some(4), 0, 800),
        ranged(&ESPIRAL, 4, 100, None, 50, 700),
    ];
    for (r, spec) in rows.into_iter().enumerate() {
        let kind = spec.kind;
        let (cpu, cpu_dir) = hunt_on(spec, &format!("dcpu_{r}"), None);
        let cpu = cpu.unwrap();
        assert_eq!((cpu.sessions[0].device.as_str(), cpu.sessions[0].card_tests), ("cpu", None));
        let dev = GmpGeneral::new(9);
        let (got, dir) = hunt_on(spec, &format!("dall_{r}"), Some(&dev));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, kind.name());
        let s = &got.sessions[0];
        assert_eq!((s.device.as_str(), s.simd.as_str(), s.card_to_processor), ("gmp-general", "card", Some(0)), "{}", kind.name());
        assert_eq!(s.card_tests, Some(got.tests_plus), "{}: one test per candidate on the device", kind.name());
        std::fs::remove_dir_all(&dir).ok();
        let plan = plan_spiral(&target(0, 0), &spec).unwrap();
        let mid_bits = u64::from(kind.value(&plan.params(plan.a_of(plan.candidates / 2))).significant_bits());
        let dev = GmpGeneral { max_bits: Some(mid_bits), fail_calls: [1, 3].into_iter().collect(), ..GmpGeneral::new(9) };
        let (got, dir) = hunt_on(spec, &format!("dpart_{r}"), Some(&dev));
        let got = got.unwrap();
        same_hunt(&cpu, &cpu_dir, &got, &dir, kind.name());
        let s = &got.sessions[0];
        assert!(s.card_tests.unwrap() > 0 && s.card_to_processor.unwrap() > 0, "{}: {:?} {:?}", kind.name(), s.card_tests, s.card_to_processor);
        assert_eq!(s.card_tests.unwrap() + s.card_to_processor.unwrap(), got.tests_plus, "{}", kind.name());
        std::fs::remove_dir_all(&dir).ok();
        std::fs::remove_dir_all(&cpu_dir).ok();
    }
}

/// 0.8.0: a device that answers "probable prime" for a composite number stops the hunt with an error that says the
/// card and GMP disagree; nothing is recorded for it, neither a find nor a rejection. (A wrong "composite" for a
/// prime is outside what the hunt can see: the Gerbicz-Li check on the device guards that answer.)
#[test]
fn a_wrong_prime_of_the_device_is_an_error() {
    let spec = ranged(&GSPIRAL, 4, 118, None, 0, 1200);
    let dev = GmpGeneral { wrong_prime: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(9) };
    let (got, dir) = hunt_on(spec, "dwrong", Some(&dev));
    let e = got.expect_err("a wrong probable prime is an error");
    assert!(e.contains("does not confirm") && e.contains("disagree"), "{e}");
    let rec = read_record(&dir.join("h.json")).unwrap();
    assert!(rec.status.starts_with("error"), "{}", rec.status);
    let plan = plan_spiral(&target(0, 0), &spec).unwrap();
    for t in &rec.twins {
        let a: u64 = t.k.parse().unwrap();
        assert_ne!(GSPIRAL.value(&plan.params(a)).is_probably_prime(30), IsPrime::No);
    }
    assert!(rec.rejected.iter().all(|x| x.reason.starts_with("not proved")), "{:?}", rec.rejected);
    std::fs::remove_dir_all(&dir).ok();
}

/// A report of the device, as `kt hunt --device gpu` gives the hunt.
fn report() -> crate::device::DeviceReport {
    crate::device::DeviceReport { name: "gmp-general".into(), batch: 9, arith: String::new(), trial: Vec::new(), tests_per_second: 0.0 }
}

/// 0.8.0 review: a card whose calls fail (an error, or a short answer) is called no more after three failures in a
/// session; the record is the processor's, every test of the session handed to the processor. A short answer alone
/// sends its numbers to the processor and the rest stay on the card.
#[test]
fn three_card_errors_leave_the_card_for_the_session() {
    let spec = ranged(&GSPIRAL, 4, 118, None, 0, 1200);
    let (cpu, cpu_dir) = hunt_on(spec, "eccpu", None);
    let cpu = cpu.unwrap();
    let short = GmpGeneral { short_calls: [1].into_iter().collect(), ..GmpGeneral::new(9) };
    let (got, dir) = hunt_on(spec, "ecshort", Some(&short));
    let got = got.unwrap();
    same_hunt(&cpu, &cpu_dir, &got, &dir, "a short answer");
    let s = &got.sessions[0];
    assert_eq!((s.card_tests.unwrap() + s.card_to_processor.unwrap(), s.card_to_processor.unwrap() > 0), (got.tests_plus, true));
    std::fs::remove_dir_all(&dir).ok();
    let dev = GmpGeneral { fail_calls: [0, 2, 3, 4].into_iter().collect(), short_calls: [1].into_iter().collect(), ..GmpGeneral::new(9) };
    let (got, dir) = hunt_on(spec, "ecdev", Some(&dev));
    let got = got.unwrap();
    same_hunt(&cpu, &cpu_dir, &got, &dir, "three errors");
    assert_eq!(*dev.calls.lock().unwrap(), 3);
    assert_eq!((got.sessions[0].card_tests, got.sessions[0].card_to_processor), (Some(0), Some(got.tests_plus)));
    std::fs::remove_dir_all(&dir).ok();
    std::fs::remove_dir_all(&cpu_dir).ok();
}

/// 0.8.0 review: the card's counts are those of the candidates applied. A target of finds reached inside a batch of
/// 32 gives the counts and the position of a hunt in batches of 1, and its resume to the next find counts each test
/// once.
#[test]
fn counts_of_a_batch_cut_by_the_target() {
    let spec = ranged(&GSPIRAL, 4, 118, None, 0, 1200);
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

/// 0.8.0 review: an answer with a failed check is counted as handed to the processor and the record is the
/// processor's; three failed checks in a row stop the hunt by the rule of the K*2^m hunts.
#[test]
fn failed_checks_on_the_card() {
    let spec = ranged(&GSPIRAL, 4, 118, None, 0, 1200);
    let (cpu, cpu_dir) = hunt_on(spec, "fccpu", None);
    let cpu = cpu.unwrap();
    let plan = plan_spiral(&target(0, 0), &spec).unwrap();
    let first = GSPIRAL.value(&plan.params(cpu.twins[0].k.parse().unwrap())).to_string();
    let one = GmpGeneral { failed_check: [first].into_iter().collect(), ..GmpGeneral::new(9) };
    let (got, dir) = hunt_on(spec, "fcone", Some(&one));
    let got = got.unwrap();
    same_hunt(&cpu, &cpu_dir, &got, &dir, "one failed check");
    let s = &got.sessions[0];
    assert_eq!((s.card_tests, s.card_to_processor, got.gerbicz_failures), (Some(got.tests_plus - 1), Some(1), 1));
    std::fs::remove_dir_all(&dir).ok();
    let bad = GmpGeneral { failed_check: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(9) };
    let (got, dir) = hunt_on(spec, "fcbad", Some(&bad));
    let e = got.expect_err("three failed checks in a row stop the hunt");
    assert!(e.contains("3 numbers in a row") && e.contains("not reliable"), "{e}");
    let rec = read_record(&dir.join("h.json")).unwrap();
    assert!(rec.status.starts_with("error") && rec.next_index >= 3 && rec.next_index < cpu.next_index, "{} {}", rec.status, rec.next_index);
    std::fs::remove_dir_all(&dir).ok();
    std::fs::remove_dir_all(&cpu_dir).ok();
}

/// 0.8.0 review: a card hunt stopped inside (its test cap) and resumed on the card or on the processor, a processor's
/// hunt resumed on the card, and a hunt stopped by a disagreement of the card resumed on the processor, give the
/// record of the processor's hunt run straight through apart from the pinned fields; the record keeps the device the
/// hunt was made on.
#[test]
fn stopped_card_hunts_resume_on_either_device() {
    let rows = [ranged(&GSPIRAL, 4, 118, None, 0, 1200), ranged(&GMULT, 4, 104, Some(4), 0, 800), ranged(&ESPIRAL, 4, 100, None, 50, 700)];
    for (r, spec) in rows.into_iter().enumerate() {
        let (cpu, cpu_dir) = hunt_on(spec, &format!("rcpu_{r}"), None);
        let cpu = cpu.unwrap();
        for (first_card, second_card) in [(true, true), (true, false), (false, true)] {
            let what = format!("{} {first_card} {second_card}", spec.kind.name());
            let results = temp_results(&format!("r{first_card}{second_card}_{r}"));
            let mut cfg = config(spec, "h", &results);
            cfg.batch = Some(9);
            cfg.max_tests = Some(cpu.tests_plus / 2);
            let dev = GmpGeneral::new(9);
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
        if r == 0 {
            let wrong = GmpGeneral { wrong_prime: ["*".to_string()].into_iter().collect(), ..GmpGeneral::new(9) };
            let results = temp_results("rwrong");
            let cfg = config(spec, "h", &results);
            assert!(hunt_in(&cfg, Some(&wrong)).unwrap_err().contains("disagree"));
            let rec = hunt_in(&cfg, None).unwrap();
            same_hunt(&cpu, &cpu_dir, &rec, &results, "resumed after a disagreement");
            std::fs::remove_dir_all(&results).ok();
        }
        std::fs::remove_dir_all(&cpu_dir).ok();
    }
}
