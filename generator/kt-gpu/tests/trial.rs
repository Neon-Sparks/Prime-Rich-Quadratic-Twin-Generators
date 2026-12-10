//! The batch trial on the card (part 2, Task 4): a few batch sizes around the table's, the fastest taken, its rate
//! the test time of the sieve's depth rule. Skips itself with a printed line when no graphics card is found.

use kt_core::family::Form;
use kt_gpu::arith::arith_for;
use kt_gpu::card::{devices, Card};
use kt_gpu::trial::{batch_trial, batch_trial_signed, WHOLE_TEST_FACTOR};
use rug::Integer;

/// One test at a time on the card: these tests measure rates, and two trials at once halve each other's.
static ONE: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// 10,000 digits for a 40-bit K (the trial program's first size), and a known probable prime there.
const M10K: u32 = 33178;
const P10K: u64 = 800339819235;

#[test]
fn trial_picks_a_batch_and_a_rate() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let mut card = Card::open(0).unwrap();
    let form = Form { k: Integer::from(P10K), m: M10K };
    let table = arith_for(&form).unwrap().batch;
    let r = batch_trial(&mut card, &form, 1.0).unwrap();
    for (b, rate) in &r.trial {
        println!("trial: batch {b}: {rate:.1} tests/s ({:.1} from the squarings alone)", rate / WHOLE_TEST_FACTOR);
    }
    println!("taken: batch {}, {:.1} tests/s; {}; {}", r.batch, r.tests_per_second, r.arith, r.name);
    let batches: Vec<usize> = r.trial.iter().map(|x| x.0).collect();
    assert_eq!(batches, [table / 2, table, 2 * table], "the table's batch, its half and its double");
    let best = r.trial.iter().map(|x| x.1).fold(0.0, f64::max);
    assert_eq!(r.tests_per_second, best, "the fastest row is taken");
    assert_eq!(r.trial.iter().find(|x| x.1 == best).unwrap().0, r.batch);
    assert!((50.0..=300.0).contains(&r.tests_per_second), "{}", r.tests_per_second);
    assert_eq!(r.name, card.info().name);
    assert!(r.arith.contains("2^12"), "{}", r.arith);
}

/// The trial at 1,000,000 digits (length 2^18 with three primes, the longest row), with the hunt's second per batch:
/// the table's batch, its half and its double, and how long the whole trial takes with its check against GMP. Run
/// with `--ignored`.
#[test]
#[ignore = "a few minutes, most of it the check against GMP; run with --ignored"]
fn trial_at_the_longest_row() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let mut card = Card::open(0).unwrap();
    let form = Form { k: Integer::from(P10K), m: 3_321_890 };
    let table = arith_for(&form).unwrap().batch;
    let t = std::time::Instant::now();
    let r = batch_trial(&mut card, &form, 1.0).unwrap();
    let secs = t.elapsed().as_secs_f64();
    for (b, rate) in &r.trial {
        println!("trial: batch {b}: {rate:.4} tests/s");
    }
    println!("taken: batch {}, {:.4} tests/s; {}; whole trial {secs:.1} s", r.batch, r.tests_per_second, r.arith);
    let batches: Vec<usize> = r.trial.iter().map(|x| x.0).collect();
    assert_eq!(batches, [table / 2, table, 2 * table], "the table's batch, its half and its double");
    assert!(r.arith.contains("2^18") && r.arith.contains("three primes"), "{}", r.arith);
}

/// The trial of K·2^m + 1 (kind proth) at 10,000 digits (two primes, the whole squaring in one kernel) and 125,000
/// digits (three primes, the joined kernels): its residues are checked against GMP's for that sign as the trial of
/// K·2^m − 1 checks its own, and its rate is not far below that of K·2^m − 1 (the fold is the only kernel that
/// differs; a rough check, the card may be shared). The rates of both signs are printed.
#[test]
fn trial_of_plus_runs_near_the_rate_of_minus() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let mut card = Card::open(0).unwrap();
    for m in [M10K, 415_199] {
        let form = Form { k: Integer::from(P10K), m };
        let minus = batch_trial_signed(&mut card, &form, false, 1.0).unwrap();
        let plus = batch_trial_signed(&mut card, &form, true, 1.0).unwrap();
        let sq = |r: &kt_core::device::DeviceReport| r.tests_per_second / WHOLE_TEST_FACTOR * f64::from(m);
        println!(
            "m = {m}, {}: squarings per second, K*2^m-1 {:.0} (batch {}), K*2^m+1 {:.0} (batch {})",
            plus.arith,
            sq(&minus),
            minus.batch,
            sq(&plus),
            plus.batch
        );
        assert_eq!(plus.arith, minus.arith);
        assert!(plus.tests_per_second > 0.5 * minus.tests_per_second, "m = {m}: +1 far slower than -1");
    }
}

/// A form outside the card's table is refused with a plain message, before any work on the card.
#[test]
fn trial_refuses_a_size_outside_the_table() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let mut card = Card::open(0).unwrap();
    let e = batch_trial(&mut card, &Form { k: Integer::from(P10K), m: 9_000 }, 1.0).unwrap_err();
    assert!(e.contains("table"), "{e}");
    assert_eq!(card.calls(), 0);
}
