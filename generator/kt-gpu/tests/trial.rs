//! The batch trial on the card (part 2, Task 4): a few batch sizes around the table's, the fastest taken, its rate
//! the test time of the sieve's depth rule. Skips itself with a printed line when no graphics card is found.

use kt_core::family::Form;
use kt_gpu::arith::arith_for;
use kt_gpu::card::{devices, Card};
use kt_gpu::trial::{batch_trial, WHOLE_TEST_FACTOR};
use rug::Integer;

/// 10,000 digits for a 40-bit K (the trial program's first size), and a known probable prime there.
const M10K: u32 = 33178;
const P10K: u64 = 800339819235;

#[test]
fn trial_picks_a_batch_and_a_rate() {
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

/// A form outside the card's table is refused with a plain message, before any work on the card.
#[test]
fn trial_refuses_a_size_outside_the_table() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let mut card = Card::open(0).unwrap();
    let e = batch_trial(&mut card, &Form { k: Integer::from(P10K), m: 9_000 }, 1.0).unwrap_err();
    assert!(e.contains("table"), "{e}");
    assert_eq!(card.calls(), 0);
}
