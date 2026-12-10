//! The rows of lengths 2^19 to 2^24 (three primes) and 2^19 and 2^20 (two primes) on the card: each row against
//! the model word for word and a chain of squarings against GMP, both signs; at the longest row a changed word
//! caught by the check of a short checked chain, and the batch trial taking a batch the card holds. At these
//! lengths the model and GMP take seconds a step, so the checks are short: one squaring and one product per sign
//! against the model, at the smallest m of each row, and a chain of a few hundred squarings against GMP (reduced
//! with the special form of N). Every test skips itself with a printed line when no graphics card is found; the
//! rows from 2^20 are behind `--ignored` (a few minutes each, most of it on the processor).

use kt_core::family::Form;
use kt_core::proof::SpecialMod;
use kt_gpu::arith::{fits_signed, rows, K_BITS};
use kt_gpu::batch::{CardDevice, CardFault};
use kt_gpu::card::{devices, memory_check, Card, Slot};
use kt_gpu::model::{model_product_signed, model_square_signed};
use kt_gpu::{digits_to_int, int_to_digits, r_bits, to_r_form, Arith};
use rug::integer::Order;
use rug::Integer;
use std::time::Instant;

/// splitmix64.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: &Integer) -> Integer {
        let words: Vec<u64> = (0..n.significant_bits() as usize / 64 + 2).map(|_| self.next()).collect();
        Integer::from_digits(&words, Order::Lsf) % n
    }
    /// An odd K of 40 bits.
    fn k(&mut self) -> u64 {
        (self.next() >> 24) | 1 | (1 << 39)
    }
}

/// The first card, or None after printing the skip line.
fn card() -> Option<Card> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(Card::open(0).expect("a card was found, so it opens"))
}

/// K·2^m − 1, or with `plus` K·2^m + 1.
fn modulus(k: u64, m: u32, plus: bool) -> Integer {
    let n = Integer::from(k) << m;
    if plus {
        n + 1u32
    } else {
        n - 1u32
    }
}

/// The table's row of `primes` primes at length 2^`len_log`, and the smallest m it holds that the row before it
/// (of the same primes) does not.
fn row(primes: u32, len_log: u32) -> (Arith, u32) {
    let all = rows(primes);
    let i = all.iter().position(|a| a.len == 1 << len_log).expect("a row of that length");
    let before = &all[i - 1];
    let fits = |a: &Arith, m: u32| fits_signed(a.primes, a.d, a.len, m, false);
    let top = (1..=(before.len / 2) as u32 * before.d).rev().find(|&m| fits(before, m)).unwrap();
    let a = all[i].clone();
    assert!(fits(&a, top + 1));
    (a, top + 1)
}

/// At the row's smallest m, for each sign, with K just below 2^47 (and a random 40-bit K up to 2^20, where two
/// numbers are cheap) in one load of the card: one squaring and one product of random residues against the model
/// word for word, then `steps` squarings of lane 0 from a random residue against the same chain with GMP (reduced
/// through the special form of N), compared in the card's R-form (the card's value minus x·R is a multiple of N).
fn check_row(card: &mut Card, rng: &mut Rng, primes: u32, len_log: u32, steps: u32) {
    let (row, m) = row(primes, len_log);
    let kmax = (1u64 << K_BITS) - 1;
    let ks: Vec<u64> = if len_log <= 20 { vec![kmax, rng.k()] } else { vec![kmax] };
    let a = Arith { batch: ks.len(), ..row };
    let rbits = r_bits(&a, m);
    for plus in [false, true] {
        let clock = Instant::now();
        let what = format!("{} at m = {m}, {}", if plus { "K*2^m+1" } else { "K*2^m-1" }, kt_gpu::trial::describe(&a));
        card.load_signed(&a, &ks, m, plus).unwrap_or_else(|e| panic!("{what}: {e}"));
        let lanes = |rng: &mut Rng| -> Vec<Vec<u32>> {
            ks.iter().map(|&k| int_to_digits(&rng.below(&modulus(k, m, plus)), a.d, a.len)).collect()
        };
        let (x, y) = (lanes(rng), lanes(rng));
        card.write(Slot::X, &x).unwrap();
        card.write(Slot::D, &y).unwrap();
        card.square(Slot::X, 1).unwrap();
        card.product(Slot::D, Slot::X).unwrap();
        let (gx, gy) = (card.read(Slot::X).unwrap(), card.read(Slot::D).unwrap());
        for (i, &k) in ks.iter().enumerate() {
            let want = model_square_signed(&a, k, m, plus, &x[i]);
            assert_eq!(gx[i], want, "{what}, K = {k}: one squaring");
            assert_eq!(gy[i], model_product_signed(&a, k, m, plus, &y[i], &want), "{what}, K = {k}: a product");
        }
        let model = clock.elapsed().as_secs_f64();
        let n = modulus(kmax, m, plus);
        let start = rng.below(&n);
        let mut z = x;
        z[0] = int_to_digits(&to_r_form(&start, &n, rbits), a.d, a.len);
        card.write(Slot::X, &z).unwrap();
        let t = Instant::now();
        card.square(Slot::X, steps).unwrap();
        let got = digits_to_int(&card.read(Slot::X).unwrap()[0], a.d);
        let card_secs = t.elapsed().as_secs_f64();
        let mut red = SpecialMod::new(&Form { k: Integer::from(kmax), m }, !plus);
        let mut x = start;
        for _ in 0..steps {
            x.square_mut();
            red.reduce(&mut x);
        }
        assert!((got - to_r_form(&x, &n, rbits)).is_divisible(&n), "{what}: {steps} squarings differ from GMP");
        println!(
            "{what}: as the model ({model:.1} s with the load), {steps} squarings as GMP ({card_secs:.1} s on the card, \
             {:.1} s in all)",
            clock.elapsed().as_secs_f64()
        );
    }
}

/// The rows of 2^19, two primes and three: against the model and 300 squarings against GMP, both signs.
#[test]
fn rows_of_2_19() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(40);
    for primes in [2, 3] {
        check_row(&mut card, &mut rng, primes, 19, 300);
    }
}

/// The rows of 2^20 (two primes and three) and the three-prime rows of 2^21 and 2^22: against the model and 300
/// squarings against GMP, both signs.
#[test]
#[ignore = "a few minutes, most of it the model and GMP on the processor; run with --ignored"]
fn rows_of_2_20_to_2_22() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(41);
    for (primes, len_log) in [(2, 20), (3, 20), (3, 21), (3, 22)] {
        check_row(&mut card, &mut rng, primes, len_log, 300);
    }
}

/// The three-prime rows of 2^23 and 2^24: against the model and 200 squarings against GMP, both signs.
#[test]
#[ignore = "several minutes, most of it the model and GMP on the processor; run with --ignored"]
fn rows_of_2_23_and_2_24() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(42);
    for len_log in [23, 24] {
        check_row(&mut card, &mut rng, 3, len_log, 200);
    }
}

/// K with N = K·2^m − 1 free of the factors 3 and 5 (so the card runs it).
fn card_ks(rng: &mut Rng, count: usize, m: u32) -> Vec<u64> {
    std::iter::repeat_with(|| rng.k())
        .filter(|&k| {
            let n = modulus(k, m, false);
            !n.is_divisible_u(3) && !n.is_divisible_u(5)
        })
        .take(count)
        .collect()
}

/// At the longest row (2^24, three primes), at its smallest m: a short checked chain through the batch code of the
/// whole test (r = 2 squarings with GMP, t = 4 blocks of L = 10 on the card) fails its check in the lane with a
/// changed word and passes in the other; both pass without the fault.
#[test]
#[ignore = "several minutes, most of it GMP on the processor; run with --ignored"]
fn changed_word_caught_at_the_longest_row() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let (row, m) = row(3, 24);
    let mut rng = Rng(43);
    let fs: Vec<Form> = card_ks(&mut rng, 2, m).into_iter().map(|k| Form { k: Integer::from(k), m }).collect();
    assert_eq!(kt_gpu::arith_for(&fs[0]).map(|a| a.len), Some(row.len), "the table's row of 2^24");
    let cpu = kt_core::device::CpuDevice::new(1, kt_core::fftsq::simd_detected()).unwrap();
    let dev = CardDevice::new(Card::open(0).unwrap(), cpu);
    let chain = (2, 4, 10);
    let t = Instant::now();
    let checks = dev.short_checks(&fs, chain, Some(CardFault::Word { lane: 1, block: 2 })).unwrap();
    assert_eq!(checks, [true, false], "the check fails in the lane with the changed word alone");
    let faulted = t.elapsed().as_secs_f64();
    let clean = dev.short_checks(&fs, chain, None).unwrap();
    assert_eq!(clean, [true, true], "without a fault every check passes");
    println!(
        "m = {m} ({} digits): short checked chains {checks:?} in {faulted:.1} s, {clean:?} in {:.1} s",
        fs[0].digits(),
        t.elapsed().as_secs_f64() - faulted
    );
}

/// The batch trial at the longest row: every batch it tried, and the one it took, fits the card's memory and its
/// largest buffer; its residues equal GMP's (the trial checks that itself).
#[test]
#[ignore = "a few minutes, most of it the trial's check against GMP; run with --ignored"]
fn trial_at_the_longest_row_fits_memory() {
    let Some(mut card) = card() else { return };
    let (row, m) = row(3, 24);
    let form = Form { k: Integer::from(15898321815u64), m };
    assert_eq!(kt_gpu::arith_for(&form).map(|a| a.len), Some(row.len));
    let t = Instant::now();
    let r = kt_gpu::trial::batch_trial(&mut card, &form, 0.2).unwrap();
    for (b, rate) in &r.trial {
        let need = memory_check(&row, *b, card.info().memory_bytes).unwrap();
        assert!(kt_gpu::card::largest_buffer(&row, *b) <= card.max_alloc());
        println!("trial: batch {b}: {rate:.3e} tests/s, {} MB of card memory", need >> 20);
    }
    assert!(r.trial.iter().any(|x| x.0 == r.batch) && r.arith.contains("2^24"), "{}", r.arith);
    println!("taken: batch {}; {}; whole trial {:.1} s", r.batch, r.arith, t.elapsed().as_secs_f64());
}

/// The kernel check a hunt on the card runs at its own size (`kernels_for_size`), at a size of the three-prime row of
/// 2^19 (about 2 million digits), both signs: there it runs two numbers and 1,000 squarings against GMP.
#[test]
#[ignore = "about four minutes, most of it GMP on the processor; run with --ignored"]
fn hunt_kernel_check_at_2_19() {
    let Some(mut card) = card() else { return };
    let m = 6_600_000;
    assert_eq!(kt_gpu::arith_for(&Form { k: Integer::from(15898321815u64), m }).map(|a| (a.primes, a.len)), Some((3, 1 << 19)));
    for plus in [false, true] {
        let t = Instant::now();
        let mut said = Vec::new();
        kt_gpu::selftest::kernels_for_size_signed(&mut card, m, plus, &mut |s| said.push(s)).unwrap();
        assert!(said.iter().any(|s| s.contains("1000 squarings as GMP")), "{said:?}");
        println!("{said:?} in {:.1} s", t.elapsed().as_secs_f64());
    }
}
