//! The kernels on the card against the model, word for word, and against GMP (check 2 of the spec). Every
//! test skips itself with a printed line when no graphics card is found.

use kt_core::family::Form;
use kt_gpu::arith::{arith_tuned, layout, Tuning, DIGIT_SLACK, K_BITS};
use kt_gpu::card::{devices, Card, Slot};
use kt_gpu::model::{model_product_signed, model_square_signed};
use kt_gpu::{arith_for, digits_to_int, from_r_form, int_to_digits, model_product, model_square, r_bits, to_r_form, Arith};
use rug::integer::Order;
use rug::Integer;

/// splitmix64, as the trial program's.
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
    /// A random odd K of 40 bits.
    fn k(&mut self) -> u64 {
        (self.next() >> 24) | 1 | (1 << 39)
    }
}

/// The exponents of the trial program's three sizes: 10,000, 50,000 and 100,448 digits.
const SIZES: [u32; 3] = [33178, 166096, 333645];
/// Numbers per batch in these tests.
const LANES: usize = 8;

/// The first card, or None after printing the skip line.
fn card() -> Option<Card> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(Card::open(0).expect("a card was found, so it opens"))
}

fn modulus(k: u64, m: u32) -> Integer {
    (Integer::from(k) << m) - 1u32
}

fn arith(k: u64, m: u32) -> Arith {
    arith_for(&Form { k: Integer::from(k), m }).expect("inside the table")
}

/// Random residues of each lane's N as digits.
fn random_lanes(rng: &mut Rng, a: &Arith, ks: &[u64], m: u32) -> Vec<Vec<u32>> {
    ks.iter().map(|&k| int_to_digits(&rng.below(&modulus(k, m)), a.d, a.len)).collect()
}

#[test]
fn card_square_equals_model() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(11);
    for m in SIZES {
        let ks: Vec<u64> = (0..LANES).map(|_| rng.k()).collect();
        let a = arith(ks[0], m);
        card.load(&a, &ks, m).unwrap();
        let x = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::X, &x).unwrap();
        assert_eq!(card.read(Slot::X).unwrap(), x, "m = {m}: digits come back as written");
        // One step, then three more (the joined squarings' body runs between the first and the last).
        card.square(Slot::X, 1).unwrap();
        let mut want: Vec<Vec<u32>> = x.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: one step");
        card.square(Slot::X, 3).unwrap();
        for _ in 0..3 {
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        }
        let after_x = card.read(Slot::X).unwrap();
        assert_eq!(after_x, want, "m = {m}: three steps");
        // Squarings of another slot leave X as it was.
        let y = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::D, &y).unwrap();
        card.square(Slot::D, 2).unwrap();
        let want_y: Vec<Vec<u32>> = y
            .iter()
            .zip(&ks)
            .map(|(z, &k)| model_square(&a, k, m, &model_square(&a, k, m, z)))
            .collect();
        assert_eq!(card.read(Slot::D).unwrap(), want_y, "m = {m}: two steps of D");
        assert_eq!(card.read(Slot::X).unwrap(), after_x, "m = {m}: X kept");
    }
}

#[test]
fn card_many_squares_equal_gmp() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(12);
    const STEPS: u32 = 2000;
    for m in SIZES {
        let ks: Vec<u64> = (0..LANES).map(|_| rng.k()).collect();
        let a = arith(ks[0], m);
        let rbits = r_bits(&a, m);
        card.load(&a, &ks, m).unwrap();
        let starts: Vec<Integer> = ks.iter().map(|&k| rng.below(&modulus(k, m))).collect();
        let lanes: Vec<Vec<u32>> = starts
            .iter()
            .zip(&ks)
            .map(|(x, &k)| int_to_digits(&to_r_form(x, &modulus(k, m), rbits), a.d, a.len))
            .collect();
        card.write(Slot::X, &lanes).unwrap();
        card.square(Slot::X, STEPS).unwrap();
        let got = card.read(Slot::X).unwrap();
        let e = Integer::from(1) << STEPS;
        for (i, (&k, x)) in ks.iter().zip(&starts).enumerate() {
            let n = modulus(k, m);
            let want = x.clone().pow_mod(&e, &n).unwrap();
            let v = from_r_form(&(digits_to_int(&got[i], a.d) % &n), &n, rbits);
            assert_eq!(v, want, "m = {m}, lane {i}, K = {k}: x^(2^{STEPS}) differs from GMP");
        }
    }
}

#[test]
fn card_product_equals_model() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(13);
    for m in SIZES {
        let ks: Vec<u64> = (0..LANES).map(|_| rng.k()).collect();
        let a = arith(ks[0], m);
        card.load(&a, &ks, m).unwrap();
        let mp = |x: &[Vec<u32>], y: &[Vec<u32>]| -> Vec<Vec<u32>> {
            x.iter().zip(y).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect()
        };
        let [x, y, u, v] = std::array::from_fn(|_| random_lanes(&mut rng, &a, &ks, m));
        card.write(Slot::X, &x).unwrap();
        card.write(Slot::D, &y).unwrap();
        card.write(Slot::Kept, &u).unwrap();
        card.write(Slot::Start, &v).unwrap();
        // X <- X·D.
        card.product(Slot::X, Slot::D).unwrap();
        let xd = mp(&x, &y);
        assert_eq!(card.read(Slot::X).unwrap(), xd, "m = {m}: X·D");
        assert_eq!(card.read(Slot::D).unwrap(), y, "m = {m}: D kept");
        // Into another slot: Kept <- Kept·Start; X and Start stay.
        card.product(Slot::Kept, Slot::Start).unwrap();
        assert_eq!(card.read(Slot::Kept).unwrap(), mp(&u, &v), "m = {m}: Kept·Start");
        assert_eq!(card.read(Slot::Start).unwrap(), v, "m = {m}: Start kept");
        assert_eq!(card.read(Slot::X).unwrap(), xd, "m = {m}: X kept");
        // A slot by itself, and a product of a running product (digits above 2^d).
        card.product(Slot::D, Slot::D).unwrap();
        assert_eq!(card.read(Slot::D).unwrap(), mp(&y, &y), "m = {m}: D·D");
        card.product(Slot::X, Slot::Start).unwrap();
        assert_eq!(card.read(Slot::X).unwrap(), mp(&xd, &v), "m = {m}: (X·D)·Start");
        // Copies.
        card.copy(Slot::X, Slot::Kept).unwrap();
        assert_eq!(card.read(Slot::Kept).unwrap(), mp(&xd, &v), "m = {m}: copy");
    }
}

#[test]
fn card_edges() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(14);
    let kmax = (1u64 << K_BITS) - 1;
    for m in SIZES {
        let ks = [kmax, kmax - 2, 3, kmax, kmax - 2, 3, kmax, rng.k()];
        let a = arith(kmax, m);
        let l = layout(a.d, m);
        let s = l.q0 as u32 * a.d;
        let mut big = vec![0u32; a.len];
        big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
        let lanes: Vec<Vec<u32>> = ks
            .iter()
            .enumerate()
            .map(|(i, &k)| {
                let n = modulus(k, m);
                match i {
                    0 => int_to_digits(&Integer::new(), a.d, a.len),
                    1 => int_to_digits(&Integer::from(1), a.d, a.len),
                    2 => int_to_digits(&Integer::from(&n - 1u32), a.d, a.len),
                    // Every digit below 2^s at its largest value.
                    3 => int_to_digits(&(&n - (Integer::from(1) << s)), a.d, a.len),
                    // A value above N, as a step may leave it.
                    4 => int_to_digits(&(&n + Integer::from(&n >> 5)), a.d, a.len),
                    // Every digit in use at its largest allowed value.
                    5 | 6 => big.clone(),
                    _ => int_to_digits(&rng.below(&n), a.d, a.len),
                }
            })
            .collect();
        card.load(&a, &ks, m).unwrap();
        // Ten steps from the edges, word for word.
        card.write(Slot::X, &lanes).unwrap();
        let mut want = lanes.clone();
        for step in 1..=10 {
            card.square(Slot::X, 1).unwrap();
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
            assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: step {step} from the edges");
        }
        // Each edge times another (the lanes reversed).
        let rev: Vec<Vec<u32>> = lanes.iter().rev().cloned().collect();
        card.write(Slot::X, &lanes).unwrap();
        card.write(Slot::Start, &rev).unwrap();
        card.product(Slot::X, Slot::Start).unwrap();
        let want: Vec<Vec<u32>> =
            lanes.iter().zip(&rev).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: products of the edges");
    }
}

/// T53's rows of the table: 30 squarings and one product as the model at 200,700 digits (`[4]+12`), 388,342
/// digits (`[4]+13`: 33,792 bytes of local memory, one prime per work group) and 500,000 digits (`[4,2]+12`), with
/// the two-prime rows (`--primes 2`; at 500,000 digits the table now takes three primes) and two numbers per batch.
#[test]
fn card_large_rows_equal_model() {
    let Some(mut card) = card() else { return };
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let mut rng = Rng(16);
    for (m, len_log) in [(666_674u32, 16u32), (1_290_007, 17), (1_660_927, 18)] {
        let ks: Vec<u64> = (0..2).map(|_| rng.k()).collect();
        let f = Form { k: Integer::from(ks[0]), m };
        let a = arith_tuned(&f, &Tuning { primes: Some(2), batch: Some(2), ..Tuning::default() }).unwrap();
        assert_eq!((a.primes, a.d, a.len), (2, 21, 1 << len_log), "m = {m}: the two-prime row");
        if len_log < 18 {
            assert_eq!(a, Arith { batch: 2, ..arith_for(&f).expect("inside the table") }, "m = {m}: the table's row");
        }
        card.load(&a, &ks, m).unwrap();
        let x = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::X, &x).unwrap();
        card.square(Slot::X, 30).unwrap();
        let mut want = x;
        for _ in 0..30 {
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        }
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: 30 squarings");
        let y = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::D, &y).unwrap();
        card.product(Slot::X, Slot::D).unwrap();
        let want: Vec<Vec<u32>> = want.iter().zip(&y).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: a product");
        println!("m = {m}: {} as the model", kt_gpu::trial::describe(&a));
    }
}

/// Two outer passes (the outermost in the joined kernels, a middle pass between them and the local kernel): 30
/// squarings and one product as the model at 500,000 digits with `[3,3]+12` (length 2^18), at 388,342 digits
/// with `[3,2]+12` (2^17) and at 200,700 digits with `[2,2]+12` (2^16), two primes, two numbers per batch.
#[test]
fn card_two_outer_passes_equal_model() {
    let Some(mut card) = card() else { return };
    if card.local_memory() < 16_896 {
        println!("skipped: the card has {} bytes of local memory, under 16,896", card.local_memory());
        return;
    }
    let mut rng = Rng(17);
    for (m, outer) in [(1_660_927u32, [3u32, 3]), (1_290_007, [3, 2]), (666_674, [2, 2])] {
        let ks: Vec<u64> = (0..2).map(|_| rng.k()).collect();
        let t = Tuning { primes: Some(2), outer: Some(outer.to_vec()), local: Some(12), batch: Some(2), ..Tuning::default() };
        let a = arith_tuned(&Form { k: Integer::from(ks[0]), m }, &t).unwrap();
        assert_eq!((a.outer.clone(), a.local), (outer.to_vec(), 12));
        card.load(&a, &ks, m).unwrap();
        let x = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::X, &x).unwrap();
        card.square(Slot::X, 30).unwrap();
        let mut want = x;
        for _ in 0..30 {
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        }
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}, {outer:?}: 30 squarings");
        let y = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::D, &y).unwrap();
        card.product(Slot::X, Slot::D).unwrap();
        let want: Vec<Vec<u32>> = want.iter().zip(&y).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}, {outer:?}: a product");
        println!("m = {m}: {} as the model", kt_gpu::trial::describe(&a));
    }
}

/// Speed of the squarings at 100,448 digits: microseconds per squaring per number over 2,000 squarings after
/// a warm-up (the trial program made 2.65 with both joins). Run with `--ignored`, nothing else running.
#[test]
#[ignore]
fn card_square_speed_100k() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(15);
    let m = SIZES[2];
    let a = arith(rng.k(), m);
    let ks: Vec<u64> = (0..a.batch).map(|_| rng.k()).collect();
    card.load(&a, &ks, m).unwrap();
    let x = random_lanes(&mut rng, &a, &ks, m);
    card.write(Slot::X, &x).unwrap();
    card.square(Slot::X, 200).unwrap();
    card.read(Slot::X).unwrap();
    let mut times = Vec::new();
    for _ in 0..3 {
        let t = std::time::Instant::now();
        card.square(Slot::X, 2000).unwrap();
        card.read(Slot::X).unwrap();
        times.push(t.elapsed().as_secs_f64() * 1e6 / (2000.0 * a.batch as f64));
    }
    times.sort_by(f64::total_cmp);
    println!("100,448 digits, batch {}: {:.4} microseconds per squaring per number (rounds {times:.4?})", a.batch, times[1]);
}

/// The three-prime arithmetic of K·2^m − 1 from the settings (`--primes 3`).
fn arith3(k: u64, m: u32, t: Tuning) -> Arith {
    let a = arith_tuned(&Form { k: Integer::from(k), m }, &Tuning { primes: Some(3), ..t }).unwrap();
    assert_eq!((a.primes, a.d), (3, 30));
    a
}

/// Squarings (one, then three, then two of another slot) and products (into X, into another slot, a slot by
/// itself) of random residues, and ten squarings and a product of the edges (0, 1, N − 1, every digit at its
/// largest value below 2^s, a value above N, every digit in use at 2^d + DIGIT_SLACK), all as the model.
fn three_primes_as_model(card: &mut Card, rng: &mut Rng, a: &Arith, m: u32, lanes: usize) {
    let what = format!("m = {m}, {}", kt_gpu::trial::describe(a));
    let kmax = (1u64 << K_BITS) - 1;
    let ks: Vec<u64> = (0..lanes).map(|i| if i < 2 { kmax - 2 * i as u64 } else { rng.k() }).collect();
    card.load(a, &ks, m).unwrap_or_else(|e| panic!("{what}: {e}"));
    let sq = |x: &[Vec<u32>]| -> Vec<Vec<u32>> { x.iter().zip(&ks).map(|(z, &k)| model_square(a, k, m, z)).collect() };
    let mp = |x: &[Vec<u32>], y: &[Vec<u32>]| -> Vec<Vec<u32>> {
        x.iter().zip(y).zip(&ks).map(|((x, y), &k)| model_product(a, k, m, x, y)).collect()
    };
    let x = random_lanes(rng, a, &ks, m);
    card.write(Slot::X, &x).unwrap();
    card.square(Slot::X, 1).unwrap();
    let mut want = sq(&x);
    assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: one step");
    card.square(Slot::X, 3).unwrap();
    for _ in 0..3 {
        want = sq(&want);
    }
    assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: three steps");
    let [y, u] = std::array::from_fn(|_| random_lanes(rng, a, &ks, m));
    card.write(Slot::D, &y).unwrap();
    card.write(Slot::Start, &u).unwrap();
    card.square(Slot::D, 2).unwrap();
    let y2 = sq(&sq(&y));
    assert_eq!(card.read(Slot::D).unwrap(), y2, "{what}: two steps of D");
    assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: X kept");
    card.product(Slot::X, Slot::D).unwrap();
    let xd = mp(&want, &y2);
    assert_eq!(card.read(Slot::X).unwrap(), xd, "{what}: X·D");
    card.product(Slot::D, Slot::Start).unwrap();
    assert_eq!(card.read(Slot::D).unwrap(), mp(&y2, &u), "{what}: D·Start");
    card.product(Slot::X, Slot::X).unwrap();
    assert_eq!(card.read(Slot::X).unwrap(), mp(&xd, &xd), "{what}: X·X");
    // The edges.
    let l = layout(a.d, m);
    let s = l.q0 as u32 * a.d;
    let mut big = vec![0u32; a.len];
    big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
    let edges: Vec<Vec<u32>> = ks
        .iter()
        .enumerate()
        .map(|(i, &k)| {
            let n = modulus(k, m);
            match i % 6 {
                0 => int_to_digits(&Integer::new(), a.d, a.len),
                1 => int_to_digits(&Integer::from(1), a.d, a.len),
                2 => int_to_digits(&Integer::from(&n - 1u32), a.d, a.len),
                3 => int_to_digits(&(&n - (Integer::from(1) << s)), a.d, a.len),
                4 => int_to_digits(&(&n + Integer::from(&n >> 5)), a.d, a.len),
                _ => big.clone(),
            }
        })
        .collect();
    card.write(Slot::X, &edges).unwrap();
    card.square(Slot::X, 1).unwrap();
    let mut want = sq(&edges);
    assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: one step from the edges");
    // The largest digits stand for a value far above N; the next steps go on from in-shape residues only.
    let ok: Vec<usize> = (0..lanes).filter(|i| i % 6 != 5).collect();
    let keep = |v: &[Vec<u32>], fill: &[Vec<u32>]| -> Vec<Vec<u32>> {
        (0..lanes).map(|i| if ok.contains(&i) { v[i].clone() } else { fill[i].clone() }).collect()
    };
    let from = keep(&want, &x);
    card.write(Slot::X, &from).unwrap();
    card.square(Slot::X, 9).unwrap();
    want = from;
    for _ in 0..9 {
        want = sq(&want);
    }
    assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: nine more steps from the edges");
    let rev: Vec<Vec<u32>> = edges.iter().rev().cloned().collect();
    card.write(Slot::X, &edges).unwrap();
    card.write(Slot::Start, &rev).unwrap();
    card.product(Slot::X, Slot::Start).unwrap();
    assert_eq!(card.read(Slot::X).unwrap(), mp(&edges, &rev), "{what}: products of the edges");
    println!("{what}: as the model");
}

/// Three primes at lengths 2^10 to 2^13 (d = 30), with no outer pass (the local kernel, one prime per group, then
/// the rebuild from three residues), one outer pass (the joined kernels) and two outer passes, against the model
/// word for word.
#[test]
fn card_three_primes_short_lengths_equal_model() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(18);
    // m with its digits near the most each length holds at 30 bits (2n + 2 ≤ len).
    let cases: [(u32, u32, &[u32], u32); 8] = [
        (15_000, 10, &[], 10),
        (15_000, 10, &[2], 8),
        (30_000, 11, &[], 11),
        (30_000, 11, &[3], 8),
        (33_178, 12, &[], 12),
        (33_178, 12, &[4], 8),
        (120_000, 13, &[3], 10),
        (120_000, 13, &[2, 1], 10),
    ];
    for (m, len_log, outer, local) in cases {
        let base = arith3(1099511627791, m.max(33_178), Tuning::default());
        let a = Arith { len: 1 << len_log, outer: outer.to_vec(), local, lwg: 128, batch: 8, ..base };
        if kt_gpu::arith::local_memory_need(&a) > card.local_memory() {
            println!("skipped length 2^{len_log}, {outer:?}+{local}: local memory");
            continue;
        }
        three_primes_as_model(&mut card, &mut rng, &a, m, 8);
    }
}

/// Three primes at 200,700 digits (2^16, `[4]+12`) and 500,000 digits (2^17 in place of 2^18, `[4]+13`), the
/// two-prime row's settings of the length, two numbers per batch.
#[test]
fn card_three_primes_large_lengths_equal_model() {
    let Some(mut card) = card() else { return };
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let mut rng = Rng(19);
    for (m, len_log) in [(666_674u32, 16u32), (1_660_927, 17)] {
        let t = std::time::Instant::now();
        let a = arith3(1099511627791, m, Tuning { batch: Some(2), ..Tuning::default() });
        assert_eq!(a.len, 1 << len_log);
        let ks: Vec<u64> = vec![(1 << K_BITS) - 1, rng.k()];
        card.load(&a, &ks, m).unwrap();
        let x = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::X, &x).unwrap();
        card.square(Slot::X, 10).unwrap();
        let mut want = x;
        for _ in 0..10 {
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        }
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: 10 squarings");
        let y = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::D, &y).unwrap();
        card.product(Slot::X, Slot::D).unwrap();
        let want: Vec<Vec<u32>> = want.iter().zip(&y).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "m = {m}: a product");
        println!("m = {m}: {} as the model in {:.1} s", kt_gpu::trial::describe(&a), t.elapsed().as_secs_f64());
    }
}

/// Three primes: 2,000 squarings on the card as GMP at 10,000 and 100,448 digits (lengths 2^12 and 2^15).
#[test]
fn card_three_primes_many_squares_equal_gmp() {
    let Some(mut card) = card() else { return };
    let mut rng = Rng(20);
    const STEPS: u32 = 2000;
    for m in [SIZES[0], SIZES[2]] {
        let ks: Vec<u64> = (0..LANES).map(|i| if i == 0 { (1 << K_BITS) - 1 } else { rng.k() }).collect();
        let a = arith3(ks[0], m, Tuning::default());
        let rbits = r_bits(&a, m);
        card.load(&a, &ks, m).unwrap();
        let starts: Vec<Integer> = ks.iter().map(|&k| rng.below(&modulus(k, m))).collect();
        let lanes: Vec<Vec<u32>> =
            starts.iter().zip(&ks).map(|(x, &k)| int_to_digits(&to_r_form(x, &modulus(k, m), rbits), a.d, a.len)).collect();
        card.write(Slot::X, &lanes).unwrap();
        card.square(Slot::X, STEPS).unwrap();
        let got = card.read(Slot::X).unwrap();
        let e = Integer::from(1) << STEPS;
        for (i, (&k, x)) in ks.iter().zip(&starts).enumerate() {
            let n = modulus(k, m);
            let v = from_r_form(&(digits_to_int(&got[i], a.d) % &n), &n, rbits);
            assert_eq!(v, x.clone().pow_mod(&e, &n).unwrap(), "m = {m}, lane {i}, K = {k}: x^(2^{STEPS}) differs from GMP");
        }
        println!("m = {m}: {}: {STEPS} squarings as GMP", kt_gpu::trial::describe(&a));
    }
}

/// N = K·2^m + 1 on every row of the table, two primes and three (the whole squaring in one kernel at 2^12, the
/// local kernel with the separate fold of three primes at 2^12, the joined kernels with one outer pass and with two):
/// one squaring, three more, a product and a product of a slot by itself as the model of +1 word for word, K just
/// below 2^47 and random K; at the shorter rows also 200 squarings as GMP and the edges (0, 1, N − 1, N − 2, a
/// value above N, every digit in use at 2^d + DIGIT_SLACK) one step and a product as the model.
#[test]
fn card_plus_equals_model_on_every_row() {
    let Some(mut card) = card() else { return };
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let mut rng = Rng(25);
    let plus_n = |k: u64, m: u32| (Integer::from(k) << m) + 1u32;
    let two = Tuning { primes: Some(2), batch: Some(2), ..Tuning::default() };
    let three = Tuning { primes: Some(3), batch: Some(2), ..Tuning::default() };
    // (digits, settings, primes and length the row must have)
    let rows: [(u64, &Tuning, u32, u32); 12] = [
        (10_000, &two, 2, 12),
        (10_000, &three, 3, 12),
        (50_000, &two, 2, 14),
        (100_448, &two, 2, 15),
        (200_700, &two, 2, 16),
        (388_342, &two, 2, 17),
        (500_000, &two, 2, 18),
        (60_000, &three, 3, 14),
        (125_000, &three, 3, 15),
        (250_000, &three, 3, 16),
        (500_000, &three, 3, 17),
        (1_000_000, &three, 3, 18),
    ];
    for (digits, t, primes, len_log) in rows {
        let clock = std::time::Instant::now();
        let m = m_for(digits);
        let kmax = (1u64 << K_BITS) - 1;
        let lanes = if digits <= 100_448 { 8 } else { 2 };
        let ks: Vec<u64> = (0..lanes).map(|i| if i == 0 { kmax } else { rng.k() }).collect();
        let a = arith_tuned(&Form { k: Integer::from(ks[1]), m }, t).unwrap();
        assert_eq!((a.primes, a.len), (primes, 1 << len_log), "{digits} digits: the row");
        let what = format!("+1, {digits} digits, {}", kt_gpu::trial::describe(&a));
        card.load_signed(&a, &ks, m, true).unwrap_or_else(|e| panic!("{what}: {e}"));
        let sq = |x: &[Vec<u32>]| -> Vec<Vec<u32>> { x.iter().zip(&ks).map(|(z, &k)| model_square_signed(&a, k, m, true, z)).collect() };
        let mp = |x: &[Vec<u32>], y: &[Vec<u32>]| -> Vec<Vec<u32>> {
            x.iter().zip(y).zip(&ks).map(|((x, y), &k)| model_product_signed(&a, k, m, true, x, y)).collect()
        };
        let rand = |rng: &mut Rng| -> Vec<Vec<u32>> { ks.iter().map(|&k| int_to_digits(&rng.below(&plus_n(k, m)), a.d, a.len)).collect() };
        let x = rand(&mut rng);
        card.write(Slot::X, &x).unwrap();
        card.square(Slot::X, 1).unwrap();
        let mut want = sq(&x);
        assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: one step");
        card.square(Slot::X, 3).unwrap();
        for _ in 0..3 {
            want = sq(&want);
        }
        assert_eq!(card.read(Slot::X).unwrap(), want, "{what}: three steps");
        let y = rand(&mut rng);
        card.write(Slot::D, &y).unwrap();
        card.product(Slot::X, Slot::D).unwrap();
        let xd = mp(&want, &y);
        assert_eq!(card.read(Slot::X).unwrap(), xd, "{what}: X·D");
        card.product(Slot::D, Slot::D).unwrap();
        assert_eq!(card.read(Slot::D).unwrap(), mp(&y, &y), "{what}: D·D");
        if digits <= 100_448 {
            // 200 squarings as GMP.
            let rbits = r_bits(&a, m);
            let starts: Vec<Integer> = ks.iter().map(|&k| rng.below(&plus_n(k, m))).collect();
            let r: Vec<Vec<u32>> =
                starts.iter().zip(&ks).map(|(s, &k)| int_to_digits(&to_r_form(s, &plus_n(k, m), rbits), a.d, a.len)).collect();
            card.write(Slot::X, &r).unwrap();
            card.square(Slot::X, 200).unwrap();
            let got = card.read(Slot::X).unwrap();
            let e = Integer::from(1) << 200u32;
            for (i, &k) in ks.iter().enumerate() {
                let n = plus_n(k, m);
                let v = from_r_form(&(digits_to_int(&got[i], a.d) % &n), &n, rbits);
                assert_eq!(v, starts[i].clone().pow_mod(&e, &n).unwrap(), "{what}, K = {k}: 200 squarings differ from GMP");
            }
            // The edges.
            let l = layout(a.d, m);
            let mut big = vec![0u32; a.len];
            big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
            let edges: Vec<Vec<u32>> = ks
                .iter()
                .enumerate()
                .map(|(i, &k)| {
                    let n = plus_n(k, m);
                    match i % 6 {
                        0 => int_to_digits(&Integer::new(), a.d, a.len),
                        1 => int_to_digits(&Integer::from(1), a.d, a.len),
                        2 => int_to_digits(&Integer::from(&n - 1u32), a.d, a.len),
                        3 => int_to_digits(&Integer::from(&n - 2u32), a.d, a.len),
                        4 => int_to_digits(&(&n + Integer::from(&n >> 5)), a.d, a.len),
                        _ => big.clone(),
                    }
                })
                .collect();
            card.write(Slot::X, &edges).unwrap();
            card.square(Slot::X, 1).unwrap();
            assert_eq!(card.read(Slot::X).unwrap(), sq(&edges), "{what}: one step from the edges");
            let rev: Vec<Vec<u32>> = edges.iter().rev().cloned().collect();
            card.write(Slot::X, &edges).unwrap();
            card.write(Slot::Start, &rev).unwrap();
            card.product(Slot::X, Slot::Start).unwrap();
            assert_eq!(card.read(Slot::X).unwrap(), mp(&edges, &rev), "{what}: products of the edges");
        }
        println!("{what}: as the model in {:.1} s", clock.elapsed().as_secs_f64());
    }
}

/// The smallest m at which every odd 40-bit K gives at least `digits` decimal digits.
fn m_for(digits: u64) -> u32 {
    let k = Integer::from(1u64 << 39);
    let guess = ((digits as f64 - 12.0) / std::f64::consts::LOG10_2) as u32;
    (guess.saturating_sub(64)..).find(|&m| Form { k: k.clone(), m }.digits() >= digits).unwrap()
}

/// T55's three-prime rows as the table takes them (60,000, 125,000, 250,000, 500,000 and 1,000,000 digits:
/// lengths 2^14 to 2^18 with the measured settings): ten squarings and a product as the model word for word, K
/// just below 2^47 and a random K, two numbers per batch.
#[test]
fn card_three_prime_rows_equal_model() {
    let Some(mut card) = card() else { return };
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let mut rng = Rng(24);
    for (digits, len_log) in [(60_000u64, 14u32), (125_000, 15), (250_000, 16), (500_000, 17), (1_000_000, 18)] {
        let t = std::time::Instant::now();
        let m = m_for(digits);
        let ks: Vec<u64> = vec![(1 << K_BITS) - 1, rng.k()];
        let row = arith_for(&Form { k: Integer::from(ks[1]), m }).expect("inside the table");
        assert_eq!((row.primes, row.d, row.len), (3, 30, 1 << len_log), "{digits} digits: the table's three-prime row");
        let a = Arith { batch: 2, ..row };
        card.load(&a, &ks, m).unwrap();
        let x = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::X, &x).unwrap();
        card.square(Slot::X, 10).unwrap();
        let mut want = x;
        for _ in 0..10 {
            want = want.iter().zip(&ks).map(|(z, &k)| model_square(&a, k, m, z)).collect();
        }
        assert_eq!(card.read(Slot::X).unwrap(), want, "{digits} digits: 10 squarings");
        let y = random_lanes(&mut rng, &a, &ks, m);
        card.write(Slot::D, &y).unwrap();
        card.product(Slot::X, Slot::D).unwrap();
        let want: Vec<Vec<u32>> = want.iter().zip(&y).zip(&ks).map(|((x, y), &k)| model_product(&a, k, m, x, y)).collect();
        assert_eq!(card.read(Slot::X).unwrap(), want, "{digits} digits: a product");
        println!("m = {m} ({digits} digits): {} as the model in {:.1} s", kt_gpu::trial::describe(&a), t.elapsed().as_secs_f64());
    }
}
