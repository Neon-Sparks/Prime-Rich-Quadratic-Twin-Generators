//! The kernels on the card against the model, word for word, and against GMP (check 2 of the spec). Every
//! test skips itself with a printed line when no graphics card is found.

use kt_core::family::Form;
use kt_gpu::arith::{arith_tuned, layout, Tuning, DIGIT_SLACK, K_BITS};
use kt_gpu::card::{devices, Card, Slot};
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
/// the table's arithmetic and two numbers per batch.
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
        let a = arith_tuned(&f, &Tuning { batch: Some(2), ..Tuning::default() }).unwrap();
        assert_eq!(a, Arith { batch: 2, ..arith_for(&f).expect("inside the table") }, "m = {m}: the table's row");
        assert_eq!(a.len, 1 << len_log, "m = {m}");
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
/// with `[3,2]+12` (2^17) and at 200,700 digits with `[2,2]+12` (2^16), two numbers per batch.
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
        let t = Tuning { outer: Some(outer.to_vec()), local: Some(12), batch: Some(2), ..Tuning::default() };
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
