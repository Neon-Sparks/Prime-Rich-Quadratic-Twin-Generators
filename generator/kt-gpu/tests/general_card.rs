//! The general engine on the card (`kt_gpu::general`): Montgomery products modulo any odd N on the three-prime
//! transform, and the checked Fermat test on it. The proved bound and its refusals; the plain model of the step
//! against GMP, on random inputs and on the worst-case digits that reach the bound; the card's kernels against the
//! model word for word; products and squarings on the card against GMP for random odd N and the kinds the engine
//! is for (`gmult`, `gm-norm`, `roof`); whole checked tests against GMP's verdict and residue; the first steps at
//! 100,000 and 1,000,000 digits; injected faults. The tests that need a card skip themselves with a printed line
//! when none is found; they run one at a time.

use kt_gpu::arith::{digits_to_int, int_to_digits, PRIMES};
use kt_gpu::card::{devices, Card};
use kt_gpu::general::{
    blocks, bound, choose, fermat_batch, fermat_checked_general, fermat_checked_general_with, general_batch,
    general_batch_for, general_compiles, general_memory, half_power_batch, largest_bits, model_step, model_trace,
    modulus_digits, n_limit, power_checked_general, power_checked_general_systematic, power_checked_general_with, third_power_batch, Cubic, DigitFault,
    GeneralChain, PowerJob, Systematic, BATCH_CAP, D_MAX, D_MIN, EXP_MIN_BITS, MIN_BITS, W_MAX, W_MIN,
};
use rug::Integer;
use std::sync::Mutex;
use std::time::Instant;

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

/// splitmix64.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: &Integer) -> Integer {
        let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| self.next()).collect();
        Integer::from_digits(&words, rug::integer::Order::Lsf) % n
    }
    /// An odd number of exactly `bits` bits.
    fn odd(&mut self, bits: u32) -> Integer {
        let top = Integer::from(1) << (bits - 1);
        let mut x = self.below(&top) + &top;
        x.set_bit(0, true);
        x
    }
}

/// x + y·i times u + v·i.
fn g_mul(x: &(Integer, Integer), y: &(Integer, Integer)) -> (Integer, Integer) {
    let re = Integer::from(&x.0 * &y.0) - Integer::from(&x.1 * &y.1);
    let im = Integer::from(&x.0 * &y.1) + Integer::from(&x.1 * &y.0);
    (re, im)
}

fn g_pow(z: (Integer, Integer), mut e: u32) -> (Integer, Integer) {
    let (mut acc, mut base) = ((Integer::from(1), Integer::new()), z);
    while e > 0 {
        if e & 1 == 1 {
            acc = g_mul(&acc, &base);
        }
        base = g_mul(&base, &base);
        e >>= 1;
    }
    acc
}

/// `gmult`: N = |(1 + i)^j·z^L − i|² with z = a + b·i.
fn gmult(j: u32, a: i64, b: i64, l: u32) -> Integer {
    let c = g_pow((Integer::from(1), Integer::from(1)), j);
    let (x, y) = g_mul(&c, &g_pow((Integer::from(a), Integer::from(b)), l));
    Integer::from(x.square_ref()) + (y - 1u32).square()
}

/// `gm-norm`: N = |(1 + i)^p − 1|².
fn gm_norm(p: u32) -> Integer {
    let (x, y) = g_pow((Integer::from(1), Integer::from(1)), p);
    (x - 1u32).square() + y.square()
}

/// `roof`: N = 2^(2m) − k·2^m + 1.
fn roof(m: u32, k: u64) -> Integer {
    (Integer::from(1) << (2 * m)) - (Integer::from(k) << m) + 1u32
}

fn mersenne(p: u32) -> Integer {
    (Integer::from(1) << p) - 1u32
}

/// GMP's a^(N−1) mod N.
fn gmp_residue(n: &Integer, a: u64) -> Integer {
    Integer::from(a).pow_mod(&Integer::from(n - 1u32), n).expect("positive modulus")
}

/// R mod N and 1/R mod N for D digits of w bits.
fn r_of(n: &Integer, w: u32, d: usize) -> (Integer, Integer) {
    let r = Integer::from(1) << (w as usize * d) as u32;
    let rm = Integer::from(&r % n);
    let ri = r.invert(n).expect("N odd");
    (rm, ri)
}

/// The product of the three primes.
fn p123() -> u128 {
    PRIMES.iter().map(|&p| p as u128).product()
}

// ---------------------------------------------------------------------------------------------------------------
// The bound and its refusals (no card).

/// The bound holds at every length of the card's table (D = 16 to 2^23 digits of 30 bits) for a = 3 and up to
/// a = 2^31: the largest coefficient stays below P1·P2·P3, every digit below P3, the carries' pieces at most five.
/// Refused: w above 30 (a digit no longer below P3) or below 16, D not a power of two or outside 16 to 2^23, a below
/// 2; an even N, N below 3, an N above the largest the longest length takes. The largest N taken is printed.
#[test]
fn bound_holds_and_refuses() {
    let p = p123();
    for a in [2u64, 3, 5, 1 << 20, (1 << 31) - 1] {
        let mut d = D_MIN;
        while d <= D_MAX {
            let b = bound(W_MAX, d, a).unwrap_or_else(|| panic!("a = {a}, D = {d}: the bound holds"));
            assert_eq!((b.w, b.d, b.a), (W_MAX, d, a));
            assert!(b.coef < p && b.coef == d as u128 * u128::from(b.h) * u128::from(b.h), "a = {a}, D = {d}");
            assert!(b.h < PRIMES[2] && b.ht < PRIMES[2] && b.hm < PRIMES[2], "a = {a}, D = {d}: digits below P3");
            assert!(b.kt <= 5 && b.km <= 5 && b.ku <= 5, "{b:?}");
            assert!(b.h >= (1 << W_MAX) - 1);
            d *= 2;
        }
    }
    let b = bound(W_MAX, D_MAX, 3).unwrap();
    println!("a = 3, D = 2^23: {b:?}");
    for w in W_MIN..=W_MAX {
        assert!(bound(w, 1 << 12, 3).is_some(), "w = {w}");
    }
    assert!(bound(W_MAX + 1, 1 << 12, 3).is_none(), "w = 31: a digit is no longer below P3");
    assert!(bound(W_MIN - 1, 1 << 12, 3).is_none());
    assert!(bound(W_MAX, D_MAX * 2, 3).is_none(), "no length above 2^24");
    assert!(bound(W_MAX, D_MIN / 2, 3).is_none() && bound(W_MAX, 1000, 3).is_none());
    assert!(bound(W_MAX, 1 << 12, 1).is_none() && bound(W_MAX, 1 << 12, 0).is_none());
    assert!(bound(W_MAX, 1 << 12, 1 << 32).is_none(), "the factor is a 32-bit word");

    // N: odd, at least 3, and at most the limit of the longest length.
    assert!(choose(&Integer::from(1_000_000u32), 3, W_MAX).is_err(), "even N");
    assert!(choose(&Integer::from(1u32), 3, W_MAX).is_err() && choose(&Integer::from(-7), 3, W_MAX).is_err());
    let top = n_limit(&b);
    assert_eq!(u64::from(top.significant_bits()), largest_bits(3, W_MAX));
    let mut over = Integer::from(1) << top.significant_bits();
    over += 1u32;
    let e = choose(&over, 3, W_MAX).expect_err("above the longest length");
    assert!(e.contains("digits"), "{e}");
    let digits = (f64::from(top.significant_bits()) * 2f64.log10()).floor() as u64;
    println!("the largest N the engine takes with a = 3: {} bits, {digits} digits", top.significant_bits());
    assert!(top.significant_bits() >= 30 * (1 << 23) - 6);

    // The limit of each length is exact: N at the limit takes that D, the next odd number the next D.
    for d in [16usize, 64, 1 << 12] {
        let b = bound(W_MAX, d, 3).unwrap();
        let mut lim = n_limit(&b);
        if lim.is_even() {
            lim -= 1u32;
        }
        assert_eq!(choose(&lim, 3, W_MAX).unwrap().d, d);
        assert_eq!(choose(&(lim.clone() + 2u32), 3, W_MAX).unwrap().d, 2 * d);
        // The limit is about R/(4a): 4·a·N below R.
        let r = Integer::from(1) << (30 * d) as u32;
        assert!(Integer::from(&lim * 12u32) < r && Integer::from(&lim * 13u32) > r, "D = {d}");
    }
    assert_eq!(choose(&Integer::from(3u32), 3, W_MAX).unwrap().d, D_MIN);
}

/// The exhaustive largest coefficient for small D: over every pair of digit vectors with digits up to h the largest
/// coefficient is D·h², reached by every digit at h, and the model's rebuilt coefficients reach exactly that.
#[test]
fn bound_is_reached_by_the_worst_case() {
    for d in [16usize, 32, 64] {
        let b = bound(W_MAX, d, 3).unwrap();
        let n = Rng(d as u64).odd(30 * d as u32 - 8);
        let (nd, npd) = modulus_digits(&n, &b);
        let h = b.h as u32;
        let x = vec![h; d];
        let tr = model_trace(&b, &nd, &npd, &x, &x, 1);
        assert_eq!(tr.max_coef, b.coef, "D = {d}: the worst case reaches the bound");
        assert!(tr.max_coef < p123());
    }
}

// ---------------------------------------------------------------------------------------------------------------
// (a) The plain model against GMP.

/// The numbers of the tests: random odd N of several sizes and the kinds the engine is for.
fn kinds() -> Vec<(String, Integer)> {
    let mut rng = Rng(77);
    let mut v: Vec<(String, Integer)> = [5u32, 64, 100, 481, 960, 1000, 4000, 30_000]
        .iter()
        .map(|&bits| (format!("random odd, {bits} bits"), rng.odd(bits)))
        .collect();
    v.push(("gmult j 3, z 3+5i, L 64".into(), gmult(3, 3, 5, 64)));
    v.push(("gmult j 1, z 2+7i, L 512".into(), gmult(1, 2, 7, 512)));
    v.push(("gmult j 7, z -4+9i, L 2048".into(), gmult(7, -4, 9, 2048)));
    v.push(("gm-norm p 1367".into(), gm_norm(1367)));
    v.push(("roof m 1000, k 3*12345".into(), roof(1000, 3 * 12345)));
    v.push(("roof m 4000, k 999".into(), roof(4000, 999)));
    v
}

/// The model's step against GMP: for random x, y below 2N (the engine's range) and below N, the factor 1 and a, the
/// output U satisfies U·R ≡ f·x·y (mod N) exactly, U < 2N, no flag, every digit within the bound; and the trace's
/// identities: T = f·x·y, T + m·N ≡ 0 (mod R), U·R = T + m·N.
#[test]
fn model_against_gmp_random() {
    let mut rng = Rng(5);
    for (name, n) in kinds() {
        for a in [3u64, 2, 65_537] {
            let b = choose(&n, a, W_MAX).unwrap();
            let (nd, npd) = modulus_digits(&n, &b);
            let (w, d) = (b.w, b.d);
            let r = Integer::from(1) << (w as usize * d) as u32;
            let two_n = Integer::from(&n * 2u32);
            for trial in 0..6 {
                let lim = if trial % 2 == 0 { &two_n } else { &n };
                let (x, y) = (rng.below(lim), rng.below(lim));
                let (xd, yd) = (int_to_digits(&x, w, d), int_to_digits(&y, w, d));
                for f in [1u64, a] {
                    let tr = model_trace(&b, &nd, &npd, &xd, &yd, f);
                    assert!(!tr.flag, "{name}: flagged");
                    let t = digits_to_int(&tr.t, w);
                    assert_eq!(t, Integer::from(&x * &y) * f, "{name}: T");
                    let m = digits_to_int(&tr.m, w);
                    assert!(Integer::from(&t + &m * &n).is_divisible(&r), "{name}: T + m·N ≡ 0 mod R");
                    let u = digits_to_int(&tr.out, w);
                    assert_eq!(Integer::from(&u * &r), t + m * &n, "{name}: U·R = T + m·N");
                    assert!(u < two_n, "{name}: U < 2N");
                    assert!(tr.out.iter().all(|&z| u64::from(z) <= b.h), "{name}: digits within the bound");
                    let (out, flag) = model_step(&b, &nd, &npd, &xd, &yd, f);
                    assert_eq!((out, flag), (tr.out.clone(), false));
                }
            }
            // A chain of 40 squarings with random factors, in Montgomery form, against GMP.
            let (rm, ri) = r_of(&n, w, d);
            let x0 = rng.below(&n);
            let mut xd = int_to_digits(&(Integer::from(&x0 * &rm) % &n), w, d);
            let mut want = x0.clone();
            for _ in 0..40 {
                let bit = rng.next() & 1 == 1;
                let (out, flag) = model_step(&b, &nd, &npd, &xd, &xd, if bit { a } else { 1 });
                assert!(!flag);
                xd = out;
                want.square_mut();
                if bit {
                    want *= a;
                }
                want %= &n;
            }
            let got = digits_to_int(&xd, w) * &ri % &n;
            assert_eq!(got, want, "{name}, a = {a}: 40 squarings");
        }
    }
}

/// The worst-case digits that reach the bound (every digit h, alternating h and 0, the top digit alone h, every
/// digit h − 1): the first product reaches its largest coefficient, every value stays exact (T = f·x·y with the
/// digits' values, T + m·N ≡ 0 mod R) and the model is never silently wrong: unflagged, U·R = T + m·N; where U would
/// not fit D digits (values far above 2N, which a sound chain never makes), the step is flagged.
#[test]
fn model_worst_case_digits() {
    let mut flagged = 0;
    for d in [16usize, 64, 256, 1 << 12] {
        for a in [3u64, (1 << 31) - 1] {
            let b = bound(W_MAX, d, a).unwrap();
            let n = n_limit(&b) | Integer::from(1);
            let (nd, npd) = modulus_digits(&n, &b);
            let (w, h) = (b.w, b.h as u32);
            let r = Integer::from(1) << (w as usize * d) as u32;
            let cases: Vec<Vec<u32>> = vec![
                vec![h; d],
                (0..d).map(|i| if i % 2 == 0 { h } else { 0 }).collect(),
                (0..d).map(|i| if i == d - 1 { h } else { 0 }).collect(),
                vec![h - 1; d],
            ];
            for x in &cases {
                for f in [1u64, a] {
                    let tr = model_trace(&b, &nd, &npd, x, x, f);
                    let xv = digits_to_int(x, w);
                    if x.iter().all(|&z| z == h) {
                        assert_eq!(tr.max_coef, b.coef);
                    }
                    let t = digits_to_int(&tr.t, w);
                    let m = digits_to_int(&tr.m, w);
                    let u = digits_to_int(&tr.out, w);
                    let exact = Integer::from(&u * &r) == Integer::from(&t + &m * &n);
                    if !tr.flag {
                        assert_eq!(t, Integer::from(xv.square_ref()) * f, "D = {d}: T");
                        assert!(Integer::from(&t + &m * &n).is_divisible(&r));
                        assert!(exact, "D = {d}, a = {a}: unflagged and wrong");
                    } else {
                        flagged += 1;
                    }
                }
            }
        }
    }
    println!("{flagged} worst-case steps flagged (their values pass R)");
    assert!(flagged > 0, "the all-h start with the factor passes R and is flagged");
}

// ---------------------------------------------------------------------------------------------------------------
// (b) The card's kernels against the model, word for word.

/// Every length of the card's table up to 2^18 (with and without outer passes, one and two of them): a batch of
/// three numbers, one step (square with a factor in lanes 0 and 2, without in lane 1) and one product, from a
/// residue below 2N, from every digit h and from random digits up to h; the card's digits and flags equal the
/// model's.
#[test]
fn card_matches_model_word_for_word() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(11);
    for d in [16usize, 64, 256, 1 << 11, 1 << 12, 1 << 13, 1 << 15, 1 << 17] {
        let a = 3u64;
        let b = bound(W_MAX, d, a).unwrap();
        let lim = n_limit(&b);
        let ns: Vec<Integer> = (0..3).map(|_| rng.below(&lim) | Integer::from(1)).collect();
        let mut ch = GeneralChain::new_at(&card, &ns, a, d, 3, 64).unwrap();
        let w = b.w;
        let h = b.h as u32;
        let starts: Vec<Vec<u32>> = vec![
            int_to_digits(&rng.below(&Integer::from(&ns[0] * 2u32)), w, d),
            vec![h; d],
            (0..d).map(|_| (rng.next() % (u64::from(h) + 1)) as u32).collect(),
        ];
        for (l, s) in starts.iter().enumerate() {
            ch.set_digits(l, s).unwrap();
        }
        let bits = [true, false, true];
        ch.steps(0..1, &|lane, _| bits[lane]).unwrap();
        let mut after = Vec::new();
        for l in 0..3 {
            let (nd, npd) = modulus_digits(&ns[l], &b);
            let (want, flag) = model_step(&b, &nd, &npd, &starts[l], &starts[l], if bits[l] { a } else { 1 });
            let got = ch.digits(l).unwrap();
            assert_eq!(ch.failed(l).unwrap(), flag, "D = {d}, lane {l}: flag");
            assert!(got == want, "D = {d}, lane {l}: the square differs from the model");
            after.push(got);
        }
        // A product with other digits.
        let ys: Vec<Vec<u32>> = (0..3).map(|_| (0..d).map(|_| (rng.next() % (u64::from(h) + 1)) as u32).collect()).collect();
        for (l, s) in after.iter().enumerate() {
            ch.set_digits(l, s).unwrap();
        }
        ch.multiply_digits(&ys).unwrap();
        for l in 0..3 {
            let (nd, npd) = modulus_digits(&ns[l], &b);
            let (want, flag) = model_step(&b, &nd, &npd, &after[l], &ys[l], 1);
            assert_eq!(ch.failed(l).unwrap(), flag, "D = {d}, lane {l}: product flag");
            assert!(ch.digits(l).unwrap() == want, "D = {d}, lane {l}: the product differs from the model");
        }
        println!("D = {d}: card equal to the model");
    }
}

// ---------------------------------------------------------------------------------------------------------------
// (c) Products and squarings on the card against GMP.

/// For the numbers of [`kinds`] and random odd N at several lengths, in batches: x·y mod N by the card's product,
/// then 30 squarings with the factor a where a random bit is 1, against GMP.
#[test]
fn card_products_and_squares_against_gmp() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(23);
    let mut groups: Vec<Vec<Integer>> = kinds().into_iter().map(|(_, n)| vec![n]).collect();
    for bits in [700u32, 15_000, 120_000, 500_000] {
        groups.push((0..4).map(|_| {
            let cut = (rng.next() % 50) as u32;
            rng.odd(bits - cut)
        }).collect());
    }
    groups.push(vec![gmult(5, 3, 5, 1 << 14), gmult(2, 6, -1, 1 << 14), roof(40_000, 3 * 7_777_777)]);
    for ns in &groups {
        for a in [3u64, 5] {
            let mut ch = GeneralChain::new(&card, ns, a, ns.len(), 32).unwrap();
            let xs: Vec<Integer> = ns.iter().map(|n| rng.below(n)).collect();
            let ys: Vec<Integer> = ns.iter().map(|n| rng.below(n)).collect();
            for (l, x) in xs.iter().enumerate() {
                ch.set(l, x).unwrap();
            }
            ch.multiply(&ys).unwrap();
            let mut want: Vec<Integer> = (0..ns.len()).map(|l| Integer::from(&xs[l] * &ys[l]) % &ns[l]).collect();
            for (l, w) in want.iter().enumerate() {
                assert!(!ch.failed(l).unwrap());
                assert_eq!(&ch.get(l).unwrap(), w, "product, {} bits", ns[l].significant_bits());
            }
            let pattern: Vec<u64> = (0..ns.len()).map(|_| rng.next()).collect();
            let bit = |lane: usize, i: u64| (pattern[lane] >> (i % 64)) & 1 == 1;
            ch.steps(0..30, &bit).unwrap();
            for (l, w) in want.iter_mut().enumerate() {
                for i in 0..30 {
                    w.square_mut();
                    if bit(l, i) {
                        *w *= a;
                    }
                    *w %= &ns[l];
                }
                assert!(!ch.failed(l).unwrap());
                assert_eq!(&ch.get(l).unwrap(), w, "30 squarings, {} bits, D = {}", ns[l].significant_bits(), ch.bound().d);
            }
        }
        println!("{} numbers of up to {} bits: equal to GMP", ns.len(), ns.iter().map(|n| n.significant_bits()).max().unwrap());
    }
}

// ---------------------------------------------------------------------------------------------------------------
// (d) Whole checked tests against GMP.

fn check_whole(card: &Card, ns: &[Integer], a: u64, batch: usize) {
    let t = Instant::now();
    let got = fermat_checked_general(card, ns, a, batch).unwrap();
    assert_eq!(got.len(), ns.len());
    for (n, v) in ns.iter().zip(&got) {
        let want = gmp_residue(n, a);
        assert_eq!(v.residue, want, "{} bits, a = {a}: residue", n.significant_bits());
        assert_eq!(v.prp, want == 1u32, "{} bits, a = {a}: verdict", n.significant_bits());
        // An N sharing a factor with a is GMP's (a fallback); every other is checked on the card.
        let shared = Integer::from(n.gcd_ref(&Integer::from(a))) > 1u32;
        let wanted = if shared { (0, 0, 1) } else { (1, 0, 0) };
        let got = (v.stats.gerbicz_checks, v.stats.gerbicz_failures, v.stats.fft_fallbacks);
        assert_eq!(got, wanted, "{} bits, a = {a}: checked on the card unless a shares a factor", n.significant_bits());
    }
    println!(
        "{} numbers of up to {} bits, a = {a}: verdicts {:?}, {:.1} s",
        ns.len(),
        ns.iter().map(|n| n.significant_bits()).max().unwrap(),
        got.iter().map(|v| v.prp).collect::<Vec<_>>(),
        t.elapsed().as_secs_f64()
    );
}

/// Known primes and composites of a few hundred to a few thousand digits, the verdict and the final residue equal to
/// GMP's: Mersenne primes, Gaussian Mersenne norms (`gm-norm`), a roof number, a `gmult` number, Fermat
/// pseudoprimes to base 3 (91, 121, the Carmichael numbers 1105 and 2465), products of two primes, odd numbers
/// near the primes; bases 3, 2 and 5.
#[test]
fn whole_tests_small() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(31);
    let mut semi = Vec::new();
    for bits in [300u32, 1200] {
        let p = rng.odd(bits).next_prime();
        let q = rng.odd(bits + 7).next_prime();
        semi.push(p * q);
    }
    let primes = vec![mersenne(1279), mersenne(2203), mersenne(4423), mersenne(9689), gm_norm(1367), gm_norm(3041), gm_norm(10141)];
    for p in &primes {
        assert!(p.is_probably_prime(5) != rug::integer::IsPrime::No, "{} bits: a known prime", p.significant_bits());
    }
    let mut composites = vec![
        mersenne(67),
        mersenne(71),
        (Integer::from(1u32) << 64u32) + 1u32,
        3u32 * mersenne(89),
        mersenne(1279) + 2u32,
        mersenne(4423) - 2u32,
        roof(1000, 3 * 12345),
        gmult(3, 3, 5, 256),
    ];
    composites.extend(semi);
    check_whole(&card, &primes, 3, primes.len());
    check_whole(&card, &composites, 3, composites.len());
    check_whole(&card, &composites[..4], 2, 4);
    check_whole(&card, &[mersenne(2203), gm_norm(3041), composites[6].clone()], 5, 3);
    // Below the floor (64 bits) the card refuses, alone or among others: such numbers are the processor's.
    for small in [91u32, 121, 1105, 2465] {
        assert!(fermat_checked_general(&card, &[Integer::from(small)], 3, 1).is_err(), "{small}");
        assert!(fermat_checked_general(&card, &[mersenne(1279), Integer::from(small)], 3, 2).is_err(), "{small}");
    }
}

/// One batch at about 10,000 digits (D = 2048): the Mersenne prime 2^44497 − 1 (13,395 digits), the Gaussian
/// Mersenne norm of p = 27529 (8,288 digits, prime), 2^33219 − 1 (10,000 digits, composite: 33219 = 3·11073) and a
/// random odd number of 33,000 bits.
#[test]
fn whole_tests_batch_10000_digits() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ns = vec![mersenne(44497), gm_norm(27529), mersenne(33219), Rng(41).odd(33_000)];
    check_whole(&card, &ns, 3, 4);
}

// ---------------------------------------------------------------------------------------------------------------
// (e) The first steps at large sizes.

/// About 100,000 and 1,000,000 digits (random odd N, a `gmult` number of about 803,000 digits and a roof number of
/// about 1,000,000 digits): the first steps of real tests (the exponent N − 1's top bits) on the card against GMP.
#[test]
fn first_steps_at_100k_and_1m_digits() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(53);
    let groups: Vec<(Vec<Integer>, u64)> = vec![
        (vec![rng.odd(332_193), rng.odd(332_000)], 600),
        (vec![rng.odd(3_321_928), gmult(1, 3, 5, 1 << 19), roof(1_660_964, 3 * 1_000_003)], 120),
    ];
    for (ns, steps) in groups {
        let a = 3u64;
        let t = Instant::now();
        let mut ch = GeneralChain::new(&card, &ns, a, ns.len(), steps).unwrap();
        let exps: Vec<Integer> = ns.iter().map(|n| Integer::from(n - 1u32)).collect();
        let top: Vec<u32> = exps.iter().map(|e| e.significant_bits()).collect();
        let bit = |lane: usize, i: u64| exps[lane].get_bit(top[lane] - 1 - i as u32);
        for l in 0..ns.len() {
            ch.set_one(l).unwrap();
        }
        ch.steps(0..steps, &bit).unwrap();
        let card_s = t.elapsed().as_secs_f64();
        for (l, n) in ns.iter().enumerate() {
            let want = Integer::from(a).pow_mod(&(Integer::from(&exps[l] >> (top[l] - steps as u32))), n).unwrap();
            assert!(!ch.failed(l).unwrap());
            assert_eq!(ch.get(l).unwrap(), want, "{} bits: the first {steps} steps", n.significant_bits());
        }
        println!("{steps} steps at up to {} bits (D = {}): equal to GMP; card {card_s:.1} s", top.iter().max().unwrap(), ch.bound().d);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// (f) Faults.

/// Faults injected into the card's chain: a small change of one digit in the middle of the blocks, one in the
/// check's own steps, and the top digit raised to h (the value passes R, so a later step is flagged or the check
/// fails). Each number is handed to GMP (a failed check or a flag) and its verdict and residue are GMP's; the other
/// numbers of the batch are untouched.
#[test]
fn faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ns = vec![mersenne(2203), Rng(61).odd(2200), gm_norm(1367)];
    let b = choose(&ns[0], 3, W_MAX).unwrap();
    // The chain's steps: the exponent's bits, then the check's L.
    let bits = ns.iter().map(|n| u64::from(Integer::from(n - 1u32).significant_bits())).max().unwrap();
    let (_, l) = blocks(bits);
    let cases = [
        DigitFault { lane: 0, step: bits / 2, digit: 3, delta: 1 },
        DigitFault { lane: 1, step: bits / 3, digit: 17, delta: -5 },
        DigitFault { lane: 0, step: bits + l / 2, digit: 0, delta: 1 },
        DigitFault { lane: 2, step: 100, digit: b.d - 1, delta: 1 << 30 },
    ];
    for f in cases {
        let got = fermat_checked_general_with(&card, &ns, 3, 3, Some(f)).unwrap();
        for (l, (n, v)) in ns.iter().zip(&got).enumerate() {
            let want = gmp_residue(n, 3);
            assert_eq!((v.prp, &v.residue), (want == 1u32, &want), "{f:?}, lane {l}");
            let caught = v.stats.gerbicz_failures + v.stats.fft_fallbacks;
            assert_eq!(caught, u64::from(l == f.lane), "{f:?}, lane {l}: {:?}", v.stats);
        }
        println!("{f:?}: caught, {:?}", got[f.lane].stats);
    }
}

/// A flag raised inside the check's own L steps (the top digit raised by 2^30 there): that number goes to GMP as a
/// fallback, not as a failed check. A batch of one number flagged in the middle of the blocks: every lane has
/// failed, so the chain stops early and the check's steps are skipped; the verdict is GMP's.
#[test]
fn faults_in_the_check_and_whole_batch_failed() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ns = vec![mersenne(2203), Rng(61).odd(2200), gm_norm(1367)];
    let b = choose(&ns[0], 3, W_MAX).unwrap();
    let bits = ns.iter().map(|n| u64::from(Integer::from(n - 1u32).significant_bits())).max().unwrap();
    let (_, l) = blocks(bits);
    let f = DigitFault { lane: 1, step: bits + l / 2, digit: b.d - 1, delta: 1 << 30 };
    let got = fermat_checked_general_with(&card, &ns, 3, 3, Some(f)).unwrap();
    for (lane, (n, v)) in ns.iter().zip(&got).enumerate() {
        let want = gmp_residue(n, 3);
        assert_eq!((v.prp, &v.residue), (want == 1u32, &want), "lane {lane}");
        let wanted = if lane == 1 { (0, 1, 0) } else { (1, 0, 0) };
        assert_eq!((v.stats.gerbicz_checks, v.stats.fft_fallbacks, v.stats.gerbicz_failures), wanted, "lane {lane}: {:?}", v.stats);
    }
    println!("flag inside the check's steps: {:?}", got[1].stats);

    // One number alone, flagged in the middle of the blocks.
    let one = vec![gm_norm(1367)];
    let bits = u64::from(Integer::from(&one[0] - 1u32).significant_bits());
    let b = choose(&one[0], 3, W_MAX).unwrap();
    let f = DigitFault { lane: 0, step: bits / 3, digit: b.d - 1, delta: 1 << 30 };
    let got = fermat_checked_general_with(&card, &one, 3, 1, Some(f)).unwrap();
    let want = gmp_residue(&one[0], 3);
    assert_eq!((got[0].prp, &got[0].residue), (want == 1u32, &want));
    assert_eq!((got[0].stats.fft_fallbacks, got[0].stats.gerbicz_failures, got[0].stats.gerbicz_checks), (1, 0, 0), "{:?}", got[0].stats);
    assert!(got[0].stats.fft_squarings < bits, "the chain stopped early: {:?}", got[0].stats);
    println!("whole batch failed: {:?}", got[0].stats);
}

// ---------------------------------------------------------------------------------------------------------------
// Review points: the largest factor, shared factors, mixed lengths, the limit, a long length.

/// The card against the model word for word with the factor a = 2^31 − 1, where the first product needs four
/// pieces (kt = 4): the fourth piece (bits 90 to 119) and the check against B^4 run on the card. Wholly local
/// lengths and one with an outer pass.
#[test]
fn card_matches_model_with_the_largest_factor() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(13);
    let a = (1u64 << 31) - 1;
    for d in [16usize, 256, 1 << 12, 1 << 13] {
        let b = bound(W_MAX, d, a).unwrap();
        assert_eq!(b.kt, 4, "D = {d}: four pieces for T");
        let lim = n_limit(&b);
        let ns: Vec<Integer> = (0..3).map(|_| rng.below(&lim) | Integer::from(1)).collect();
        let mut ch = GeneralChain::new_at(&card, &ns, a, d, 3, 64).unwrap();
        let (w, h) = (b.w, b.h as u32);
        let starts: Vec<Vec<u32>> = vec![
            int_to_digits(&rng.below(&Integer::from(&ns[0] * 2u32)), w, d),
            vec![h; d],
            (0..d).map(|_| (rng.next() % (u64::from(h) + 1)) as u32).collect(),
        ];
        let bits = [true, true, true];
        for (l, s) in starts.iter().enumerate() {
            ch.set_digits(l, s).unwrap();
        }
        ch.steps(0..1, &|lane, _| bits[lane]).unwrap();
        let mut fourth = false;
        for l in 0..3 {
            let (nd, npd) = modulus_digits(&ns[l], &b);
            let tr = model_trace(&b, &nd, &npd, &starts[l], &starts[l], a);
            fourth |= (tr.max_coef * u128::from(a)) >> 90 != 0;
            assert_eq!(ch.failed(l).unwrap(), tr.flag, "D = {d}, lane {l}: flag");
            assert!(ch.digits(l).unwrap() == tr.out, "D = {d}, lane {l}: the square differs from the model");
        }
        assert!(fourth, "D = {d}: a value reaches the fourth piece");
        println!("D = {d}, a = 2^31 - 1: card equal to the model");
    }
}

/// N sharing a factor with a (gcd(a, N) > 1: 3, 9, 15 and 21 times a prime, with a = 3) is not put on the card:
/// GMP's verdict, counted as a fallback (`fft_fallbacks` 1), never as a failed check; the other numbers of the batch
/// are checked on the card as usual. A batch of such numbers alone builds no chain. A base at or above N cannot reach
/// the card any more (N is at least 2^63, the base below 2^32): N below the floor of 64 bits (5, 7, 101, 2^61 − 1)
/// is refused, alone or in company.
#[test]
fn shared_factor_and_base_above_n() {
    let _g = lock();
    let Some(card) = card() else { return };
    let p = mersenne(127);
    let q = mersenne(89);
    let mixed = vec![Integer::from(&q * 3u32), mersenne(1279), Integer::from(&q * 9u32), Integer::from(&p * 3u32), gm_norm(1367), Integer::from(&p * 21u32)];
    let got = fermat_checked_general(&card, &mixed, 3, mixed.len()).unwrap();
    for (n, v) in mixed.iter().zip(&got) {
        let want = gmp_residue(n, 3);
        assert_eq!((v.prp, &v.residue), (want == 1u32, &want), "{n}");
        let shared = n.is_divisible_u(3);
        let wanted = if shared { (0, 1, 0) } else { (1, 0, 0) };
        assert_eq!((v.stats.gerbicz_checks, v.stats.fft_fallbacks, v.stats.gerbicz_failures), wanted, "{} bits: {:?}", n.significant_bits(), v.stats);
    }
    let alone = vec![Integer::from(&q * 3u32), Integer::from(&q * 15u32)];
    let got = fermat_checked_general(&card, &alone, 3, 2).unwrap();
    for (n, v) in alone.iter().zip(&got) {
        assert_eq!(v.residue, gmp_residue(n, 3));
        assert_eq!((v.stats.gerbicz_checks, v.stats.fft_fallbacks, v.stats.gerbicz_failures, v.stats.fft_squarings), (0, 1, 0, 0));
    }
    for (ns, a) in [
        (vec![Integer::from(5u32), Integer::from(101u32)], 7u64),
        (vec![Integer::from(7u32), q.clone()], (1 << 31) - 1),
        (vec![mersenne(61), mersenne(127)], 3),
    ] {
        assert!(fermat_checked_general(&card, &ns, a, ns.len()).is_err(), "{ns:?}: below the floor");
    }
    assert!(power_checked_general(&card, &[], 4).unwrap().is_empty(), "an empty call");
}

/// A checked batch whose numbers need different D (16, 64, 256 and 2048 alone): the batch runs at the largest, every
/// verdict and residue equal to GMP's, every number checked on the card.
#[test]
fn whole_tests_mixed_lengths() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut odd = Rng(43).odd(5000);
    while odd.is_divisible_u(3) {
        odd += 2u32;
    }
    let ns = vec![mersenne(89), mersenne(1279), gm_norm(3041), mersenne(44497), odd];
    let ds: Vec<usize> = ns.iter().map(|n| choose(n, 3, W_MAX).unwrap().d).collect();
    println!("D alone: {ds:?}");
    assert!(ds.iter().min() < ds.iter().max() && ds.len() > 2, "different lengths");
    check_whole(&card, &ns, 3, ns.len());
}

/// N at the limit of its D (n_limit, the odd number at or just below it) and inputs just below 2N, with and without
/// the factor, for a = 3 and 2^31 − 1: each step on the card against GMP (U·R ≡ f·X² mod N, U below 2N, no flag);
/// then 300 steps of a chain from a start just below 2N, against GMP.
#[test]
fn limit_n_near_2n_against_gmp() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(17);
    for (d, a) in [(16usize, 3u64), (256, 3), (1 << 12, 3), (1 << 13, 3), (256, (1 << 31) - 1), (1 << 12, (1 << 31) - 1)] {
        let b = bound(W_MAX, d, a).unwrap();
        let mut n = n_limit(&b);
        if n.is_even() {
            n -= 1u32;
        }
        assert_eq!(choose(&n, a, W_MAX).unwrap().d, d);
        let (w, two_n) = (b.w, Integer::from(&n * 2u32));
        let (_, ri) = r_of(&n, w, d);
        let ns = vec![n.clone(), n.clone(), n.clone()];
        let mut ch = GeneralChain::new_at(&card, &ns, a, d, 3, 320).unwrap();
        for round in 0..40 {
            let xs: Vec<Integer> = (0..3).map(|l| {
                let gap = if l == 0 { Integer::from(1 + round) } else { rng.below(&(Integer::from(1) << (20 * l as u32 + round as u32))) + 1u32 };
                two_n.clone() - gap
            }).collect();
            for (l, x) in xs.iter().enumerate() {
                ch.set_digits(l, &int_to_digits(x, w, d)).unwrap();
            }
            let bit = |lane: usize, _: u64| (lane + round).is_multiple_of(2);
            ch.steps(0..1, &bit).unwrap();
            for (l, x) in xs.iter().enumerate() {
                let f = if bit(l, 0) { a } else { 1 };
                let u = digits_to_int(&ch.digits(l).unwrap(), w);
                assert!(!ch.failed(l).unwrap(), "D = {d}, a = {a}: flagged");
                assert!(u < two_n, "D = {d}, a = {a}: U below 2N");
                let want = Integer::from(x.square_ref()) * f * &ri % &n;
                assert_eq!(u % &n, want, "D = {d}, a = {a}, round {round}, lane {l}");
            }
        }
        // 300 steps from just below 2N.
        let x = Integer::from(&two_n - 1u32);
        for l in 0..3 {
            ch.set_digits(l, &int_to_digits(&x, w, d)).unwrap();
        }
        let pattern = rng.next();
        let bit = |lane: usize, i: u64| (pattern >> ((i + lane as u64) % 64)) & 1 == 1;
        ch.steps(0..300, &bit).unwrap();
        for l in 0..3 {
            // The start in ordinary form is x/R; each step y ← y²·a^bit.
            let mut want = Integer::from(&x * &ri) % &n;
            for i in 0..300 {
                want.square_mut();
                if bit(l, i) {
                    want *= a;
                }
                want %= &n;
            }
            assert!(!ch.failed(l).unwrap());
            assert_eq!(ch.get(l).unwrap(), want, "D = {d}, a = {a}: 300 steps");
        }
        println!("D = {d}, a = {a}: N at the limit ({} bits), inputs near 2N: equal to GMP", n.significant_bits());
    }
}

/// One run at D = 2^18 (transform length 2^19, N of 6,000,000 bits): 20 steps with the factor where a bit is 1 and
/// one product, against GMP.
#[test]
fn steps_at_d_2_18() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(19);
    let n = rng.odd(6_000_000);
    assert_eq!(choose(&n, 3, W_MAX).unwrap().d, 1 << 18);
    let t = Instant::now();
    let mut ch = GeneralChain::new(&card, std::slice::from_ref(&n), 3, 1, 32).unwrap();
    let x = rng.below(&n);
    let y = rng.below(&n);
    ch.set(0, &x).unwrap();
    ch.multiply(std::slice::from_ref(&y)).unwrap();
    let pattern = rng.next();
    let bit = |_: usize, i: u64| (pattern >> i) & 1 == 1;
    ch.steps(0..20, &bit).unwrap();
    let got = ch.get(0).unwrap();
    assert!(!ch.failed(0).unwrap());
    let mut want = Integer::from(&x * &y) % &n;
    for i in 0..20 {
        want.square_mut();
        if bit(0, i) {
            want *= 3u32;
        }
        want %= &n;
    }
    assert_eq!(got, want, "D = 2^18: a product and 20 steps");
    println!("D = 2^18, 6,000,000 bits: a product and 20 steps equal to GMP, {:.1} s", t.elapsed().as_secs_f64());
}

// ---------------------------------------------------------------------------------------------------------------
// The rough timing probe (unregistered; the card and the processor are shared while it runs).

/// Milliseconds per modular squaring per number on the card at about 10,000, 100,000 and 1,000,000 digits for
/// batches 1 to 32, and GMP's time for one modular squaring on one processor thread at the same sizes. Rough and
/// unregistered. Run by hand: `cargo test --release -p kt-gpu --test general_card -- --ignored timing_probe --nocapture`.
#[test]
#[ignore]
fn timing_probe() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(71);
    for (digits, bits) in [(10_000u64, 33_220u32), (100_000, 332_193), (1_000_000, 3_321_928)] {
        let n = rng.odd(bits);
        let x = rng.below(&n);
        let reps = (2_000_000_000 / u64::from(bits)).clamp(20, 20_000);
        let mut y = x.clone();
        let t = Instant::now();
        for _ in 0..reps {
            y.square_mut();
            y %= &n;
        }
        let gmp_ms = t.elapsed().as_secs_f64() * 1e3 / reps as f64;
        let mut best = (0usize, f64::MAX);
        let mut row = Vec::new();
        for batch in [1usize, 2, 4, 8, 16, 32] {
            let ns: Vec<Integer> = (0..batch).map(|_| rng.odd(bits)).collect();
            let Ok(mut ch) = GeneralChain::new(&card, &ns, 3, batch, 2048) else { break };
            for l in 0..batch {
                ch.set(l, &x.clone().keep_bits(bits - 2)).unwrap();
            }
            let no = |_: usize, _: u64| false;
            ch.steps(0..20, &no).unwrap();
            ch.get(0).unwrap();
            let probe = Instant::now();
            ch.steps(0..20, &no).unwrap();
            ch.get(0).unwrap();
            let per = probe.elapsed().as_secs_f64() / 20.0;
            let steps = ((3.0 / per) as u64).clamp(20, 100_000);
            let t = Instant::now();
            ch.steps(0..steps, &no).unwrap();
            ch.get(0).unwrap();
            let ms = t.elapsed().as_secs_f64() * 1e3 / (steps * batch as u64) as f64;
            row.push((batch, ms));
            if ms < best.1 {
                best = (batch, ms);
            }
        }
        println!(
            "{digits} digits (D = {}): card {:.4} ms per squaring per number at batch {} (all: {:?}); GMP one thread {:.4} ms; \
             ratio {:.1} (unregistered, shared card)",
            choose(&n, 3, W_MAX).unwrap().d,
            best.1,
            best.0,
            row,
            gmp_ms,
            gmp_ms / best.1
        );
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The checked power for the hunts: any exponent, a base per number, the program cache, the batch size, the uses.

/// GMP's a^E mod N.
fn gmp_power(n: &Integer, a: u64, e: &Integer) -> Integer {
    Integer::from(a).pow_mod(e, n).expect("positive modulus")
}

/// Whether the counts say the job was checked on the card (gcd(a, N) = 1) or computed by GMP before the chain
/// (a shared factor, or N below the floor where `fermat_batch` decides it on the processor).
fn assert_counts(n: &Integer, a: u64, st: &kt_core::proof::ArithStats, what: &str) {
    let shared = Integer::from(n.gcd_ref(&Integer::from(a))) > 1u32 || n.significant_bits() < MIN_BITS;
    let got = (st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks);
    let want = if shared { (0, 0, 1) } else { (1, 0, 0) };
    assert_eq!(got, want, "{what}: {} bits, a = {a}: {st:?}", n.significant_bits());
}

/// A systematic fault, the same at every step of one lane, the check's steps included: a digit's lowest bit cleared
/// before every step (inside the bound, so no flag) and a wrong factor (base 4 where another is due). At the smallest
/// size the engine takes and at larger ones, the check fails, GMP answers and the result is GMP's; the clean lane
/// beside it (the same N, another base) is checked on the card.
#[test]
fn systematic_faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(211);
    for bits in [64u32, 65, 200, 2_000] {
        let n = rng.odd(bits);
        let e = Integer::from(&n - 1u32);
        // Two bases prime to N (a base sharing a factor goes to GMP before the chain), neither 4.
        let bases: Vec<u64> = [5u64, 7, 11, 13, 17, 19].into_iter().filter(|&a| Integer::from(n.gcd_ref(&Integer::from(a))) == 1u32).take(2).collect();
        let jobs: Vec<PowerJob> = bases.iter().map(|&a| PowerJob { n: n.clone(), a, e: e.clone() }).collect();
        let want: Vec<Integer> = jobs.iter().map(|j| gmp_power(&j.n, j.a, &j.e)).collect();
        for fault in [Systematic::Digit { lane: 0, digit: 1 }, Systematic::Base { lane: 0, base: 4 }] {
            let got = power_checked_general_systematic(&card, &jobs, 2, fault).unwrap();
            let what = format!("{bits} bits, {fault:?}");
            assert_eq!(got[0].residue, want[0], "{what}");
            assert_eq!((got[0].stats.gerbicz_checks, got[0].stats.gerbicz_failures, got[0].stats.fft_fallbacks), (1, 1, 0), "{what}: caught by the check");
            assert_eq!(got[1].residue, want[1], "{what}");
            assert_eq!((got[1].stats.gerbicz_checks, got[1].stats.gerbicz_failures, got[1].stats.fft_fallbacks), (1, 0, 0), "{what}: the clean lane");
        }
    }
}

/// One batch of 32 jobs on the card against GMP: numbers of 64, 700, 5000 and 12,000 bits (D = 16 to 512 alone, so
/// one batch of mixed lengths), bases 2, 3, 5, 65,537, 1,000,003, 2^31 − 1 and 2^32 − 1 in turn, and exponents
/// E = 1, E = 2, E = 2^64, E a power of two longer than N, E all ones longer than N, E with long runs (200 ones, 200
/// zeros, 200 ones), a short random E and a random E longer than N.
#[test]
fn power_against_gmp_exponents_and_bases() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(101);
    let ones = |k: u32| (Integer::from(1) << k) - 1u32;
    let runs = (ones(200) << 400u32) + ones(200);
    let bases = [2u64, 3, 5, 65_537, 1_000_003, (1 << 31) - 1, (1u64 << 32) - 1];
    let mut jobs = Vec::new();
    for bits in [64u32, 700, 5000, 12_000] {
        let n = rng.odd(bits);
        let exps = [
            Integer::from(1),
            Integer::from(2),
            Integer::from(1) << 64u32,
            Integer::from(1) << (bits + 17),
            ones(bits + 50),
            runs.clone(),
            rng.below(&(Integer::from(1) << 40u32)) + 1u32,
            rng.below(&(Integer::from(1) << (bits + 500))) + 1u32,
        ];
        for e in exps {
            let a = bases[jobs.len() % bases.len()];
            jobs.push(PowerJob { n: n.clone(), a, e });
        }
    }
    let got = power_checked_general(&card, &jobs, jobs.len()).unwrap();
    for (j, p) in jobs.iter().zip(&got) {
        assert_eq!(p.residue, gmp_power(&j.n, j.a, &j.e), "{} bits, a = {}, E of {} bits", j.n.significant_bits(), j.a, j.e.significant_bits());
        if j.e.significant_bits() < EXP_MIN_BITS {
            // E = 1 and E = 2: a few products, made with GMP (a fallback).
            assert_eq!((p.stats.gerbicz_checks, p.stats.fft_fallbacks), (0, 1), "E of {} bits", j.e.significant_bits());
        } else {
            assert_counts(&j.n, j.a, &p.stats, "power");
        }
    }
    println!("{} powers in one batch: equal to GMP", jobs.len());
}

/// A batch with several bases runs at the bound of its largest base: an N at the limit of D = 16 for a = 3 is past
/// the limit of D = 16 for a = 2^31 − 1, so the batch takes D = 32 and D = 16 is refused. On the card, word for word
/// against the model with each lane's own factor (bases 3, 2^31 − 1 and 65,537 at D = 256 and 2^13). The power's
/// refusals: E = 0, a base 1 or 2^32, an N above the largest base's top limit.
#[test]
fn mixed_bases_take_the_largest_bound() {
    let big = (1u64 << 31) - 1;
    let b3 = bound(W_MAX, 16, 3).unwrap();
    let mut n = n_limit(&b3);
    if n.is_even() {
        n -= 1u32;
    }
    assert!(n > n_limit(&bound(W_MAX, 16, big).unwrap()));
    let _g = lock();
    let Some(card) = card() else { return };
    let two = [n.clone(), Integer::from(101u32)];
    assert!(GeneralChain::new_at_bases(&card, &two, &[3, big], 16, 2, 32).is_err(), "D = 16 is past the largest base's limit");
    let ch = GeneralChain::new_bases(&card, &two, &[3, big], 2, 32).unwrap();
    assert_eq!((ch.bound().a, ch.bound().d), (big, 32));
    drop(ch);

    let mut rng = Rng(103);
    let bases = [3u64, big, 65_537];
    for d in [256usize, 1 << 13] {
        let b = bound(W_MAX, d, big).unwrap();
        let lim = n_limit(&b);
        let ns: Vec<Integer> = (0..3).map(|_| rng.below(&lim) | Integer::from(1)).collect();
        let mut ch = GeneralChain::new_at_bases(&card, &ns, &bases, d, 3, 64).unwrap();
        let (w, h) = (b.w, b.h as u32);
        let starts: Vec<Vec<u32>> = (0..3).map(|_| (0..d).map(|_| (rng.next() % (u64::from(h) + 1)) as u32).collect()).collect();
        for (l, s) in starts.iter().enumerate() {
            ch.set_digits(l, s).unwrap();
        }
        ch.steps(0..1, &|_, _| true).unwrap();
        for l in 0..3 {
            let (nd, npd) = modulus_digits(&ns[l], &b);
            let tr = model_trace(&b, &nd, &npd, &starts[l], &starts[l], bases[l]);
            assert_eq!(ch.failed(l).unwrap(), tr.flag, "D = {d}, lane {l}: flag");
            assert!(ch.digits(l).unwrap() == tr.out, "D = {d}, lane {l} (base {}): differs from the model", bases[l]);
        }
        let _ = w;
        println!("D = {d}, bases {bases:?}: card equal to the model");
    }

    let job = |a: u64, e: u32| PowerJob { n: mersenne(89), a, e: Integer::from(e) };
    assert!(power_checked_general(&card, &[job(3, 0)], 1).is_err(), "E = 0");
    assert!(power_checked_general(&card, &[job(1, 5)], 1).is_err(), "a = 1");
    assert!(power_checked_general(&card, &[job(1 << 32, 5)], 1).is_err(), "a = 2^32");
    let mut top = n_limit(&bound(W_MAX, D_MAX, 3).unwrap());
    if top.is_even() {
        top -= 1u32;
    }
    let jobs = [PowerJob { n: top, a: 3, e: Integer::from(5) }, job(big, 5)];
    let e = power_checked_general(&card, &jobs, 2).expect_err("N at a = 3's top limit with a larger base in the batch");
    println!("refused: {e}");
}

/// The programs of one length are built once per card: a second chain of the same length and batch (another N,
/// base and block) builds nothing; another length builds its own.
#[test]
fn second_chain_builds_nothing() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(107);
    let c0 = general_compiles(&card);
    drop(GeneralChain::new(&card, &[rng.odd(1000)], 3, 2, 32).unwrap());
    let c1 = general_compiles(&card);
    assert!(c1 > c0, "the first chain builds its programs");
    let mut ch = GeneralChain::new_bases(&card, &[rng.odd(990), rng.odd(1001)], &[5, 7], 2, 200).unwrap();
    assert_eq!(general_compiles(&card), c1, "a second chain of the same length builds nothing");
    ch.steps(0..3, &|_, _| true).unwrap();
    drop(ch);
    drop(GeneralChain::new(&card, &[rng.odd(5000)], 3, 2, 32).unwrap());
    assert!(general_compiles(&card) > c1, "another length builds");
    println!("programs built: {c1} for the first chain, {} after another length", general_compiles(&card));
}

/// The batch size: the cap with ample memory, 1 with none, never growing with the size, the batch it gives fits the
/// memory (products included) and the next does not; on the card, at least 1.
#[test]
fn batch_fits_the_memory() {
    assert_eq!(general_batch_for(1000, 3, 1 << 40, 1 << 40), BATCH_CAP);
    assert_eq!(general_batch_for(1000, 3, 0, 0), 1);
    let gb = 1u64 << 30;
    let (memory, max_alloc) = (12 * gb, 3 * gb);
    let mut last = BATCH_CAP;
    for bits in [10_000u64, 100_000, 1_000_000, 10_000_000, 100_000_000, 250_000_000] {
        let k = general_batch_for(bits, 3, memory, max_alloc);
        assert!((1..=last).contains(&k), "{bits} bits: {k}");
        last = k;
        let b = choose(&((Integer::from(1) << bits as u32) - 1u32), 3, W_MAX).unwrap();
        let len = 2 * b.d;
        let bw = (blocks(bits).1 as usize).div_ceil(32);
        let fits = |k: usize| general_memory(len, k, true, bw) <= memory && 12 * (k * len) as u64 <= max_alloc;
        assert!(fits(k) || k == 1, "{bits} bits: {k} fits");
        assert!(k == BATCH_CAP || !fits(k + 1), "{bits} bits: {k} is the largest");
        println!("{bits} bits: batch {k} on 12 GB (3 GB largest allocation)");
    }
    if let Some(card) = card() {
        let k = general_batch(&card, 332_193, 3);
        assert!(k >= 1);
        println!("this card at 332,193 bits: batch {k}");
    }
}

/// The least base a >= 3 with Jacobi (a/N) = −1 (`proth_base`'s rule); None where N shows a factor or is a square.
fn jacobi_base(n: &Integer) -> Option<u64> {
    for a in 3u64..1000 {
        match Integer::from(a).jacobi(n) {
            -1 => return Some(a),
            0 if *n > a => return None,
            _ => {}
        }
        if a == 3 && n.is_perfect_square() {
            return None;
        }
    }
    None
}

/// The roof's and gm-norm's test, r = a^((N−1)/2) mod N with the Jacobi −1 base: known primes (roof primes found by
/// GMP at m = 300 and 1000, the gm-norm primes of p = 1367, 3041, 10141 and 27529, up to 8,288 digits) give
/// r = N − 1; composites (other roof and gm-norm numbers, roof numbers of about 10,000 digits) do not; every
/// residue equals GMP's.
#[test]
fn half_powers_of_roof_and_gm_norm() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut jobs: Vec<(Integer, u64, Option<bool>)> = Vec::new();
    for m in [300u32, 1000] {
        let (mut primes, mut comps) = (0, 0);
        let mut k = 1u64;
        while (primes < 2 || comps < 2) && k < 20_000 {
            let n = roof(m, k);
            k += 2;
            let Some(a) = jacobi_base(&n) else { continue };
            let prime = n.is_probably_prime(25) != rug::integer::IsPrime::No;
            if prime && primes < 2 {
                primes += 1;
                jobs.push((n, a, Some(true)));
            } else if !prime && comps < 2 {
                comps += 1;
                jobs.push((n, a, Some(false)));
            }
        }
        assert_eq!((primes, comps), (2, 2), "m = {m}: roof primes found");
    }
    for p in [1367u32, 3041, 10141, 27529] {
        let n = gm_norm(p);
        let a = jacobi_base(&n).unwrap();
        jobs.push((n, a, Some(true)));
    }
    for p in [1361u32, 3037, 10139] {
        let n = gm_norm(p);
        if let Some(a) = jacobi_base(&n) {
            let prime = n.is_probably_prime(25) != rug::integer::IsPrime::No;
            jobs.push((n, a, Some(prime)));
        }
    }
    for k in [15u64, 33, 999] {
        let n = roof(16_610, k);
        if let Some(a) = jacobi_base(&n) {
            jobs.push((n, a, None));
        }
    }
    let input: Vec<(Integer, u64)> = jobs.iter().map(|(n, a, _)| (n.clone(), *a)).collect();
    let got = half_power_batch(&card, &input).unwrap();
    for ((n, a, prime), o) in jobs.iter().zip(&got) {
        let want = gmp_power(n, *a, &(Integer::from(n - 1u32) >> 1u32));
        assert_eq!(o.residue, want, "{} bits, a = {a}", n.significant_bits());
        assert_eq!(o.result, want == Integer::from(n - 1u32));
        if let Some(p) = prime {
            assert_eq!(o.result, *p, "{} bits, a = {a}: the verdict", n.significant_bits());
        }
        assert_counts(n, *a, &o.stats, "half power");
    }
    println!("{} roof and gm-norm numbers: {:?}", jobs.len(), got.iter().map(|o| o.result).collect::<Vec<_>>());
}

/// em-norm: N = 3^p ± 3^((p+1)/2) + 1.
fn em_norm(p: u32, plus: bool) -> Integer {
    let a = Integer::from(Integer::u_pow_u(3, p));
    let b = Integer::from(Integer::u_pow_u(3, p.div_ceil(2)));
    if plus {
        a + b + 1u32
    } else {
        a - b + 1u32
    }
}

fn is_small_prime(a: u64) -> bool {
    a >= 2 && (2..a).take_while(|d| d * d <= a).all(|d| !a.is_multiple_of(d))
}

/// em-norm's test, c = a^((N−1)/3) mod N: em-norm primes found by GMP (p from 41, above the floor, to 1500)
/// with base 2 or the first prime base whose c is not 1 give c² + c + 1 ≡ 0; a prime with a cubic-residue base
/// gives c = 1 (next base);
/// composites with base 2 are composite (or c = 1); every residue equals GMP's.
#[test]
fn third_powers_of_em_norm() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut primes = Vec::new();
    let mut comps = Vec::new();
    for p in (41u32..1500).step_by(2) {
        for plus in [false, true] {
            let n = em_norm(p, plus);
            if n.is_probably_prime(25) != rug::integer::IsPrime::No {
                primes.push(n);
            } else if comps.len() < 6 && p > 300 && !n.is_divisible_u(2) {
                comps.push(n);
            }
        }
    }
    assert!(primes.len() >= 4, "em-norm primes found: {}", primes.len());
    let bases: Vec<u64> = (2u64..200).filter(|&a| a != 3 && is_small_prime(a)).collect();
    let c_of = |n: &Integer, a: u64| gmp_power(n, a, &(Integer::from(n - 1u32) / 3u32));
    let mut jobs: Vec<(Integer, u64, Cubic)> = Vec::new();
    let mut residue_case = false;
    for n in &primes {
        let good = *bases.iter().find(|&&a| c_of(n, a) != 1u32).unwrap();
        jobs.push((n.clone(), good, Cubic::Prime));
        if !residue_case {
            if let Some(&a) = bases.iter().find(|&&a| c_of(n, a) == 1u32) {
                jobs.push((n.clone(), a, Cubic::NextBase));
                residue_case = true;
            }
        }
    }
    assert!(residue_case, "a cubic-residue base was found");
    for n in &comps {
        let want = if c_of(n, 2) == 1u32 { Cubic::NextBase } else { Cubic::Composite };
        jobs.push((n.clone(), 2, want));
    }
    let input: Vec<(Integer, u64)> = jobs.iter().map(|(n, a, _)| (n.clone(), *a)).collect();
    let got = third_power_batch(&card, &input).unwrap();
    for ((n, a, want), o) in jobs.iter().zip(&got) {
        assert_eq!(o.residue, c_of(n, *a), "{} bits, a = {a}", n.significant_bits());
        assert_eq!(o.result, *want, "{} bits, a = {a}", n.significant_bits());
        assert_counts(n, *a, &o.stats, "third power");
    }
    assert!(third_power_batch(&card, &[(Integer::from(101u32), 2)]).is_err(), "3 does not divide 100");
    println!("{} em-norm jobs ({} primes): equal to GMP", jobs.len(), primes.len());
}

/// x + y·ω times u + v·ω (ω² = −1 − ω).
fn e_mul(x: &(Integer, Integer), y: &(Integer, Integer)) -> (Integer, Integer) {
    let re = Integer::from(&x.0 * &y.0) - Integer::from(&x.1 * &y.1);
    let im = Integer::from(&x.0 * &y.1) + Integer::from(&x.1 * &y.0) - Integer::from(&x.1 * &y.1);
    (re, im)
}

fn e_pow(z: (Integer, Integer), mut e: u32) -> (Integer, Integer) {
    let (mut acc, mut base) = ((Integer::from(1), Integer::new()), z);
    while e > 0 {
        if e & 1 == 1 {
            acc = e_mul(&acc, &base);
        }
        base = e_mul(&base, &base);
        e >>= 1;
    }
    acc
}

/// `gspiral` (mirror: +i): N = |z^L ∓ i|² with z = a + b·i.
fn gspiral(a: i64, b: i64, l: u32, mirror: bool) -> Integer {
    let (x, y) = g_pow((Integer::from(a), Integer::from(b)), l);
    let y = if mirror { y + 1u32 } else { y - 1u32 };
    x.square() + y.square()
}

/// `espiral`: N = Norm(z^L + ω) with z = a + b·ω.
fn espiral(a: i64, b: i64, l: u32) -> Integer {
    let (x, y) = e_pow((Integer::from(a), Integer::from(b)), l);
    let y1 = y + 1u32;
    Integer::from(x.square_ref()) - Integer::from(&x * &y1) + y1.square()
}

/// The spiral kinds' Fermat test to base 3 (the verdict of `prp_checked`): gspiral, gspiral-mirror, gmult and
/// espiral numbers of a few hundred to about 10,000 digits, primes found by GMP among them and composites, against
/// GMP's 3^(N−1); and the small N the processor decides (2 and 3 probable primes, 1 and 4 not).
#[test]
fn fermat_of_spiral_kinds() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut ns: Vec<Integer> = Vec::new();
    let mut found = 0;
    'search: for a in 1i64..60 {
        for b in [a + 2, a + 4, a + 6] {
            for l in [16u32, 64] {
                for n in [gspiral(a, b, l, false), gspiral(a, b, l, true), gmult(3, a, b, l), espiral(a, b, l)] {
                    if n.is_probably_prime(25) != rug::integer::IsPrime::No {
                        ns.push(n);
                        found += 1;
                        if found >= 6 {
                            break 'search;
                        }
                    } else if ns.len() < 12 {
                        ns.push(n);
                    }
                }
            }
        }
    }
    assert!(found >= 4, "spiral primes found: {found}");
    ns.push(gspiral(3, 5, 1 << 11, false));
    ns.push(espiral(2, 5, 3 << 9));
    ns.push(gmult(5, 4, 7, 1 << 11));
    for small in [1u32, 2, 3, 4] {
        ns.push(Integer::from(small));
    }
    let got = fermat_batch(&card, &ns).unwrap();
    for (n, o) in ns.iter().zip(&got) {
        if *n < 5 {
            assert_eq!(o.result, *n == 2 || *n == 3, "N = {n}");
            continue;
        }
        let want = gmp_residue(n, 3);
        assert_eq!(o.residue, want, "{} bits", n.significant_bits());
        assert_eq!(o.result, want == 1u32);
        assert_counts(n, 3, &o.stats, "fermat");
    }
    println!(
        "{} spiral numbers up to {} bits: {} probable primes",
        ns.len(),
        ns.iter().map(|n| n.significant_bits()).max().unwrap(),
        got.iter().filter(|o| o.result).count()
    );
}

/// Faults in the new power (mixed bases, exponents not of the form N − 1): a digit changed in the blocks and one in
/// the check's own steps are caught by the check, the top digit raised is flagged; each time that job is GMP's and
/// the others are untouched.
#[test]
fn power_faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(109);
    let jobs: Vec<PowerJob> = [(2u64, 2200u32), ((1 << 31) - 1, 2100), (65_537, 2150)]
        .iter()
        .map(|&(a, bits)| {
            let mut n = rng.odd(bits);
            while !Integer::from(n.gcd_ref(&Integer::from(a))).eq(&1u32) {
                n += 2u32;
            }
            let e = rng.below(&(Integer::from(1) << 3000u32)) + 1u32;
            PowerJob { n, a, e }
        })
        .collect();
    let bits = jobs.iter().map(|j| u64::from(j.e.significant_bits())).max().unwrap();
    let (_, l) = blocks(bits);
    let d = choose(&jobs[0].n, (1 << 31) - 1, W_MAX).unwrap().d;
    let cases = [
        (DigitFault { lane: 0, step: bits / 2, digit: 3, delta: 1 }, "check"),
        (DigitFault { lane: 1, step: bits + l / 2, digit: 7, delta: -3 }, "check"),
        (DigitFault { lane: 2, step: 200, digit: d - 1, delta: 1 << 30 }, "flag"),
    ];
    for (f, how) in cases {
        let got = power_checked_general_with(&card, &jobs, 3, Some(f)).unwrap();
        for (lane, (j, p)) in jobs.iter().zip(&got).enumerate() {
            assert_eq!(p.residue, gmp_power(&j.n, j.a, &j.e), "{f:?}, lane {lane}");
            let st = (p.stats.gerbicz_checks, p.stats.gerbicz_failures, p.stats.fft_fallbacks);
            let want = if lane != f.lane { (1, 0, 0) } else if how == "check" { (1, 1, 0) } else { (0, 0, 1) };
            assert_eq!(st, want, "{f:?}, lane {lane}: {:?}", p.stats);
        }
        println!("{f:?}: caught by the {how}");
    }
}

/// The first 300 steps of powers with different bases at about 100,000 digits (D = 2^14), against GMP.
#[test]
fn power_first_steps_at_100k_digits() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(113);
    let ns = vec![rng.odd(332_193), rng.odd(330_000), roof(166_096, 3 * 41)];
    let bases = [3u64, (1 << 31) - 1, 7];
    let exps: Vec<Integer> = ns.iter().map(|n| rng.below(n) | Integer::from(1) << (n.significant_bits() - 1)).collect();
    let steps = 300u64;
    let mut ch = GeneralChain::new_bases(&card, &ns, &bases, ns.len(), steps).unwrap();
    let top: Vec<u32> = exps.iter().map(|e| e.significant_bits()).collect();
    let bit = |lane: usize, i: u64| exps[lane].get_bit(top[lane] - 1 - i as u32);
    ch.steps(0..steps, &bit).unwrap();
    for (l, n) in ns.iter().enumerate() {
        let want = gmp_power(n, bases[l], &(Integer::from(&exps[l] >> (top[l] - steps as u32))));
        assert!(!ch.failed(l).unwrap());
        assert_eq!(ch.get(l).unwrap(), want, "{} bits, base {}", n.significant_bits(), bases[l]);
    }
    println!("{steps} steps at up to 332,193 bits (D = {}), bases {bases:?}: equal to GMP", ch.bound().d);
}
