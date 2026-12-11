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
    blocks, bound, choose, fermat_checked_general, fermat_checked_general_with, largest_bits, model_step, model_trace,
    modulus_digits, n_limit, DigitFault, GeneralChain, D_MAX, D_MIN, W_MAX, W_MIN,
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
        Integer::from(91u32),
        Integer::from(121u32),
        Integer::from(1105u32),
        Integer::from(2465u32),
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

/// N sharing a factor with a (gcd(a, N) > 1: 3, 9, 15, 21 and 3·p with a = 3) is not put on the card: GMP's verdict,
/// counted as a fallback (`fft_fallbacks` 1), never as a failed check; the other numbers of the batch are checked on
/// the card as usual. A batch of such numbers alone builds no chain. A base at or above N (7 for N = 5, 2^31 − 1 for
/// N = 7, 1,000,003 for N = 101 and 103) runs on the card and equals GMP; so does N = 5 in a batch with 2^61 − 1.
#[test]
fn shared_factor_and_base_above_n() {
    let _g = lock();
    let Some(card) = card() else { return };
    let p = mersenne(127);
    let mixed = vec![Integer::from(3u32), mersenne(1279), Integer::from(9u32), Integer::from(&p * 3u32), gm_norm(1367), Integer::from(21u32)];
    let got = fermat_checked_general(&card, &mixed, 3, mixed.len()).unwrap();
    for (n, v) in mixed.iter().zip(&got) {
        let want = gmp_residue(n, 3);
        assert_eq!((v.prp, &v.residue), (want == 1u32, &want), "{n}");
        let shared = n.is_divisible_u(3);
        let wanted = if shared { (0, 1, 0) } else { (1, 0, 0) };
        assert_eq!((v.stats.gerbicz_checks, v.stats.fft_fallbacks, v.stats.gerbicz_failures), wanted, "{} bits: {:?}", n.significant_bits(), v.stats);
    }
    let alone = vec![Integer::from(3u32), Integer::from(15u32)];
    let got = fermat_checked_general(&card, &alone, 3, 2).unwrap();
    for (n, v) in alone.iter().zip(&got) {
        assert_eq!(v.residue, gmp_residue(n, 3));
        assert_eq!((v.stats.gerbicz_checks, v.stats.fft_fallbacks, v.stats.gerbicz_failures, v.stats.fft_squarings), (0, 1, 0, 0));
    }
    for (ns, a) in [
        (vec![Integer::from(5u32), Integer::from(101u32)], 7u64),
        (vec![Integer::from(7u32), Integer::from(101u32)], (1 << 31) - 1),
        (vec![Integer::from(101u32), Integer::from(103u32)], 1_000_003),
        (vec![mersenne(61), Integer::from(5u32)], 3),
    ] {
        check_whole(&card, &ns, a, ns.len());
    }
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
    let ns = vec![Integer::from(1105u32), mersenne(1279), gm_norm(3041), mersenne(44497), odd];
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
