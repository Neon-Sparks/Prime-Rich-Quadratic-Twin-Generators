//! The three-term path on the card (`kt_gpu::sparse`): roof, gm-norm and em-norm modulo a multiple
//! B^D − t·B^Q + u of N, one transform squaring per step. The card's kernels against the plain model word for word
//! (random digits and the bound's worst cases, every kind, short and long transforms); steps against GMP at about
//! 100,000 digits; whole checked tests against GMP's verdicts on primes and composites of each kind; mixed sizes in
//! one batch; injected faults; refusals. Tests that need a card skip themselves when none is found; they run one at
//! a time.

use kt_core::kind::sparse::{em_sign, gm_sign};
use kt_gpu::card::{devices, Card};
use kt_gpu::general::{Cubic, DigitFault, PowerJob, Systematic};
use kt_gpu::sparse::{
    half_power_batch, lane, model_step, plan, plan_batch, power_checked_sparse, power_checked_sparse_systematic, power_checked_sparse_with, takes,
    third_power_batch, worst_input, Lane, Shape, SparseChain,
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
}

fn gm(p: u64) -> Shape {
    Shape::GmNorm { p, s: gm_sign(p) }
}
fn em(p: u64) -> Shape {
    Shape::EmNorm { p, s: em_sign(p) }
}

/// The card's step against the model, word for word, for each lane alone at its own plan's w and length: from
/// every digit hd, from alternating ±hd and from random digits, steps with the bit 0 and 1.
fn word_for_word(card: &Card, ln: &Lane, rng: &mut Rng) {
    let len = ln.transform_len();
    let mut ch = SparseChain::with_lanes(card, vec![ln.clone(), ln.clone()], len, 2, 64).unwrap();
    let hd = ln.hd as i64;
    let starts: Vec<Vec<i64>> = vec![
        vec![hd; ln.l],
        (0..ln.l).map(|i| if i % 2 == 0 { hd } else { -hd }).collect(),
        (0..ln.l).map(|_| (rng.next() % (2 * ln.hd + 1)) as i64 - hd).collect(),
    ];
    for x in &starts {
        ch.set_digits(0, x).unwrap();
        ch.set_digits(1, x).unwrap();
        let mut want = (x.clone(), x.clone());
        for step in 0..3u64 {
            ch.run(step..step + 1, &|lane, _| lane == 1 || step == 1).unwrap();
            let (a, fa) = model_step(ln, &want.0, if step == 1 { ln.g } else { 1 });
            let (b, fb) = model_step(ln, &want.1, ln.g);
            assert!(!fa && !fb, "{:?}: the model flags inside the bound", ln.shape);
            assert_eq!(ch.digits(0).unwrap(), a, "{:?} w = {} len {len} step {step} lane 0", ln.shape, ln.w);
            assert_eq!(ch.digits(1).unwrap(), b, "{:?} w = {} len {len} step {step} lane 1", ln.shape, ln.w);
            assert!(!ch.flagged(0) && !ch.flagged(1));
            want = (a, b);
        }
    }
}

#[test]
fn card_matches_model_word_for_word() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(1);
    // Short transforms (wholly local), 2^13 (one outer pass) and 2^15, 2^17 (outer passes); every kind; the largest
    // and smallest w; a roof with a k of several digits.
    let mut lanes: Vec<Lane> = Vec::new();
    for s in [gm(1367), em(1033), Shape::Roof { m: 300, k: 51 }, Shape::Roof { m: 777, k: (1 << 61) + 3 }, gm(40_009), em(30_011), Shape::Roof { m: 100_000, k: 3 * 77_777 }, gm(2_000_003)] {
        lanes.push(plan(s, 7).unwrap());
        let (w0, _) = kt_gpu::sparse::w_range(s.form().beta);
        if let Some(x) = lane(s, w0, 1000) {
            lanes.push(x);
        }
    }
    for ln in &lanes {
        word_for_word(&card, ln, &mut rng);
    }
    let lens: Vec<usize> = lanes.iter().map(|x| x.transform_len()).collect();
    println!("lengths checked: {lens:?}");
    assert!(lens.iter().any(|&l| l >= 1 << 17) && lens.iter().any(|&l| l <= 1 << 12) && lens.iter().any(|&l| l == 1 << 13 || l == 1 << 14));
}

/// Steps x ← x²·g^bit on the card against GMP, for a batch of numbers of different sizes (one length).
fn steps_against_gmp(card: &Card, shapes: &[Shape], bases: &[u64], steps: u64, seed: u64) {
    let (lanes, len) = plan_batch(shapes, bases).unwrap();
    let ns: Vec<Integer> = shapes.iter().map(|s| s.value()).collect();
    let mut ch = SparseChain::with_lanes(card, lanes, len, shapes.len(), 256).unwrap();
    let mut rng = Rng(seed);
    let xs: Vec<Integer> = ns.iter().map(|n| rng.below(n)).collect();
    for (l, x) in xs.iter().enumerate() {
        ch.put(l, x).unwrap();
    }
    let pat: Vec<u64> = (0..ns.len()).map(|_| rng.next()).collect();
    let bit = |lane: usize, i: u64| (pat[lane] >> (i % 61)) & 1 == 1;
    ch.run(0..steps, &bit).unwrap();
    for (l, n) in ns.iter().enumerate() {
        let mut want = xs[l].clone();
        for i in 0..steps {
            want.square_mut();
            if bit(l, i) {
                want *= bases[l];
            }
            want %= n;
        }
        assert!(!ch.flagged(l));
        assert_eq!(ch.value(l).unwrap(), want, "{:?}", shapes[l]);
    }
}

#[test]
fn steps_against_gmp_mixed_sizes() {
    let _g = lock();
    let Some(card) = card() else { return };
    steps_against_gmp(&card, &[gm(9_689), gm(10_141), gm(11_213), Shape::Roof { m: 5_000, k: 3 * 1001 }], &[3, 5, 7, 3], 300, 2);
    steps_against_gmp(&card, &[em(6_007), em(6_421), em(5_501)], &[2, 5, 1000], 300, 3);
}

#[test]
fn steps_at_100k_digits() {
    let _g = lock();
    let Some(card) = card() else { return };
    // About 100,000 decimal digits: gm-norm p = 332,201, em-norm p = 209,597, a roof m = 166,111.
    let t = Instant::now();
    steps_against_gmp(&card, &[gm(332_201), Shape::Roof { m: 166_111, k: 3 * 4567 }], &[3, 3], 2000, 4);
    steps_against_gmp(&card, &[em(209_597)], &[2], 2000, 5);
    println!("2000 steps at about 100,000 digits: {:.1} s with GMP", t.elapsed().as_secs_f64());
}

fn is_prime(n: &Integer) -> bool {
    n.is_probably_prime(25) != rug::integer::IsPrime::No
}

#[test]
fn verdicts_of_the_three_kinds() {
    let _g = lock();
    let Some(card) = card() else { return };
    // gm-norm: primes at p = 1367, 3041, 10141 (3,053 digits) and composites at other primes p.
    let gm_ps = [1367u64, 3041, 10141, 1361, 3037, 10139];
    let jobs: Vec<(Integer, u64)> = gm_ps
        .iter()
        .map(|&p| {
            let n = gm(p).value();
            let a = (3u64..).find(|&a| Integer::from(a).jacobi(&n) == -1).unwrap();
            (n, a)
        })
        .collect();
    let got = half_power_batch(&card, &jobs).unwrap();
    for ((n, _), o) in jobs.iter().zip(&got) {
        assert_eq!(o.result, is_prime(n), "gm-norm of {} bits", n.significant_bits());
        assert_eq!(o.stats.gerbicz_checks, 1);
    }
    assert!(got[..3].iter().all(|o| o.result));
    // roof: primes and composites found with GMP at m = 300, 1000 and 5000 (base 3).
    let mut jobs = Vec::new();
    for m in [300u64, 1000, 5000] {
        let (mut primes, mut comps) = (0, 0);
        let mut k = 3u64;
        while primes < 2 || comps < 2 {
            let n = Shape::Roof { m, k }.value();
            let p = is_prime(&n);
            if (p && primes < 2) || (!p && comps < 2 && !n.is_divisible_u(5)) {
                if p {
                    primes += 1
                } else {
                    comps += 1
                }
                jobs.push((n, 3u64));
            }
            k += 3;
        }
    }
    let got = half_power_batch(&card, &jobs).unwrap();
    for ((n, _), o) in jobs.iter().zip(&got) {
        assert_eq!(o.result, is_prime(n), "roof of {} bits", n.significant_bits());
    }
    // em-norm: every prime p from 41 to 1500 (smaller numbers are below the card's floor of 64 bits and refused) whose
    // number GMP calls prime, with bases 2 and 5 (a cubic residue gives NextBase), and composites.
    let mut jobs = Vec::new();
    let mut want = Vec::new();
    for p in (41u64..1500).step_by(2).filter(|&p| Integer::from(p).is_probably_prime(20) != rug::integer::IsPrime::No) {
        let n = em(p).value();
        let prime = is_prime(&n);
        if !prime && p % 7 != 0 && jobs.len() > 30 {
            continue;
        }
        for a in [2u64, 5] {
            let c = Integer::from(a).pow_mod(&(Integer::from(&n - 1u32) / 3u32), &n).unwrap();
            let w = if c == 1 {
                Cubic::NextBase
            } else if (Integer::from(c.square_ref()) + &c + 1u32).is_divisible(&n) {
                Cubic::Prime
            } else {
                Cubic::Composite
            };
            jobs.push((n.clone(), a));
            want.push(w);
        }
    }
    let got = third_power_batch(&card, &jobs).unwrap();
    for (i, o) in got.iter().enumerate() {
        assert_eq!(o.result, want[i], "em-norm of {} bits, base {}", jobs[i].0.significant_bits(), jobs[i].1);
    }
    assert!(want.contains(&Cubic::NextBase) && want.contains(&Cubic::Prime) && want.contains(&Cubic::Composite));
    let primes = want.iter().filter(|&&w| w == Cubic::Prime).count();
    println!("em-norm: {} jobs, {primes} prime verdicts", jobs.len());
}

#[test]
fn verdicts_at_some_thousands_of_digits() {
    let _g = lock();
    let Some(card) = card() else { return };
    // gm-norm p = 27529 (8,288 digits) is prime; em-norm p = 6007 is checked with GMP; a roof of 10,000 digits.
    let n = gm(27529).value();
    let a = (3u64..).find(|&a| Integer::from(a).jacobi(&n) == -1).unwrap();
    let mut jobs = vec![(n, a)];
    let n = Shape::Roof { m: 16_610, k: 3 * 7 }.value();
    jobs.push((n, 3));
    let got = half_power_batch(&card, &jobs).unwrap();
    assert!(got[0].result, "gm-norm p = 27529 is prime");
    for ((n, a), o) in jobs.iter().zip(&got) {
        let r = Integer::from(*a).pow_mod(&(Integer::from(n - 1u32) >> 1u32), n).unwrap();
        assert_eq!(o.residue, r);
        assert_eq!(o.stats.gerbicz_checks, 1);
    }
    let n = em(6007).value();
    let got = third_power_batch(&card, &[(n.clone(), 2)]).unwrap();
    assert_eq!(got[0].residue, Integer::from(2).pow_mod(&(Integer::from(&n - 1u32) / 3u32), &n).unwrap());
}

#[test]
fn faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let shapes = [gm(10_141), gm(9_689), Shape::Roof { m: 5_000, k: 21 }];
    let jobs: Vec<PowerJob> = shapes
        .iter()
        .map(|s| {
            let n = s.value();
            PowerJob { e: Integer::from(&n - 1u32) >> 1u32, n, a: 3 }
        })
        .collect();
    let want: Vec<Integer> = jobs.iter().map(|j| Integer::from(j.a).pow_mod(&j.e, &j.n).unwrap()).collect();
    // A digit changed by 1 in the middle: the check fails, GMP answers.
    for (fault, failures, fallbacks) in [
        (DigitFault { lane: 1, step: 3000, digit: 17, delta: 1 }, 1, 0),
        (DigitFault { lane: 0, step: 9900, digit: 2, delta: -5 }, 1, 0),
        // Raised by 2^30 (twice hd): still inside the 128-bit headroom, so not flagged; the check catches it.
        (DigitFault { lane: 2, step: 1000, digit: 5, delta: 1 << 30 }, 1, 0),
    ] {
        let got = power_checked_sparse_with(&card, &jobs, 3, Some(fault)).unwrap();
        for (i, p) in got.iter().enumerate() {
            assert_eq!(p.residue, want[i], "lane {i} after {fault:?}");
            if i == fault.lane {
                assert_eq!((p.stats.gerbicz_failures, p.stats.fft_fallbacks), (failures, fallbacks), "{fault:?}");
            } else {
                assert_eq!((p.stats.gerbicz_failures, p.stats.fft_fallbacks, p.stats.gerbicz_checks), (0, 0, 1));
            }
        }
    }
    // Without a fault every lane is checked on the card.
    let got = power_checked_sparse(&card, &jobs, 3).unwrap();
    assert!(got.iter().zip(&want).all(|(p, w)| p.residue == *w && p.stats.gerbicz_checks == 1 && p.stats.gerbicz_failures == 0));
}

/// A systematic fault, the same at every step of one lane, the check's steps included (a wrong program or a broken
/// card would repeat itself): a digit negated before every step (inside the bound, so no flag) and a wrong factor
/// (base 4 where another is due). At the smallest size the path takes and at a larger one, for each kind, the check
/// fails, GMP answers and the result is GMP's; the clean lane beside it (the same N, another base) is checked on the
/// card.
#[test]
fn systematic_faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let small = [gm(67), em(41), Shape::Roof { m: 33, k: 5 }];
    let large = [gm(1_367), em(1_033), Shape::Roof { m: 1_000, k: 21 }];
    for s in small.iter().chain(&large) {
        let n = s.value();
        let e = if matches!(s, Shape::EmNorm { .. }) { Integer::from(&n - 1u32) / 3u32 } else { Integer::from(&n - 1u32) >> 1u32 };
        // Two bases prime to N (a base sharing a factor goes to GMP before the chain), neither 4.
        let bases: Vec<u64> = [5u64, 7, 11, 13, 17, 19].into_iter().filter(|&a| Integer::from(n.gcd_ref(&Integer::from(a))) == 1u32).take(2).collect();
        let jobs: Vec<PowerJob> = bases.iter().map(|&a| PowerJob { n: n.clone(), a, e: e.clone() }).collect();
        let want: Vec<Integer> = jobs.iter().map(|j| Integer::from(j.a).pow_mod(&j.e, &j.n).unwrap()).collect();
        for fault in [Systematic::Digit { lane: 0, digit: 1 }, Systematic::Base { lane: 0, base: 4 }] {
            let got = power_checked_sparse_systematic(&card, &jobs, 2, fault).unwrap();
            let what = format!("{s:?} ({} bits), {fault:?}", n.significant_bits());
            assert_eq!(got[0].residue, want[0], "{what}");
            assert_eq!((got[0].stats.gerbicz_checks, got[0].stats.gerbicz_failures, got[0].stats.fft_fallbacks), (1, 1, 0), "{what}: caught by the check");
            assert_eq!(got[1].residue, want[1], "{what}");
            assert_eq!((got[1].stats.gerbicz_checks, got[1].stats.gerbicz_failures, got[1].stats.fft_fallbacks), (1, 0, 0), "{what}: the clean lane");
        }
    }
}

/// Digits far outside the bound (every digit near ±2^31, four times hd) in a lane whose K pieces hold little more
/// than its bound (roof m = 300 at w = 30: K = 3 pieces hold about 2^89, E is about 2^87): the reduced values need a
/// fourth piece and the kernels flag the lane, as the model does; a lane inside the bound beside it is not flagged
/// and equals the model.
#[test]
fn kernels_flag_digits_outside_the_bound() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ln = plan(Shape::Roof { m: 300, k: 51 }, 1000).unwrap();
    assert_eq!((ln.w, ln.k), (30, 3));
    let mut ch = SparseChain::with_lanes(&card, vec![ln.clone(), ln.clone()], ln.transform_len(), 2, 64).unwrap();
    let wild: Vec<i32> = (0..ln.l).map(|i| if i % 3 == 0 { i32::MAX } else { i32::MIN + 1 }).collect();
    ch.set_digits_unchecked(0, &wild).unwrap();
    let good: Vec<i64> = vec![ln.hd as i64; ln.l];
    ch.set_digits(1, &good).unwrap();
    ch.run(0..1, &|_, _| true).unwrap();
    let wild64: Vec<i64> = wild.iter().map(|&v| i64::from(v)).collect();
    assert!(model_step(&ln, &wild64, ln.g).1, "the model flags it");
    assert!(ch.flagged(0), "the card flags it");
    assert!(!ch.flagged(1));
    assert_eq!(ch.digits(1).unwrap(), model_step(&ln, &good, ln.g).0);
}

#[test]
fn refusals() {
    let _g = lock();
    // Not a sparse shape; above the longest transform; a base of 2^32; 2 and 3 in one batch.
    let odd = Integer::from(1_000_003);
    assert!(!takes(&odd, 3));
    assert!(plan(gm(600_000_001), 3).is_err());
    assert!(plan(gm(1367), 1 << 32).is_err());
    assert!(plan_batch(&[gm(1367), em(1033)], &[3, 2]).is_err());
    let Some(card) = card() else { return };
    let r = power_checked_sparse(&card, &[PowerJob { n: odd.clone(), a: 3, e: Integer::from(10) }], 1);
    assert!(r.is_err());
    assert!(half_power_batch(&card, &[(odd, 3)]).is_err());
}

/// The edges of a call: an empty call gives an empty result (as the general engine's); a base sharing a factor
/// with N goes to GMP (a fallback) and its neighbour is checked on the card; an exponent shorter than 16 bits goes
/// to GMP; a base at or above N cannot reach the path (N is at least 2^63, the base below 2^32) and such a call is
/// refused; N below the floor is refused by every entry point, and one refused number refuses the whole call; a
/// lane changed by hand is refused by the chain.
#[test]
fn edges_of_a_call() {
    let _g = lock();
    let Some(card) = card() else { return };
    assert!(power_checked_sparse(&card, &[], 4).unwrap().is_empty());
    assert!(half_power_batch(&card, &[]).unwrap().is_empty());
    assert!(third_power_batch(&card, &[]).unwrap().is_empty());
    // 5 divides roof m = 33, k = 5.
    let n = Shape::Roof { m: 33, k: 5 }.value();
    assert!(n.is_divisible_u(5));
    let e = Integer::from(&n - 1u32) >> 1u32;
    let jobs = [
        PowerJob { n: n.clone(), a: 5, e: e.clone() },
        PowerJob { n: n.clone(), a: 7, e: e.clone() },
        PowerJob { n: n.clone(), a: 7, e: Integer::from(30_000) },
    ];
    let got = power_checked_sparse(&card, &jobs, 2).unwrap();
    for (j, p) in jobs.iter().zip(&got) {
        assert_eq!(p.residue, Integer::from(j.a).pow_mod(&j.e, &j.n).unwrap());
    }
    let counts: Vec<(u64, u64)> = got.iter().map(|p| (p.stats.gerbicz_checks, p.stats.fft_fallbacks)).collect();
    assert_eq!(counts, vec![(0, 1), (1, 0), (0, 1)]);
    // Below the floor (and so with a base at or above N): refused alone and in company.
    let tiny = gm(29).value();
    assert!(tiny < (1u64 << 32));
    assert!(!takes(&tiny, 3));
    assert!(power_checked_sparse(&card, &[PowerJob { n: tiny.clone(), a: (1 << 32) - 5, e: Integer::from(&tiny - 1u32) }], 1).is_err());
    assert!(half_power_batch(&card, &[(gm(1367).value(), 3), (gm(61).value(), 3)]).is_err());
    assert!(third_power_batch(&card, &[(em(37).value(), 2)]).is_err());
    // A lane changed by hand.
    let mut ln = plan(gm(1367), 3).unwrap();
    assert!(SparseChain::with_lanes(&card, vec![ln.clone()], ln.transform_len(), 1, 64).is_ok());
    ln.hd += 1;
    assert!(SparseChain::with_lanes(&card, vec![ln.clone()], ln.transform_len(), 1, 64).is_err());
    let mut ln = plan(gm(1367), 3).unwrap();
    ln.taps[1].mult += 1;
    assert!(SparseChain::with_lanes(&card, vec![ln.clone()], ln.transform_len(), 1, 64).is_err());
}

/// Bases near 2^32 on the card: word for word against the model at each kind's plan for base 2^32 − 5, and the
/// half and third powers against GMP with that base.
#[test]
fn bases_near_2_32() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(31);
    let big = 4_294_967_291u64;
    for s in [gm(1367), em(1033), Shape::Roof { m: 777, k: (1 << 61) + 3 }, gm(40_009)] {
        word_for_word(&card, &plan(s, big).unwrap(), &mut rng);
    }
    for s in [gm(3041), Shape::Roof { m: 1000, k: 21 }] {
        let n = s.value();
        let got = half_power_batch(&card, &[(n.clone(), big), (n.clone(), (1 << 32) - 1)]).unwrap();
        for (o, a) in got.iter().zip([big, (1 << 32) - 1]) {
            assert_eq!(o.residue, Integer::from(a).pow_mod(&(Integer::from(&n - 1u32) >> 1u32), &n).unwrap(), "{s:?} base {a}");
        }
    }
    let n = em(1033).value();
    let got = third_power_batch(&card, &[(n.clone(), big)]).unwrap();
    assert_eq!(got[0].residue, Integer::from(big).pow_mod(&(Integer::from(&n - 1u32) / 3u32), &n).unwrap());
}

/// The fold driven toward its bound with taps of both signs: the search's worst input (`sparse::worst_input`) on
/// the card, word for word against the model, with the factor and without, for each kind and the roof with k
/// near 2^62.
#[test]
fn worst_inputs_on_the_card() {
    let _g = lock();
    let Some(card) = card() else { return };
    for (s, g) in [(gm(1367), 3u64), (em(1033), 4_294_967_291), (Shape::Roof { m: 300, k: 51 }, 1000), (Shape::Roof { m: 100, k: (1 << 62) - 57 }, 3)] {
        let ln = plan(s, g).unwrap();
        let x = worst_input(&ln, 3);
        let mut ch = SparseChain::with_lanes(&card, vec![ln.clone(), ln.clone()], ln.transform_len(), 2, 64).unwrap();
        ch.set_digits(0, &x).unwrap();
        ch.set_digits(1, &x).unwrap();
        ch.run(0..1, &|lane, _| lane == 1).unwrap();
        assert_eq!(ch.digits(0).unwrap(), model_step(&ln, &x, 1).0, "{s:?}");
        assert_eq!(ch.digits(1).unwrap(), model_step(&ln, &x, ln.g).0, "{s:?}");
        assert!(!ch.flagged(0) && !ch.flagged(1));
    }
}

/// Roof with k near 2^62 at several m on the card: word for word against the model, and the half power against
/// GMP. Roof with k near 2^m at a small m is refused by the plan (it goes to the general engine).
#[test]
fn roof_k_near_the_edges_on_the_card() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(37);
    for m in [50u64, 61, 62] {
        let s = Shape::Roof { m, k: (1 << m) - (1 << (m - 20)) - 1 };
        assert!(plan(s, 3).is_err(), "{s:?} goes to the general engine");
    }
    let shapes: Vec<Shape> = [100u64, 1_000, 10_000].iter().map(|&m| Shape::Roof { m, k: (1 << 62) - 57 }).collect();
    let mut jobs = Vec::new();
    for s in shapes {
        let ln = plan(s, 3).unwrap();
        word_for_word(&card, &ln, &mut rng);
        jobs.push((s.value(), 3u64));
    }
    let got = half_power_batch(&card, &jobs).unwrap();
    for ((n, a), o) in jobs.iter().zip(&got) {
        assert_eq!(o.residue, Integer::from(*a).pow_mod(&(Integer::from(n - 1u32) >> 1u32), n).unwrap(), "{} bits", n.significant_bits());
        assert_eq!(o.stats.gerbicz_checks, 1);
    }
}

/// One long transform: card against model word for word at length 2^21 (gm-norm of about 8.7 million digits).
#[test]
fn card_matches_model_at_length_2_21() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ln = plan(gm(28_999_999), 3).unwrap();
    assert_eq!(ln.transform_len(), 1 << 21, "w = {}, L = {}", ln.w, ln.l);
    let t = Instant::now();
    word_for_word(&card, &ln, &mut Rng(41));
    println!("length 2^21 (L = {}): equal to the model in {:.0} s", ln.l, t.elapsed().as_secs_f64());
}

/// Rough timings (unregistered): ms per step per number on the card (best batch) against the general engine and
/// one GMP thread, gm-norm at about 10,000, 100,000 and 1,000,000 digits. Run by hand.
#[test]
#[ignore]
fn timing_probe() {
    let _g = lock();
    let Some(card) = card() else { return };
    for p in [33_223u64, 332_201, 3_321_937] {
        let s = gm(p);
        let n = s.value();
        let mut rng = Rng(9);
        let x = rng.below(&n);
        let reps = (2_000_000_000 / p).clamp(20, 20_000);
        let mut y = x.clone();
        let t = Instant::now();
        for _ in 0..reps {
            y.square_mut();
            y %= &n;
        }
        let gmp_ms = t.elapsed().as_secs_f64() * 1e3 / reps as f64;
        let mut best = (0, f64::MAX, 0usize);
        for batch in [1usize, 2, 4, 8, 16, 32] {
            let ps: Vec<Shape> = (0..batch).map(|_| s).collect();
            let Ok((lanes, len)) = plan_batch(&ps, &vec![3; batch]) else { break };
            let Ok(mut ch) = SparseChain::with_lanes(&card, lanes, len, batch, 2048) else { break };
            for l in 0..batch {
                ch.put(l, &x).unwrap();
            }
            ch.time_steps(20).unwrap();
            let per = ch.time_steps(20).unwrap() / 20.0;
            let steps = ((3.0 / per) as u64).clamp(20, 100_000);
            let ms = ch.time_steps(steps).unwrap() * 1e3 / (steps * batch as u64) as f64;
            if ms < best.1 {
                best = (batch, ms, len);
            }
        }
        let mut gbest = f64::MAX;
        for batch in [1usize, 2, 4, 8, 16, 32] {
            let ns: Vec<Integer> = (0..batch).map(|_| n.clone()).collect();
            let Ok(mut ch) = kt_gpu::general::GeneralChain::new(&card, &ns, 3, batch, 2048) else { break };
            let no = |_: usize, _: u64| false;
            ch.steps(0..20, &no).unwrap();
            ch.get(0).unwrap();
            let t = Instant::now();
            ch.steps(0..20, &no).unwrap();
            ch.get(0).unwrap();
            let per = t.elapsed().as_secs_f64() / 20.0;
            let steps = ((3.0 / per) as u64).clamp(20, 100_000);
            let t = Instant::now();
            ch.steps(0..steps, &no).unwrap();
            ch.get(0).unwrap();
            gbest = gbest.min(t.elapsed().as_secs_f64() * 1e3 / (steps * batch as u64) as f64);
        }
        println!(
            "gm-norm p = {p}: three-term {:.4} ms (batch {}, length {}), general {gbest:.4} ms, GMP {gmp_ms:.3} ms; general/three-term {:.1}, GMP/three-term {:.0}",
            best.1,
            best.0,
            best.2,
            gbest / best.1,
            gmp_ms / best.1
        );
    }
}
