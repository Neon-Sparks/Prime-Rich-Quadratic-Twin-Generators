//! The base family's checked Fermat test on the card (`kt_gpu::base`): the proved bound and the limits on b per n,
//! the chain against GMP step for step, whole checked tests against GMP's verdicts, faults caught by the check and
//! the number tested again with GMP, batches of several sizes. The tests that need a card skip themselves with a
//! printed line when none is found; they run one at a time.

use kt_core::kind::base::BaseMember::{self, CycloMinus, CycloPlus, GFermat};
use kt_core::kind::base_proof::prp;
use kt_core::vsq::base::{digits_value, BaseSteps};
use kt_gpu::base::{
    bound, card_limit, card_takes, fermat_checked_card, fermat_checked_card_with, CardChain, DigitFault, B_MIN, N_CARD_MAX,
    N_CARD_MIN,
};
use kt_gpu::card::{devices, Card};
use rayon::prelude::*;
use rug::ops::Pow;
use rug::Integer;
use std::sync::Mutex;

static ONE: Mutex<()> = Mutex::new(());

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
}

/// The limits on b per n (index n − N_CARD_MIN), from the bound alone (no measurement): b^(2^n) + 1 and Φ.
const GFERMAT_LIMITS: [u64; 9] = [64_723_556, 45_766_464, 32_361_776, 22_883_230, 16_180_886, 11_441_612, 8_090_440, 5_720_804, 4_045_218];
const CYCLO_LIMITS: [u64; 9] = [63_270_830, 44_739_230, 31_635_408, 22_369_608, 15_817_698, 11_184_798, 7_908_842, 5_592_392, 3_954_414];

/// The bound gives these limits; it holds at the limit and not one above it, and for every b from 5 to 5,000 and the
/// 20,000 b below the limit; b = 2, n outside 11 to 19 and the −1 member are not taken; b = 3 and 4 only at some n
/// (their carries need more than 16 digits). Needs no card.
#[test]
fn bound_and_limits() {
    for (member, limits) in [(GFermat, GFERMAT_LIMITS), (CycloPlus, CYCLO_LIMITS)] {
        for n in N_CARD_MIN..=N_CARD_MAX {
            let lim = card_limit(member, n).expect("a limit");
            assert_eq!(lim, limits[(n - N_CARD_MIN) as usize], "{member:?} n {n}");
            assert!(bound(member, lim, n).is_some() && bound(member, lim + 1, n).is_none(), "{member:?} n {n}");
            assert!(card_takes(member, lim, n) && !card_takes(member, lim + 1, n));
            let low: Vec<u64> = (5..5000).chain(lim - 20_000..=lim).collect();
            assert!(low.par_iter().all(|&b| card_takes(member, b, n)), "{member:?} n {n}: a b below the limit not taken");
            assert!(!card_takes(member, 2, n));
            let bd = bound(member, lim, n).unwrap();
            assert!(bd.k <= 16 && bd.h >= bd.hb && bd.hb == lim.div_ceil(2));
        }
        assert!(card_limit(member, N_CARD_MIN - 1).is_none() && card_limit(member, N_CARD_MAX + 1).is_none());
        assert!(!card_takes(member, 1000, 10) && !card_takes(member, 1000, 20));
    }
    assert!((1..30).all(|n| card_limit(CycloMinus, n).is_none() && !card_takes(CycloMinus, 1000, n)));
    assert!(card_takes(GFermat, B_MIN + 1, N_CARD_MIN) && card_takes(CycloPlus, B_MIN, N_CARD_MIN));
    assert!(!card_takes(CycloPlus, 3, 12) && !card_takes(GFermat, 4, 20));
    // The processor's chain at n = 16 stops at 741,455; the card's bound is about fifteen times higher.
    assert!(card_limit(GFermat, 16).unwrap() > 15 * 741_455);
}

/// x²·3^t mod N.
fn step_gmp(x: &Integer, n: &Integer, t: bool) -> Integer {
    let mut y = Integer::from(x * x);
    if t {
        y *= 3u32;
    }
    y % n
}

/// The b of a test row at level n: the limit, the largest of the right parity below it, a power of two, small b.
fn bs_for(member: BaseMember, n: u32) -> Vec<u64> {
    let lim = card_limit(member, n).unwrap();
    let mut v = vec![lim, lim - 1, 1 << 20, 4, 3, 1000, 65_536, lim / 3];
    if member == GFermat {
        v.iter_mut().for_each(|b| *b &= !1);
        v.retain(|&b| b >= 4);
    }
    v.retain(|&b| card_takes(member, b, n));
    v.dedup();
    v
}

/// The card's chain equals GMP after every step (random bits for the factor 3, random residues and N − 1, 0 and 1 as
/// starts) for both members at every n the card takes (fewer steps at the larger n), b from 3 up to the limit; a b
/// one above the limit is refused.
#[test]
fn chain_matches_gmp() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut rng = Rng(11);
    let mut compared = 0u64;
    for member in [GFermat, CycloPlus] {
        for n in N_CARD_MIN..=N_CARD_MAX {
            let steps = if n <= 13 { 6 } else if n <= 16 { 3 } else { 2 };
            let bs = bs_for(member, n);
            let mut ch = CardChain::new(&mut c, member, &bs, n, bs.len(), 64).unwrap();
            let mut xs: Vec<Integer> = (0..bs.len()).map(|l| rng.below(ch.modulus(l))).collect();
            xs[0] = Integer::from(ch.modulus(0) - 1u32);
            xs[1] = Integer::new();
            xs[2] = Integer::from(1u32);
            for (l, x) in xs.iter().enumerate() {
                ch.set(l, x).unwrap();
            }
            for s in 0..steps {
                let pattern: Vec<bool> = (0..bs.len()).map(|_| rng.next() & 1 == 1).collect();
                ch.steps(s..s + 1, &|l, _| pattern[l]).unwrap();
                for l in 0..bs.len() {
                    xs[l] = step_gmp(&xs[l], ch.modulus(l), pattern[l]);
                    assert!(!ch.failed(l).unwrap(), "{member:?} n {n} b {} step {s}: flagged", bs[l]);
                    assert_eq!(ch.get(l).unwrap(), xs[l], "{member:?} n {n} b {} step {s}", bs[l]);
                    compared += 1;
                }
            }
            // Several steps in one call, as a block runs them.
            let pattern: Vec<u64> = (0..bs.len()).map(|_| rng.next()).collect();
            ch.steps(0..10, &|l, i| (pattern[l] >> i) & 1 == 1).unwrap();
            for l in 0..bs.len() {
                for i in 0..10 {
                    xs[l] = step_gmp(&xs[l], ch.modulus(l), (pattern[l] >> i) & 1 == 1);
                }
                assert_eq!(ch.get(l).unwrap(), xs[l], "{member:?} n {n} b {} after ten steps", bs[l]);
                compared += 1;
            }
            let lim = card_limit(member, n).unwrap();
            let e = CardChain::new(&mut c, member, &[lim + 2], n, 1, 64).err().expect("above the limit");
            assert!(e.contains("outside the card's bound"), "{e}");
        }
    }
    println!("{compared} residues equal to GMP's");
}

/// The bound's worst case: at the limit of b (n = 11, 15, 19, both members) the chain starts from every digit b/2,
/// every digit +h, every digit −h and +h, −h alternating (h the bound's digit limit), each with a first step of
/// factor 1 and of factor 3, then three more steps with mixed factors; after every step the card equals GMP and no
/// lane is flagged. These starts drive the square's coefficients to about D·h², near the centring limit (P − 1)/2
/// and, for Φ, near the kernel's int64 limit.
#[test]
fn worst_case_starts_match_gmp() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut compared = 0u64;
    for member in [GFermat, CycloPlus] {
        for n in [11, 15, 19] {
            let b = card_limit(member, n).unwrap();
            assert_eq!(b % 2, 0, "the limits used here are even, so b/2 is a whole digit");
            let h = bound(member, b, n).unwrap().h as i32;
            let d = 1usize << n;
            let starts: [Vec<i32>; 4] = [
                vec![(b / 2) as i32; d],
                vec![h; d],
                vec![-h; d],
                (0..d).map(|j| if j % 2 == 0 { h } else { -h }).collect(),
            ];
            let bs = vec![b; 8];
            let mut ch = CardChain::new(&mut c, member, &bs, n, 8, 64).unwrap();
            let pows: Vec<Integer> = (0..=n).map(|k| Integer::from(b).pow(1u32 << k)).collect();
            let mut xs = Vec::new();
            for lane in 0..8 {
                let start = &starts[lane % 4];
                ch.set_digits(lane, start).unwrap();
                let v: Vec<i64> = start.iter().map(|&x| i64::from(x)).collect();
                let x = digits_value(&v, &pows) % ch.modulus(lane);
                xs.push(if x < 0 { x + ch.modulus(lane) } else { x });
            }
            for (lane, x) in xs.iter().enumerate() {
                assert_eq!(ch.get(lane).unwrap(), *x, "{member:?} n {n}: the start read back");
            }
            let bit = |lane: usize, i: u64| if i == 0 { lane >= 4 } else { (lane as u64 + i) % 2 == 1 };
            for step in 0..4u64 {
                ch.steps(step..step + 1, &bit).unwrap();
                for (lane, x) in xs.iter_mut().enumerate() {
                    *x = step_gmp(x, ch.modulus(lane), bit(lane, step));
                    assert!(!ch.failed(lane).unwrap(), "{member:?} n {n} lane {lane} step {step}: flagged");
                    assert_eq!(ch.get(lane).unwrap(), *x, "{member:?} n {n} b {b} lane {lane} step {step}");
                    compared += 1;
                }
            }
            // A start beyond the bound is refused.
            assert!(ch.set_digits(0, &vec![h + 1; d]).is_err());
        }
    }
    println!("{compared} worst-case residues equal to GMP's");
}

/// GMP's verdicts (a Fermat test to base 3) on these b, in parallel.
fn gmp_verdicts(member: BaseMember, n: u32, bs: &[u64]) -> Vec<bool> {
    bs.par_iter().map(|&b| prp(&member.value(b, n))).collect()
}

/// Groups of b at n = 11 and 12 around the base-3 probable primes of each member below a few thousand (found by a
/// GMP scan: b^2048 + 1 for b = 150 below 1600, b^4096 + 1 for b = 1534 below 1600; the +1 cyclotomic member at
/// n = 11 for b = 3, 9, 27, 81, 243 and 424 below 600, at n = 12 for b = 9, 27, 81, 243 and 484 from 5 to 600).
/// GMP's verdict on every b is the expected one.
const CYCLO_12: [u64; 11] = [9, 27, 81, 243, 484, 485, 486, 487, 488, 489, 490];
const GROUPS: [(BaseMember, u32, [u64; 11]); 4] = [
    (GFermat, 11, [150, 152, 154, 156, 158, 160, 162, 164, 166, 168, 170]),
    (CycloPlus, 11, [3, 9, 27, 81, 243, 424, 425, 426, 427, 428, 429]),
    (GFermat, 12, [1534, 1536, 1538, 1540, 1542, 1544, 1546, 1548, 1550, 1552, 1554]),
    (CycloPlus, 12, CYCLO_12),
];

/// Whole checked tests on the card give GMP's verdicts for groups of primes and composites at n = 11 and 12, every
/// check made and passed, no fallback; the same in batches of 3 and of 8 (the card's batch padded).
#[test]
fn fermat_matches_gmp() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut counted = (0u64, 0u64);
    for (member, n, bs) in GROUPS {
        let want = gmp_verdicts(member, n, &bs);
        assert!(want.iter().any(|&p| p), "{member:?} n {n}: no prime in the group");
        for batch in [3, 8] {
            for (group, want) in bs.chunks(batch).zip(want.chunks(batch)) {
                let got = fermat_checked_card(&mut c, member, group, n, batch).unwrap();
                for ((&b, &w), (prime, st)) in group.iter().zip(want).zip(&got) {
                    assert_eq!(*prime, w, "{member:?} n {n} b {b} batch {batch}");
                    assert_eq!((st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks), (1, 0, 0), "{member:?} n {n} b {b}");
                    assert_eq!(st.max_error, 0.0, "exact arithmetic");
                    if *prime {
                        counted.0 += 1;
                    } else {
                        counted.1 += 1;
                    }
                }
            }
        }
    }
    assert!(counted.0 >= 8, "too few primes tested: {counted:?}");
    println!("{} prime and {} composite verdicts equal to GMP's", counted.0, counted.1);
}

/// A wrong digit (a whole number, no flag) in one lane, in the first block, the last block and the check's own steps,
/// fails that lane's check and the number is tested again with GMP; a digit far outside the bound is flagged (or
/// caught by the check). Every verdict is GMP's and the other lanes are untouched.
#[test]
fn faults_are_caught() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let n = 11;
    for member in [GFermat, CycloPlus] {
        let bs: Vec<u64> = if member == GFermat { vec![150, 152, 154] } else { vec![424, 425, 426] };
        let want = gmp_verdicts(member, n, &bs);
        assert!(want[0], "the first b gives a probable prime");
        let bits = bs.iter().map(|&b| u64::from(member.value(b, n).significant_bits())).max().unwrap();
        let (t, l) = kt_gpu::base::card_blocks(bits);
        let steps = bits;
        assert!(t >= 2, "two blocks at least");
        for at in [3, steps - 2, steps + l / 2] {
            for (lane, delta, whole) in [(0usize, 1i64, true), (2, 5, true), (1, 1 << 30, false)] {
                let f = DigitFault { lane, step: at, digit: 17, delta };
                let got = fermat_checked_card_with(&mut c, member, &bs, n, 4, Some(f)).unwrap();
                for (i, (prime, st)) in got.iter().enumerate() {
                    assert_eq!(*prime, want[i], "{member:?} at {at} lane {lane} b {}", bs[i]);
                    let caught = (st.gerbicz_failures, st.fft_fallbacks);
                    if i != lane {
                        assert_eq!(caught, (0, 0), "{member:?} at {at}: lane {i} touched");
                    } else if whole {
                        assert_eq!(caught, (1, 0), "{member:?} at {at} lane {lane}: the check missed it");
                    } else {
                        assert_eq!(caught.0 + caught.1, 1, "{member:?} at {at} lane {lane}: not caught {caught:?}");
                    }
                }
            }
        }
    }
}

/// n = 13 with b at the card's limit (b^8192 + 1, 204,373 bits): the whole checked test on the card gives GMP's
/// verdict with its check passed, and the card's chain over the bits of N − 1 from 1 ends at GMP's residue
/// 3^(N−1) mod N. In the same batch a lane with b = 4 (whose GMP retest is cheap) gets a wrong digit late in its
/// chain: its check fails, it is tested again with GMP, and the lane at the limit is untouched. GMP's reference for
/// the limit runs on its own thread meanwhile (about four minutes on the test machine).
#[test]
fn whole_test_at_the_limit_n13() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let n = 13;
    let lim = card_limit(GFermat, n).unwrap();
    let big = GFermat.value(lim, n);
    let reference = {
        let big = big.clone();
        std::thread::spawn(move || Integer::from(3u32).pow_mod(&Integer::from(&big - 1u32), &big).unwrap())
    };
    let bits = u64::from(big.significant_bits());
    let want4 = prp(&GFermat.value(4, n));
    let f = DigitFault { lane: 1, step: bits - 500, digit: 100, delta: 1 };
    let got = fermat_checked_card_with(&mut c, GFermat, &[lim, 4], n, 2, Some(f)).unwrap();
    assert_eq!((got[0].1.gerbicz_checks, got[0].1.gerbicz_failures, got[0].1.fft_fallbacks), (1, 0, 0), "the lane at the limit");
    assert_eq!((got[1].1.gerbicz_failures, got[1].1.fft_fallbacks), (1, 0), "the fault was not caught");
    assert_eq!(got[1].0, want4);
    // The plain chain: x <- x^2 * 3^bit over the bits of N − 1, highest first, from 1.
    let e = Integer::from(&big - 1u32);
    let mut ch = CardChain::new(&mut c, GFermat, &[lim], n, 1, 2048).unwrap();
    ch.set_one(0).unwrap();
    ch.steps(0..bits, &|_, i| e.get_bit((bits - 1 - i) as u32)).unwrap();
    assert!(!ch.failed(0).unwrap());
    let r = reference.join().unwrap();
    assert_eq!(ch.get(0).unwrap(), r, "the card's residue 3^(N-1) mod N");
    assert_eq!(got[0].0, r == 1u32, "the checked test's verdict");
    println!("n = 13, b = {lim}: verdict {} and residue equal to GMP's; the fault in the b = 4 lane caught", got[0].0);
}
