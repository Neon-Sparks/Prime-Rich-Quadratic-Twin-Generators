//! The base family's checked Fermat test on the card (`kt_gpu::base`): the proved bound and the limits on b per n,
//! the chain against GMP step for step, whole checked tests against GMP's verdicts, faults caught by the check and
//! the number tested again with GMP, batches of several sizes. The tests that need a card skip themselves with a
//! printed line when none is found; they run one at a time.

use kt_core::kind::base::BaseMember::{self, CycloMinus, CycloPlus, GFermat};
use kt_core::kind::base_proof::prp;
use kt_core::vsq::base::{digits_value, BaseSteps};
use kt_core::kind::base::B_LIMIT;
use kt_gpu::base::{
    bound, bound3, card_bound, card_limit, card_primes, card_takes, fermat_checked_card, fermat_checked_card_with,
    two_prime_limit, CardChain, DigitFault, B_MIN, N_CARD_MAX, N_CARD_MIN, N_TWO_MAX,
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

/// The two-prime limits on b per n (index n − N_CARD_MIN, n up to 19), from the bound alone (no measurement):
/// b^(2^n) + 1 and Φ.
const GFERMAT_LIMITS: [u64; 9] = [64_723_556, 45_766_464, 32_361_776, 22_883_230, 16_180_886, 11_441_612, 8_090_440, 5_720_804, 4_045_218];
const CYCLO_LIMITS: [u64; 9] = [63_270_830, 44_739_230, 31_635_408, 22_369_608, 15_817_698, 11_184_798, 7_908_842, 5_592_392, 3_954_414];
/// The same for the −1 cyclotomic member b^(2^n) − b^(2^(n−1)) − 1 (computed with exact integers): its fold has
/// T = 5D/2 products in place of 3D/2, so the 64-bit condition 3·T·h² ≤ 2^63 − 1 lowers each limit by
/// log2(5/3)/2 ≈ 0.37 bit.
const CYCLO_MINUS_LIMITS: [u64; 9] = [49_009_372, 34_654_856, 24_504_680, 17_327_422, 12_252_334, 8_663_704, 6_126_160, 4_331_846, 3_063_074];

/// The two-prime bound gives these limits up to n = 19 (it holds at the limit and not one above it); above them,
/// and at every n from 20 to 23, the three-prime bound holds up to the kind's largest b (B_LIMIT − 1), for every b
/// from 5 to 5,000, around the two-prime limit and the 20,000 b below the top. The carry's numbers are the same on
/// both paths. b = 2, n outside 11 to 23 and the −1 member are not taken; b = 3 and 4 only at some n (their carries
/// need more than 16 digits). Needs no card.
#[test]
fn bound_and_limits() {
    for (member, limits) in [(GFermat, GFERMAT_LIMITS), (CycloPlus, CYCLO_LIMITS), (CycloMinus, CYCLO_MINUS_LIMITS)] {
        for n in N_CARD_MIN..=N_CARD_MAX {
            let lim = card_limit(member, n).expect("a limit");
            assert_eq!(lim, B_LIMIT - 1, "{member:?} n {n}: the card takes every b of the kind's range");
            assert!(card_takes(member, lim, n) && !card_takes(member, lim + 1, n));
            let two = two_prime_limit(member, n);
            if n <= N_TWO_MAX {
                let two = two.expect("a two-prime limit");
                assert_eq!(two, limits[(n - N_CARD_MIN) as usize], "{member:?} n {n}");
                assert!(bound(member, two, n).is_some() && bound(member, two + 1, n).is_none(), "{member:?} n {n}");
                assert_eq!((card_primes(member, two, n), card_primes(member, two + 1, n)), (Some(2), Some(3)));
                assert_eq!(bound(member, two, n), bound3(member, two, n), "the same carry on both paths");
            } else {
                assert!(two.is_none(), "no two-prime length at n {n}");
                assert_eq!(card_primes(member, 1000, n), Some(3));
            }
            // b = 5 of the −1 member at n = 23 needs more than 16 digits per split.
            let from = if member == CycloMinus && n == 23 { 6 } else { 5 };
            let low: Vec<u64> = (from..5000).chain(lim - 20_000..=lim).chain(2_000_000..2_010_000).collect();
            assert!(low.par_iter().all(|&b| card_takes(member, b, n)), "{member:?} n {n}: a b below the limit not taken");
            assert!(!card_takes(member, 2, n));
            let bd = card_bound(member, lim, n).unwrap();
            assert!(bd.k <= 16 && bd.h >= bd.hb && bd.hb == lim.div_ceil(2) && bd.h < 1_711_276_033);
        }
        assert!(card_limit(member, N_CARD_MIN - 1).is_none() && card_limit(member, N_CARD_MAX + 1).is_none());
        assert!(!card_takes(member, 1000, 10) && !card_takes(member, 1000, 24));
        assert!(bound3(member, B_LIMIT, 20).is_none(), "nothing at or above the kind's B_LIMIT");
    }
    assert!(card_takes(GFermat, B_MIN + 1, N_CARD_MIN) && card_takes(CycloPlus, B_MIN, N_CARD_MIN));
    assert!(!card_takes(CycloMinus, 3, N_CARD_MIN) && card_takes(CycloMinus, 4, N_CARD_MIN));
    assert!(!card_takes(CycloMinus, 5, 23) && card_takes(CycloMinus, 6, 23) && card_takes(CycloMinus, 5, 22));
    assert_eq!(kt_gpu::base::member_code(CycloMinus), Some(3));
    assert!(!card_takes(CycloPlus, 3, 12) && !card_takes(GFermat, 4, 23) && card_takes(GFermat, 4, 20));
    // The processor's chain at n = 16 stops at 741,455; the card's two-prime bound is about fifteen times higher.
    assert!(two_prime_limit(GFermat, 16).unwrap() > 15 * 741_455);
    // The record sizes of the research notes: 2,524,190^(2^21) + 1 and Φ at b = 516,693, n = 21, on three primes.
    assert_eq!(card_primes(GFermat, 2_524_190, 21), Some(3));
    assert_eq!(card_primes(CycloPlus, 516_693, 21), Some(3));
}

/// The two-prime path's three-prime twin: the step's exactness with three primes also needs the first quotient
/// below 2^62 and h below the third prime; both hold far beyond the kind's b, so only B_LIMIT stops the card.
#[test]
fn three_prime_bound_margins() {
    for member in [GFermat, CycloPlus, CycloMinus] {
        for n in N_CARD_MIN..=N_CARD_MAX {
            let bd = bound3(member, B_LIMIT - 1, n).unwrap();
            let d = 1u128 << n;
            let t = match member {
                GFermat => d,
                CycloPlus => 3 * d / 2,
                CycloMinus => 5 * d / 2,
            };
            let h2 = u128::from(bd.h) * u128::from(bd.h);
            let p: u128 = 2130706433u128 * 2013265921 * 1711276033;
            assert!(d * h2 <= (p - 1) / 2 / 16, "{member:?} n {n}: Garner's margin is at least 16 times");
            assert!((3 * t * h2 + u128::from(bd.hb)) / u128::from(B_LIMIT - 1) < 1 << 57, "{member:?} n {n}");
        }
    }
}

/// A plain model of one step of the card (y ← y²·m3 modulo N) for the member, written apart from the kernel: the
/// acyclic square in i128, the fold by blocks of M = D/2 coefficients (X^D + 1: C0 − C2 + Y·(C1 − C3); Φ: Y² ≡ Y − 1,
/// Y³ ≡ −1; N₋: Y² ≡ Y + 1, Y³ ≡ 2Y + 1, so C0 + C2 + C3 + Y·(C1 + C2 + 2·C3)), the factor m3, then the two carry
/// rounds in scatter form (each value split into K balanced digits that land at s, s + 1, …; a digit at D + u comes
/// back as −digit at u for X^D + 1, −digit at u and +digit at M + u for Φ, +digit at u and at M + u for N₋; then each
/// place's sum split once and its quotient carried one place up, the top's wrapped the same way). Every claim of the
/// bound is checked on the way: |c| ≤ D·h², |m3·e| ≤ 3·T·h², each last quotient ≤ hb, each place's sum ≤ 2·K·hb (K·hb
/// for X^D + 1) and each new digit ≤ h. Err names the first claim that fails.
fn model_step(member: BaseMember, b: u64, n: u32, digits: &[i64], m3: i128) -> Result<Vec<i64>, String> {
    let bd = card_bound_any(member, b, n).ok_or("no bound")?;
    let (d, m) = (1usize << n, 1usize << (n - 1));
    let (bb, hb, h, k) = (i128::from(b), i128::from(bd.hb), i128::from(bd.h), bd.k as usize);
    let mut c = vec![0i128; 2 * d];
    for (i, &x) in digits.iter().enumerate() {
        for (j, &y) in digits.iter().enumerate() {
            c[i + j] += i128::from(x) * i128::from(y);
        }
    }
    if c.iter().any(|v| v.abs() > d as i128 * h * h) {
        return Err("a coefficient above D·h²".into());
    }
    let blk = |q: usize, u: usize| c[q * m + u];
    let mut e = vec![0i128; d];
    let terms: i128 = match member {
        GFermat => d as i128,
        CycloPlus => 3 * d as i128 / 2,
        CycloMinus => 5 * d as i128 / 2,
    };
    for u in 0..m {
        let (lo, hi) = match member {
            GFermat => (blk(0, u) - blk(2, u), blk(1, u) - blk(3, u)),
            CycloPlus => (blk(0, u) - blk(2, u) - blk(3, u), blk(1, u) + blk(2, u)),
            CycloMinus => (blk(0, u) + blk(2, u) + blk(3, u), blk(1, u) + blk(2, u) + 2 * blk(3, u)),
        };
        e[u] = lo * m3;
        e[m + u] = hi * m3;
    }
    if e.iter().any(|v| v.abs() > 3 * terms * h * h) {
        return Err("a reduced value above 3·T·h²".into());
    }
    let split = |v: i128| -> (i128, i128) {
        let (mut q, mut r) = (v.div_euclid(bb), v.rem_euclid(bb));
        if 2 * r > bb {
            r -= bb;
            q += 1;
        }
        (q, r)
    };
    // Adds v at place p (p < 2D), a place at or above D wrapped by the member's rule.
    let put = |t: &mut Vec<i128>, p: usize, v: i128| {
        if p < d {
            t[p] += v;
            return;
        }
        let u = p - d;
        match member {
            GFermat => t[u] -= v,
            CycloPlus => {
                t[u] -= v;
                t[m + u] += v;
            }
            CycloMinus => {
                t[u] += v;
                t[m + u] += v;
            }
        }
    };
    let mut t = vec![0i128; d];
    for (s, &v) in e.iter().enumerate() {
        let mut q = v;
        for i in 0..k {
            let dig = if i + 1 < k {
                let (qq, r) = split(q);
                q = qq;
                r
            } else {
                if q.abs() > hb {
                    return Err("a last quotient above hb".into());
                }
                q
            };
            put(&mut t, s + i, dig);
        }
    }
    let cc: i128 = if member == GFermat { 1 } else { 2 };
    if t.iter().any(|v| v.abs() > cc * k as i128 * hb) {
        return Err("a place's sum above c·K·hb".into());
    }
    let mut out = vec![0i128; d];
    for (p, &v) in t.iter().enumerate() {
        let (q, r) = split(v);
        out[p] += r;
        put(&mut out, p + 1, q);
    }
    if out.iter().any(|v| v.abs() > h) {
        return Err("a digit above h".into());
    }
    Ok(out.into_iter().map(|v| v as i64).collect())
}

/// The bound of either path at any n (the model runs below the card's levels): two primes where they hold, else three.
fn card_bound_any(member: BaseMember, b: u64, n: u32) -> Option<kt_gpu::base::Bound> {
    bound(member, b, n).or_else(|| bound3(member, b, n))
}

/// The largest b at level n whose bound holds by `holds` (from b = 64, by halving).
fn largest_b(holds: impl Fn(u64) -> bool) -> u64 {
    let (mut lo, mut hi) = (64u64, B_LIMIT - 1);
    assert!(holds(lo));
    while lo < hi {
        let mid = lo + (hi - lo).div_ceil(2);
        if holds(mid) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo
}

/// The plain model of the fold and the carries ([`model_step`]) equals GMP's y²·m3 mod N for every member at n = 5
/// to 10 (the kernel's index rules hold from M ≥ K − 1, so from n = 5), at the top of the two-prime bound and of the
/// three-prime bound (B_LIMIT − 1, or the largest even b), at small b, from the bound's worst-case starts (every
/// digit +h, −h, alternating, b/2) and random digits within ±h, with factor 1 and 3, each claim of the bound
/// holding. Needs no card.
#[test]
fn fold_model_matches_gmp() {
    let mut rng = Rng(77);
    let mut compared = 0u64;
    for member in [GFermat, CycloPlus, CycloMinus] {
        for n in 5..=10u32 {
            let even = |b: u64| if member == GFermat { b & !1 } else { b };
            let two = even(largest_b(|b| bound(member, b, n).is_some()));
            let three = even(largest_b(|b| bound3(member, b, n).is_some()));
            for b in [two, three, even(1001), 10, 7] {
                let Some(bd) = card_bound_any(member, b, n) else { continue };
                let d = 1usize << n;
                let h = bd.h as i64;
                let modulus = member.value(b, n);
                let pows: Vec<Integer> = (0..=n).map(|k| Integer::from(b).pow(1u32 << k)).collect();
                let mut starts: Vec<Vec<i64>> = vec![
                    vec![h; d],
                    vec![-h; d],
                    (0..d).map(|j| if j % 2 == 0 { h } else { -h }).collect(),
                    vec![(b / 2) as i64; d],
                ];
                for _ in 0..3 {
                    starts.push((0..d).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect());
                }
                for start in &starts {
                    for m3 in [1i128, 3] {
                        let got = model_step(member, b, n, start, m3).unwrap_or_else(|e| panic!("{member:?} n {n} b {b}: {e}"));
                        let x = digits_value(start, &pows);
                        let want = (Integer::from(&x * &x) * m3 as i64) % &modulus;
                        let v = (digits_value(&got, &pows) - want) % &modulus;
                        assert_eq!(v, 0, "{member:?} n {n} b {b} m3 {m3}");
                        compared += 1;
                    }
                }
            }
        }
    }
    println!("{compared} model steps equal to GMP's");
}

/// x²·3^t mod N.
fn step_gmp(x: &Integer, n: &Integer, t: bool) -> Integer {
    let mut y = Integer::from(x * x);
    if t {
        y *= 3u32;
    }
    y % n
}

/// The b of a test row at level n: the limit, the largest of the right parity below it, a power of two, small b,
/// and the two-prime limit and the b just above it (where n has two primes).
fn bs_for(member: BaseMember, n: u32) -> Vec<u64> {
    let lim = card_limit(member, n).unwrap();
    let mut v = vec![lim, lim - 1, 1 << 20, 4, 3, 1000, 65_536, lim / 3];
    if let Some(two) = two_prime_limit(member, n) {
        v.extend([two, two + 1, two + 2]);
    }
    if member == GFermat {
        v.iter_mut().for_each(|b| *b &= !1);
        v.retain(|&b| b >= 4);
    }
    v.retain(|&b| card_takes(member, b, n));
    v.dedup();
    v
}

/// The card's chain equals GMP after every step (random bits for the factor 3, random residues and N − 1, 0 and 1 as
/// starts) for both members at every n the card takes (fewer steps at the larger n; n = 11 to 20 here, 21 to 23 in
/// the test below), b from 3 up to the limit; a b one above the limit is refused.
#[test]
fn chain_matches_gmp() {
    chain_at(N_CARD_MIN..=20);
}

/// [`chain_matches_gmp`] at n = 21 to 23 (lengths 2^22 to 2^24, numbers of up to 78 million digits, where GMP's
/// steps take most of the time). Run by hand.
#[test]
#[ignore]
fn chain_matches_gmp_n21_to_23() {
    chain_at(21..=N_CARD_MAX);
}

fn chain_at(ns: std::ops::RangeInclusive<u32>) {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut rng = Rng(11);
    let mut compared = 0u64;
    for member in [GFermat, CycloPlus, CycloMinus] {
        for n in ns.clone() {
            let steps = if n <= 13 { 6 } else if n <= 16 { 3 } else if n <= 20 { 2 } else { 1 };
            let all = bs_for(member, n);
            // A batch on two primes (where n has them) and one with b that need three.
            let two: Vec<u64> = all.iter().copied().filter(|&b| card_primes(member, b, n) == Some(2)).collect();
            for bs in [two, all.clone()] {
            if bs.is_empty() {
                continue;
            }
            let mut ch = CardChain::new(&mut c, member, &bs, n, bs.len(), 64).unwrap();
            let want_primes = bs.iter().filter_map(|&b| card_primes(member, b, n)).max().unwrap();
            assert_eq!(ch.primes(), want_primes);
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
            let many = if n <= 19 { 10 } else { 3 };
            let pattern: Vec<u64> = (0..bs.len()).map(|_| rng.next()).collect();
            ch.steps(0..many, &|l, i| (pattern[l] >> i) & 1 == 1).unwrap();
            for l in 0..bs.len() {
                for i in 0..many {
                    xs[l] = step_gmp(&xs[l], ch.modulus(l), (pattern[l] >> i) & 1 == 1);
                }
                assert_eq!(ch.get(l).unwrap(), xs[l], "{member:?} n {n} b {} after {many} steps", bs[l]);
                compared += 1;
            }
            }
            let lim = card_limit(member, n).unwrap();
            let e = CardChain::new(&mut c, member, &[lim + 2], n, 1, 64).err().expect("above the limit");
            assert!(e.contains("outside the card's bound"), "{e}");
        }
    }
    println!("{compared} residues equal to GMP's");
}

/// The bound's worst case: at every n the card takes (11 to 20 here, 21 to 23 in the test below), both members, at the top of each path (the two-prime limit
/// where n has two primes, and the largest even b of the three-prime path, B_LIMIT − 2), the chain starts from
/// every digit b/2, every digit +h, every digit −h and +h, −h alternating (h the bound's digit limit), each with a
/// first step of factor 1 and of factor 3, then more steps with mixed factors (three below n = 20, one above); after
/// every step the card equals GMP and no lane is flagged. These starts drive the square's coefficients to about
/// D·h²: on two primes near the centring limit (P − 1)/2 and, for Φ, near the kernel's int64 limit; on three primes
/// to the largest 128-bit values and first quotients the kernel meets.
#[test]
fn worst_case_starts_match_gmp() {
    worst_case_at(N_CARD_MIN..=20);
}

/// [`worst_case_starts_match_gmp`] at n = 21 to 23 (about an hour here, most of it GMP). Run by hand.
#[test]
#[ignore]
fn worst_case_starts_match_gmp_n21_to_23() {
    worst_case_at(21..=N_CARD_MAX);
}

fn worst_case_at(ns: std::ops::RangeInclusive<u32>) {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut compared = 0u64;
    for member in [GFermat, CycloPlus, CycloMinus] {
        for n in ns.clone() {
        let tops = [two_prime_limit(member, n), Some((card_limit(member, n).unwrap()) & !1)];
        for b in tops.into_iter().flatten() {
            assert_eq!(b % 2, 0, "the limits used here are even, so b/2 is a whole digit");
            let h = card_bound(member, b, n).unwrap().h as i32;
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
            let steps = if n <= 19 { 4 } else { 2 };
            for step in 0..steps {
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
            println!("{member:?} n {n} b {b} ({} primes): worst-case starts equal to GMP", ch.primes());
        }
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
const GROUPS: [(BaseMember, u32, [u64; 11]); 6] = [
    (GFermat, 11, [150, 152, 154, 156, 158, 160, 162, 164, 166, 168, 170]),
    (CycloPlus, 11, [3, 9, 27, 81, 243, 424, 425, 426, 427, 428, 429]),
    (GFermat, 12, [1534, 1536, 1538, 1540, 1542, 1544, 1546, 1548, 1550, 1552, 1554]),
    (CycloPlus, 12, CYCLO_12),
    // The −1 member: no base-3 probable prime for b below 700 at n = 11 nor below 400 at n = 12 (a GMP scan);
    // 61932^2048 − 61932^1024 − 1 (9,814 digits) is a prime, found and proved by the card's hunt of `cyclo-minus`
    // (with 20165 and 57524, the first three primes of that hunt of b below 76,000).
    (CycloMinus, 11, [61_932, 61_933, 61_934, 61_935, 61_936, 61_937, 61_938, 61_939, 61_940, 61_941, 61_942]),
    (CycloMinus, 12, [100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110]),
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
        assert!(want.iter().any(|&p| p) || (member, n) == (CycloMinus, 12), "{member:?} n {n}: no prime in the group");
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
/// caught by the check). Every verdict is GMP's and the other lanes are untouched. Run on two primes, and on three:
/// a fourth lane with b just above the two-prime limit puts the whole batch on three primes (the faults stay in the
/// first three lanes, whose GMP tests are cheap).
#[test]
fn faults_are_caught() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let n = 11;
    for member in [GFermat, CycloPlus, CycloMinus] {
        let small: Vec<u64> = match member {
            GFermat => vec![150, 152, 154],
            CycloPlus => vec![424, 425, 426],
            CycloMinus => vec![20_165, 20_166, 20_167],
        };
        let big = (two_prime_limit(member, n).unwrap() + 2) & !1;
        let want_big = prp(&member.value(big, n));
        for primes in [2, 3] {
            let mut bs = small.clone();
            if primes == 3 {
                bs.push(big);
            }
            let mut want = gmp_verdicts(member, n, &small);
            if primes == 3 {
                want.push(want_big);
            }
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
                        assert_eq!(*prime, want[i], "{member:?} {primes} primes at {at} lane {lane} b {}", bs[i]);
                        let caught = (st.gerbicz_failures, st.fft_fallbacks);
                        if i != lane {
                            assert_eq!(caught, (0, 0), "{member:?} {primes} primes at {at}: lane {i} touched");
                        } else if whole {
                            assert_eq!(caught, (1, 0), "{member:?} {primes} primes at {at} lane {lane}: the check missed it");
                        } else {
                            assert_eq!(caught.0 + caught.1, 1, "{member:?} {primes} primes at {at} lane {lane}: not caught {caught:?}");
                        }
                    }
                }
            }
        }
    }
}

/// At n = 20 (three primes only): a wrong digit, small or as large as 2^30, is a whole-number fault: the step stays
/// exact for the changed value (the bound's margin covers one digit of 2^30), no flag is set, and the lane equals
/// GMP's step from the changed value, not from the right one; only the check catches it. The other lanes stay equal
/// to GMP.
#[test]
fn three_prime_faults_at_n20() {
    three_prime_faults(GFermat, 20, [1_000_000, 2_524_190, 3_000_000]);
}

/// [`three_prime_faults_at_n20`] for the −1 member, at n = 20 (three primes only; about 12 s).
#[test]
fn three_prime_faults_minus_n20() {
    three_prime_faults(CycloMinus, 20, [1_000_000, 2_524_190, 3_000_000]);
}

/// The same faults for the −1 member at n = 11 on three primes (b above the two-prime limit, up to 2^31 − 1);
/// seconds.
#[test]
fn three_prime_faults_minus_n11() {
    three_prime_faults(CycloMinus, 11, [60_000_000, 1_000_000_000, B_LIMIT - 1]);
}

fn three_prime_faults(member: BaseMember, n: u32, bs: [u64; 3]) {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut ch = CardChain::new(&mut c, member, &bs, n, 3, 64).unwrap();
    assert_eq!(ch.primes(), 3);
    let mut xs: Vec<Integer> = (0..3).map(|l| Integer::from(ch.modulus(l) / 7u32) + 11u32).collect();
    for (l, x) in xs.iter().enumerate() {
        ch.set(l, x).unwrap();
    }
    for (lane, digit, delta, step) in [(0usize, 5usize, 1i64 << 30, 1u64), (1, 99, 1, 3)] {
        ch.inject(DigitFault { lane, step, digit, delta });
        ch.steps(step - 1..step + 1, &|_, i| i % 2 == 0).unwrap();
        for (l, x) in xs.iter_mut().enumerate() {
            *x = step_gmp(x, ch.modulus(l), (step - 1) % 2 == 0);
            if l == lane {
                let m = ch.modulus(l).clone();
                *x += Integer::from(delta) * Integer::from(bs[l]).pow(digit as u32);
                *x %= &m;
            }
            *x = step_gmp(x, ch.modulus(l), step % 2 == 0);
        }
        for (l, x) in xs.iter().enumerate() {
            assert!(!ch.failed(l).unwrap(), "{member:?} lane {l}: no flag");
            assert_eq!(ch.get(l).unwrap(), *x, "{member:?} lane {l} after the fault in lane {lane}");
        }
    }
}

/// The card's chain as the checked test runs it, keeping each lane's residue after the last block (3^(N−1) mod N).
struct Watch<'a, 'c> {
    ch: &'a mut CardChain<'c>,
    total: u64,
    last_end: u64,
    at_end: Vec<Option<Integer>>,
}

impl BaseSteps for Watch<'_, '_> {
    fn used(&self) -> usize {
        self.ch.used()
    }
    fn modulus(&self, lane: usize) -> &Integer {
        self.ch.modulus(lane)
    }
    fn set(&mut self, lane: usize, x: &Integer) -> Result<(), String> {
        self.ch.set(lane, x)
    }
    fn set_one(&mut self, lane: usize) -> Result<(), String> {
        self.ch.set_one(lane)
    }
    fn get(&mut self, lane: usize) -> Result<Integer, String> {
        let y = self.ch.get(lane)?;
        if self.last_end == self.total && self.at_end[lane].is_none() {
            self.at_end[lane] = Some(y.clone());
        }
        Ok(y)
    }
    fn failed(&mut self, lane: usize) -> Result<bool, String> {
        self.ch.failed(lane)
    }
    fn stats(&self, lane: usize) -> kt_core::proof::ArithStats {
        self.ch.stats(lane)
    }
    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<(), String> {
        self.last_end = range.end;
        self.ch.steps(range, bit)
    }
    fn blocks(&self, bits: u64) -> (u64, u64) {
        self.ch.blocks(bits)
    }
}

/// n = 20, three primes, b = 38 and 58: b^1048576 + 1 (5.5 and 6.1 million bits) are both divisible by
/// q = 11·2^21 + 1 = 23,068,673 (found by a scan of q ≡ 1 mod 2^21). The whole checked test on the card (one
/// batch of two) passes its check in both lanes with the verdict composite, and the residue after the last block,
/// 3^(N−1) mod N, reduced mod q equals 3^((N−1) mod (q−1)) mod q, which is computed without N's residue. About
/// 6.2 million steps of the batch: on the test machine's card about 9 to 15 hours (not yet run to its end); an
/// overnight run by hand.
#[test]
#[ignore]
fn whole_test_n20_three_primes() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let n = 20;
    let q = Integer::from(23_068_673u32);
    let bs = [38u64, 58];
    for &b in &bs {
        assert!(card_takes(GFermat, b, n) && card_primes(GFermat, b, n) == Some(3));
        assert_eq!(Integer::from(b).pow_mod(&Integer::from(1u32 << n), &q).unwrap(), Integer::from(&q - 1u32), "q divides N");
    }
    let bits = bs.iter().map(|&b| u64::from(GFermat.value(b, n).significant_bits())).max().unwrap();
    let (t, l) = kt_gpu::base::card_blocks(bits);
    let mut ch = CardChain::new(&mut c, GFermat, &bs, n, 2, l).unwrap();
    let mut w = Watch { ch: &mut ch, total: t * l, last_end: 0, at_end: vec![None; 2] };
    let start = std::time::Instant::now();
    let got = kt_core::vsq::base::fermat_with(&mut w).unwrap();
    for (i, &b) in bs.iter().enumerate() {
        let (prime, st) = &got[i];
        assert!(!prime, "b = {b}: composite");
        assert_eq!((st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks), (1, 0, 0), "b = {b}");
        let r = w.at_end[i].clone().expect("the residue after the last block");
        let e = (GFermat.value(b, n) - 1u32) % Integer::from(&q - 1u32);
        let want = Integer::from(3u32).pow_mod(&e, &q).unwrap();
        assert_eq!(r % &q, want, "b = {b}: 3^(N-1) mod N, reduced mod q");
    }
    println!("n = 20, b = 38 and 58 on three primes: checks passed, residues right mod q; {:.0} s", start.elapsed().as_secs_f64());
}

/// Whole checked tests on the three-prime path at small sizes: n = 13 to 16, both members, small b (b^(2^n) + 1 for
/// b = 4 and 6, the other for b = 4 and 5), run on three primes although two would do (the test hook
/// `CardChain::new_three`). Each check passes, and the residue after the last block, 3^(N−1) mod N, and the
/// verdict equal GMP's (computed on other threads meanwhile).
#[test]
fn whole_tests_three_primes_n13_to_16() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let start = std::time::Instant::now();
    let mut cases = Vec::new();
    for n in 13..=16u32 {
        cases.push((GFermat, n, vec![4u64, 6]));
        cases.push((CycloPlus, n, vec![4u64, 5]));
    }
    // GMP's residues, on other threads while the card works.
    let refs: Vec<std::thread::JoinHandle<Vec<Integer>>> = cases
        .iter()
        .map(|(m, n, bs)| {
            let (m, n, bs) = (*m, *n, bs.clone());
            std::thread::spawn(move || {
                bs.iter()
                    .map(|&b| {
                        let v = m.value(b, n);
                        Integer::from(3u32).pow_mod(&Integer::from(&v - 1u32), &v).unwrap()
                    })
                    .collect()
            })
        })
        .collect();
    let mut got = Vec::new();
    for (m, n, bs) in &cases {
        let bits = bs.iter().map(|&b| u64::from(m.value(b, *n).significant_bits())).max().unwrap();
        let (t, l) = kt_gpu::base::card_blocks(bits);
        let mut ch = CardChain::new_three(&mut c, *m, bs, *n, bs.len(), l).unwrap();
        assert_eq!(ch.primes(), 3);
        let mut w = Watch { ch: &mut ch, total: t * l, last_end: 0, at_end: vec![None; bs.len()] };
        let out = kt_core::vsq::base::fermat_with(&mut w).unwrap();
        got.push((out, w.at_end.clone()));
    }
    for (((m, n, bs), (out, ends)), r) in cases.iter().zip(got).zip(refs) {
        let want = r.join().unwrap();
        for (i, &b) in bs.iter().enumerate() {
            let (prime, st) = &out[i];
            assert_eq!((st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks), (1, 0, 0), "{m:?} n {n} b {b}");
            assert_eq!(ends[i].as_ref().unwrap(), &want[i], "{m:?} n {n} b {b}: the residue");
            assert_eq!(*prime, want[i] == 1u32, "{m:?} n {n} b {b}: the verdict");
        }
    }
    println!("16 whole tests on three primes at n = 13 to 16 equal to GMP; {:.0} s", start.elapsed().as_secs_f64());
}

/// The first steps of real tests at n = 20 to 23 on three primes (n = 20 and 22: b^(2^n) + 1 with b = 4; n = 21
/// and 23: the other member with b = 5): from 1, the chain over the top 2,000 bits of N − 1 (x ← x²·3^bit), as the
/// test's first block runs it, equals GMP's 3^e mod N for e those bits, with no flag. (A whole test at these n
/// takes hours: `whole_test_n20_three_primes`.) Some minutes per n, most of it GMP; run by hand.
#[test]
#[ignore]
fn first_steps_at_n20_to_23() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let steps = 2000u64;
    let cases = [(GFermat, 20u32, 4u64), (CycloPlus, 21, 5), (GFermat, 22, 4), (CycloPlus, 23, 5)];
    let refs: Vec<std::thread::JoinHandle<Integer>> = cases
        .iter()
        .map(|&(m, n, b)| {
            std::thread::spawn(move || {
                let v = m.value(b, n);
                let e = Integer::from(&v - 1u32);
                let top = e.significant_bits() - steps as u32;
                Integer::from(3u32).pow_mod(&Integer::from(&e >> top), &v).unwrap()
            })
        })
        .collect();
    for (&(m, n, b), r) in cases.iter().zip(refs) {
        let t0 = std::time::Instant::now();
        let mut ch = CardChain::new(&mut c, m, &[b], n, 1, 2048).unwrap();
        assert_eq!(ch.primes(), 3);
        let e = Integer::from(ch.modulus(0) - 1u32);
        let bits = u64::from(e.significant_bits());
        ch.set_one(0).unwrap();
        ch.steps(0..steps, &|_, i| e.get_bit((bits - 1 - i) as u32)).unwrap();
        assert!(!ch.failed(0).unwrap(), "{m:?} n {n}: flagged");
        let got = ch.get(0).unwrap();
        let card_s = t0.elapsed().as_secs_f64();
        assert_eq!(got, r.join().unwrap(), "{m:?} n {n} b {b}: {steps} steps");
        println!("{m:?} n {n} b {b}: {steps} steps equal to GMP (card {card_s:.0} s)");
    }
}

/// n = 13 with b at the card's two-prime limit (b^8192 + 1, 204,373 bits): the whole checked test on the card gives GMP's
/// verdict with its check passed, and the card's chain over the bits of N − 1 from 1 ends at GMP's residue
/// 3^(N−1) mod N. In the same batch a lane with b = 4 (whose GMP retest is cheap) gets a wrong digit late in its
/// chain: its check fails, it is tested again with GMP, and the lane at the limit is untouched. GMP's reference for
/// the limit runs on its own thread meanwhile (about four minutes on the test machine).
#[test]
fn whole_test_at_the_limit_n13() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let n = 13;
    let lim = two_prime_limit(GFermat, n).unwrap();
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

/// Whole checked tests of the −1 member on the card, each in a batch of its own: per case whether the check passed
/// and the residue after the last block (3^(N−1) mod N), against GMP's residue computed on other threads meanwhile.
/// `three`: on three primes even where two would do.
fn whole_minus(cases: &[(u32, Vec<u64>, bool)]) {
    let Some(mut c) = card() else { return };
    let start = std::time::Instant::now();
    let refs: Vec<Vec<std::thread::JoinHandle<Integer>>> = cases
        .iter()
        .map(|(n, bs, _)| {
            bs.iter()
                .map(|&b| {
                    let n = *n;
                    std::thread::spawn(move || {
                        let v = CycloMinus.value(b, n);
                        Integer::from(3u32).pow_mod(&Integer::from(&v - 1u32), &v).unwrap()
                    })
                })
                .collect()
        })
        .collect();
    let mut got = Vec::new();
    for (n, bs, three) in cases {
        let bits = bs.iter().map(|&b| u64::from(CycloMinus.value(b, *n).significant_bits())).max().unwrap();
        let (t, l) = kt_gpu::base::card_blocks(bits);
        let mut ch = if *three {
            CardChain::new_three(&mut c, CycloMinus, bs, *n, bs.len(), l).unwrap()
        } else {
            CardChain::new(&mut c, CycloMinus, bs, *n, bs.len(), l).unwrap()
        };
        let primes = ch.primes();
        let mut w = Watch { ch: &mut ch, total: t * l, last_end: 0, at_end: vec![None; bs.len()] };
        let out = kt_core::vsq::base::fermat_with(&mut w).unwrap();
        got.push((out, w.at_end.clone(), primes));
    }
    for (((n, bs, _), (out, ends, primes)), r) in cases.iter().zip(got).zip(refs) {
        for (i, (&b, r)) in bs.iter().zip(r).enumerate() {
            let want = r.join().unwrap();
            let (prime, st) = &out[i];
            assert_eq!((st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks), (1, 0, 0), "n {n} b {b}");
            assert_eq!(ends[i].as_ref().unwrap(), &want, "n {n} b {b}: the residue");
            assert_eq!(*prime, want == 1u32, "n {n} b {b}: the verdict");
            println!("N- n {n} b {b} ({primes} primes): check passed, residue and verdict ({prime}) equal to GMP's");
        }
    }
    println!("{:.0} s", start.elapsed().as_secs_f64());
}

/// The −1 member, whole checked tests on the card at n = 11 to 13: small b on three primes (forced) and on two, and at
/// n = 11 and 12 the top of both paths (the two-prime limit, and b = 2^31 − 1 on three primes). Residues and
/// verdicts equal GMP's. About a minute, most of it GMP at n = 12, b = 2^31 − 1.
#[test]
fn whole_tests_minus_n11_to_13() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let mut cases = Vec::new();
    for n in 11..=13u32 {
        cases.push((n, vec![6u64, 7], true));
        cases.push((n, vec![10u64, 11], false));
    }
    for n in [11u32, 12] {
        cases.push((n, vec![two_prime_limit(CycloMinus, n).unwrap()], false));
        cases.push((n, vec![B_LIMIT - 1], false));
    }
    whole_minus(&cases);
}

/// [`whole_tests_minus_n11_to_13`] at the limits of n = 13 (two-prime limit 24,504,680 and 2^31 − 1, about 200,000
/// and 254,000 bits): GMP's references take about five minutes here. Run by hand.
#[test]
#[ignore]
fn whole_tests_minus_n13_limits() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    whole_minus(&[(13, vec![two_prime_limit(CycloMinus, 13).unwrap()], false), (13, vec![B_LIMIT - 1], false)]);
}

/// Tests per second of the −1 member, card against processor (unregistered timing): at n = 12 and 14 with b from
/// 100,000, the card's whole checked tests in one batch of the arithmetic's size, and GMP's Fermat tests (the
/// processor's only test of this member) of one b per thread, all at once. Prints the rates. Most
/// of it GMP at n = 14 (28 minutes in all here); run by hand with nothing else loading the card or the processor.
#[test]
#[ignore]
fn minus_timing() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    for n in [12u32, 14] {
        let batch = kt_gpu::base::base_arith(n).unwrap().batch;
        let bs: Vec<u64> = (0..batch as u64).map(|i| 100_000 + i).collect();
        let t = std::time::Instant::now();
        let got = fermat_checked_card(&mut c, CycloMinus, &bs, n, batch).unwrap();
        let card_rate = bs.len() as f64 / t.elapsed().as_secs_f64();
        assert!(got.iter().all(|(_, st)| st.gerbicz_failures == 0 && st.fft_fallbacks == 0));
        let threads = rayon::current_num_threads();
        let some: Vec<u64> = bs.iter().copied().take(threads.max(1)).collect();
        let t = std::time::Instant::now();
        let want = gmp_verdicts(CycloMinus, n, &some);
        let cpu_rate = some.len() as f64 / t.elapsed().as_secs_f64();
        for (i, w) in want.iter().enumerate() {
            assert_eq!(got[i].0, *w, "n {n} b {}", some[i]);
        }
        let digits = kt_core::kind::base::digits_of(&CycloMinus.value(bs[0], n));
        println!(
            "TIMING N- n {n} b from 100000 ({digits} digits): card {card_rate:.2} tests/s (batch {batch}), processor GMP \
             {cpu_rate:.2} tests/s ({threads} threads, {} tests); ratio {:.1}",
            some.len(),
            card_rate / cpu_rate
        );
    }
}

/// The −1 member's chain at n = 11 to 13 against GMP after every step, in a short form of [`chain_matches_gmp`]:
/// one batch on two primes (b from 4 up to the two-prime limit) and one on three (b above it, up to 2^31 − 1), random
/// residues and N − 1, 0, 1, factor 3 at random. Seconds; the quick check of the new fold.
#[test]
fn minus_steps_match_gmp_quick() {
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(mut c) = card() else { return };
    let mut rng = Rng(23);
    for n in 11..=13u32 {
        let two = two_prime_limit(CycloMinus, n).unwrap();
        for (bs, primes) in [(vec![two, two - 1, 4, 5, 1000, 65_537], 2), (vec![two + 1, B_LIMIT - 1, B_LIMIT - 2, 1 << 30], 3)] {
            let mut ch = CardChain::new(&mut c, CycloMinus, &bs, n, bs.len(), 64).unwrap();
            assert_eq!(ch.primes(), primes);
            let mut xs: Vec<Integer> = (0..bs.len()).map(|l| rng.below(ch.modulus(l))).collect();
            xs[0] = Integer::from(ch.modulus(0) - 1u32);
            xs[1] = Integer::new();
            xs[2] = Integer::from(1u32);
            for (l, x) in xs.iter().enumerate() {
                ch.set(l, x).unwrap();
            }
            for s in 0..6u64 {
                let pattern: Vec<bool> = (0..bs.len()).map(|_| rng.next() & 1 == 1).collect();
                ch.steps(s..s + 1, &|l, _| pattern[l]).unwrap();
                for l in 0..bs.len() {
                    xs[l] = step_gmp(&xs[l], ch.modulus(l), pattern[l]);
                    assert!(!ch.failed(l).unwrap(), "n {n} b {} step {s}: flagged", bs[l]);
                    assert_eq!(ch.get(l).unwrap(), xs[l], "n {n} b {} step {s}", bs[l]);
                }
            }
        }
    }
}

/// A test of one number (the −1 member of cyclo after a proved +1 member) loads a chain of one lane, not a whole
/// batch of copies of it; a part-filled batch (0.8.0) the least of the fixed lane counts that holds it; a call of
/// more than a batch ends with its remainder's lanes. The verdicts are GMP's. Every remainder from 1 to 70 then
/// builds no kernels beyond those of the lane counts already used (at most four counts per batch).
#[test]
fn one_number_one_lane() {
    use kt_core::device::BaseDevice;
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(c) = card() else { return };
    let dev = kt_gpu::base::BaseCardDevice::new(c).with_batch(11, 64);
    let many: Vec<u64> = (61_900..61_970).collect();
    for (bs, lanes) in [(vec![947u64], 1), (vec![61_932, 61_933], 8), ((61_932..61_937).collect(), 8), (many.clone(), 8), (many[..20].to_vec(), 64)] {
        let got = dev.fermat(CycloMinus, &bs, 11).unwrap();
        assert_eq!(got.iter().map(|g| g.0).collect::<Vec<_>>(), gmp_verdicts(CycloMinus, 11, &bs), "{bs:?}");
        assert_eq!(dev.chain_batch(), Some(lanes), "{bs:?}");
    }
    let built = dev.compiles();
    for count in 1..=many.len() {
        dev.fermat(CycloMinus, &many[..count], 11).unwrap();
        assert!(dev.chain_batch().is_some_and(|l| [1, 8, 64].contains(&l)), "{count} numbers: {:?} lanes", dev.chain_batch());
    }
    assert_eq!(dev.compiles(), built, "remainders 1 to 70 build nothing new");
}

/// A part batch on three primes (0.8.0): five b above the two-prime limit at n = 11 in a batch of 64 load a chain of
/// eight lanes on three primes; the verdicts are GMP's.
#[test]
fn part_batch_on_three_primes() {
    use kt_core::device::BaseDevice;
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let Some(c) = card() else { return };
    let dev = kt_gpu::base::BaseCardDevice::new(c).with_batch(11, 64);
    for member in [GFermat, CycloMinus] {
        let Some(two) = two_prime_limit(member, 11) else { continue };
        let bs: Vec<u64> = (two + 1..).filter(|&b| card_takes(member, b, 11)).take(5).collect();
        assert!(bs.iter().all(|&b| card_primes(member, b, 11) == Some(3)), "{member:?} {bs:?}");
        let got = dev.fermat(member, &bs, 11).unwrap();
        assert_eq!(got.iter().map(|g| g.0).collect::<Vec<_>>(), gmp_verdicts(member, 11, &bs), "{member:?} {bs:?}");
        assert_eq!(dev.chain_batch(), Some(8), "{member:?}");
    }
}
