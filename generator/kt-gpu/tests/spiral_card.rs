//! The base-z path on the card (`kt_gpu::spiral`): gspiral, gspiral-mirror and espiral modulo N through the ring
//! Z[T]/(T^n + 1) or Z[T]/(T^n − T^(n/2) + 1) with T = z^m. The card's kernels against the plain model word for word
//! (the bound's largest digits, alternating and random digits, every kind, short and long transforms); steps against
//! GMP; whole checked tests against GMP's verdicts on primes and composites of each kind; injected and systematic
//! faults; refusals; the routing of the card's general device. Tests that need a card skip themselves when none is
//! found; they run one at a time.

use kt_core::device::GeneralDevice;
use kt_core::kind::spiral::{SpiralParams, ESPIRAL, GMULT, GSPIRAL, GSPIRAL_MIRROR};
use kt_gpu::card::{devices, Card};
use kt_gpu::general::{DigitFault, GeneralCardDevice, PowerJob, Systematic, MIN_BITS};
use kt_gpu::spiral::{
    cap_memory_for_tests, fermat_batch, power_checked_spiral_conv, ConvFault, lane, model_step, plan, plan_for, power_checked_spiral, power_checked_spiral_systematic, power_checked_spiral_with,
    spiral_memory, spiral_numbers_run, spiral_numbers_searched, takes, Kind, Lane, SpiralChain, SpiralShape, STOP_AFTER,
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

fn sh(kind: Kind, l: u32, a: i64, b: i64) -> SpiralShape {
    SpiralShape { kind, l, a, b }
}

/// The shape, or the next with a raised by 2 (the parity kept), whose π' is primitive: for L of 2^14 and more a
/// prime p ≡ 1 (mod 4L) divides both coordinates of π' often (about (L/p)² of the time).
fn prim(mut s: SpiralShape) -> SpiralShape {
    loop {
        let g = s.generator();
        if Integer::from(g.0.gcd_ref(&g.1)) == 1u32 {
            return s;
        }
        s.a += 2;
    }
}

fn gmp_pow(n: &Integer, a: u64, e: &Integer) -> Integer {
    Integer::from(a).pow_mod(e, n).unwrap()
}

/// The card's step against the model, word for word, for the lane twice (lane 1 always with the factor): from every
/// digit h, from alternating ±h and from random digits, three steps.
fn word_for_word(card: &Card, ln: &Lane, rng: &mut Rng, steps: u64) {
    let len = ln.transform_len();
    let mut ch = SpiralChain::with_lanes(card, vec![ln.clone(), ln.clone()], len, 2, 64).unwrap();
    let h = ln.step().h as i64;
    let n = ln.n();
    let starts: Vec<Vec<i64>> = vec![
        vec![h; n],
        (0..n).map(|i| if i % 2 == 0 { h } else { -h }).collect(),
        (0..n).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect(),
    ];
    for x in &starts {
        ch.set_digits(0, x).unwrap();
        ch.set_digits(1, x).unwrap();
        let mut want = (x.clone(), x.clone());
        for step in 0..steps {
            ch.run(step..step + 1, &|lane, _| lane == 1 || step == 1).unwrap();
            let (a, fa) = model_step(ln, &want.0, if step == 1 { ln.g() } else { 1 });
            let (b, fb) = model_step(ln, &want.1, ln.g());
            assert!(!fa && !fb, "{:?}: the model flags inside the bound", ln.shape);
            assert_eq!(ch.digits(0).unwrap(), a, "{:?} m = {} len {len} step {step} lane 0", ln.shape, ln.m);
            assert_eq!(ch.digits(1).unwrap(), b, "{:?} m = {} len {len} step {step} lane 1", ln.shape, ln.m);
            assert!(!ch.flagged(0) && !ch.flagged(1));
            want = (a, b);
        }
    }
    // Past the bound, flagged values included: lane 0 from random digits with every fifth at ±(2^30 − 1) (the square
    // still exact on the card), lane 1 from random digits; two steps. Every word and both flags as the model's.
    let wild: Vec<i64> = (0..n).map(|i| if i % 5 == 0 { if i % 10 == 0 { (1 << 30) - 1 } else { 1 - (1 << 30) } } else { (rng.next() % (2 * h as u64 + 1)) as i64 - h }).collect();
    let tame: Vec<i64> = (0..n).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect();
    ch.set_digits_unchecked(0, &wild.iter().map(|&v| v as i32).collect::<Vec<i32>>()).unwrap();
    ch.set_digits(1, &tame).unwrap();
    let mut want = (wild, tame);
    let mut flag0 = false;
    for step in 0..2u64 {
        ch.run(step..step + 1, &|lane, _| lane == 1).unwrap();
        let (a, fa) = model_step(ln, &want.0, 1);
        let (b, fb) = model_step(ln, &want.1, ln.g());
        flag0 |= fa;
        assert!(!fb);
        assert_eq!(ch.digits(0).unwrap(), a, "{:?} m = {} len {len} step {step}: past the bound", ln.shape, ln.m);
        assert_eq!(ch.digits(1).unwrap(), b, "{:?} m = {} len {len} step {step}: beside a lane past the bound", ln.shape, ln.m);
        assert_eq!((ch.flagged(0), ch.flagged(1)), (flag0, false), "{:?} step {step}: flags", ln.shape);
        // A flagged lane's digits are void (they may pass P3, where the transform no longer reads them exactly).
        if flag0 {
            break;
        }
        want = (a, b);
    }
}

/// The fallback is narrow: with the card's memory capped (a test hook) so that the short spiral numbers fit and the
/// long ones do not, a mixed `fermat3` call (short and long spiral numbers, gmult, a number of no kind) answers every
/// number as GMP does: the short ones on the base-z path, the long ones and the rest on the general engine (each
/// checked there: one Gerbicz–Li check, no fallback), none on the processor.
#[test]
fn narrow_fallback() {
    struct Uncap;
    impl Drop for Uncap {
        fn drop(&mut self) {
            cap_memory_for_tests(0);
        }
    }
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let short: Vec<Integer> = row(Kind::Spiral, 16, 118, 250, 4).into_iter().filter(|n| takes(n, 3)).collect();
    let long: Vec<Integer> = row(Kind::Spiral, 1024, 121, 32_767, 4).into_iter().filter(|n| takes(n, 3)).collect();
    assert!(short.len() >= 3 && long.len() >= 3);
    let len_of = |n: &Integer| plan_for(n, 3).unwrap().transform_len();
    let ls = short.iter().map(len_of).max().unwrap();
    let ll = long.iter().map(len_of).min().unwrap();
    let cap = spiral_memory(ls, 32, 8, 64);
    assert!(cap < spiral_memory(ll, 1, 1, 1), "lengths {ls} and {ll}");
    let mut ns = Vec::new();
    for i in 0..3 {
        ns.push(short[i].clone());
        ns.push(long[i].clone());
    }
    ns.push(GMULT.value(&SpiralParams { l: 16, a: 251, b: 104, j: 3 }));
    ns.push((Integer::from(1) << 300u32) + 157u32);
    let _u = Uncap;
    cap_memory_for_tests(cap);
    let before = spiral_numbers_run();
    let got = dev.fermat3(&ns).unwrap();
    assert_eq!(spiral_numbers_run() - before, 3, "only the short numbers on the base-z path");
    for (n, (prp, st)) in ns.iter().zip(&got) {
        assert_eq!(*prp, gmp_pow(n, 3, &Integer::from(n - 1u32)) == 1u32, "{} bits", n.significant_bits());
        assert_eq!((st.gerbicz_checks, st.gerbicz_failures, st.fft_fallbacks), (1, 0, 0), "{} bits: checked on the card", n.significant_bits());
    }
    println!("lengths {ls} (fits) and {ll} (does not) under a cap of {cap} bytes: every number answered on the card");
}

/// The cost of recognising numbers the path does not take: gmult numbers (j = 3, about 80 to 320 digits) and random
/// odd numbers of 300 to 1,500 bits, one after another; none taken, and the time per number below 0.25 ms (the
/// earlier search, which factored every candidate norm, took about 0.4 ms here; a regression to that or to tens of
/// milliseconds breaks it).
#[test]
fn recognition_is_cheap() {
    let _g = lock();
    let mut ns = Vec::new();
    for l in [16u32, 32, 64] {
        for a in 250..290 {
            ns.push(GMULT.value(&SpiralParams { l, a, b: 104, j: 3 }));
        }
    }
    let mut rng = Rng(21);
    for bits in (300..1500).step_by(30) {
        let words: Vec<u64> = (0..bits / 64 + 1).map(|_| rng.next()).collect();
        ns.push(Integer::from_digits(&words, rug::integer::Order::Lsf).keep_bits(bits) | 1u32);
    }
    assert!(!takes(&ns[0], 3));
    let t = Instant::now();
    for n in &ns {
        assert!(!takes(n, 3), "{} bits", n.significant_bits());
    }
    let per = t.elapsed().as_secs_f64() * 1000.0 / ns.len() as f64;
    println!("recognition of {} numbers not taken: {per:.4} ms a number", ns.len());
    assert!(per < 0.25, "{per} ms a number");
    // Numbers that are taken (gspiral, mirror, espiral rows): the time per number, for the note.
    let taken: Vec<Integer> = (0..40).map(|i| sh(Kind::Spiral, 64, 3 + 2 * i, 7).value()).chain((0..40).map(|i| sh(Kind::Eisenstein, 96, 41 + i, 17).value())).collect();
    let t = Instant::now();
    let found = taken.iter().filter(|n| SpiralShape::of(n).is_some()).count();
    println!("recognition of {} spiral numbers ({found} with a primitive π): {:.4} ms a number", taken.len(), t.elapsed().as_secs_f64() * 1000.0 / taken.len() as f64);
}

/// The device's search stops on other kinds: a `fermat3` call of 40 gmult numbers (j = 3) searches only the first
/// [`STOP_AFTER`] for a shape, and answers all as GMP does; a call that opens with three gmult numbers and goes on with
/// spiral numbers searches every number (the count restarts at each shape) and runs the spiral ones on the path.
#[test]
fn search_stops_on_other_kinds() {
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let gm: Vec<Integer> = (250..290).map(|a| GMULT.value(&SpiralParams { l: 16, a, b: 104, j: 3 })).collect();
    let before = spiral_numbers_searched();
    let got = dev.fermat3(&gm).unwrap();
    assert_eq!(spiral_numbers_searched() - before, STOP_AFTER as u64);
    for (n, (prp, _)) in gm.iter().zip(&got) {
        assert_eq!(*prp, gmp_pow(n, 3, &Integer::from(n - 1u32)) == 1u32);
    }
    let mut mix: Vec<Integer> = gm[..3].to_vec();
    let sp = row(Kind::Spiral, 16, 118, 250, 30);
    mix.extend(sp.iter().cloned());
    let (before, ran) = (spiral_numbers_searched(), spiral_numbers_run());
    let got = dev.fermat3(&mix).unwrap();
    assert_eq!(spiral_numbers_searched() - before, mix.len() as u64);
    assert_eq!(spiral_numbers_run() - ran, sp.iter().filter(|n| takes(n, 3)).count() as u64);
    for (n, (prp, _)) in mix.iter().zip(&got) {
        assert_eq!(*prp, gmp_pow(n, 3, &Integer::from(n - 1u32)) == 1u32);
    }
}

/// The shape found from N is canonical: the largest L (the smallest z), whatever was searched before. z = 3 + 7i at
/// L = 64 is also z² = −40 + 42i at L = 32; after numbers of other L (32 among them) the same N gives the same shape.
#[test]
fn shape_is_canonical() {
    let s = sh(Kind::Spiral, 64, 3, 7);
    let n = s.value();
    assert_eq!(sh(Kind::Spiral, 32, -40, 42).value(), n);
    let first = SpiralShape::of(&n).expect("taken");
    assert_eq!(first.l, 64);
    for other in [prim(sh(Kind::Spiral, 32, 41, 43)), sh(Kind::Eisenstein, 96, 41, 17), sh(Kind::Mirror, 8, 1001, 3), prim(sh(Kind::Spiral, 16, 1001, 3)), sh(Kind::Spiral, 32, -40, 42)] {
        assert!(SpiralShape::of(&other.value()).is_some(), "{other:?}");
        assert_eq!(SpiralShape::of(&n), Some(first), "after {other:?}");
    }
}

/// The kernels' flags: digits of about 2^30 (far past h; the square still exact, n·2^60 being far below P/2) in lane 0
/// give the model's flag, and the model's digits word for word, flagged or not; lane 1 beside it, inside the
/// bound, is not flagged and equals the model. A lane of a large β has room to spare and carries such digits without a
/// flag; the lanes of a small β (m = 1 for a small z) must flag.
#[test]
fn flags_match_model() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut lanes = lanes_short();
    let small = [lane(sh(Kind::Spiral, 64, 3, 7), 1, 3).unwrap(), lane(sh(Kind::Eisenstein, 96, 41, 17), 1, 3).unwrap(), lane(sh(Kind::Mirror, 8, 1001, 3), 1, 3).unwrap()];
    lanes.extend(small.iter().cloned());
    let mut flagged = 0;
    for ln in &lanes {
        let len = ln.transform_len();
        let mut ch = SpiralChain::with_lanes(&card, vec![ln.clone(), ln.clone()], len, 2, 64).unwrap();
        let h = ln.step().h as i64;
        let big = (1i64 << 30) - 1;
        let n = ln.n();
        let wild: Vec<i64> = (0..n).map(|i| if i % 3 == 0 { -big } else { big }).collect();
        let tame: Vec<i64> = (0..n).map(|i| if i % 2 == 0 { h } else { -h }).collect();
        ch.set_digits_unchecked(0, &wild.iter().map(|&v| v as i32).collect::<Vec<i32>>()).unwrap();
        ch.set_digits(1, &tame).unwrap();
        ch.run(0..1, &|_, _| false).unwrap();
        let (a, fa) = model_step(ln, &wild, 1);
        let (b, fb) = model_step(ln, &tame, 1);
        assert!(!fb, "{:?}: the model flags inside the bound", ln.shape);
        assert_eq!((ch.flagged(0), ch.flagged(1)), (fa, false), "{:?} m = {}: the card's flags", ln.shape, ln.m);
        // Flagged or not, every word is the model's (the kernel is defined for every input, as the model is).
        assert_eq!(ch.digits(0).unwrap(), a, "{:?} m = {}: digits past the bound (flagged {fa})", ln.shape, ln.m);
        assert_eq!(ch.digits(1).unwrap(), b, "{:?}", ln.shape);
        flagged += usize::from(fa);
        if small.contains(ln) {
            assert!(fa, "{:?} m = 1: a small β must flag digits of 2^30", ln.shape);
        }
    }
    println!("{flagged} of {} lanes flagged digits of 2^30, card and model alike", lanes.len());
}

/// Lanes of every kind at transform lengths from 32 to 2^17: wholly local (up to 2^12), one outer pass (2^13 to
/// 2^15), two (2^17); m from 1 to 8; n a power of two and 3 times one (espiral); bases 3 and 2^32 − 1.
fn lanes_short() -> Vec<Lane> {
    let mut out = Vec::new();
    for (s, g) in [
        (sh(Kind::Spiral, 4, 250_000, 2), 3u64),
        (sh(Kind::Spiral, 64, 3, 7), 3),
        (sh(Kind::Mirror, 256, 123_457, 98_765), u64::from(u32::MAX)),
        (sh(Kind::Eisenstein, 96, 41, 17), 3),
        (sh(Kind::Eisenstein, 384, 300_001, 2), u64::from(u32::MAX)),
        (sh(Kind::Spiral, 1 << 14, 7777, 123), 3),
        (sh(Kind::Eisenstein, 3 << 12, 41, 17), 3),
        (sh(Kind::Mirror, 1 << 16, 1023, 3), 3),
        (sh(Kind::Spiral, 128, 2_000_000_001, 1_000_000_001), 3),
        (sh(Kind::Eisenstein, 256, 1_700_000_011, 900_000_000), 3),
    ] {
        out.push(plan(s, g).unwrap());
    }
    out
}

#[test]
fn card_matches_model_word_for_word() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(1);
    let lanes = lanes_short();
    for ln in &lanes {
        word_for_word(&card, ln, &mut rng, 3);
    }
    let lens: Vec<(usize, u32, u32)> = lanes.iter().map(|x| (x.transform_len(), x.m, x.step().k)).collect();
    println!("lengths, m and K checked: {lens:?}");
    assert!(lens.iter().any(|l| l.0 >= 1 << 17) && lens.iter().any(|l| l.0 <= 1 << 12) && lens.iter().any(|l| l.0 == 1 << 15));
}

/// Word for word at transform lengths 2^20 (gspiral-mirror, about 4.7 million digits) and 2^21 (gspiral, about 9.5
/// million digits): two steps from random digits.
#[test]
fn card_matches_model_long() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(11);
    for s in [sh(Kind::Mirror, 1 << 19, 32_767, 3), sh(Kind::Spiral, 1 << 20, 32_767, 3)] {
        let t = Instant::now();
        let ln = plan(s, 3).unwrap();
        let len = ln.transform_len();
        let mut ch = SpiralChain::with_lanes(&card, vec![ln.clone()], len, 1, 64).unwrap();
        let h = ln.step().h as i64;
        let mut x: Vec<i64> = (0..ln.n()).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect();
        ch.set_digits(0, &x).unwrap();
        for step in 0..2u64 {
            ch.run(step..step + 1, &|_, _| step == 1).unwrap();
            let (want, f) = model_step(&ln, &x, if step == 1 { 3 } else { 1 });
            assert!(!f);
            assert_eq!(ch.digits(0).unwrap(), want, "{s:?} step {step}");
            x = want;
        }
        println!("{s:?}: length {len}, n = {}, K = {}, about {:.2e} digits: equal ({:.1} s)", ln.n(), ln.step().k, f64::from(s.l) * (s.norm_z() as f64).log10(), t.elapsed().as_secs_f64());
    }
}

/// Steps x ← x²·g^bit on the card against GMP for a batch (one length, the lanes' own plans).
fn steps_against_gmp(card: &Card, shapes: &[SpiralShape], bases: &[u64], steps: u64, seed: u64) {
    let lanes: Vec<Lane> = shapes.iter().zip(bases).map(|(s, &g)| plan(*s, g).unwrap()).collect();
    let len = lanes.iter().map(Lane::transform_len).max().unwrap();
    let ns: Vec<Integer> = shapes.iter().map(|s| s.value()).collect();
    let mut ch = SpiralChain::with_lanes(card, lanes, len, shapes.len(), 256).unwrap();
    let mut rng = Rng(seed);
    let xs: Vec<Integer> = ns.iter().map(|n| rng.below(n)).collect();
    for (l, x) in xs.iter().enumerate() {
        ch.put(l, x).unwrap();
        assert_eq!(&ch.value(l).unwrap(), x);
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
        assert!(!ch.flagged(l), "{:?}", shapes[l]);
        assert_eq!(ch.value(l).unwrap(), want, "{:?}", shapes[l]);
    }
}

#[test]
fn steps_against_gmp_mixed_sizes() {
    let _g = lock();
    let Some(card) = card() else { return };
    steps_against_gmp(
        &card,
        &[sh(Kind::Spiral, 64, 3, 7), sh(Kind::Mirror, 256, 123_457, 98_765), sh(Kind::Eisenstein, 96, 41, 17), sh(Kind::Eisenstein, 384, 300_001, 2), sh(Kind::Spiral, 4, 250_000, 2)],
        &[3, 5, 7, 1000, u64::from(u32::MAX)],
        300,
        2,
    );
}

/// 2,000 steps at about 160,000 to 200,000 digits for each kind.
#[test]
fn steps_against_gmp_long() {
    let _g = lock();
    let Some(card) = card() else { return };
    let t = Instant::now();
    let shapes = [prim(sh(Kind::Spiral, 1 << 14, 1_048_575, 5)), prim(sh(Kind::Mirror, 1 << 14, 1_048_573, 7)), prim(sh(Kind::Eisenstein, 3 << 12, 4_194_303, 9))];
    steps_against_gmp(&card, &shapes, &[3, 3, 3], 2000, 5);
    println!("2,000 steps at about 160,000 to 200,000 digits: equal ({:.1} s)", t.elapsed().as_secs_f64());
}

/// Numbers of a kind from a row: (L, b) fixed, a from `a0` on; odd ones only.
fn row(kind: Kind, l: u32, b: i64, a0: i64, count: usize) -> Vec<Integer> {
    let sk = match kind {
        Kind::Spiral => &GSPIRAL,
        Kind::Mirror => &GSPIRAL_MIRROR,
        Kind::Eisenstein => &ESPIRAL,
    };
    (a0..).map(|a| sk.value(&SpiralParams { l, a, b, j: 0 })).filter(|n| n.is_odd()).take(count).collect()
}

/// The first `primes` probable primes of a row (GMP) and the composites met on the way (at most `comps`), of the
/// numbers the path takes (a row's number whose π' is not primitive is a multiple of a square and not taken).
fn primes_of(kind: Kind, l: u32, b: i64, a0: i64, primes: usize, comps: usize) -> (Vec<Integer>, Vec<Integer>) {
    let (mut p, mut c) = (Vec::new(), Vec::new());
    for n in row(kind, l, b, a0, 100_000).into_iter().filter(|n| takes(n, 3)) {
        if n.is_probably_prime(20) != rug::integer::IsPrime::No {
            p.push(n);
            if p.len() >= primes {
                break;
            }
        } else if c.len() < comps {
            c.push(n);
        }
    }
    (p, c)
}

fn verdicts(card: &Card, ns: &[Integer], what: &str) -> usize {
    let got = fermat_batch(card, ns).unwrap();
    let mut primes = 0;
    for (n, o) in ns.iter().zip(&got) {
        let want = gmp_pow(n, 3, &Integer::from(n - 1u32));
        assert_eq!(o.residue, want, "{what}: {} bits", n.significant_bits());
        assert_eq!(o.result, want == 1u32, "{what}");
        assert_eq!((o.stats.gerbicz_checks, o.stats.gerbicz_failures, o.stats.fft_fallbacks), (1, 0, 0), "{what}: checked on the card");
        primes += usize::from(o.result);
    }
    primes
}

/// Whole checked tests: probable primes and composites of each kind from rows of small sizes and of about 1,000 to
/// 1,500 digits, in mixed batches; every verdict and residue equal to GMP's, every number checked on the card.
#[test]
fn verdicts_against_gmp() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut all = Vec::new();
    let mut biggest = (0u32, String::new());
    for (kind, l, b, a0, k) in [
        (Kind::Spiral, 8, 1000, 3000, 4),
        (Kind::Mirror, 8, 1001, 3001, 4),
        (Kind::Eisenstein, 6, 1000, 50_000, 4),
        (Kind::Eisenstein, 8, 1001, 30_000, 4),
        (Kind::Spiral, 64, 118, 250, 3),
        (Kind::Eisenstein, 96, 17, 41, 3),
    ] {
        let (p, c) = primes_of(kind, l, b, a0, k, 3);
        assert_eq!(p.len(), k, "{kind:?} L = {l}");
        all.extend(p);
        all.extend(c);
    }
    let found = verdicts(&card, &all, "small");
    println!("small rows: {found} probable primes of {} numbers, equal to GMP", all.len());
    // About 1,000 to 1,500 digits (GMP finds the primes of a row in some seconds there).
    let t = Instant::now();
    let mut big = Vec::new();
    for (kind, l, b, a0) in [(Kind::Spiral, 128, 123, 7777), (Kind::Mirror, 128, 125, 7777), (Kind::Eisenstein, 192, 117, 7777)] {
        let (p, c) = primes_of(kind, l, b, a0, 1, 2);
        assert_eq!(p.len(), 1);
        let d = p[0].to_string().len() as u32;
        if d > biggest.0 {
            biggest = (d, format!("{kind:?} L = {l}, b = {b}"));
        }
        big.extend(p);
        big.extend(c);
    }
    let found = verdicts(&card, &big, "1,000 digits and more");
    assert_eq!(found, 3);
    println!("rows of 1,000 digits and more: {found} probable primes of {} numbers, equal to GMP; the largest {} digits ({}); {:.1} s", big.len(), biggest.0, biggest.1, t.elapsed().as_secs_f64());
}

/// Edge z on the card against GMP: z = 1 + i, b = 0 and a = 0 (each kind), espiral numbers with 3 dividing N, and
/// |z|² = 5 (gspiral and mirror numbers are then even; Z[ω] has no element of norm 5). Each number is either refused
/// by `takes` (asserted, with GMP showing why where it can) or its card residue equals GMP's.
#[test]
fn edge_z_against_gmp() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut shapes = vec![sh(Kind::Spiral, 128, 1, 1), sh(Kind::Mirror, 128, 1, 1), sh(Kind::Spiral, 256, 1, 1), sh(Kind::Mirror, 64, 1, -1)];
    for kind in [Kind::Spiral, Kind::Mirror, Kind::Eisenstein] {
        let l = if kind == Kind::Eisenstein { 48 } else { 32 };
        for (a, b) in [(7i64, 0i64), (0, 7), (9, 0), (0, 9), (11, 0), (0, 11), (-7, 0), (0, -9)] {
            shapes.push(sh(kind, l, a, b));
        }
    }
    // 3 | N needs z^L ≡ the unit modulo 1 − ω, so an odd L (L = 3; with an even L, z^L is 0 or 1 there and N is
    // never a multiple of 3).
    let mut three = 0;
    'outer: for a in 2000..4000i64 {
        for b in [1i64, 2, 5] {
            assert!(!sh(Kind::Eisenstein, 48, a, b).value().is_divisible_u(3));
            let s = sh(Kind::Eisenstein, 3, a, b);
            if s.value().is_divisible_u(3) {
                shapes.push(s);
                three += 1;
                if three >= 3 {
                    break 'outer;
                }
            }
        }
    }
    assert_eq!(three, 3);
    for (a, b) in [(2i64, 1i64), (1, 2), (-2, 1), (2, -1)] {
        for kind in [Kind::Spiral, Kind::Mirror] {
            let s = sh(kind, 64, a, b);
            assert!(s.value().is_even() && !takes(&s.value(), 3), "{s:?}");
        }
    }
    let (mut taken, mut refused) = (Vec::new(), Vec::new());
    for s in shapes {
        let n = s.value();
        if takes(&n, 3) {
            taken.push((s, n));
        } else {
            // A refusal: N even, a multiple of 3 or of a square (π' not primitive), or below the floor.
            let g = s.generator();
            let prim = Integer::from(g.0.gcd_ref(&g.1)) == 1u32;
            assert!(n.is_even() || n.is_divisible_u(3) || !prim || n.significant_bits() < MIN_BITS || plan_for(&n, 3).is_none(), "{s:?}");
            refused.push(s);
        }
    }
    let jobs: Vec<PowerJob> = taken.iter().map(|(_, n)| PowerJob { n: n.clone(), a: 3, e: Integer::from(n - 1u32) }).collect();
    let got = power_checked_spiral(&card, &jobs, jobs.len()).unwrap();
    for ((s, n), p) in taken.iter().zip(&got) {
        assert_eq!(p.residue, gmp_pow(n, 3, &Integer::from(n - 1u32)), "{s:?}");
        // A base sharing a factor with N (3 | N) is decided by GMP on the processor; every other number on the card.
        let want = if n.is_divisible_u(3) { (0, 0, 1) } else { (1, 0, 0) };
        assert_eq!((p.stats.gerbicz_checks, p.stats.gerbicz_failures, p.stats.fft_fallbacks), want, "{s:?}");
    }
    println!("edge z: {} taken and equal to GMP, {} refused by takes", taken.len(), refused.len());
    assert!(taken.iter().any(|(s, _)| s.a.abs() == 1 && s.b.abs() == 1) || refused.iter().any(|s| s.a.abs() == 1 && s.b.abs() == 1));
}

/// Composite verdicts end to end at about 10,000 to 20,000 digits: for each kind, the first composites of a row that
/// the path takes; the card's residue equals GMP's 3^(N−1) mod N and the verdict is composite.
#[test]
fn composites_large_against_gmp() {
    let _g = lock();
    let Some(card) = card() else { return };
    for (kind, l, a0, b) in [(Kind::Spiral, 2048, 1001, 3), (Kind::Mirror, 2048, 1001, 5), (Kind::Eisenstein, 1536, 10_000, 7)] {
        let ns: Vec<Integer> = row(kind, l, b, a0, 40).into_iter().filter(|n| takes(n, 3)).take(3).collect();
        assert_eq!(ns.len(), 3, "{kind:?}");
        let t = Instant::now();
        let got = fermat_batch(&card, &ns).unwrap();
        for (n, o) in ns.iter().zip(&got) {
            let digits = n.to_string_radix(10).len();
            assert!((10_000..=20_000).contains(&digits), "{kind:?}: {digits} digits");
            let want = gmp_pow(n, 3, &Integer::from(n - 1u32));
            assert_eq!(o.residue, want, "{kind:?} {digits} digits");
            assert_eq!(o.result, want == 1u32);
            assert!(!o.result, "{kind:?} {digits} digits: expected a composite");
            assert_eq!((o.stats.gerbicz_checks, o.stats.gerbicz_failures, o.stats.fft_fallbacks), (1, 0, 0));
        }
        println!("{kind:?} L = {l}: 3 composites of about {} digits equal to GMP ({:.1} s)", ns[0].to_string_radix(10).len(), t.elapsed().as_secs_f64());
    }
}

/// Base 2^32 − 1 with β of norm near the 63-bit quotient limit: the largest such β the bound accepts (searched from
/// Norm β about 2^62 down), its model's steps against GMP (through the lane's conversions) and the card against the
/// model word for word.
#[test]
fn base_2_32_with_large_beta() {
    let _g = lock();
    let g = u64::from(u32::MAX);
    let mut found = Vec::new();
    for kind in [Kind::Spiral, Kind::Mirror, Kind::Eisenstein] {
        let l = if kind == Kind::Eisenstein { 48 } else { 32 };
        let mut got = None;
        for e in (40..=62u32).rev() {
            let a = (2f64.powf(f64::from(e) / 2.0)) as i64 | 1;
            let s = prim(sh(kind, l, a, if kind == Kind::Eisenstein { 2 } else { 1 }));
            if let Some(ln) = lane(s, 1, g) {
                got = Some((e, ln));
                break;
            }
        }
        let (e, ln) = got.unwrap_or_else(|| panic!("{kind:?}: no β takes base 2^32 − 1"));
        println!("{kind:?}: base 2^32 − 1 taken with Norm β about 2^{e} (K = {})", ln.step().k);
        assert!(e >= 44, "{kind:?}: only up to 2^{e}");
        assert!(lane(prim(sh(kind, l, (2f64.powf(f64::from(e + 2) / 2.0)) as i64 | 1, if kind == Kind::Eisenstein { 2 } else { 1 })), 1, g).is_none());
        found.push(ln);
    }
    let mut rng = Rng(77);
    for ln in &found {
        let conv = kt_gpu::spiral::Conv::new(ln, None).unwrap();
        let h = ln.step().h as i64;
        let mut x: Vec<i64> = (0..ln.n()).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect();
        for step in 0..4u64 {
            let f = if step % 2 == 1 { g } else { 1 };
            let (y, flag) = model_step(ln, &x, f);
            assert!(!flag);
            let want = Integer::from(conv.get(&x).square_ref()) * f % &conv.n;
            assert_eq!(conv.get(&y), want, "{:?} step {step}", ln.shape);
            x = y;
        }
    }
    let Some(card) = card() else { return };
    for ln in &found {
        word_for_word(&card, ln, &mut rng, 4);
    }
}

/// Word for word at transform length 2^22 (gspiral, about 19 million digits): two steps from random digits.
#[test]
fn card_matches_model_2_22() {
    let _g = lock();
    let Some(card) = card() else { return };
    let mut rng = Rng(23);
    let s = sh(Kind::Spiral, 1 << 21, 32_767, 3);
    let t = Instant::now();
    let ln = plan(s, 3).unwrap();
    let len = ln.transform_len();
    assert_eq!(len, 1 << 22);
    let mut ch = SpiralChain::with_lanes(&card, vec![ln.clone()], len, 1, 64).unwrap();
    let h = ln.step().h as i64;
    let mut x: Vec<i64> = (0..ln.n()).map(|_| (rng.next() % (2 * h as u64 + 1)) as i64 - h).collect();
    ch.set_digits(0, &x).unwrap();
    for step in 0..2u64 {
        ch.run(step..step + 1, &|_, _| step == 1).unwrap();
        let (want, f) = model_step(&ln, &x, if step == 1 { 3 } else { 1 });
        assert!(!f);
        assert_eq!(ch.digits(0).unwrap(), want, "step {step}");
        x = want;
    }
    println!("{s:?}: length {len}, n = {}, K = {}: equal ({:.1} s)", ln.n(), ln.step().k, t.elapsed().as_secs_f64());
}

/// Injected faults: a digit changed by +1, by −5 and by 2^30 in mid-chain, each in one lane of a batch of two: the
/// check fails or the kernels flag it, the number takes GMP's residue, the other lane is checked on the card.
#[test]
fn faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ns = [sh(Kind::Spiral, 512, 7777, 123).value(), sh(Kind::Eisenstein, 384, 300_001, 2).value()];
    let jobs: Vec<PowerJob> = ns.iter().map(|n| PowerJob { n: n.clone(), a: 3, e: Integer::from(n - 1u32) }).collect();
    for (lane, step, digit, delta) in [(0usize, 500u64, 7usize, 1i64), (1, 900, 3, -5), (0, 1200, 0, 1 << 30), (1, 2000, 100, 1 << 30)] {
        let got = power_checked_spiral_with(&card, &jobs, 2, Some(DigitFault { lane, step, digit, delta })).unwrap();
        for (l, (n, p)) in ns.iter().zip(&got).enumerate() {
            assert_eq!(p.residue, gmp_pow(n, 3, &Integer::from(n - 1u32)), "lane {l}");
            if l == lane {
                assert_eq!(p.stats.gerbicz_failures + p.stats.fft_fallbacks, 1, "fault {delta} at step {step}: {:?}", p.stats);
            } else {
                assert_eq!((p.stats.gerbicz_checks, p.stats.gerbicz_failures, p.stats.fft_fallbacks), (1, 0, 0));
            }
        }
        println!("fault {delta:+} in lane {lane} at step {step}: {:?}", got[lane].stats);
    }
}

/// Wrong conversions in one lane of a batch of two: ι one more (`get` reads wrong values) and β with its first
/// coordinate one more (`get` and `set` both wrong). The check fails or the conversion refuses in that lane (the
/// counts show it), the other lane is checked on the card, and every residue is GMP's.
#[test]
fn conversion_faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let ns = [sh(Kind::Spiral, 512, 7777, 123).value(), sh(Kind::Eisenstein, 384, 300_001, 2).value()];
    let jobs: Vec<PowerJob> = ns.iter().map(|n| PowerJob { n: n.clone(), a: 3, e: Integer::from(n - 1u32) }).collect();
    for (lane, f) in [(0usize, ConvFault::Iota), (1, ConvFault::Iota), (0, ConvFault::Beta), (1, ConvFault::Beta)] {
        let got = power_checked_spiral_conv(&card, &jobs, 2, lane, f).unwrap();
        for (l, (n, p)) in ns.iter().zip(&got).enumerate() {
            assert_eq!(p.residue, gmp_pow(n, 3, &Integer::from(n - 1u32)), "{f:?} in lane {lane}: lane {l}");
            if l == lane {
                assert!(p.stats.gerbicz_failures + p.stats.fft_fallbacks >= 1, "{f:?} in lane {lane}: {:?}", p.stats);
            } else {
                assert_eq!((p.stats.gerbicz_checks, p.stats.gerbicz_failures, p.stats.fft_fallbacks), (1, 0, 0), "{f:?}: lane {l}");
            }
        }
        println!("{f:?} in lane {lane}: {:?}", got[lane].stats);
    }
}

/// Systematic faults (the same at every step of one lane, chain and check alike: a digit negated, or the factor
/// replaced by another base) at the smallest accepted size (about 64 bits) and a larger one: one failed check in
/// that lane, none in the other, every residue GMP's.
#[test]
fn systematic_faults_are_caught() {
    let _g = lock();
    let Some(card) = card() else { return };
    let small = (200..).map(|a| sh(Kind::Spiral, 4, a, 2)).find(|s| s.value().significant_bits() >= MIN_BITS && takes(&s.value(), 3)).unwrap();
    assert!(small.value().significant_bits() <= MIN_BITS + 2);
    let small_e = (200..).map(|a| sh(Kind::Eisenstein, 4, a, 7)).find(|s| s.value().significant_bits() >= MIN_BITS && takes(&s.value(), 3)).unwrap();
    for pair in [[small, small_e], [sh(Kind::Mirror, 64, 1001, 3), sh(Kind::Eisenstein, 384, 300_001, 2)]] {
        let ns: Vec<Integer> = pair.iter().map(|s| s.value()).collect();
        let jobs: Vec<PowerJob> = ns.iter().map(|n| PowerJob { n: n.clone(), a: 3, e: Integer::from(n - 1u32) }).collect();
        for s in [Systematic::Digit { lane: 0, digit: 1 }, Systematic::Base { lane: 1, base: 5 }, Systematic::Base { lane: 0, base: 9 }] {
            let got = power_checked_spiral_systematic(&card, &jobs, 2, s).unwrap();
            let bad = match s {
                Systematic::Digit { lane, .. } | Systematic::Base { lane, .. } => lane,
            };
            for (l, (n, p)) in ns.iter().zip(&got).enumerate() {
                assert_eq!(p.residue, gmp_pow(n, 3, &Integer::from(n - 1u32)), "{s:?} lane {l}");
                if l == bad {
                    assert_eq!(p.stats.gerbicz_failures + p.stats.fft_fallbacks, 1, "{s:?} at {} bits: {:?}", n.significant_bits(), p.stats);
                } else {
                    assert_eq!((p.stats.gerbicz_checks, p.stats.gerbicz_failures), (1, 0), "{s:?}");
                }
            }
        }
        println!("systematic faults caught at {} and {} bits", ns[0].significant_bits(), ns[1].significant_bits());
    }
}

/// Refusals, alike by `takes`, `plan` and the entry points: a non-primitive generator, gmult, N below 64 bits, a z
/// too large for any m, a size past the longest transform; one refused number refuses a whole call; a lane changed by
/// hand is refused by the chain; an empty call gives an empty answer.
#[test]
fn refusals() {
    let _g = lock();
    let np = sh(Kind::Spiral, 2, 65_536, 65_536); // π' = (2^33 − 1)·i
    let gm = GMULT.value(&SpiralParams { l: 64, a: 3, b: 5, j: 4 });
    let tiny = sh(Kind::Spiral, 2, 1000, 2);
    let wide = sh(Kind::Spiral, 8, 2_147_483_647, 2_147_483_645); // |z| past 2^31.2: no m holds
    let long = sh(Kind::Spiral, 1 << 24, 32_767, 3); // n = 2^23 at m = 2 is past the bound's h (or the length)
    assert!(np.value().significant_bits() >= MIN_BITS && tiny.value().significant_bits() < MIN_BITS);
    for (what, n, planned) in [("non-primitive", np.value(), plan(np, 3).is_ok()), ("gmult", gm.clone(), false), ("below 64 bits", tiny.value(), plan(tiny, 3).is_ok()), ("z too large", wide.value(), plan(wide, 3).is_ok())] {
        assert!(!takes(&n, 3), "{what}");
        println!("{what}: plan {planned}, takes false");
    }
    assert!(plan(tiny, 3).is_err() && plan(wide, 3).is_err() && plan(long, 3).is_err());
    let Some(card) = card() else { return };
    let ok = sh(Kind::Spiral, 64, 3, 7).value();
    for bad in [np.value(), gm, tiny.value(), wide.value()] {
        let jobs = vec![PowerJob { n: ok.clone(), a: 3, e: Integer::from(&ok - 1u32) }, PowerJob { n: bad.clone(), a: 3, e: Integer::from(&bad - 1u32) }];
        assert!(power_checked_spiral(&card, &jobs, 2).is_err());
        assert!(fermat_batch(&card, &[ok.clone(), bad]).is_err());
    }
    assert!(power_checked_spiral(&card, &[], 2).unwrap().is_empty());
    let mut ln = plan(sh(Kind::Spiral, 64, 3, 7), 3).unwrap();
    ln.bound.step.k += 1;
    let len = ln.transform_len();
    assert!(SpiralChain::with_lanes(&card, vec![ln], len, 1, 64).is_err());
    // A lane of another m than its plan's is its bound's own and taken.
    let s = sh(Kind::Spiral, 64, 3, 7);
    let other = (0..6).map(|k| 1u32 << k).filter_map(|m| lane(s, m, 3)).find(|x| x.m != plan(s, 3).unwrap().m).unwrap();
    let len = other.transform_len();
    assert!(SpiralChain::with_lanes(&card, vec![other], len, 1, 64).is_ok());
}

/// The card's general device sends the spiral numbers it takes to the base-z path and the rest (gmult, numbers below
/// the floor, numbers of no kind) to the general engine: every verdict equals GMP's, in the caller's order, and the
/// path's counter rose by the number of spiral numbers.
#[test]
fn device_routes_spiral_numbers() {
    let _g = lock();
    let Some(c) = card() else { return };
    let dev = GeneralCardDevice::new(c);
    let mut ns = row(Kind::Spiral, 64, 118, 250, 3);
    ns.push(GMULT.value(&SpiralParams { l: 64, a: 3, b: 5, j: 4 }));
    ns.extend(row(Kind::Eisenstein, 96, 17, 41, 2));
    ns.push(Integer::from(1_000_003u32));
    ns.push((Integer::from(1) << 200u32) + 235u32);
    ns.extend(row(Kind::Mirror, 8, 1001, 3001, 2));
    // A row's number whose π' is not primitive (a small p² divides N) is not taken and goes to the general engine.
    let spiral = ns.iter().filter(|n| takes(n, 3)).count();
    assert!((5..=7).contains(&spiral), "{spiral}");
    assert!(!takes(&ns[3], 3) && !takes(&ns[6], 3) && !takes(&ns[7], 3));
    let before = spiral_numbers_run();
    let got = dev.fermat3(&ns).unwrap();
    assert_eq!(spiral_numbers_run() - before, spiral as u64);
    for (n, (prp, _)) in ns.iter().zip(&got) {
        assert_eq!(*prp, gmp_pow(n, 3, &Integer::from(n - 1u32)) == 1u32, "{} bits", n.significant_bits());
    }
}

/// Rough timings (not a registered test; the card and processor may be shared): milliseconds per squaring per number
/// on the base-z path and the general engine at about 1,000, 10,000 and 100,000 digits, best batch of 1 to 32, and
/// the time of one read-back (`get`) of a whole batch.
#[test]
#[ignore]
fn timing_probe() {
    let _g = lock();
    let Some(card) = card() else { return };
    for (what, s) in [
        ("1,000 digits", prim(sh(Kind::Spiral, 128, 7777, 123))),
        ("10,000 digits", prim(sh(Kind::Spiral, 1024, 32_767, 121))),
        ("100,000 digits", prim(sh(Kind::Spiral, 1 << 13, 1_048_575, 5))),
        ("100,000 digits, espiral", prim(sh(Kind::Eisenstein, 3 << 11, 134_217_727, 9))),
    ] {
        let ln = plan(s, 3).unwrap();
        let n = s.value();
        let len = ln.transform_len();
        let mut best = (f64::MAX, 0usize);
        let mut get_ms = 0.0;
        for b in [1usize, 4, 16, 32] {
            let Ok(mut ch) = SpiralChain::with_lanes(&card, vec![ln.clone(); b], len, b, 64) else { continue };
            ch.time_steps(4).unwrap();
            let steps = 64u64;
            let t = ch.time_steps(steps).unwrap();
            let per = t * 1000.0 / steps as f64 / b as f64;
            if per < best.0 {
                best = (per, b);
                get_ms = ch.time_get().unwrap() * 1000.0;
            }
        }
        let mut gbest = (f64::MAX, 0usize);
        for b in [1usize, 4, 16, 32] {
            let ns = vec![n.clone(); b];
            let Ok(mut ch) = kt_gpu::general::GeneralChain::new(&card, &ns, 3, b, 64) else { continue };
            let no = |_: usize, _: u64| false;
            ch.steps(0..4, &no).unwrap();
            ch.get(0).unwrap();
            let t = Instant::now();
            ch.steps(0..64, &no).unwrap();
            ch.get(0).unwrap();
            let per = t.elapsed().as_secs_f64() * 1000.0 / 64.0 / b as f64;
            if per < gbest.0 {
                gbest = (per, b);
            }
        }
        println!(
            "{what} ({} bits, n = {}, length {len}, K = {}): base-z {:.4} ms (batch {}), general {:.4} ms (batch {}), ratio {:.2}; one get of the batch {:.1} ms",
            n.significant_bits(),
            ln.n(),
            ln.step().k,
            best.0,
            best.1,
            gbest.0,
            gbest.1,
            gbest.0 / best.0,
            get_ms
        );
    }
}
