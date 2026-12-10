//! Whole checked tests of batches on the card through `CardDevice` (checks 3 and 4 of the spec): the card's
//! verdicts equal the processor's, the known primes pass and their neighbours fail, a changed word and a wrong K
//! are caught, and every way a batch can go wrong is an error, never a verdict. Every test skips itself with a
//! printed line when no graphics card is found.

use kt_core::device::{CpuDevice, FermatDevice, MidBatch, Part, PartFile};
use kt_core::family::Form;
use kt_core::fftsq::simd_detected;
use kt_core::proof::{ArithStats, FermatResult};
use kt_gpu::batch::{blocks, CardDevice, CardFault};
use kt_gpu::card::{devices, Card};
use rug::Integer;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Duration;

/// 5,000, 10,000, 50,000 and 100,448 digits for 40-bit K (the last three are the trial program's sizes).
const M5K: u32 = 16568;
const M10K: u32 = 33178;
const M50K: u32 = 166096;
const M100K: u32 = 333645;

/// The two known probable primes of the plan.
const P10K: u64 = 800339819235;
const P100K: u64 = 15898321815;

fn threads() -> usize {
    std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
}

fn cpu() -> CpuDevice {
    CpuDevice::new(threads(), simd_detected()).unwrap()
}

/// The card device on the first card, or None after printing the skip line.
fn device() -> Option<CardDevice> {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return None;
    }
    Some(CardDevice::new(Card::open(0).expect("a card was found, so it opens"), cpu()))
}

fn forms(ks: &[u64], m: u32) -> Vec<Form> {
    ks.iter().map(|&k| Form { k: Integer::from(k), m }).collect()
}

/// `count` odd 40-bit K from a seed (splitmix64), all different.
fn random_ks(seed: u64, count: usize) -> Vec<u64> {
    let mut s = seed;
    let mut out: Vec<u64> = Vec::new();
    while out.len() < count {
        s = s.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = s;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        let k = ((z ^ (z >> 31)) >> 24) | 1 | (1 << 39);
        if !out.contains(&k) {
            out.push(k);
        }
    }
    out
}

/// K·2^m − 1 has neither the factor 3 nor 5.
fn no_3_or_5(k: u64, m: u32) -> bool {
    let n = (Integer::from(k) << m) - 1u32;
    !n.is_divisible_u(3) && !n.is_divisible_u(5)
}

/// `count` random K that all run on the card (form i is lane i of the card's batch).
fn card_ks(seed: u64, count: usize, m: u32) -> Vec<u64> {
    random_ks(seed, 4 * count + 8).into_iter().filter(|&k| no_3_or_5(k, m)).take(count).collect()
}

fn verdicts(r:&[(FermatResult, ArithStats)]) -> Vec<FermatResult> {
    r.iter().map(|(f, _)| *f).collect()
}

fn failures(r: &[(FermatResult, ArithStats)]) -> u64 {
    r.iter().map(|(_, s)| s.gerbicz_failures).sum()
}

/// Any probable prime besides the two known ones is printed so that it is not lost.
fn report_prps(fs: &[Form], r: &[(FermatResult, ArithStats)]) {
    for (f, (v, _)) in fs.iter().zip(r) {
        let known = (f.m == M10K && f.k == P10K) || (f.m == M100K && f.k == P100K);
        if v.probable_prime && !known {
            println!("NEW PROBABLE PRIME: K = {}, m = {}", f.k, f.m);
        }
    }
}

/// The card's verdicts against the processor's for `count` random K at m.
fn compare_with_processor(dev: &CardDevice, seed: u64, count: usize, m: u32) {
    let fs = forms(&card_ks(seed, count, m), m);
    assert!(fs.iter().all(|f| dev.accepts(f)));
    let t = std::time::Instant::now();
    let card = dev.fermat(&fs).unwrap();
    let tc = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let proc = cpu().fermat(&fs).unwrap();
    let tp = t.elapsed().as_secs_f64();
    report_prps(&fs, &card);
    assert_eq!(card.len(), fs.len());
    assert_eq!(verdicts(&card), verdicts(&proc), "m = {m}: the card's verdicts differ from the processor's");
    assert_eq!(failures(&card), 0, "m = {m}: no check fails without a fault");
    let checked = card.iter().filter(|(_, s)| s.gerbicz_checks == 1).count();
    let prps = card.iter().filter(|(v, _)| v.probable_prime).count();
    println!(
        "m = {m}: {count} candidates, {checked} checked on the card, {prps} probable primes; card {tc:.1} s, processor {tp:.1} s"
    );
}

#[test]
fn verdicts_equal_processor() {
    let Some(dev) = device() else { return };
    compare_with_processor(&dev, 61, 512, M5K);
}

/// The 50,000-digit half of `verdicts_equal_processor`: the processor needs about 20 minutes for its 128
/// tests, so it runs with `--ignored`.
#[test]
#[ignore = "about 20 minutes on the processor; run with --ignored"]
fn verdicts_equal_processor_50k() {
    let Some(dev) = device() else { return };
    compare_with_processor(&dev, 62, 128, M50K);
}

#[test]
fn known_primes_pass_neighbours_fail() {
    let Some(dev) = device() else { return };
    for (k, m) in [(P10K, M10K), (P100K, M100K)] {
        let fs = forms(&[k, k + 2], m);
        let t = std::time::Instant::now();
        let r = dev.fermat(&fs).unwrap();
        println!("K = {k}, m = {m}: {:?} in {:.1} s", verdicts(&r), t.elapsed().as_secs_f64());
        assert!(r[0].0.probable_prime && r[0].0.base == 3, "{k}*2^{m}-1 is a probable prime");
        assert!(!r[1].0.probable_prime, "{}*2^{m}-1 is composite", k + 2);
        assert_eq!(r[0].1.gerbicz_checks, 1, "the prime was tested on the card");
        assert_eq!(failures(&r), 0);
    }
}

#[test]
fn changed_word_is_caught_and_verdict_right() {
    let Some(dev) = device() else { return };
    // Lane 5 holds the 10,000-digit prime, so the verdict after the retest must be "probable prime".
    let mut ks = card_ks(63, 16, M10K);
    ks[5] = P10K;
    let fs = forms(&ks, M10K);
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    let (_, t, _) = blocks(M10K);
    for (lane, block) in [(5, t / 2), (5, t), (9, t / 2)] {
        dev.set_fault(Some(CardFault::Word { lane, block }));
        let r = dev.fermat(&fs).unwrap();
        assert_eq!(verdicts(&r), want, "fault in lane {lane}, block {block}: verdicts as the processor's");
        assert_eq!(failures(&r), 1, "fault in lane {lane}, block {block}: one failed check");
        assert_eq!(r[lane].1.gerbicz_failures, 1, "the faulted lane's check failed");
        assert_eq!(r[lane].1.fft_fallbacks, 1, "the faulted lane was tested again on the processor");
        println!("changed word in lane {lane}, block {block} of {t}: caught by the check, verdict {:?}", r[lane].0);
    }
    assert!(want[5].probable_prime);
    // The fault was used once: the next batch is clean.
    assert_eq!(failures(&dev.fermat(&fs).unwrap()), 0);
}

/// The fallback where the processor's vector chain takes no size (its level scalar, as at a size above the chain's
/// table or on a PC without AVX2 and FMA): a lane whose check failed is tested again with GMP and its verdict is
/// right, not an error.
#[test]
fn failed_check_without_processor_chain_is_tested_with_gmp() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let fallback = CpuDevice::new(threads(), kt_core::fftsq::Simd::Scalar).unwrap();
    let dev = CardDevice::new(Card::open(0).expect("a card was found, so it opens"), fallback);
    // Lane 2: the −1 side of a 5,000-digit twin of T22, a prime.
    let mut ks = card_ks(64, 8, M5K);
    ks[2] = 1037982114183;
    let fs = forms(&ks, M5K);
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    let (_, t, _) = blocks(M5K);
    for lane in [2, 5] {
        dev.set_fault(Some(CardFault::Word { lane, block: t / 2 }));
        let r = dev.fermat(&fs).unwrap();
        assert_eq!(verdicts(&r), want, "fault in lane {lane}: verdicts as the processor's");
        assert_eq!((r[lane].1.gerbicz_failures, r[lane].1.fft_fallbacks), (1, 1), "lane {lane} tested again");
    }
    assert!(want[2].probable_prime);
}

#[test]
fn wrong_k_is_caught() {
    let Some(dev) = device() else { return };
    // Lane 3 holds the 10,000-digit prime: a wrong K there that nothing caught would lose a prime.
    let mut ks = card_ks(64, 16, M10K);
    ks[3] = P10K;
    let fs = forms(&ks, M10K);
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    assert!(want[3].probable_prime);
    // The block done again takes lane (batches so far) mod B: lane 0 for this device's first batch, lane 1 for
    // its second. A wrong K in lane 3 is not that batch's turn. The Gerbicz check alone did not catch it (its two
    // sides came back equal as integers; first run of this test); the last product done again with GMP modulo the
    // true N does.
    dev.set_fault(Some(CardFault::WrongK { lane: 3 }));
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), want, "the prime in the wrong-K lane is found by the processor's retest");
    assert_eq!((r[3].1.gerbicz_failures, r[3].1.fft_fallbacks, failures(&r)), (1, 1, 1));
    println!(
        "wrong K in lane 3 (not the block-again lane): caught by the check of step 4 through its new part, the last product done again with GMP (the Gerbicz identity alone passed); tested again, verdict {:?}",
        r[3].0
    );
    // A wrong K in the lane whose block is done again: that guard sees it and the batch is an error.
    dev.set_fault(Some(CardFault::WrongK { lane: 1 }));
    let e = dev.fermat(&fs).expect_err("the block done again differs: an error, no verdicts");
    assert!(e.contains("block done again"), "{e}");
    println!("wrong K in lane 1 (the block-again lane): caught by the block done again with GMP: {e}");
}

#[test]
fn large_k_goes_to_processor() {
    let Some(dev) = device() else { return };
    let big = (1u64 << 47) + 1;
    assert!(!dev.accepts(&Form { k: Integer::from(big), m: M5K }), "K = 2^47 + 1 is refused");
    let mut ks = random_ks(65, 8);
    ks[2] = big;
    let fs = forms(&ks, M5K);
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), verdicts(&cpu().fermat(&fs).unwrap()));
    assert_eq!(failures(&r), 0);
}

#[test]
fn mixed_m_is_an_error() {
    let Some(dev) = device() else { return };
    let mut fs = forms(&random_ks(66, 4), M5K);
    fs.push(Form { k: Integer::from(P10K), m: M5K + 2 });
    let e = dev.fermat(&fs).expect_err("forms of two m are an error");
    assert!(e.contains("one m"), "{e}");
}

#[test]
fn empty_batch_is_empty() {
    let Some(dev) = device() else { return };
    assert!(dev.fermat(&[]).unwrap().is_empty());
}

#[test]
fn batch_too_large_for_memory_is_an_error() {
    let Some(dev) = device() else { return };
    // About 1 MB of card memory per number at 100,448 digits: more numbers than the card has megabytes.
    let mem = devices()[0].memory_bytes;
    let b = (mem >> 20) as usize + 64;
    let dev = dev.with_batch(b);
    // K whose N has no factor 3 or 5, so all of them go to the card (the processor answers the others).
    let ks: Vec<u64> = (0..).map(|i| P100K + 2 * i).filter(|&k| no_3_or_5(k, M100K)).take(b).collect();
    let t = std::time::Instant::now();
    let e = dev.fermat(&forms(&ks, M100K)).expect_err("a batch larger than the card's memory is an error");
    assert!(e.contains(&format!("batch of {b}")) && e.contains("MB"), "{e}");
    assert!(t.elapsed().as_secs_f64() < 30.0, "refused before the start values are made");
    println!("{e}");
}

#[test]
fn opencl_error_is_an_error_not_a_verdict() {
    let Some(dev) = device() else { return };
    let fs = forms(&card_ks(67, 8, M5K), M5K);
    dev.set_fault(Some(CardFault::Lost { block: 2 }));
    let e = dev.fermat(&fs).expect_err("an OpenCL error in a batch is an error for the batch");
    assert!(e.contains("graphics card"), "{e}");
    println!("{e}");
    // The card works again for the next batch.
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), verdicts(&cpu().fermat(&fs).unwrap()));
}

/// One read-back per batch, at the end: the card is never made to wait in the middle of its chain (the spec's
/// "one read-back per test, the card never waits").
#[test]
fn reads_only_at_the_end() {
    let Some(dev) = device() else { return };
    let fs = forms(&card_ks(68, 16, M5K), M5K);
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(failures(&r), 0);
    let (total, mid) = dev.read_counts();
    println!("blocking reads in the batch: {total}, of them in the middle of the card's work: {mid}");
    assert_eq!(mid, 0, "no read between the first block and the last");
    assert_eq!(total, 5, "x_m, d_t, the right side, the residue before the last block and d_(t-1), at the end");
}

/// A lane tested again on the processor after its check failed carries the processor's counts and the card's
/// failed check: nothing of either is lost.
#[test]
fn retested_lane_keeps_processor_counts() {
    let Some(dev) = device() else { return };
    let fs = forms(&card_ks(69, 8, M5K), M5K);
    let p = cpu().fermat(&fs).unwrap();
    let (_, t, l) = blocks(M5K);
    dev.set_fault(Some(CardFault::Word { lane: 2, block: t / 2 }));
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), verdicts(&p));
    let (got, cpu) = (&r[2].1, &p[2].1);
    println!("lane 2 tested again: {got:?}; the processor alone: {cpu:?}");
    assert_eq!(got.fft_squarings, cpu.fft_squarings + u64::from((t + 1) * l), "the processor's and the card's squarings");
    assert_eq!(got.gerbicz_checks, cpu.gerbicz_checks + 1, "the processor's checks and the card's");
    assert_eq!(got.gerbicz_failures, cpu.gerbicz_failures + 1, "the card's failed check");
    assert_eq!(got.fft_fallbacks, cpu.fft_fallbacks + 1, "the test done again");
    assert_eq!(got.max_error, cpu.max_error, "the processor's largest rounding error");
    assert_eq!(failures(&r), 1 + failures(&p));
}

/// A form below 5,000 digits inside a batch of one m (a small K) is answered by the processor, the rest of the
/// batch by the card; no error.
#[test]
fn form_outside_table_goes_to_processor() {
    let Some(dev) = device() else { return };
    let mut ks = card_ks(71, 8, M5K);
    ks[0] = 3;
    let fs = forms(&ks, M5K);
    assert!(fs[0].digits() < 5000 && !dev.accepts(&fs[0]) && dev.accepts(&fs[1]));
    let r = dev.fermat(&fs).expect("a form outside the table goes to the processor, not an error");
    let p = cpu().fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), verdicts(&p));
    assert_eq!(r[0].1, p[0].1, "the small form's answer is the processor's");
    assert!(r[1..].iter().all(|(_, s)| s.gerbicz_checks == 1 && s.gerbicz_failures == 0), "the rest on the card");
}

/// T53's rows (200,700, 388,342 and 500,000 digits, two primes; at 500,000 digits the table now takes three): a
/// short checked chain through the batch code of the whole test, r = 10 squarings with GMP and t = 8 blocks of
/// L = 240 on the card (2,160 squarings, where a whole test takes 0.7 to 1.7 million). The check passes on every
/// lane but one, in which one word was changed: that lane's check fails. The block done again with GMP passes too.
#[test]
fn short_checked_chains_at_the_large_rows() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let card = Card::open(0).expect("a card was found, so it opens");
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let dev = CardDevice::new(card, cpu()).with_primes(2);
    let chain = (10, 8, 240);
    for m in [666_674u32, 1_290_007, 1_660_927] {
        let fs = forms(&card_ks(80 + u64::from(m), 4, m), m);
        let t = std::time::Instant::now();
        // Lane 3 is never the lane whose block is done again here (lanes 0, 1 and 2 take their turns).
        let checks = dev.short_checks(&fs, chain, Some(CardFault::Word { lane: 3, block: 4 })).unwrap();
        assert_eq!(checks, [true, true, true, false], "m = {m}: the check passes but in the lane with the changed word");
        println!("m = {m} ({} digits): short checked chain {checks:?} in {:.1} s", fs[0].digits(), t.elapsed().as_secs_f64());
    }
}

/// Card path 2: the three stages one after the other give `fermat`'s answers, verdicts and counts.
#[test]
fn stages_give_fermats_answers() {
    let Some(dev) = device() else { return };
    let staged = dev.staged().expect("the card has a staged form");
    let fs = forms(&card_ks(72, 64, M5K), M5K);
    let whole = dev.fermat(&fs).unwrap();
    let parts = staged.judge(staged.run(staged.prepare(&fs).unwrap()).unwrap()).unwrap();
    report_prps(&fs, &parts);
    assert_eq!(verdicts(&parts), verdicts(&whole));
    let counts = |r: &[(FermatResult, ArithStats)]| r.iter().map(|(_, s)| (s.gerbicz_checks, s.gerbicz_failures)).collect::<Vec<_>>();
    assert_eq!(counts(&parts), counts(&whole));
    assert_eq!(verdicts(&parts), verdicts(&cpu().fermat(&fs).unwrap()));
    assert_eq!(staged.batch(&fs[0]), kt_gpu::arith::arith_for(&fs[0]).unwrap().batch, "the table's batch");
    assert_eq!(dev.with_batch(48).staged().unwrap().batch(&fs[0]), 48, "the batch asked for");
}

/// Card path 2: preparing a batch (the start values) is processor work only: no call reaches the card, so it can
/// run while the card works on another batch.
#[test]
fn prepare_needs_no_card_call() {
    let Some(dev) = device() else { return };
    let staged = dev.staged().unwrap();
    let fs = forms(&card_ks(73, 16, M5K), M5K);
    let before = dev.card_calls();
    let p = staged.prepare(&fs).unwrap();
    assert_eq!(dev.card_calls(), before, "prepare made no call to the card");
    let r = staged.run(p).unwrap();
    assert!(dev.card_calls() > before, "run works on the card");
    assert_eq!(verdicts(&staged.judge(r).unwrap()), verdicts(&cpu().fermat(&fs).unwrap()));
}

/// Card path 2: judging a batch (the checks, the verdicts, the retests) is processor work only.
#[test]
fn judge_needs_no_card_call() {
    let Some(dev) = device() else { return };
    let staged = dev.staged().unwrap();
    let fs = forms(&card_ks(74, 16, M5K), M5K);
    let r = staged.run(staged.prepare(&fs).unwrap()).unwrap();
    let before = dev.card_calls();
    // With a failed check, so that the retest on the processor is part of what is judged.
    let (_, t, _) = blocks(M5K);
    dev.set_fault(Some(CardFault::Word { lane: 1, block: t / 2 }));
    let r2 = staged.run(staged.prepare(&fs).unwrap()).unwrap();
    let mid = dev.card_calls();
    assert!(mid > before);
    let a = staged.judge(r).unwrap();
    let b = staged.judge(r2).unwrap();
    assert_eq!(dev.card_calls(), mid, "judge made no call to the card");
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    assert_eq!((verdicts(&a), verdicts(&b)), (want.clone(), want));
    assert_eq!((failures(&a), failures(&b), b[1].1.gerbicz_failures), (0, 1, 1));
}

/// Whole-test speed through `CardDevice::fermat`, one batch of the table's size at 10,000, 50,000 and 100,448
/// digits: tests per second with the start values, the read-back and the judging (T50's trial program made
/// 101.8, 4.00 and 0.97 without T51's joins). About two minutes; run with `--ignored`, nothing else running.
#[test]
#[ignore = "about two minutes of the card; run with --ignored, nothing else running"]
fn whole_test_speed() {
    let Some(dev) = device() else { return };
    for (m, b) in [(M10K, 1024usize), (M50K, 128), (M100K, 64)] {
        // K with no factor 3 or 5 in N, so every number runs on the card.
        let ks: Vec<u64> = card_ks(70 + m as u64, b, m);
        let fs = forms(&ks, m);
        // Warm-up: the kernels built and the card awake.
        dev.fermat(&fs[..2]).unwrap();
        let t = std::time::Instant::now();
        let r = dev.fermat(&fs).unwrap();
        let s = t.elapsed().as_secs_f64();
        report_prps(&fs, &r);
        assert_eq!(failures(&r), 0);
        assert!(r.iter().all(|(_, st)| st.gerbicz_checks == 1));
        println!("m = {m}: {b} tests in {s:.2} s: {:.3} tests/s whole-test", b as f64 / s);
    }
}

/// The batch of the save tests: eight numbers at 10,000 digits, lane 3 the known probable prime.
fn part_forms() -> Vec<Form> {
    let mut ks = card_ks(71, 7, M10K);
    ks.insert(3, P10K);
    forms(&ks, M10K)
}

/// The batch run whole: its verdicts and the residues at its end.
fn run_whole(dev: &CardDevice, fs: &[Form]) -> (Vec<(FermatResult, ArithStats)>, Vec<Integer>) {
    let st = dev.staged().unwrap();
    let ran = st.run(st.prepare(fs).unwrap()).unwrap();
    let res = CardDevice::end_residues(&*ran);
    (st.judge(ran).unwrap(), res)
}

/// The batch stopped after its `saves`-th save in the middle (a save at every passed check): the last state saved,
/// passed through the file's bytes.
fn run_to_save(dev: &CardDevice, fs: &[Form], saves: usize) -> Part {
    let st = dev.staged().unwrap();
    let done = AtomicUsize::new(0);
    let mut last: Option<Part> = None;
    let mut save = |p: &Part| {
        last = Some(p.clone());
        done.fetch_add(1, Ordering::SeqCst);
        Ok(())
    };
    let stop = || done.load(Ordering::SeqCst) >= saves;
    let mut mid = MidBatch { interval: Duration::ZERO, stop: &stop, save: &mut save, resume: None };
    let out = st.run_saving(st.prepare(fs).unwrap(), &mut mid).unwrap();
    assert!(out.is_none(), "the batch stopped after a save");
    assert_eq!(done.load(Ordering::SeqCst), saves);
    let file = PartFile { tag: "t".into(), start: 0, seconds: 1.0, forms: fs.to_vec(), part: last.unwrap() };
    PartFile::from_bytes(&file.bytes()).unwrap().part
}

/// The batch continued from a saved state, with no further save: its verdicts and the residues at its end.
fn run_from(dev: &CardDevice, fs: &[Form], part: Part) -> (Vec<(FermatResult, ArithStats)>, Vec<Integer>) {
    let st = dev.staged().unwrap();
    st.part_fits(fs, &part).unwrap();
    let mut save = |_: &Part| -> kt_core::family::Result<()> { panic!("no save was due") };
    let mut mid = MidBatch { interval: Duration::MAX, stop: &|| false, save: &mut save, resume: Some(part) };
    let ran = st.run_saving(st.prepare(fs).unwrap(), &mut mid).unwrap().expect("the whole batch");
    let res = CardDevice::end_residues(&*ran);
    (st.judge(ran).unwrap(), res)
}

/// The save in the middle of a batch (Task 4 of card path part 3, (a)): a batch stopped after a save and continued
/// from it gives the verdicts and the residues at the end of the batch run whole, the known probable prime among
/// them; the state saved is that of the third passed check.
#[test]
fn part_batch_continues_exactly() {
    let Some(dev) = device() else { return };
    let dev = dev.with_batch(8);
    let fs = part_forms();
    let (whole, res) = run_whole(&dev, &fs);
    assert!(whole[3].0.probable_prime && failures(&whole) == 0);
    let part = run_to_save(&dev, &fs, 3);
    let (r, _, l) = blocks(M10K);
    assert_eq!((part.squarings, part.block, part.lanes.len()), (u64::from(r + 3 * l), l, 8));
    let (cont, cres) = run_from(&dev, &fs, part);
    assert_eq!(verdicts(&cont), verdicts(&whole));
    assert_eq!(cres, res, "the residues at the end");
    assert_eq!(failures(&cont), 0);
    println!("stopped after squaring {} of {M10K}, continued: the same verdicts and residues", r + 3 * l);
}

/// (f): a word changed on the card after the saved point is caught by the check in the batch continued from it (the
/// check goes on across the saved point); the lane is tested again on the processor and the verdict is right.
#[test]
fn changed_word_after_the_saved_point_is_caught() {
    let Some(dev) = device() else { return };
    let dev = dev.with_batch(8);
    let fs = part_forms();
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    let part = run_to_save(&dev, &fs, 2);
    for lane in [3, 6] {
        dev.set_fault(Some(CardFault::Word { lane, block: 5 }));
        let (r, _) = run_from(&dev, &fs, part.clone());
        assert_eq!(verdicts(&r), want, "fault in lane {lane}: verdicts as the processor's");
        assert_eq!(failures(&r), 1, "fault in lane {lane}: one failed check");
        assert_eq!(r[lane].1.gerbicz_failures, 1, "the faulted lane's check failed");
    }
    assert!(want[3].probable_prime);
}

/// Three primes through the whole test (the hidden path `with_three_primes`, every step of the batch: start
/// values, squarings, products, the Gerbicz check, the product done again and the block done again): a form above
/// the two-prime table is taken only with three primes; at 10,000 digits the verdicts are the processor's (GMP's),
/// the known prime passes and a changed word is caught by the check; at 100,448 digits the known prime passes and
/// its neighbour fails; at 5,000 digits 64 candidates as the processor.
#[test]
fn three_primes_whole_tests_equal_processor() {
    let Some(two) = device() else { return };
    let two = two.with_primes(2);
    let dev = CardDevice::new(Card::open(0).expect("a card was found, so it opens"), cpu()).with_three_primes();
    let big = Form { k: Integer::from(P100K), m: 12_000_000 };
    assert!(dev.accepts(&big) && !two.accepts(&big), "3,612,370 digits: only three primes hold it");
    drop(two);
    let mut ks = card_ks(81, 16, M10K);
    ks[5] = P10K;
    let fs = forms(&ks, M10K);
    let want = verdicts(&cpu().fermat(&fs).unwrap());
    let r = dev.fermat(&fs).unwrap();
    report_prps(&fs, &r);
    assert_eq!(verdicts(&r), want, "10,000 digits: verdicts as the processor's");
    assert!(r[5].0.probable_prime && r.iter().all(|(_, s)| s.gerbicz_checks == 1 && s.gerbicz_failures == 0));
    let (_, t, _) = blocks(M10K);
    dev.set_fault(Some(CardFault::Word { lane: 9, block: t / 2 }));
    let r = dev.fermat(&fs).unwrap();
    assert_eq!(verdicts(&r), want, "a changed word: verdicts as the processor's");
    assert_eq!((failures(&r), r[9].1.gerbicz_failures, r[9].1.fft_fallbacks), (1, 1, 1), "the changed word in lane 9 is caught");
    let r = dev.fermat(&forms(&[P100K, P100K + 2], M100K)).unwrap();
    assert!(r[0].0.probable_prime && !r[1].0.probable_prime && r[0].1.gerbicz_checks == 1 && failures(&r) == 0);
    compare_with_processor(&dev, 82, 64, M5K);
}

/// Three primes: a short checked chain through the batch code of the whole test (r = 10 squarings with GMP, t = 8
/// blocks of L = 240 on the card) at 100,448, 200,700 and 500,000 digits (lengths 2^15, 2^16 and 2^17): the check
/// passes on every lane but the one with a changed word.
#[test]
fn three_primes_short_checked_chains() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let card = Card::open(0).expect("a card was found, so it opens");
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let dev = CardDevice::new(card, cpu()).with_three_primes();
    let chain = (10, 8, 240);
    for m in [M100K, 666_674, 1_660_927] {
        let fs = forms(&card_ks(90 + u64::from(m), 4, m), m);
        let t = std::time::Instant::now();
        let checks = dev.short_checks(&fs, chain, Some(CardFault::Word { lane: 3, block: 4 })).unwrap();
        assert_eq!(checks, [true, true, true, false], "m = {m}: the check passes but in the lane with the changed word");
        let clean = dev.short_checks(&fs, chain, None).unwrap();
        assert_eq!(clean, [true; 4], "m = {m}: without a fault every check passes");
        println!("m = {m} ({} digits), three primes: short checked chain {checks:?} in {:.1} s", fs[0].digits(), t.elapsed().as_secs_f64());
    }
}

/// The smallest m at which every odd 40-bit K gives at least `digits` decimal digits.
fn m_for(digits: u64) -> u32 {
    let k = Integer::from(1u64 << 39);
    let guess = ((digits as f64 - 12.0) / std::f64::consts::LOG10_2) as u32;
    (guess.saturating_sub(64)..).find(|&m| Form { k: k.clone(), m }.digits() >= digits).unwrap()
}

/// T55's three-prime rows as the table takes them, with no hook (125,000, 250,000, 500,000 and 1,000,000 digits:
/// lengths 2^15 to 2^18): a short checked chain through the batch code of the whole test (r = 10 squarings with
/// GMP, t = 8 blocks of L = 240 on the card) passes on every lane but the one with a changed word, and on every
/// lane without one.
#[test]
fn short_checked_chains_at_the_three_prime_rows() {
    if devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let card = Card::open(0).expect("a card was found, so it opens");
    if card.local_memory() < 33_792 {
        println!("skipped: the card has {} bytes of local memory, under 33,792", card.local_memory());
        return;
    }
    let dev = CardDevice::new(card, cpu());
    let chain = (10, 8, 240);
    for (digits, len_log) in [(125_000u64, 15u32), (250_000, 16), (500_000, 17), (1_000_000, 18)] {
        let m = m_for(digits);
        let fs = forms(&card_ks(95 + u64::from(m), 4, m), m);
        let a = kt_gpu::arith::arith_for(&fs[0]).expect("inside the table");
        assert_eq!((a.primes, a.len), (3, 1 << len_log), "{digits} digits: the table's three-prime row");
        let t = std::time::Instant::now();
        let checks = dev.short_checks(&fs, chain, Some(CardFault::Word { lane: 3, block: 4 })).unwrap();
        assert_eq!(checks, [true, true, true, false], "{digits} digits: the check passes but in the lane with the changed word");
        let clean = dev.short_checks(&fs, chain, None).unwrap();
        assert_eq!(clean, [true; 4], "{digits} digits: without a fault every check passes");
        println!("m = {m} ({digits} digits), {}: short checked chains {checks:?} in {:.1} s", kt_gpu::trial::describe(&a), t.elapsed().as_secs_f64());
    }
}

// N = K·2^m + 1 (kind proth): the card's +1 side.

/// K·2^m + 1.
fn plus_n(k: u64, m: u32) -> Integer {
    (Integer::from(k) << m) + 1u32
}

/// `count` random K whose K·2^m + 1 has neither the factor 3 nor 5 (all run on the card, form i is lane i).
fn plus_ks(seed: u64, count: usize, m: u32) -> Vec<u64> {
    random_ks(seed, 4 * count + 8)
        .into_iter()
        .filter(|&k| {
            let n = plus_n(k, m);
            !n.is_divisible_u(3) && !n.is_divisible_u(5)
        })
        .take(count)
        .collect()
}

/// 3^(K·2^e) mod K·2^m + 1 with GMP.
fn gmp_plus(k: u64, m: u32, e: u32) -> Integer {
    let n = plus_n(k, m);
    Integer::from(3).pow_mod(&(Integer::from(k) << e), &n).unwrap()
}

/// The +1 side of the card at 5,000 and 10,000 digits: the verdicts of whole tests equal the processor's
/// (`fermat_plus`, its vector chain of that sign), every lane checked on the card with no failed check, and the
/// residues at the end of the chain, 3^(N−1) mod N, equal GMP's in every lane.
#[test]
fn plus_whole_tests_equal_processor_and_gmp() {
    use rayon::prelude::*;
    let Some(dev) = device() else { return };
    let plus = dev.staged_plus().expect("the card has a staged +1 side");
    for (m, count, seed) in [(M5K, 64usize, 101u64), (M10K, 16, 102)] {
        let ks = plus_ks(seed, count, m);
        let fs = forms(&ks, m);
        assert!(fs.iter().all(|f| dev.plus().accepts(f)));
        let t = std::time::Instant::now();
        let ran = plus.run(plus.prepare(&fs).unwrap()).unwrap();
        let ends = CardDevice::end_residues(&*ran);
        let card = plus.judge(ran).unwrap();
        let tc = t.elapsed().as_secs_f64();
        let proc = cpu().fermat_plus(&fs).unwrap();
        assert_eq!(verdicts(&card), verdicts(&proc), "m = {m}: the card's +1 verdicts differ from the processor's");
        assert!(card.iter().all(|(_, s)| s.gerbicz_checks == 1 && s.gerbicz_failures == 0), "m = {m}: all on the card, no failed check");
        assert_eq!(verdicts(&dev.fermat_plus(&fs).unwrap()), verdicts(&proc), "m = {m}: fermat_plus as the stages");
        let gmp: Vec<Integer> = ks.par_iter().map(|&k| gmp_plus(k, m, m)).collect();
        assert_eq!(ends, gmp, "m = {m}: the residues at the end equal GMP's");
        for (f, (v, _)) in fs.iter().zip(&card) {
            if v.probable_prime {
                println!("probable prime {}*2^{}+1", f.k, f.m);
            }
        }
        println!("+1, m = {m}: {count} whole tests on the card in {tc:.1} s as the processor and GMP");
    }
}

/// The +1 side at 50,000 digits (two primes, 2^14) and 125,000 digits (three primes, 2^15): a short checked chain
/// through the batch code of the whole test (r = 10 squarings with GMP, t = 6 blocks of L = 160 on the card) ends
/// on GMP's residue 3^(K·2^(r+tL)) mod N in every lane with every check passed; with one word changed in lane 3
/// that lane's check fails and the others pass.
#[test]
fn plus_short_chains_equal_gmp() {
    use rayon::prelude::*;
    let Some(dev) = device() else { return };
    let chain = (10u32, 6u32, 160u32);
    let e = chain.0 + chain.1 * chain.2;
    for (m, primes) in [(M50K, 2u32), (m_for(125_000), 3)] {
        let ks = plus_ks(110 + u64::from(m), 4, m);
        let fs = forms(&ks, m);
        assert_eq!(kt_gpu::arith::arith_for(&fs[0]).map(|a| a.primes), Some(primes));
        let t = std::time::Instant::now();
        let got = dev.plus().short_chain(&fs, chain, None).unwrap();
        let gmp: Vec<Integer> = ks.par_iter().map(|&k| gmp_plus(k, m, e)).collect();
        assert!(got.iter().all(|(ok, _)| *ok), "m = {m}: every check passes");
        assert_eq!(got.into_iter().map(|(_, x)| x).collect::<Vec<_>>(), gmp, "m = {m}: the residues equal GMP's");
        let checks = dev.plus().short_checks(&fs, chain, Some(CardFault::Word { lane: 3, block: 4 })).unwrap();
        assert_eq!(checks, [true, true, true, false], "m = {m}: the check fails in the lane with the changed word alone");
        println!("+1, m = {m} ({} digits), {primes} primes: short chains as GMP, changed word caught, {:.1} s", fs[0].digits(), t.elapsed().as_secs_f64());
    }
}

/// A word changed on the card on the +1 side (whole tests at 10,000 digits, in the middle and in the last block) is
/// caught by the Gerbicz check; the lane is tested again on the processor (`fermat_plus`) and the verdicts are the
/// processor's.
#[test]
fn plus_changed_word_is_caught() {
    let Some(dev) = device() else { return };
    let fs = forms(&plus_ks(103, 16, M10K), M10K);
    let want = verdicts(&cpu().fermat_plus(&fs).unwrap());
    let (_, t, _) = blocks(M10K);
    for (lane, block) in [(5, t / 2), (9, t)] {
        dev.set_fault(Some(CardFault::Word { lane, block }));
        let r = dev.fermat_plus(&fs).unwrap();
        assert_eq!(verdicts(&r), want, "fault in lane {lane}, block {block}: verdicts as the processor's");
        assert_eq!(failures(&r), 1, "fault in lane {lane}, block {block}: one failed check");
        assert_eq!((r[lane].1.gerbicz_failures, r[lane].1.fft_fallbacks), (1, 1), "the lane was tested again");
    }
    assert_eq!(failures(&dev.fermat_plus(&fs).unwrap()), 0, "the fault was used once");
}

/// A part batch records its sign: one saved on the −1 side is refused by the +1 side's `part_fits` and the reverse,
/// and a run of one side given the other's state is an error; on the +1 side a batch stopped after a save and
/// continued from it ends with the verdicts and residues of the batch run whole.
#[test]
fn part_batch_of_one_sign_is_refused_for_the_other() {
    let Some(dev) = device() else { return };
    let dev = dev.with_batch(8);
    let (minus, plus) = (dev.staged().unwrap(), dev.staged_plus().unwrap());
    let fm = part_forms();
    let fp = forms(&plus_ks(104, 8, M10K), M10K);
    let pm = run_to_save_on(minus, &fm, 2);
    let pp = run_to_save_on(plus, &fp, 2);
    assert!(!pm.plus && pp.plus, "each part records its sign");
    let e = plus.part_fits(&fm, &pm).unwrap_err();
    assert!(e.contains("K*2^m-1") && e.contains("K*2^m+1"), "{e}");
    let e = minus.part_fits(&fp, &pp).unwrap_err();
    assert!(e.contains("K*2^m+1") && e.contains("K*2^m-1"), "{e}");
    let mut save = |_: &Part| -> kt_core::family::Result<()> { Ok(()) };
    let mut mid = MidBatch { interval: Duration::MAX, stop: &|| false, save: &mut save, resume: Some(pm.clone()) };
    let Err(e) = plus.run_saving(plus.prepare(&fm).unwrap(), &mut mid) else { panic!("a −1 state on the +1 side is an error") };
    assert!(e.contains("cannot go on"), "{e}");
    // The +1 side continues its own state exactly.
    let ran = plus.run(plus.prepare(&fp).unwrap()).unwrap();
    let res = CardDevice::end_residues(&*ran);
    let whole = plus.judge(ran).unwrap();
    plus.part_fits(&fp, &pp).unwrap();
    let mut save = |_: &Part| -> kt_core::family::Result<()> { panic!("no save was due") };
    let mut mid = MidBatch { interval: Duration::MAX, stop: &|| false, save: &mut save, resume: Some(pp) };
    let ran = plus.run_saving(plus.prepare(&fp).unwrap(), &mut mid).unwrap().expect("the whole batch");
    assert_eq!(CardDevice::end_residues(&*ran), res, "+1: the residues at the end");
    assert_eq!(verdicts(&plus.judge(ran).unwrap()), verdicts(&whole), "+1: the verdicts");
}

/// [`run_to_save`] on the stages `st` (either side).
fn run_to_save_on(st: &dyn kt_core::device::StagedDevice, fs: &[Form], saves: usize) -> Part {
    let done = AtomicUsize::new(0);
    let mut last: Option<Part> = None;
    let mut save = |p: &Part| {
        last = Some(p.clone());
        done.fetch_add(1, Ordering::SeqCst);
        Ok(())
    };
    let stop = || done.load(Ordering::SeqCst) >= saves;
    let mut mid = MidBatch { interval: Duration::ZERO, stop: &stop, save: &mut save, resume: None };
    assert!(st.run_saving(st.prepare(fs).unwrap(), &mut mid).unwrap().is_none(), "the batch stopped after a save");
    let file = PartFile { tag: "t".into(), start: 0, seconds: 1.0, forms: fs.to_vec(), part: last.unwrap() };
    PartFile::from_bytes(&file.bytes()).unwrap().part
}
