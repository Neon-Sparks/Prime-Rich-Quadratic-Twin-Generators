//! What `kt selftest --device gpu` and `kt bench --device gpu` run on the user's card: the kernels against the
//! model word for word and against GMP (check 2 of the spec), a short whole test with one changed word (checks
//! 3 and 4 in small), and the short timing of the squarings.

use crate::arith::{
    arith_for, arith_tuned, digits_to_int, from_r_form, int_to_digits, largest_m, largest_m_with, layout, r_bits, to_r_form, Arith, Tuning,
    DIGIT_SLACK,
    K_BITS,
};
use crate::batch::{blocks, CardDevice, CardFault};
use crate::card::{Card, Slot};
use crate::model::{model_product_signed, model_square_signed};
use kt_core::device::{CpuDevice, FermatDevice};
use kt_core::family::Form;
use rayon::prelude::*;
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

/// The trial program's three sizes (10,000, 50,000 and 100,448 digits) and 5,000 digits, for 40-bit K.
const SIZES: [u32; 3] = [33178, 166096, 333645];
const M5K: u32 = 16568;
const LANES: usize = 8;

/// K·2^m − 1, or with `plus` K·2^m + 1.
fn modulus(k: u64, m: u32, plus: bool) -> Integer {
    if plus {
        (Integer::from(k) << m) + 1u32
    } else {
        (Integer::from(k) << m) - 1u32
    }
}

fn arith(k: u64, m: u32) -> Result<Arith, String> {
    arith_for(&Form { k: Integer::from(k), m }).ok_or_else(|| format!("m = {m} is outside the card's table"))
}

fn same(what: String, ok: bool) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        Err(format!("{what}: the card differs"))
    }
}

/// The kernels against the model (one, four and two steps; products; edges) and 2,000 squarings against GMP, at
/// the trial program's three sizes for K·2^m − 1, and at the first of them for K·2^m + 1.
fn kernels(card: &mut Card, say: &mut dyn FnMut(String)) -> Result<(), String> {
    let mut rng = Rng(21);
    for m in SIZES {
        kernels_at(card, m, false, &mut rng, say)?;
    }
    kernels_at(card, SIZES[0], true, &mut rng, say)
}

/// The kernel part of the self-test at one size (the hunt's, before a hunt on the card): its K are random 40-bit
/// ones. An error names the check that failed; m outside the card's table is an error too.
pub fn kernels_for_size(card: &mut Card, m: u32, say: &mut dyn FnMut(String)) -> Result<(), String> {
    kernels_for_size_signed(card, m, false, say)
}

/// [`kernels_for_size`] for the numbers K·2^m − 1, or with `plus` for K·2^m + 1 (the kernels of that sign).
pub fn kernels_for_size_signed(card: &mut Card, m: u32, plus: bool, say: &mut dyn FnMut(String)) -> Result<(), String> {
    kernels_at(card, m, plus, &mut Rng(21 ^ u64::from(m)), say)
}

/// Above the rows of 2^18 (about 1.18 million digits) the model and GMP take seconds a step: there the kernel check
/// runs two numbers in place of eight (two of the edges: N − 1 and every digit at its largest), and its chain
/// against GMP is 2,000 squarings halved for each doubling of the length, at least 100.
fn kernels_at(card: &mut Card, m: u32, plus: bool, rng: &mut Rng, say: &mut dyn FnMut(String)) -> Result<(), String> {
    let kmax = (1u64 << K_BITS) - 1;
    let len_log = arith(kmax, m)?.len.trailing_zeros();
    let long = len_log > 18;
    let (lanes_n, steps) = if long { (2, (2000u32 >> (len_log - 18)).max(100)) } else { (LANES, 2000) };
    {
        let ks: Vec<u64> = (0..lanes_n).map(|_| rng.k()).collect();
        let a = arith(ks[0], m)?;
        card.load_signed(&a, &ks, m, plus)?;
        let lanes = |rng: &mut Rng| -> Vec<Vec<u32>> {
            ks.iter().map(|&k| int_to_digits(&rng.below(&modulus(k, m, plus)), a.d, a.len)).collect()
        };
        let sq = |x: &[Vec<u32>]| -> Vec<Vec<u32>> { x.iter().zip(&ks).map(|(z, &k)| model_square_signed(&a, k, m, plus, z)).collect() };
        let mp = |x: &[Vec<u32>], y: &[Vec<u32>]| -> Vec<Vec<u32>> {
            x.iter().zip(y).zip(&ks).map(|((x, y), &k)| model_product_signed(&a, k, m, plus, x, y)).collect()
        };
        // Squarings: one step, then three.
        let x = lanes(&mut *rng);
        card.write(Slot::X, &x)?;
        card.square(Slot::X, 1)?;
        let mut want = sq(&x);
        same(format!("m = {m}: one squaring against the model"), card.read(Slot::X)? == want)?;
        card.square(Slot::X, 3)?;
        for _ in 0..3 {
            want = sq(&want);
        }
        same(format!("m = {m}: three squarings against the model"), card.read(Slot::X)? == want)?;
        // Products, into X and into another slot.
        let (y, u) = (lanes(&mut *rng), lanes(&mut *rng));
        card.write(Slot::D, &y)?;
        card.write(Slot::Start, &u)?;
        card.product(Slot::X, Slot::D)?;
        same(format!("m = {m}: a product against the model"), card.read(Slot::X)? == mp(&want, &y))?;
        card.product(Slot::D, Slot::Start)?;
        same(format!("m = {m}: a product of another slot against the model"), card.read(Slot::D)? == mp(&y, &u))?;
        // 2,000 squarings against GMP (fewer above 2^18).
        let rbits = r_bits(&a, m);
        let starts: Vec<Integer> = ks.iter().map(|&k| rng.below(&modulus(k, m, plus))).collect();
        let r: Vec<Vec<u32>> =
            starts.iter().zip(&ks).map(|(x, &k)| int_to_digits(&to_r_form(x, &modulus(k, m, plus), rbits), a.d, a.len)).collect();
        card.write(Slot::X, &r)?;
        card.square(Slot::X, steps)?;
        let got = card.read(Slot::X)?;
        let e = Integer::from(1) << steps;
        (0..lanes_n).into_par_iter().try_for_each(|i| {
            let n = modulus(ks[i], m, plus);
            let v = from_r_form(&(digits_to_int(&got[i], a.d) % &n), &n, rbits);
            let k = ks[i];
            same(format!("m = {m}, K = {k}: {steps} squarings against GMP"), v == starts[i].clone().pow_mod(&e, &n).unwrap())
        })?;
        // Edges: K near 2^47, residues 0, 1, N − 1, every digit at its largest allowed value.
        let all = [kmax, kmax - 2, 3, kmax, kmax - 2, 3, kmax, rng.k()];
        let kinds: Vec<usize> = if long { vec![2, 5] } else { (0..all.len()).collect() };
        let eks: Vec<u64> = kinds.iter().map(|&i| all[i]).collect();
        let ea = arith(kmax, m)?;
        let l = layout(ea.d, m);
        let mut big = vec![0u32; ea.len];
        big[..l.n].fill(((1u64 << ea.d) + DIGIT_SLACK) as u32);
        let edges: Vec<Vec<u32>> = kinds
            .iter()
            .zip(&eks)
            .map(|(&i, &k)| match i {
                0 => int_to_digits(&Integer::new(), ea.d, ea.len),
                1 => int_to_digits(&Integer::from(1), ea.d, ea.len),
                2 => int_to_digits(&(modulus(k, m, plus) - 1u32), ea.d, ea.len),
                5 | 6 => big.clone(),
                _ => int_to_digits(&rng.below(&modulus(k, m, plus)), ea.d, ea.len),
            })
            .collect();
        card.load_signed(&ea, &eks, m, plus)?;
        card.write(Slot::X, &edges)?;
        card.square(Slot::X, 3)?;
        let mut want = edges.clone();
        for _ in 0..3 {
            want = want.iter().zip(&eks).map(|(z, &k)| model_square_signed(&ea, k, m, plus, z)).collect();
        }
        same(format!("m = {m}: squarings from the edges against the model"), card.read(Slot::X)? == want)?;
        let form = if plus { "K*2^m+1" } else { "K*2^m-1" };
        say(format!(
            "passed: kernels at m = {m} ({} digits, {form}): squarings, products and edges as the model, {} squarings as GMP",
            Form { k: Integer::from(ks[0]), m }.digits(),
            if steps == 2000 { "2,000".to_string() } else { steps.to_string() }
        ));
    }
    Ok(())
}

/// Runs the self-test on card `index`, telling each check that passed through `say`. An error names the first
/// check that failed (or says there is no card).
pub fn selftest(index: usize, threads: usize, say: &mut dyn FnMut(String)) -> Result<(), String> {
    let mut card = Card::open(index)?;
    say(format!("graphics card {index}: {} ({})", card.info().name, card.info().vendor));
    kernels(&mut card, say)?;
    let dev = CardDevice::new(card, CpuDevice::new(threads, kt_core::fftsq::simd_detected())?);
    let cpu = CpuDevice::new(threads, kt_core::fftsq::simd_detected())?;
    // A short whole test of each sign: 64 candidates at 5,000 digits, one word changed in the middle of lane 7's
    // chain.
    for plus in [false, true] {
        let mut rng = Rng(if plus { 24 } else { 22 });
        // K whose N has no factor 3 or 5, so that every number runs on the card and form i is lane i.
        let fs: Vec<Form> = std::iter::repeat_with(|| Form { k: Integer::from(rng.k()), m: M5K })
            .filter(|f| {
                let n = if plus { (Integer::from(&f.k) << f.m) + 1u32 } else { (Integer::from(&f.k) << f.m) - 1u32 };
                !n.is_divisible_u(3) && !n.is_divisible_u(5)
            })
            .take(64)
            .collect();
        let want = if plus { cpu.fermat_plus(&fs)? } else { cpu.fermat(&fs)? };
        let (_, t, _) = blocks(M5K);
        dev.set_fault(Some(CardFault::Word { lane: 7, block: t / 2 }));
        let got = if plus { dev.fermat_plus(&fs)? } else { dev.fermat(&fs)? };
        let form = if plus { "K*2^m+1" } else { "K*2^m-1" };
        let verdicts = |r: &[(kt_core::proof::FermatResult, kt_core::proof::ArithStats)]| r.iter().map(|x| x.0).collect::<Vec<_>>();
        same(format!("whole tests of {form} at 5,000 digits: verdicts against the processor's"), verdicts(&got) == verdicts(&want))?;
        let failed: Vec<usize> = (0..got.len()).filter(|&i| got[i].1.gerbicz_failures > 0).collect();
        if failed != [7] {
            return Err(format!(
                "whole tests of {form} at 5,000 digits: the changed word in lane 7 was not caught alone (failed checks {failed:?})"
            ));
        }
        say(format!(
            "passed: 64 whole tests of {form} at 5,000 digits as the processor's; the changed word was caught by the check and the number tested again"
        ));
    }
    Ok(())
}

/// The short timing of `kt bench --device gpu`.
pub struct Bench {
    pub card: String,
    pub k: u64,
    pub m: u32,
    pub digits: u64,
    pub batch: usize,
    /// The arithmetic, as [`crate::trial::describe`] gives it.
    pub arith: String,
    /// Squarings per run.
    pub squarings: u32,
    /// Microseconds per squaring per number (the median of three runs).
    pub us_per_squaring: f64,
    /// The tests per second that stands for (m squarings per test).
    pub tests_per_s: f64,
}

/// 2,000 squarings of a batch of the table's size at `digits` digits after a warm-up, three times; the result
/// of the last run compared with GMP.
pub fn bench(index: usize, digits: u64) -> Result<Bench, String> {
    bench_tuned(index, digits, &Tuning::default(), 2000)
}

/// [`bench`] with the arithmetic's settings `t` (see [`arith_tuned`]; with `t.primes`, the rows of that many primes)
/// and `squarings` per run. Settings that do not fit, and sizes above the table, are refused before the card is
/// opened.
pub fn bench_tuned(index: usize, digits: u64, t: &Tuning, squarings: u32) -> Result<Bench, String> {
    bench_signed(index, digits, t, squarings, false)
}

/// [`bench_tuned`] of the numbers K·2^m − 1, or with `plus` of K·2^m + 1 (the kernels of that sign).
pub fn bench_signed(index: usize, digits: u64, t: &Tuning, squarings: u32, plus: bool) -> Result<Bench, String> {
    const K: u64 = 15898321815;
    if squarings == 0 {
        return Err("the bench needs at least one squaring".into());
    }
    let form = |m: u32| Form { k: Integer::from(K), m };
    let top = match t.primes {
        Some(p @ 2..=3) => largest_m_with(p),
        _ => largest_m(),
    };
    let most = form(top).digits();
    if digits > most {
        return Err(format!(
            "{digits} digits is above the card's table: the largest size it has is {most} digits (m = {top} for K = {K})"
        ));
    }
    // The smallest m from an estimate a little below it.
    let guess = ((digits as f64 - (K as f64).log10()) / std::f64::consts::LOG10_2) as u32;
    let m = (guess.saturating_sub(64).max(1)..=top).find(|&m| form(m).digits() >= digits).expect("at most the largest size");
    let a = arith_tuned(&form(m), t)?;
    let mut card = Card::open(index)?;
    let ks: Vec<u64> = (0..a.batch as u64).map(|i| K + 2 * i).collect();
    card.load_signed(&a, &ks, m, plus)?;
    let rbits = r_bits(&a, m);
    let mut rng = Rng(23);
    let starts: Vec<Integer> = ks.iter().map(|&k| rng.below(&modulus(k, m, plus))).collect();
    let lanes: Vec<Vec<u32>> =
        starts.iter().zip(&ks).map(|(x, &k)| int_to_digits(&to_r_form(x, &modulus(k, m, plus), rbits), a.d, a.len)).collect();
    card.write(Slot::X, &lanes)?;
    card.square(Slot::X, 200)?;
    card.read(Slot::X)?;
    let mut times = Vec::new();
    for _ in 0..3 {
        card.write(Slot::X, &lanes)?;
        let t = Instant::now();
        card.square(Slot::X, squarings)?;
        card.read(Slot::X)?;
        times.push(t.elapsed().as_secs_f64() * 1e6 / (f64::from(squarings) * a.batch as f64));
    }
    // The first and the last number of the batch against GMP.
    let got = card.read(Slot::X)?;
    let e = Integer::from(1) << squarings;
    let check = |i: usize| {
        let n = modulus(ks[i], m, plus);
        let v = from_r_form(&(digits_to_int(&got[i], a.d) % &n), &n, rbits);
        same(format!("K = {}: {squarings} squarings against GMP", ks[i]), v == starts[i].clone().pow_mod(&e, &n).unwrap())
    };
    let (first, last) = rayon::join(|| check(0), || check(ks.len() - 1));
    first?;
    last?;
    times.sort_by(f64::total_cmp);
    let us = times[1];
    Ok(Bench {
        card: card.info().name.clone(),
        k: K,
        m,
        digits: form(m).digits(),
        batch: a.batch,
        arith: crate::trial::describe(&a),
        squarings,
        us_per_squaring: us,
        tests_per_s: 1e6 / (us * f64::from(m)),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A size far above the card's table fails at once (no scan of every m) and names the largest size the table
    /// has. Needs no card: the size is refused before the card is opened.
    #[test]
    fn bench_above_the_table_fails_at_once() {
        let t = Instant::now();
        let e = bench(0, 100_000_000).err().expect("100,000,000 digits is above the card's table");
        assert!(t.elapsed().as_secs_f64() < 0.1, "refused at once, not after {:.2} s", t.elapsed().as_secs_f64());
        assert!(e.contains("largest size") && e.contains("digits"), "{e}");
        println!("{e}");
    }
}
