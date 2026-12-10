//! The batch trial at the start of a hunt on the card (the spec's "The hunt with a card", "Batch size"): the
//! table's batch for the hunt's size, its half and its double (those the card's memory and its largest single
//! buffer hold), each squaring for
//! about `secs` after a warm-up, as T47's load trial does for the processor's lanes. The fastest is taken; its
//! rate, turned into whole tests per second, is the test time of the sieve's depth rule and goes into the record.

use crate::arith::{arith_for, digits_to_int, from_r_form, int_to_digits, r_bits, to_r_form, Arith, K_BITS};
use crate::card::{largest_buffer, memory_check, Card, Slot};
use kt_core::device::DeviceReport;
use kt_core::family::{Form, Result};
use rayon::prelude::*;
use rug::Integer;
use std::time::Instant;

/// Whole tests per second as a share of what the squarings alone stand for: the start values, the checks and the
/// read-backs (an estimate; the hunts' measured rates correct it).
pub const WHOLE_TEST_FACTOR: f64 = 0.95;

/// Seconds of squarings before the timed part: after a pause the card needs about a quarter of a second to come
/// back to speed (idea C5).
const WARM_UP: f64 = 0.3;

/// The arithmetic in words, for the record (three primes named; two, the table's, not).
pub fn describe(a: &Arith) -> String {
    format!(
        "d = {}, length 2^{}, outer passes {:?}, {} local stages, work group {}{}",
        a.d,
        a.len.trailing_zeros(),
        a.outer,
        a.local,
        a.lwg,
        if a.primes == 3 { ", three primes" } else { "" }
    )
}

/// What one row of the trial leaves to check with GMP after the timing: the moduli and start values of two lanes,
/// the squarings done and the card's last residues of those lanes.
struct Check {
    lanes: Vec<(Integer, Integer, Vec<u32>)>,
    squarings: u32,
}

/// The trial for the hunt's form (its K and m stand for the batch: the batch's K are K, K + 2, …, or downwards
/// where that would pass 2^47). Error for a form outside the card's table, before any call to the card; and when a
/// row's residues differ from GMP's.
pub fn batch_trial(card: &mut Card, form: &Form, secs: f64) -> Result<DeviceReport> {
    batch_trial_signed(card, form, false, secs)
}

/// [`batch_trial`] of the numbers K·2^m − 1, or with `plus` of K·2^m + 1 (the card's arithmetic of that sign).
pub fn batch_trial_signed(card: &mut Card, form: &Form, plus: bool, secs: f64) -> Result<DeviceReport> {
    let a = arith_for(form).ok_or_else(|| {
        format!(
            "the graphics card has no row of its table for {} digits (K = {}, m = {}); its table covers 5000 digits \
             to the longest length built, K odd and below 2^{K_BITS}",
            form.digits(),
            form.k,
            form.m
        )
    })?;
    let (k0, m) = (form.k.to_u64().expect("below 2^47"), form.m);
    let (memory, max_alloc) = (card.info().memory_bytes, Some(card.max_alloc()).filter(|&x| x > 0).unwrap_or(u64::MAX));
    let sizes: Vec<usize> = [a.batch / 2, a.batch, 2 * a.batch]
        .into_iter()
        .filter(|&b| b >= 1 && memory_check(&a, b, memory).is_ok() && largest_buffer(&a, b) <= max_alloc)
        .collect();
    let rbits = r_bits(&a, m);
    let mut rows = Vec::new();
    let mut checks = Vec::new();
    for &b in &sizes {
        let ks: Vec<u64> =
            (0..b as u64).map(|i| if (k0 + 2 * i) >> K_BITS == 0 { k0 + 2 * i } else { k0 - 2 * i }).collect();
        card.load_signed(&a, &ks, m, plus)?;
        let moduli: Vec<Integer> =
            ks.iter().map(|&k| if plus { (Integer::from(k) << m) + 1u32 } else { (Integer::from(k) << m) - 1u32 }).collect();
        let starts: Vec<Integer> = moduli.iter().map(|n| Integer::from(n / 3u32) + 7u32).collect();
        let lanes: Vec<Vec<u32>> =
            starts.par_iter().zip(&moduli).map(|(x, n)| int_to_digits(&to_r_form(x, n, rbits), a.d, a.len)).collect();
        card.write(Slot::X, &lanes)?;
        // The speed of one squaring, then the warm-up, then about `secs` of squarings, each ended by a read.
        let probe = 20;
        let t = Instant::now();
        card.square(Slot::X, probe)?;
        card.read(Slot::X)?;
        let per = t.elapsed().as_secs_f64() / f64::from(probe);
        let warm = ((WARM_UP / per) as u32).max(1);
        card.square(Slot::X, warm)?;
        card.read(Slot::X)?;
        let steps = ((secs / per) as u32).clamp(10, 1_000_000);
        let t = Instant::now();
        card.square(Slot::X, steps)?;
        let got = card.read(Slot::X)?;
        let seconds = t.elapsed().as_secs_f64();
        let squarings_per_second = (b as f64) * f64::from(steps) / seconds;
        rows.push((b, squarings_per_second / f64::from(m) * WHOLE_TEST_FACTOR));
        let pick = [0, b - 1];
        checks.push(Check {
            lanes: pick.iter().map(|&i| (moduli[i].clone(), starts[i].clone(), got[i].clone())).collect(),
            squarings: probe + warm + steps,
        });
    }
    // Every row's first and last lane against GMP, after the timing, all of them at once (at length 2^18 each takes
    // most of a minute).
    let lanes: Vec<_> = checks.iter().zip(&sizes).flat_map(|(c, &b)| c.lanes.iter().map(move |l| (c, b, l))).collect();
    lanes.par_iter().try_for_each(|&(c, b, (n, x, z))| -> Result<()> {
        let e = Integer::from(1) << c.squarings;
        let card_value = from_r_form(&(digits_to_int(z, a.d) % n), n, rbits);
        if card_value != x.clone().pow_mod(&e, n).expect("positive exponent") {
            return Err(format!(
                "graphics card: the batch trial's residues differ from GMP's after {} squarings (batch {b}, m = {m}); \
                 the card's arithmetic is not to be trusted",
                c.squarings
            ));
        }
        Ok(())
    })?;
    let &(batch, tests_per_second) =
        rows.iter().max_by(|x, y| x.1.total_cmp(&y.1)).ok_or("graphics card: no batch of the trial fits its memory")?;
    Ok(DeviceReport { name: card.info().name.clone(), batch, arith: describe(&a), trial: rows, tests_per_second })
}
