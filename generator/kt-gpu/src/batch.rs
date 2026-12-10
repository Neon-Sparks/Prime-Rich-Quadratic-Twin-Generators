//! The whole checked Fermat test of a batch on the card, and [`CardDevice`], the card behind `kt-core`'s
//! [`FermatDevice`] (the spec's "The test on the card"; the order of T50's trial program, `kt-gpu-spike`'s chain).
//!
//! For B numbers N = K·2^m − 1 of one m, with m = r + t·L ([`blocks`], the processor's rule with the card's product
//! at [`PRODUCT_COST`] squarings):
//!
//! 1. **Processor** (its threads): x_r = 3^K mod N and r squarings with GMP, into the R-form.
//! 2. **Card:** blocks 1 to t − 1 of L squarings, after each d ← d·x (d_0 = x_r).
//! 3. **Card**, the check's right side: d_{t−1} squared L times, times x_r. d_{t−1} is kept in a spare slot, and
//!    the last block: x_m, and d_t = d_{t−1}·x_m. The residue before the last block stays on the card for the
//!    block done again. Nothing is read inside the batch: the card never waits for the processor.
//! 4. **Read-back** at the end: x_m, d_t, the right side, the residue before the last block and d_{t−1}.
//!    **Processor:** both sides reduced with GMP modulo the true N; equal and not zero, and the last product
//!    d_t = d_{t−1}·x_m done again with GMP modulo the true N equal to the card's, means the chain stands; then
//!    x_m against 9 (all in R-form, which is a bijection). The product done again is a guard the spec did not
//!    have: a lane that reduces modulo a wrong N keeps its two sides of the check equal as integers, so the
//!    check alone does not see it (measured by `wrong_k_is_caught`); the product modulo the true N does.
//! 5. **A failed check** (either part): the number is tested again on the fallback device (the processor) and
//!    counted.
//! 6. **The block done again:** in every batch the last block of one lane (lane (batches so far) mod B, so the
//!    lanes take turns) is repeated with GMP from the residue read back. A difference is an error for the
//!    whole batch: the card's arithmetic is not to be trusted.
//!
//! 7. **Saves in the middle** (a hunt from `kt_core::search::PART_DIGITS` digits, [`StagedDevice::run_saving`]):
//!    at a point where the check, made there for the purpose, has just passed in every lane, x and d are read back
//!    and saved; a stop asked for ends the batch there, and a resumed hunt goes on from the state saved
//!    (`CardDevice::run_batch`). These are the only reads inside a batch.
//!
//! Every OpenCL error inside a batch is an error for the call, never a verdict.

use crate::arith::{arith_for, arith_tuned, digits_to_int, from_r_form, int_to_digits, r_bits, to_r_form, Arith, Tuning, K_BITS};
use crate::card::{memory_check, Card, Mark, Slot};
use kt_core::device::{CpuDevice, FermatDevice, MidBatch, Part, StagedDevice};
use kt_core::family::{Form, Result};
use kt_core::proof::{gerbicz_blocks_at, ArithStats, FermatResult};
use rayon::prelude::*;
use rug::Integer;
use std::any::Any;
use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// The card's product of two residues costs about this many squarings (T45).
pub const PRODUCT_COST: f64 = 1.45;

/// The blocks (r, t, L) of the card's checked chain of m squarings.
pub fn blocks(m: u32) -> (u32, u32, u32) {
    gerbicz_blocks_at(m, PRODUCT_COST)
}

/// Test hook: a fault in the next batch on the card. Lanes are those of the call's first card batch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CardFault {
    /// One word of the lane's residue changed after the squarings of block `block` (1 to t).
    Word { lane: usize, block: u32 },
    /// The card is given another K for the lane than the processor judges it with.
    WrongK { lane: usize },
    /// An OpenCL error after block `block`, as when the card is lost in the middle of a batch.
    Lost { block: u32 },
}

/// The graphics card as a [`FermatDevice`], with the processor as its fallback.
pub struct CardDevice {
    card: Mutex<Card>,
    name: String,
    /// The card's memory: a batch it has no room for is refused before the processor's work for it.
    memory_bytes: u64,
    fallback: CpuDevice,
    batch: Option<usize>,
    /// The primes of the card's transform: None, the table's choice; 2 or 3 only through [`CardDevice::with_primes`].
    primes: Option<u32>,
    /// Card batches run so far: whose turn the block done again is.
    turns: AtomicUsize,
    fault: Mutex<Option<CardFault>>,
    /// Blocks of L squarings run on the card since it was opened, and the test hook's stop request: raised when
    /// that count reaches the number given.
    blocks_run: AtomicU64,
    stop_at: Mutex<Option<(u64, Arc<AtomicBool>)>>,
}

/// The saves in the middle of a card batch ([`StagedDevice::run_saving`]): the hunt's side, the head r of the
/// chain, and the block and state (x and d in the card's digits) to go on from.
struct Saving<'s, 'm> {
    mid: &'s mut MidBatch<'m>,
    r: u32,
    from: Option<(u32, Lanes, Lanes)>,
}

/// The digits of one slot, lane by lane.
type Lanes = Vec<Vec<u32>>;

/// What the card says about one lane before the processor's follow-up.
struct Lane {
    check_ok: bool,
    prp: bool,
    squarings: u64,
}

/// N = K·2^m − 1 > 5 with the factor 3 or 5 (the processor calls it composite without a test).
fn has_3_or_5(k: u64, m: u32) -> bool {
    let div = |p: u64| {
        let two = Integer::from(2).pow_mod(&Integer::from(m), &Integer::from(p)).unwrap().to_u64().unwrap();
        (k % p * two + p - 1).is_multiple_of(p)
    };
    (div(3) || div(5)) && (Integer::from(k) << m) > 6
}

fn modulus(k: u64, m: u32) -> Integer {
    (Integer::from(k) << m) - 1u32
}

/// Every OpenCL error of a batch, with what it was in.
fn in_batch(b: usize, m: u32) -> impl Fn(String) -> String {
    move |e| format!("{e} (batch of {b} numbers at m = {m}; no verdicts from it)")
}

/// A call's forms as the stages pass them on: which go to the card (index and K, in card batches of `chunks`) and
/// which to the processor.
struct Call {
    forms: Vec<Form>,
    m: u32,
    /// The arithmetic of the forms on the card (None when none go there).
    a: Option<Arith>,
    on_card: Vec<(usize, u64)>,
    on_cpu: Vec<usize>,
    /// Numbers per card batch.
    chunk: usize,
}

/// Stage 1's work: the call, and the start values of each card batch.
struct Prepared {
    call: Call,
    starts: Vec<Vec<Vec<u32>>>,
}

/// What one card batch read back at its end (step 4), and the lane whose last block is done again.
struct ReadBack {
    turn: usize,
    end: Vec<Vec<u32>>,
    dt: Vec<Vec<u32>>,
    right: Vec<Vec<u32>>,
    before: Vec<Vec<u32>>,
    dprev: Vec<Vec<u32>>,
}

/// Stage 2's work: the call, and the read-back of each card batch.
struct Ran {
    call: Call,
    backs: Vec<ReadBack>,
}

impl CardDevice {
    /// The card, with `fallback` for the forms the card does not take and the numbers whose check fails.
    pub fn new(card: Card, fallback: CpuDevice) -> Self {
        let (name, memory_bytes) = (card.info().name.clone(), card.info().memory_bytes);
        CardDevice {
            card: Mutex::new(card),
            name,
            memory_bytes,
            fallback,
            batch: None,
            primes: None,
            turns: AtomicUsize::new(0),
            fault: Mutex::new(None),
            blocks_run: AtomicU64::new(0),
            stop_at: Mutex::new(None),
        }
    }

    /// Numbers per card batch in place of the table's.
    pub fn with_batch(mut self, batch: usize) -> Self {
        self.batch = Some(batch.max(1));
        self
    }

    /// Test hook: every batch in the arithmetic of `primes` primes (2 or 3; the rows of [`crate::arith::rows`], as
    /// `kt bench --primes`) in place of the table's choice, through every step of the whole test. The forms the card
    /// takes are those that many primes hold.
    #[doc(hidden)]
    pub fn with_primes(mut self, primes: u32) -> Self {
        self.primes = Some(primes);
        self
    }

    /// Test hook: [`CardDevice::with_primes`]`(3)`.
    #[doc(hidden)]
    pub fn with_three_primes(self) -> Self {
        self.with_primes(3)
    }

    /// The card's arithmetic for a form: the table's row, or with primes set the row of [`crate::arith::rows`].
    fn arith_of(&self, form: &Form) -> Option<Arith> {
        match self.primes {
            Some(p) => arith_tuned(form, &Tuning { primes: Some(p), ..Tuning::default() }).ok(),
            None => arith_for(form),
        }
    }

    /// Whether the card takes a form in this device's arithmetic (with the table's, [`card_takes`]).
    fn takes(&self, form: &Form) -> bool {
        match self.primes {
            Some(_) => form.check_proth_range().is_ok() && self.arith_of(form).is_some(),
            None => card_takes(form),
        }
    }

    /// [`route`] by this device's arithmetic.
    fn route(&self, forms: &[Form]) -> (Vec<(usize, u64)>, Vec<usize>) {
        route_by(forms, |f| self.takes(f))
    }

    /// Test hook: a fault for the next batch on the card (used once).
    #[doc(hidden)]
    pub fn set_fault(&self, f: Option<CardFault>) {
        *self.fault.lock().unwrap() = f;
    }

    /// Test hook: a short checked chain in place of the whole test, r squarings with GMP and t blocks of L on the
    /// card, through the whole test's own steps (the block done again included), for forms of one m that all run on
    /// the card in one batch: whether each lane's check passed. Nothing is tested again on the processor. For sizes
    /// where a whole test takes minutes.
    #[doc(hidden)]
    pub fn short_checks(&self, forms: &[Form], (r, t, l): (u32, u32, u32), fault: Option<CardFault>) -> Result<Vec<bool>> {
        let m = forms.first().map_or(0, |f| f.m);
        let (on_card, on_cpu) = self.route(forms);
        if on_card.is_empty() || !on_cpu.is_empty() || forms.iter().any(|f| f.m != m) {
            return Err("a short chain takes forms of one m that all run on the card".into());
        }
        let a = self.arith_of(&forms[0]).expect("on the card");
        let ks: Vec<u64> = on_card.iter().map(|&(_, k)| k).collect();
        memory_check(&a, ks.len(), self.memory_bytes).map_err(in_batch(ks.len(), m))?;
        let start = Self::start_values(&a, &ks, m, r);
        let rb = {
            let mut card = self.card.lock().map_err(|_| "graphics card: an earlier batch panicked".to_string())?;
            self.run_batch(&mut card, &a, &ks, m, (t, l), &start, fault, None)?.expect("no saves, so the whole batch")
        };
        Ok(Self::judge_batch(&a, &ks, m, (t, l), &rb)?.into_iter().map(|lane| lane.check_ok).collect())
    }

    /// Test hook: with (n, stop), `stop` is raised once the card has run n more blocks of L squarings (as Ctrl+C
    /// would in the middle of a batch); None takes the hook away.
    #[doc(hidden)]
    pub fn stop_after_blocks(&self, hook: Option<(u64, Arc<AtomicBool>)>) {
        let now = self.blocks_run.load(Ordering::SeqCst);
        *self.stop_at.lock().unwrap() = hook.map(|(n, stop)| (now + n, stop));
    }

    /// Test hook: the blocks of L squarings run on the card since it was opened.
    #[doc(hidden)]
    pub fn blocks_run(&self) -> u64 {
        self.blocks_run.load(Ordering::SeqCst)
    }

    fn block_done(&self) {
        let n = self.blocks_run.fetch_add(1, Ordering::SeqCst) + 1;
        if let Some((at, stop)) = &*self.stop_at.lock().unwrap() {
            if n >= *at {
                stop.store(true, Ordering::SeqCst);
            }
        }
    }

    /// Test hook: the card's blocking reads in its last batch, all of them and those in the middle of its work
    /// ([`Card::read_counts`]).
    #[doc(hidden)]
    pub fn read_counts(&self) -> (u64, u64) {
        self.card.lock().unwrap().read_counts()
    }

    /// Test hook: the calls that reached the card since it was opened ([`Card::calls`]).
    #[doc(hidden)]
    pub fn card_calls(&self) -> u64 {
        self.card.lock().unwrap().calls()
    }

    /// Test hook: the residues x_m at the end of a batch run on the card ([`StagedDevice::run`]), reduced modulo N
    /// and out of the R-form, lane by lane over its card batches.
    #[doc(hidden)]
    pub fn end_residues(ran: &(dyn Any + Send)) -> Vec<Integer> {
        let Ran { call, backs } = ran.downcast_ref::<Ran>().expect("a batch run on the card");
        let Some(a) = &call.a else { return Vec::new() };
        let rbits = r_bits(a, call.m);
        backs
            .iter()
            .enumerate()
            .flat_map(|(i, rb)| {
                call.ks(i).into_iter().zip(&rb.end).map(|(k, z)| {
                    let n = modulus(k, call.m);
                    from_r_form(&(digits_to_int(z, a.d) % &n), &n, rbits)
                })
            })
            .collect()
    }

    /// Step 1 for one card batch, on the processor's threads: x_r in R-form per number.
    fn start_values(a: &Arith, ks: &[u64], m: u32, r: u32) -> Vec<Vec<u32>> {
        let rbits = r_bits(a, m);
        ks.par_iter()
            .map(|&k| {
                let n = modulus(k, m);
                let mut x = Integer::from(3).pow_mod(&Integer::from(k), &n).expect("positive exponent");
                for _ in 0..r {
                    x.square_mut();
                    x %= &n;
                }
                int_to_digits(&to_r_form(&x, &n, rbits), a.d, a.len)
            })
            .collect()
    }

    /// Steps 2 to 4 of one card batch on the card, from its start values, in t blocks of L squarings: the
    /// read-back, or an error for the whole batch. With `saving`, from the state it gives, if any, and with saves
    /// in the middle ([`StagedDevice::run_saving`]): None when the batch stopped after a save.
    ///
    /// A save after block j: d_(j−1) is kept before the block's product, and after it the check's right side
    /// d_(j−1)^(2^L)·x_r is made beside the chain (L more squarings and a product); x_j, d_j, the right side and
    /// d_(j−1) are read back and judged on the processor as at the end of the batch (the check, and the product
    /// d_j = d_(j−1)·x_j done again modulo the true N). Only a state whose check passed in every lane is saved; after
    /// a check that failed, the batch saves no more and runs to its end, where that lane is tested again. While
    /// saves are on, the processor keeps at most two blocks queued ahead of the card, so that the time and a stop
    /// are seen as the card goes.
    #[allow(clippy::too_many_arguments)]
    fn run_batch(
        &self,
        card: &mut Card,
        a: &Arith,
        ks: &[u64],
        m: u32,
        (t, l): (u32, u32),
        start: &[Vec<u32>],
        fault: Option<CardFault>,
        mut saving: Option<Saving>,
    ) -> Result<Option<ReadBack>> {
        let b = ks.len();
        let err = in_batch(b, m);
        let mut card_ks = ks.to_vec();
        if let Some(CardFault::WrongK { lane }) = fault {
            let k = card_ks[lane];
            card_ks[lane] = if (k + 2) >> K_BITS == 0 { k + 2 } else { k - 2 };
        }
        card.load(a, &card_ks, m).map_err(&err)?;
        let turn = self.turns.fetch_add(1, Ordering::Relaxed) % b;
        let mut c = || -> std::result::Result<_, String> {
            let (first, x, d) = match saving.as_mut().and_then(|s| s.from.take()) {
                Some((j, x, d)) => (j + 1, x, d),
                None => (1, start.to_vec(), start.to_vec()),
            };
            card.write(Slot::X, &x)?;
            card.write(Slot::D, &d)?;
            card.write(Slot::Start, start)?;
            let word = |card: &mut Card, blk: u32| -> std::result::Result<(), String> {
                if let Some(CardFault::Word { lane, block }) = fault {
                    if block == blk {
                        let mut x = card.read(Slot::X)?;
                        x[lane][1] ^= 1;
                        card.write(Slot::X, &x)?;
                    }
                }
                Ok(())
            };
            // 2. Blocks 1 to t − 1, d ← d·x after each; with saves, the check and a save where one is due.
            let mut marks: VecDeque<Mark> = VecDeque::new();
            let mut last = Instant::now();
            let mut checking = saving.is_some();
            for blk in first..t {
                let due = match &saving {
                    Some(s) if checking => {
                        while marks.len() >= 2 {
                            marks.pop_front().expect("two marks").wait()?;
                        }
                        (s.mid.stop)() || last.elapsed() >= s.mid.interval
                    }
                    _ => false,
                };
                if due {
                    card.copy(Slot::D, Slot::Prev)?;
                }
                card.square(Slot::X, l)?;
                word(card, blk)?;
                card.product(Slot::D, Slot::X)?;
                if fault == Some(CardFault::Lost { block: blk }) {
                    card.provoke_error()?;
                }
                self.block_done();
                if due {
                    card.copy(Slot::Prev, Slot::Kept)?;
                    card.square(Slot::Prev, l)?;
                    card.product(Slot::Prev, Slot::Start)?;
                    let (x, d) = (card.read(Slot::X)?, card.read(Slot::D)?);
                    let (right, dprev) = (card.read(Slot::Prev)?, card.read(Slot::Kept)?);
                    marks.clear();
                    let s = saving.as_mut().expect("saves are on");
                    match Self::judge_mid(a, ks, m, &x, &d, &right, &dprev) {
                        Some(lanes) => {
                            let squarings = u64::from(s.r) + u64::from(blk) * u64::from(l);
                            (s.mid.save)(&Part { squarings, block: l, lanes })?;
                            last = Instant::now();
                            if (s.mid.stop)() {
                                return Ok(None);
                            }
                        }
                        None => checking = false,
                    }
                } else if checking {
                    marks.push_back(card.mark()?);
                }
            }
            // 3. The check's right side d_{t−1}^(2^L)·x_r (in Start), then the last block from the residue kept
            // for the block done again.
            card.copy(Slot::X, Slot::Kept)?;
            card.copy(Slot::D, Slot::X)?;
            card.square(Slot::X, l)?;
            card.product(Slot::Start, Slot::X)?;
            // d_{t−1} kept for the last product done again with GMP, read back with the rest at the end.
            card.copy(Slot::D, Slot::Prev)?;
            card.copy(Slot::Kept, Slot::X)?;
            card.square(Slot::X, l)?;
            word(card, t)?;
            card.product(Slot::D, Slot::X)?;
            // 4. The read-back.
            Ok(Some((card.read(Slot::X)?, card.read(Slot::D)?, card.read(Slot::Start)?, card.read(Slot::Kept)?, card.read(Slot::Prev)?)))
        };
        Ok(c().map_err(&err)?.map(|(end, dt, right, before, dprev)| ReadBack { turn, end, dt, right, before, dprev }))
    }

    /// The check at a save in the middle of a card batch, on the processor (see [`CardDevice::run_batch`]): x_j and
    /// d_j of every lane as numbers below N when the check and the product done again passed in every lane.
    fn judge_mid(
        a: &Arith,
        ks: &[u64],
        m: u32,
        x: &[Vec<u32>],
        d: &[Vec<u32>],
        right: &[Vec<u32>],
        dprev: &[Vec<u32>],
    ) -> Option<Vec<(Integer, Integer)>> {
        let rbits = r_bits(a, m);
        (0..ks.len())
            .into_par_iter()
            .map(|i| {
                let n = modulus(ks[i], m);
                let red = |z: &[u32]| digits_to_int(z, a.d) % &n;
                let (xi, di) = (red(&x[i]), red(&d[i]));
                let gerbicz = di != 0 && red(&right[i]) == di;
                let product = Integer::from(&di << rbits) % &n == (red(&dprev[i]) * &xi) % &n;
                (gerbicz && product).then(|| (from_r_form(&xi, &n, rbits), from_r_form(&di, &n, rbits)))
            })
            .collect()
    }

    /// The state of a part batch in the card's digits: x and d of every lane in R-form.
    fn part_digits(a: &Arith, ks: &[u64], m: u32, part: &Part) -> (Lanes, Lanes) {
        let rbits = r_bits(a, m);
        let digits = |z: &Integer, n: &Integer| int_to_digits(&to_r_form(z, n, rbits), a.d, a.len);
        ks.iter()
            .zip(&part.lanes)
            .map(|(&k, (x, d))| {
                let n = modulus(k, m);
                (digits(x, &n), digits(d, &n))
            })
            .unzip()
    }

    /// Steps 4 and 6 of one card batch of t blocks of L squarings on the processor: the card's word on each lane,
    /// or an error for the whole batch when the block done again differs.
    fn judge_batch(a: &Arith, ks: &[u64], m: u32, (t, l): (u32, u32), rb: &ReadBack) -> Result<Vec<Lane>> {
        let b = ks.len();
        let rbits = r_bits(a, m);
        let ReadBack { turn, end, dt, right, before, dprev } = rb;
        let turn = *turn;
        // 6. The block done again with GMP, beside the judging.
        let replay = || -> Result<()> {
            let n = modulus(ks[turn], m);
            let x0 = from_r_form(&(digits_to_int(&before[turn], a.d) % &n), &n, rbits);
            let want = x0.pow_mod(&(Integer::from(1) << l), &n).expect("positive exponent");
            let got = from_r_form(&(digits_to_int(&end[turn], a.d) % &n), &n, rbits);
            if got != want {
                return Err(format!(
                    "graphics card: the block done again with GMP differs from the card's for K = {} (lane {turn} \
                     of a batch of {b} at m = {m}); the card's arithmetic is not to be trusted, no verdicts from this batch",
                    ks[turn]
                ));
            }
            Ok(())
        };
        // 4. Judging with GMP modulo the true N.
        let judge = || -> Vec<Lane> {
            (0..b)
                .into_par_iter()
                .map(|i| {
                    let n = modulus(ks[i], m);
                    let red = |z: &[u32]| digits_to_int(z, a.d) % &n;
                    let d = red(&dt[i]);
                    // The Gerbicz check, and the last product d_t = d_{t−1}·x_m·R⁻¹ done again modulo the true N:
                    // the card's two sides of the check are equal as integers when it reduces modulo a wrong N
                    // (`wrong_k_is_caught` in tests/whole_tests.rs), the product is not.
                    let gerbicz = d != 0 && red(&right[i]) == d;
                    let product = Integer::from(&d << rbits) % &n == (red(&dprev[i]) * red(&end[i])) % &n;
                    let check_ok = gerbicz && product;
                    let nine = to_r_form(&Integer::from(9), &n, rbits);
                    Lane { check_ok, prp: red(&end[i]) == nine, squarings: u64::from((t + 1) * l) }
                })
                .collect()
        };
        let (again, lanes) = rayon::join(replay, judge);
        again?;
        Ok(lanes)
    }
}

/// Whether the card takes a form: inside its table (5,000 digits to the longest length built), K odd and below 2^47.
fn card_takes(form: &Form) -> bool {
    form.check_proth_range().is_ok() && arith_for(form).is_some()
}

/// The forms of a batch of one m for the card (index and K), and those for the processor: outside the card's table
/// or range, or N with the factor 3 or 5 (the processor answers those without a test).
#[cfg(test)]
fn route(forms: &[Form]) -> (Vec<(usize, u64)>, Vec<usize>) {
    route_by(forms, card_takes)
}

/// [`route`] with `takes` saying which forms the card's arithmetic holds.
fn route_by(forms: &[Form], takes: impl Fn(&Form) -> bool) -> (Vec<(usize, u64)>, Vec<usize>) {
    let mut on_card: Vec<(usize, u64)> = Vec::new();
    let mut on_cpu: Vec<usize> = Vec::new();
    for (i, f) in forms.iter().enumerate() {
        match f.k.to_u64() {
            Some(k) if takes(f) && !has_3_or_5(k, f.m) => on_card.push((i, k)),
            _ => on_cpu.push(i),
        }
    }
    (on_card, on_cpu)
}

impl Call {
    /// The K of card batch `i`.
    fn ks(&self, i: usize) -> Vec<u64> {
        self.on_card.chunks(self.chunk).nth(i).expect("a card batch of the call").iter().map(|&(_, k)| k).collect()
    }

    fn chunks(&self) -> usize {
        self.on_card.len().div_ceil(self.chunk)
    }
}

impl FermatDevice for CardDevice {
    fn name(&self) -> String {
        self.name.clone()
    }

    /// Forms inside the card's table (5,000 digits to the longest length built) with K below 2^47.
    fn accepts(&self, form: &Form) -> bool {
        self.takes(form)
    }

    /// The three stages one after the other.
    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        self.judge(self.run(self.prepare(forms)?)?)
    }

    fn staged(&self) -> Option<&dyn StagedDevice> {
        Some(self)
    }
}

impl StagedDevice for CardDevice {
    /// Routes the forms, refuses a card batch the card has no memory for, and makes the start values (step 1) on
    /// the processor's threads. No call reaches the card.
    fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>> {
        let m = forms.first().map_or(0, |f| f.m);
        if let Some(f) = forms.iter().find(|f| f.m != m) {
            return Err(format!("the graphics card tests a batch of one m; this one has m = {m} and m = {}", f.m));
        }
        let (on_card, on_cpu) = self.route(forms);
        let a = on_card.first().map(|&(i, _)| self.arith_of(&forms[i]).expect("accepted"));
        let chunk = a.as_ref().map_or(1, |a| self.batch.unwrap_or(a.batch));
        let call = Call { forms: forms.to_vec(), m, a, on_card, on_cpu, chunk };
        let mut starts = Vec::new();
        if let Some(a) = &call.a {
            for i in 0..call.chunks() {
                let ks = call.ks(i);
                memory_check(a, ks.len(), self.memory_bytes).map_err(in_batch(ks.len(), m))?;
            }
            for i in 0..call.chunks() {
                starts.push(Self::start_values(a, &call.ks(i), m, blocks(m).0));
            }
        }
        Ok(Box::new(Prepared { call, starts }))
    }

    /// Steps 2 to 4 of every card batch of the call on the card, each with one read-back at its end.
    fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>> {
        let Prepared { call, starts } =
            *prepared.downcast::<Prepared>().map_err(|_| "graphics card: run was given no prepared batch".to_string())?;
        let mut backs = Vec::new();
        if let Some(a) = &call.a {
            let mut card = self.card.lock().map_err(|_| "graphics card: an earlier batch panicked".to_string())?;
            for (i, start) in starts.iter().enumerate() {
                let fault = self.fault.lock().unwrap().take();
                let (_, t, l) = blocks(call.m);
                let rb = self.run_batch(&mut card, a, &call.ks(i), call.m, (t, l), start, fault, None)?;
                backs.push(rb.expect("no saves, so the whole batch"));
            }
        }
        Ok(Box::new(Ran { call, backs }))
    }

    /// [`StagedDevice::run`] with saves in the middle where the call is one card batch (a call of several runs whole).
    fn run_saving(&self, prepared: Box<dyn Any + Send>, mid: &mut MidBatch) -> Result<Option<Box<dyn Any + Send>>> {
        let Prepared { call, starts } =
            *prepared.downcast::<Prepared>().map_err(|_| "graphics card: run was given no prepared batch".to_string())?;
        let (Some(a), 1) = (&call.a, starts.len()) else {
            return self.run(Box::new(Prepared { call, starts })).map(Some);
        };
        let (r, t, l) = blocks(call.m);
        let ks = call.ks(0);
        let from = mid.resume.take().map(|p| {
            let (x, d) = Self::part_digits(a, &ks, call.m, &p);
            ((p.squarings - u64::from(r)) as u32 / l, x, d)
        });
        let mut card = self.card.lock().map_err(|_| "graphics card: an earlier batch panicked".to_string())?;
        let fault = self.fault.lock().unwrap().take();
        let saving = Saving { mid, r, from };
        let rb = self.run_batch(&mut card, a, &ks, call.m, (t, l), &starts[0], fault, Some(saving))?;
        drop(card);
        Ok(rb.map(|rb| Box::new(Ran { call, backs: vec![rb] }) as Box<dyn Any + Send>))
    }

    /// A state fits when the batch is one card batch of these forms, the state has one lane per number on the
    /// card, each x below N and d between 0 and N, and its squarings are those after a block of this chain other
    /// than the last (blocks of the same length).
    fn part_fits(&self, forms: &[Form], part: &Part) -> std::result::Result<(), String> {
        let m = forms.first().map_or(0, |f| f.m);
        let (on_card, _) = self.route(forms);
        let Some(a) = on_card.first().map(|&(i, _)| self.arith_of(&forms[i]).expect("accepted")) else {
            return Err("no number of the batch runs on the card".into());
        };
        if forms.iter().any(|f| f.m != m) || on_card.len() > self.batch.unwrap_or(a.batch) {
            return Err("the batch is not one card batch of one m".into());
        }
        let (r, t, l) = blocks(m);
        if part.block != l {
            return Err(format!("its blocks are {} squarings, the card's here {l}", part.block));
        }
        let j = part.squarings.checked_sub(u64::from(r)).filter(|s| s % u64::from(l) == 0).map(|s| s / u64::from(l));
        if !j.is_some_and(|j| j >= 1 && j < u64::from(t)) {
            return Err(format!("squaring {} is not a point the card saves at", part.squarings));
        }
        if part.lanes.len() != on_card.len() {
            return Err(format!("it holds {} numbers, the card runs {} of this batch", part.lanes.len(), on_card.len()));
        }
        for (&(_, k), (x, d)) in on_card.iter().zip(&part.lanes) {
            let n = modulus(k, m);
            if *x >= n || *d <= 0 || *d >= n || *x < 0 {
                return Err(format!("its numbers for K = {k} are not residues modulo N"));
            }
        }
        Ok(())
    }

    /// Steps 4 to 6 on the processor: the checks and verdicts of every card batch, the block done again, and the
    /// processor's tests of its own forms and of the numbers whose check failed.
    fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>> {
        let Ran { call, backs } =
            *ran.downcast::<Ran>().map_err(|_| "graphics card: judge was given no batch run on the card".to_string())?;
        let forms = &call.forms;
        let mut out: Vec<Option<(FermatResult, ArithStats)>> = vec![None; forms.len()];
        // Lanes whose check failed: the verdict and counts from the processor, with the card's added (its squarings
        // and its failed check, and one test done again).
        let mut again: Vec<(usize, ArithStats)> = Vec::new();
        if let Some(a) = &call.a {
            for (i, (chunk, rb)) in call.on_card.chunks(call.chunk).zip(&backs).enumerate() {
                let (_, t, l) = blocks(call.m);
                let lanes = Self::judge_batch(a, &call.ks(i), call.m, (t, l), rb)?;
                for (&(i, _), lane) in chunk.iter().zip(lanes) {
                    let mut stats = ArithStats { fft_squarings: lane.squarings, gerbicz_checks: 1, ..Default::default() };
                    if lane.check_ok {
                        out[i] = Some((FermatResult { probable_prime: lane.prp, base: 3 }, stats));
                    } else {
                        stats.gerbicz_failures = 1;
                        stats.fft_fallbacks = 1;
                        again.push((i, stats));
                    }
                }
            }
        }
        // 5. The processor: its own forms and the numbers tested again.
        let idx: Vec<usize> = call.on_cpu.iter().copied().chain(again.iter().map(|&(i, _)| i)).collect();
        if !idx.is_empty() {
            let fs: Vec<Form> = idx.iter().map(|&i| forms[i].clone()).collect();
            let res = self.fallback.fermat(&fs)?;
            for (&i, (v, s)) in idx.iter().zip(res) {
                out[i] = Some((v, s));
            }
            for (i, s) in &again {
                out[*i].as_mut().expect("answered").1.add(s);
            }
        }
        Ok(out.into_iter().map(|o| o.expect("every form was answered")).collect())
    }

    /// The table's batch for the form (or the one set with [`CardDevice::with_batch`]).
    fn batch(&self, form: &Form) -> usize {
        self.batch.or_else(|| self.arith_of(form).map(|a| a.batch)).unwrap_or(1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn form(k: u64, m: u32) -> Form {
        Form { k: Integer::from(k), m }
    }

    /// A form outside the card's table inside a batch of one m goes to the processor with the rest still on the
    /// card; a batch whose m is above the longest length goes to the processor whole. Needs no card.
    #[test]
    fn forms_outside_the_table_are_routed_to_the_processor() {
        // At m = 16,568 a 40-bit K makes 5,000 digits, K = 3 only 4,989.
        let m = 16568;
        let k40 = ((1u64 << 39) + 1..).step_by(2).find(|&k| !has_3_or_5(k, m)).unwrap();
        assert!(!has_3_or_5(3, m));
        let fs = [form(3, m), form(k40, m), form((1 << 47) + 1, m)];
        assert!(fs[0].digits() < 5000 && fs[1].digits() >= 5000);
        let (card, cpu) = route(&fs);
        assert_eq!(card, vec![(1, k40)]);
        assert_eq!(cpu, vec![0, 2]);
        // Above the longest length built (about 1.18 million digits): every form to the processor.
        let top = crate::arith::largest_m();
        let fs = [form(k40, top + 1), form(k40 + 2, top + 1)];
        assert_eq!(route(&fs), (vec![], vec![0, 1]));
    }
}
