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
//! Every OpenCL error inside a batch is an error for the call, never a verdict.

use crate::arith::{arith_for, digits_to_int, from_r_form, int_to_digits, r_bits, to_r_form, Arith, K_BITS};
use crate::card::{memory_check, Card, Slot};
use kt_core::device::{CpuDevice, FermatDevice, StagedDevice};
use kt_core::family::{Form, Result};
use kt_core::proof::{gerbicz_blocks_at, ArithStats, FermatResult};
use rayon::prelude::*;
use rug::Integer;
use std::any::Any;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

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
    /// Card batches run so far: whose turn the block done again is.
    turns: AtomicUsize,
    fault: Mutex<Option<CardFault>>,
}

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
            turns: AtomicUsize::new(0),
            fault: Mutex::new(None),
        }
    }

    /// Numbers per card batch in place of the table's.
    pub fn with_batch(mut self, batch: usize) -> Self {
        self.batch = Some(batch.max(1));
        self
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
        let (on_card, on_cpu) = route(forms);
        if on_card.is_empty() || !on_cpu.is_empty() || forms.iter().any(|f| f.m != m) {
            return Err("a short chain takes forms of one m that all run on the card".into());
        }
        let a = arith_for(&forms[0]).expect("on the card");
        let ks: Vec<u64> = on_card.iter().map(|&(_, k)| k).collect();
        memory_check(&a, ks.len(), self.memory_bytes).map_err(in_batch(ks.len(), m))?;
        let start = Self::start_values(&a, &ks, m, r);
        let rb = {
            let mut card = self.card.lock().map_err(|_| "graphics card: an earlier batch panicked".to_string())?;
            self.run_batch(&mut card, &a, &ks, m, (t, l), &start, fault)?
        };
        Ok(Self::judge_batch(&a, &ks, m, (t, l), &rb)?.into_iter().map(|lane| lane.check_ok).collect())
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
    /// read-back, or an error for the whole batch.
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
    ) -> Result<ReadBack> {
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
            card.write(Slot::X, start)?;
            card.write(Slot::D, start)?;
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
            // 2. Blocks 1 to t − 1, d ← d·x after each.
            for blk in 1..t {
                card.square(Slot::X, l)?;
                word(card, blk)?;
                card.product(Slot::D, Slot::X)?;
                if fault == Some(CardFault::Lost { block: blk }) {
                    card.provoke_error()?;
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
            Ok((card.read(Slot::X)?, card.read(Slot::D)?, card.read(Slot::Start)?, card.read(Slot::Kept)?, card.read(Slot::Prev)?))
        };
        let (end, dt, right, before, dprev) = c().map_err(&err)?;
        Ok(ReadBack { turn, end, dt, right, before, dprev })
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
fn route(forms: &[Form]) -> (Vec<(usize, u64)>, Vec<usize>) {
    let mut on_card: Vec<(usize, u64)> = Vec::new();
    let mut on_cpu: Vec<usize> = Vec::new();
    for (i, f) in forms.iter().enumerate() {
        match f.k.to_u64() {
            Some(k) if card_takes(f) && !has_3_or_5(k, f.m) => on_card.push((i, k)),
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
        card_takes(form)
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
        let (on_card, on_cpu) = route(forms);
        let a = on_card.first().map(|&(i, _)| arith_for(&forms[i]).expect("accepted"));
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
                backs.push(self.run_batch(&mut card, a, &call.ks(i), call.m, (t, l), start, fault)?);
            }
        }
        Ok(Box::new(Ran { call, backs }))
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
        self.batch.or_else(|| arith_for(form).map(|a| a.batch)).unwrap_or(1)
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
        // Above the longest length built (about 828,500 digits): every form to the processor.
        let top = crate::arith::largest_m();
        let fs = [form(k40, top + 1), form(k40 + 2, top + 1)];
        assert_eq!(route(&fs), (vec![], vec![0, 1]));
    }
}
