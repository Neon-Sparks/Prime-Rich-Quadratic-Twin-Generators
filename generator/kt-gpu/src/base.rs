//! The checked Fermat test of the base family on the card: b^(2^n) + 1 (`gfermat`), Φ_(3·2^n)(b) =
//! b^(2^n) − b^(2^(n−1)) + 1 (`cyclo-plus`, and the first member of `cyclo`) and N₋ = b^(2^n) − b^(2^(n−1)) − 1
//! (`cyclo-minus`, and the second member of `cyclo`), as the processor's chain of
//! `kt_core::vsq::base` runs it: D = 2^n signed digits base b per number, one step y ← y²·3^bit modulo N, the
//! Gerbicz–Li check of [`kt_core::vsq::base::fermat_with`] (the same code on both devices) and GMP for any number
//! whose chain or check fails. Design: `research/stage2_novel_ideas.md`, "The card's checked Fermat test for
//! `gfermat` and `cyclo-plus`" and "The card's test of the −1 cyclotomic member".
//!
//! **The step on the card.** The card's two-prime transform (exact: modulo P1 = 2130706433 and P2 = 2013265921,
//! zero-padded cyclic, length 2D) squares the digit vector; the kernel `bstep` rebuilds each coefficient (Garner),
//! takes it as the integer in (−P/2, P/2) (P = P1·P2), reduces modulo X^D + 1, Φ(X) = X^D − X^M + 1 or
//! X^D − X^M − 1 (M = D/2) with additions, multiplies by 3 where the bit is 1, and carries base b in two parallel
//! rounds (`kernels.cl`, BASE 1, 2 and 3). For X^D − X^M − 1, with Y = X^M: Y² ≡ Y + 1 and Y³ ≡ 2Y + 1, so the
//! square's blocks C0 + Y·C1 + Y²·C2 + Y³·C3 (M coefficients each) fold to (C0 + C2 + C3) + Y·(C1 + C2 + 2·C3), and a
//! digit carried past the top comes back as +digit at place 0 and at place M.
//!
//! **The bound** ([`bound`]), a proof, not a measurement. With every digit |a| ≤ h, every coefficient of the
//! acyclic square has |c| ≤ D·h² (D products at most), and a reduced and tripled value |3e| ≤ 3·T·h² with T = D
//! (b^(2^n) + 1: e_j = c_j − c_(j+D), D products in all), T = 3D/2 (Φ: three or two coefficients, 3D/2 products
//! in all) or T = 5D/2 (N₋: e_(M+u) = c_(M+u) + c_(D+u) + 2·c_(D+M+u) has (M + u + 1) + (D − 1 − u) + 2·(M − 1 − u)
//! = 5D/2 − 2 − 2u products, the most at u = 0; the low half at most D + M − 1). Garner's value is c itself where D·h² ≤ (P − 1)/2, and the kernel's 64-bit integers hold every value
//! where 3·T·h² ≤ 2^63 − 1. The digit bound h after the carries: with hb = ⌈b/2⌉, a value v splits into K
//! balanced digits (K − 1 splits r ∈ (−b/2, b/2], each quotient at most ⌊(|v| + hb)/b⌋ in size, until it is at
//! most hb; that quotient is the last digit); a place takes at most c·K digits (c = 1, or 2 for Φ and N₋, whose
//! places M to M + K − 2 also take the digits that pass the top), so its sum is at most c·K·hb; the second round
//! splits that once, its quotient at most H = ⌊(c·K·hb + hb)/b⌋, and a place takes its own remainder and at most c
//! such quotients (place 0: one, with its sign turned, or for N₋ kept; the place M of Φ and N₋: two), so
//! h = hb + c·H. Starting from h = hb (the
//! digits the processor writes), the rule is applied until h no longer grows; the card takes b where it settles
//! with both conditions held and K ≤ [`K_MAX`] (the kernel's loops). The kernel still checks the last quotient of
//! each split and each digit it writes against these bounds and flags the number if one is passed (a fault; the
//! number is then tested with GMP).
//!
//! **Three primes** ([`bound3`]). Above the two-prime bound, and at every n above [`N_TWO_MAX`] (the two-prime
//! lengths end at 2^20), the step runs on the card's three-prime transform (P3 = 1711276033): Garner's value is kept
//! whole in 128 bits and centred, the reduction and the factor 3 are 128-bit additions, and the first split of each
//! value is a long division in 32-bit pieces; from its quotient on, the carries are the two-prime code. The carry's
//! numbers K, hb and h are the same; the conditions are D·h² ≤ (P1·P2·P3 − 1)/2, the first quotient
//! ⌊(3·T·h² + hb)/b⌋ < 2^62, h < P3 (a negative digit is read as p + d for each prime) and K ≤ [`K_MAX`]. They hold
//! for every b below the kinds' `B_LIMIT` = 2^31 at every n the card takes; only the smallest b fail (K > 16).
//!
//! **Where the card is used** ([`card_takes`], [`card_primes`]): n from [`N_CARD_MIN`] to [`N_CARD_MAX`] (lengths
//! 2^12 to 2^24), b from 3 up to [`card_limit`] with the bound of one path holding: two primes where n ≤
//! [`N_TWO_MAX`] and [`bound`] holds (two transforms in place of three), else three; a batch runs on three primes when
//! one of its b needs them. Every other b and n on the processor. N₋'s larger T lowers its two-prime limits by
//! log2(5/3)/2 ≈ 0.37 bit against Φ's; on three primes it too takes every b of the kinds' range from n = 11 to 23
//! (except the smallest b, whose carries need more than 16 digits: b = 3 everywhere, 4 from n = 19, 5 at n = 23).

use crate::arith::{prime_product, rows, Arith, PRIMES};
use crate::card::{base_memory_check, Card};
use kt_core::device::{BaseDevice, DeviceReport, FermatDevice};
use kt_core::family::{Form, Result};
use kt_core::kind::base::{BaseMember, B_LIMIT};
use kt_core::proof::{ArithStats, FermatResult};
use kt_core::vsq::base::{digits_value, fermat_with, residue_digits, BaseSteps};
use rayon::prelude::*;
use rug::Integer;
use std::collections::HashMap;
use std::sync::Mutex;
use std::time::Instant;

/// The least and the largest level n the card takes.
pub const N_CARD_MIN: u32 = 11;
pub const N_CARD_MAX: u32 = 23;
/// The largest level with a two-prime length (2^20); above it, and above the two-prime bound, three primes.
pub const N_TWO_MAX: u32 = 19;
/// The most digits a value splits into in `bstep`.
pub const K_MAX: u32 = 16;
/// The least b the card takes (with b = 2 the balanced digits 0 and 1 cannot hold every residue).
pub const B_MIN: u64 = 3;

/// The carry's numbers for one b: K digits per split, hb = ⌈b/2⌉ and the digit bound h after the carries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bound {
    pub k: u32,
    pub hb: u64,
    pub h: u64,
}

/// The kernel's code for a member: 1 for b^(2^n) + 1, 2 for Φ, 3 for N₋ = b^(2^n) − b^(2^(n−1)) − 1. An Option so
/// that a member without a chain could say so; every member has one now.
pub fn member_code(member: BaseMember) -> Option<u32> {
    match member {
        BaseMember::GFermat => Some(1),
        BaseMember::CycloPlus => Some(2),
        BaseMember::CycloMinus => Some(3),
    }
}

/// T of the module notes for the member's code at D = 2^n: the most products in one reduced value (D for code 1,
/// 3D/2 for code 2, 5D/2 for code 3, whose fold adds 2·C3).
fn terms(code: u32, d: u128) -> u128 {
    match code {
        1 => d,
        2 => 3 * d / 2,
        _ => 5 * d / 2,
    }
}

/// The two-prime bound of the module notes for the member, b and n: Some where the card's two-prime step is exact
/// for every residue in digits up to h, None where it is not proved (or the member has no chain). Pure integer
/// arithmetic; does not look at the range of n the card has lengths for.
pub fn bound(member: BaseMember, b: u64, n: u32) -> Option<Bound> {
    bound_with(member, b, n, 2)
}

/// The three-prime bound of the module notes: Some where the card's three-prime step (128-bit rebuild and first
/// split) is exact for every residue in digits up to h.
pub fn bound3(member: BaseMember, b: u64, n: u32) -> Option<Bound> {
    bound_with(member, b, n, 3)
}

/// The bound with `primes` primes (2 or 3). The carry's numbers (K, hb, h) are the same for both; the conditions
/// differ: two primes need D·h² ≤ (P1·P2 − 1)/2 and every value below 2^63 (3·T·h² ≤ 2^63 − 1); three primes need
/// D·h² ≤ (P1·P2·P3 − 1)/2 (values are held in 128 bits), the first quotient of each split below 2^62
/// (⌊(3·T·h² + hb)/b⌋ < 2^62, so that the rest of the split and the sums run in 64 bits), and h below P3 (a
/// negative digit d is read into the transform as p + d for every prime, and the smallest is P3).
fn bound_with(member: BaseMember, b: u64, n: u32, primes: u32) -> Option<Bound> {
    let code = member_code(member)?;
    let cyclo = code != 1;
    if !(B_MIN..B_LIMIT).contains(&b) || n == 0 || n > 30 || !(2..=3).contains(&primes) {
        return None;
    }
    let d = 1u128 << n;
    let terms = terms(code, d);
    let c: u128 = if cyclo { 2 } else { 1 };
    let half_p = (prime_product(primes) - 1) / 2;
    let (b128, hb) = (u128::from(b), u128::from(b.div_ceil(2)));
    let mut h = hb;
    for _ in 0..64 {
        let h2 = h * h;
        if d * h2 > half_p {
            return None;
        }
        if primes == 2 && 3 * terms * h2 > i64::MAX as u128 {
            return None;
        }
        if primes == 3 && ((3 * terms * h2 + hb) / b128 >= 1 << 62 || h >= u128::from(PRIMES[2])) {
            return None;
        }
        let mut x = 3 * terms * h2;
        let mut k = 1u32;
        while x > hb {
            x = (x + hb) / b128;
            k += 1;
        }
        if k > K_MAX {
            return None;
        }
        let big_h = (c * u128::from(k) * hb + hb) / b128;
        let next = hb + c * big_h;
        if next <= h {
            return Some(Bound { k, hb: hb as u64, h: h as u64 });
        }
        h = next;
    }
    None
}

/// The primes the card's step takes for the member, b and n: two where n has a two-prime length
/// (up to [`N_TWO_MAX`]) and [`bound`] holds (two transforms in place of three at the same length), else three
/// where [`bound3`] holds; None where neither is proved (the number goes to the processor).
pub fn card_primes(member: BaseMember, b: u64, n: u32) -> Option<u32> {
    if !level_taken(member, n) {
        return None;
    }
    if n <= N_TWO_MAX && bound(member, b, n).is_some() {
        return Some(2);
    }
    bound3(member, b, n).map(|_| 3)
}

/// The carry's numbers of the card's step for the member, b and n (the same with two primes and with three).
pub fn card_bound(member: BaseMember, b: u64, n: u32) -> Option<Bound> {
    match card_primes(member, b, n)? {
        2 => bound(member, b, n),
        _ => bound3(member, b, n),
    }
}

/// Whether the level n has a length on the card and the member a chain.
fn level_taken(member: BaseMember, n: u32) -> bool {
    member_code(member).is_some() && (N_CARD_MIN..=N_CARD_MAX).contains(&n)
}

/// The largest b below `B_LIMIT` at which `holds` (the largest b whose bound holds, found by halving the interval
/// from b = 1000, where it holds at every n of the range), or None where it does not hold at b = 1000.
fn largest(holds: impl Fn(u64) -> bool) -> Option<u64> {
    let (mut lo, mut hi) = (1000u64, B_LIMIT - 1);
    if !holds(lo) {
        return None;
    }
    while lo < hi {
        let mid = lo + (hi - lo).div_ceil(2);
        if holds(mid) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    Some(lo)
}

/// The largest b at which the card takes the member at level n with either path, or None where it does not take
/// the member at that n.
pub fn card_limit(member: BaseMember, n: u32) -> Option<u64> {
    if !level_taken(member, n) {
        return None;
    }
    largest(|b| card_primes(member, b, n).is_some())
}

/// The largest b of the two-prime path at level n (None from n = [`N_TWO_MAX`] + 1, where only three primes have
/// lengths): above it the card takes three primes.
pub fn two_prime_limit(member: BaseMember, n: u32) -> Option<u64> {
    if !level_taken(member, n) || n > N_TWO_MAX {
        return None;
    }
    largest(|b| bound(member, b, n).is_some())
}

/// Whether the card takes the member, b and n: the level has a length, b is from [`B_MIN`] to [`card_limit`], and
/// the bound of one of its paths holds for this b itself.
pub fn card_takes(member: BaseMember, b: u64, n: u32) -> bool {
    card_primes(member, b, n).is_some() && card_limit(member, n).is_some_and(|l| b <= l)
}

/// The card's arithmetic for level n with `primes` primes: the row of the table at length 2^(n+1) (its passes,
/// local stages, work group and batch), or for length 2^13, where the table has none, one outer pass of 3 stages
/// and 10 local stages (as the row of 2^14 with one stage fewer outside). None outside the card's levels, and for
/// two primes above [`N_TWO_MAX`].
pub fn base_arith_with(n: u32, primes: u32) -> Option<Arith> {
    if !(N_CARD_MIN..=N_CARD_MAX).contains(&n) || (primes == 2 && n > N_TWO_MAX) || !(2..=3).contains(&primes) {
        return None;
    }
    let len = 1usize << (n + 1);
    let all = rows(primes);
    if let Some(a) = all.iter().find(|a| a.len == len) {
        return Some(a.clone());
    }
    let r14 = all.iter().find(|a| a.len == 1 << 14)?;
    Some(Arith { len, outer: vec![3], local: 10, lwg: 64, batch: 64, ..r14.clone() })
}

/// The two-prime arithmetic of level n ([`base_arith_with`]); from n = [`N_TWO_MAX`] + 1 the three-prime one.
pub fn base_arith(n: u32) -> Option<Arith> {
    base_arith_with(n, if n <= N_TWO_MAX { 2 } else { 3 })
}

/// What one checkpoint product (reading the batch back, its conversions and the GMP products of every number) costs
/// in steps of the card's batch: sets the blocks of the card's checked test. Not measured in a recorded test; a
/// larger cost gives fewer, longer blocks and does not touch the check's soundness.
pub const PRODUCT_COST: f64 = 200.0;

/// The blocks of the card's checked test with `bits` bits of exponent.
pub fn card_blocks(bits: u64) -> (u64, u64) {
    let t = ((bits as f64 / PRODUCT_COST).sqrt().round() as u64).clamp(1, bits.max(1));
    (t, bits.div_ceil(t).max(1))
}

/// Test hook: a fault in the card's chain: at step `step` (counted over the chain's steps, the check's included),
/// before it, digit `digit` of lane `lane` changes by `delta`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DigitFault {
    pub lane: usize,
    pub step: u64,
    pub digit: usize,
    pub delta: i64,
}

/// The card's chain for a group of b at one level n: the card's batch (padded with copies of the first b to the
/// batch size, which the kernels are built for), and the processor's copy of the digits and values.
pub struct CardChain<'c> {
    card: &'c mut Card,
    member: BaseMember,
    n: u32,
    primes: u32,
    used: usize,
    batch: usize,
    bw: usize,
    bs: Vec<u64>,
    moduli: Vec<Integer>,
    pows: Vec<Vec<Integer>>,
    /// The digits of every lane of the batch as the processor last knew them.
    host: Vec<Vec<i32>>,
    /// The processor's digits are those on the card / the card's are the processor's.
    host_fresh: bool,
    card_fresh: bool,
    values: Vec<Option<Integer>>,
    failed: Vec<bool>,
    stats: Vec<ArithStats>,
    steps_done: u64,
    fault: Option<DigitFault>,
}

impl<'c> CardChain<'c> {
    /// A chain for the member at level n with the given b (1 to `batch` of them, each taken by [`card_takes`]), on
    /// `card`, its kernels built for `batch` numbers and blocks of up to `block` steps.
    pub fn new(card: &'c mut Card, member: BaseMember, bs: &[u64], n: u32, batch: usize, block: u64) -> Result<CardChain<'c>> {
        Self::new_with(card, member, bs, n, batch, block, None)
    }

    /// Test hook: [`CardChain::new`] on three primes even where every b would take two (each b's three-prime bound
    /// must hold), so that small whole tests reach the three-prime path.
    #[doc(hidden)]
    pub fn new_three(card: &'c mut Card, member: BaseMember, bs: &[u64], n: u32, batch: usize, block: u64) -> Result<CardChain<'c>> {
        if let Some(&b) = bs.iter().find(|&&b| bound3(member, b, n).is_none()) {
            return Err(format!("graphics card: b = {b} at n = {n} is outside the three-prime bound"));
        }
        Self::new_with(card, member, bs, n, batch, block, Some(3))
    }

    fn new_with(
        card: &'c mut Card,
        member: BaseMember,
        bs: &[u64],
        n: u32,
        batch: usize,
        block: u64,
        force: Option<u32>,
    ) -> Result<CardChain<'c>> {
        if bs.is_empty() || bs.len() > batch {
            return Err(format!("graphics card: {} numbers in a batch of {batch}", bs.len()));
        }
        if let Some(&b) = bs.iter().find(|&&b| !card_takes(member, b, n)) {
            return Err(format!(
                "graphics card: {} with b = {b} at n = {n} is outside the card's bound (it takes n from {N_CARD_MIN} to \
                 {N_CARD_MAX} and b up to {:?} at this n)",
                member.label(),
                card_limit(member, n)
            ));
        }
        // Three primes for the whole batch where one of its b needs them.
        let primes = force.unwrap_or_else(|| bs.iter().filter_map(|&b| card_primes(member, b, n)).max().unwrap_or(2));
        let a = base_arith_with(n, primes).ok_or("graphics card: no length for this n")?;
        let code = member_code(member).expect("taken members have a code");
        let lanes: Vec<u64> = (0..batch).map(|i| bs[if i < bs.len() { i } else { 0 }]).collect();
        let params: Vec<[u32; 4]> = lanes
            .iter()
            .map(|&b| {
                let bd = card_bound(member, b, n).expect("taken");
                [b as u32, bd.k, bd.hb as u32, bd.h as u32]
            })
            .collect();
        let bw = (block as usize).div_ceil(32).max(1);
        card.load_base(&a, &params, code, bw)?;
        let (moduli, pows): (Vec<Integer>, Vec<Vec<Integer>>) = bs
            .par_iter()
            .map(|&b| {
                let mut p = vec![Integer::from(b)];
                for k in 1..=n as usize {
                    let s = Integer::from(&p[k - 1] * &p[k - 1]);
                    p.push(s);
                }
                (member.value(b, n), p)
            })
            .unzip();
        let mut one = vec![0i32; 1usize << n];
        one[0] = 1;
        Ok(CardChain {
            card,
            member,
            n,
            primes,
            used: bs.len(),
            batch,
            bw,
            bs: bs.to_vec(),
            moduli,
            pows,
            host: vec![one; batch],
            host_fresh: true,
            card_fresh: false,
            values: vec![None; bs.len()],
            failed: vec![false; bs.len()],
            stats: vec![ArithStats::default(); bs.len()],
            steps_done: 0,
            fault: None,
        })
    }

    /// Test hook: the fault of the next steps (see [`DigitFault`]).
    #[doc(hidden)]
    pub fn inject(&mut self, f: DigitFault) {
        self.fault = Some(f);
    }

    /// Test hook: lane `lane` starts from these D digits (each within the bound's h for its b) instead of a residue,
    /// so that tests can reach the bound's worst case (every digit h, −h, alternating). Its value is read back as
    /// Σ d_j·b^j mod N.
    #[doc(hidden)]
    pub fn set_digits(&mut self, lane: usize, digits: &[i32]) -> Result<()> {
        let h = card_bound(self.member, self.bs[lane], self.n).expect("taken").h;
        if digits.len() != 1usize << self.n || digits.iter().any(|&d| i64::from(d).unsigned_abs() > h) {
            return Err(format!("graphics card: a start of {} digits outside ±{h}", digits.len()));
        }
        self.sync_host()?;
        self.host[lane] = digits.to_vec();
        self.card_fresh = false;
        self.values[lane] = None;
        self.failed[lane] = false;
        Ok(())
    }

    /// The primes of the batch's transform: 2, or 3 where one of its b needs them ([`card_primes`]).
    pub fn primes(&self) -> u32 {
        self.primes
    }

    /// Probe: [`Card::base_parts_time`] on this chain's batch (the transform alone, then the carry kernel alone);
    /// leaves the digits meaningless.
    #[doc(hidden)]
    pub fn parts_time(&mut self, count: u32) -> Result<(f64, f64)> {
        self.sync_card()?;
        self.host_fresh = false;
        self.values.iter_mut().for_each(|v| *v = None);
        self.card.base_parts_time(count)
    }

    /// The b of the group.
    pub fn bs(&self) -> &[u64] {
        &self.bs
    }

    /// The processor's copy brought up to the card's digits.
    fn sync_host(&mut self) -> Result<()> {
        if !self.host_fresh {
            self.host = self.card.base_read()?;
            self.host_fresh = true;
        }
        Ok(())
    }

    /// The card's digits brought up to the processor's copy.
    fn sync_card(&mut self) -> Result<()> {
        if !self.card_fresh {
            self.card.base_write(&self.host)?;
            self.card_fresh = true;
        }
        Ok(())
    }

    /// Steps of one call to the card (at most 32·bw), then its flags.
    fn run(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        let count = (range.end - range.start) as usize;
        if count == 0 {
            return Ok(());
        }
        self.sync_card()?;
        let mut words = vec![0u32; self.batch * self.bw];
        for lane in 0..self.used {
            for (j, i) in range.clone().enumerate() {
                if bit(lane, i) {
                    words[lane * self.bw + j / 32] |= 1 << (j % 32);
                }
            }
        }
        // The padding lanes repeat the first lane's bits.
        for lane in self.used..self.batch {
            let (src, dst) = words.split_at_mut(lane * self.bw);
            dst[..self.bw].copy_from_slice(&src[..self.bw]);
        }
        let was = self.failed.clone();
        self.card.base_steps(&words, count as u32)?;
        self.host_fresh = false;
        self.values.iter_mut().for_each(|v| *v = None);
        let flags = self.card.base_flags()?;
        for lane in 0..self.used {
            if was[lane] {
                continue;
            }
            self.stats[lane].fft_squarings += count as u64;
            if flags[lane] != 0 {
                self.failed[lane] = true;
            }
        }
        self.steps_done += count as u64;
        Ok(())
    }
}

impl BaseSteps for CardChain<'_> {
    fn used(&self) -> usize {
        self.used
    }

    fn modulus(&self, lane: usize) -> &Integer {
        &self.moduli[lane]
    }

    fn set(&mut self, lane: usize, x: &Integer) -> Result<()> {
        assert!(*x >= 0 && *x < self.moduli[lane], "graphics card: residue out of range");
        self.sync_host()?;
        let digits = residue_digits(self.member, x, &self.pows[lane], self.n);
        self.host[lane] = digits.into_iter().map(|v| v as i32).collect();
        self.card_fresh = false;
        self.values[lane] = Some(x.clone());
        self.failed[lane] = false;
        Ok(())
    }

    fn set_one(&mut self, lane: usize) -> Result<()> {
        self.set(lane, &Integer::from(1u32))
    }

    fn get(&mut self, lane: usize) -> Result<Integer> {
        if let Some(v) = &self.values[lane] {
            return Ok(v.clone());
        }
        self.sync_host()?;
        // Every lane's value at once, on the processor's threads.
        let (host, pows, moduli) = (&self.host, &self.pows, &self.moduli);
        let got: Vec<Integer> = (0..self.used)
            .into_par_iter()
            .map(|l| {
                let digits: Vec<i64> = host[l].iter().map(|&v| i64::from(v)).collect();
                let mut v = digits_value(&digits, &pows[l]) % &moduli[l];
                if v < 0 {
                    v += &moduli[l];
                }
                v
            })
            .collect();
        for (slot, v) in self.values.iter_mut().zip(got) {
            *slot = Some(v);
        }
        Ok(self.values[lane].clone().expect("just made"))
    }

    fn failed(&mut self, lane: usize) -> Result<bool> {
        Ok(self.failed[lane])
    }

    fn stats(&self, lane: usize) -> ArithStats {
        self.stats[lane]
    }

    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<()> {
        let call = 32 * self.bw as u64;
        let mut i = range.start;
        while i < range.end {
            let mut end = range.end.min(i + call);
            // A fault due inside this call: run up to it, change the digit, go on.
            if let Some(f) = self.fault {
                if let Some(off) = f.step.checked_sub(self.steps_done).filter(|&o| o < end - i) {
                    self.run(i..i + off, bit)?;
                    i += off;
                    self.sync_host()?;
                    self.host[f.lane][f.digit] += f.delta as i32;
                    self.card_fresh = false;
                    self.values[f.lane] = None;
                    self.fault = None;
                    end = range.end.min(i + call);
                }
            }
            self.run(i..end, bit)?;
            i = end;
        }
        Ok(())
    }

    fn blocks(&self, bits: u64) -> (u64, u64) {
        card_blocks(bits)
    }
}

/// The checked Fermat test of [`kt_core::vsq::base::fermat_checked`] for each b of `bs` (each taken by
/// [`card_takes`], at most `batch`) on the card: per b whether 3^(N−1) ≡ 1 (mod N), and the counts.
pub fn fermat_checked_card(card: &mut Card, member: BaseMember, bs: &[u64], n: u32, batch: usize) -> Result<Vec<(bool, ArithStats)>> {
    fermat_checked_card_with(card, member, bs, n, batch, None)
}

/// [`fermat_checked_card`] with a test fault in the chain.
#[doc(hidden)]
pub fn fermat_checked_card_with(
    card: &mut Card,
    member: BaseMember,
    bs: &[u64],
    n: u32,
    batch: usize,
    fault: Option<DigitFault>,
) -> Result<Vec<(bool, ArithStats)>> {
    let bits = bs.iter().map(|&b| u64::from(member.value(b, n).significant_bits())).max().unwrap_or(1);
    let (_, l) = card_blocks(bits);
    let mut ch = CardChain::new(card, member, bs, n, batch, l)?;
    if let Some(f) = fault {
        ch.inject(f);
    }
    fermat_with(&mut ch)
}

/// Test hook: [`fermat_checked_card`] on three primes even where two would do ([`CardChain::new_three`]).
#[doc(hidden)]
pub fn fermat_checked_card_three(card: &mut Card, member: BaseMember, bs: &[u64], n: u32, batch: usize) -> Result<Vec<(bool, ArithStats)>> {
    let bits = bs.iter().map(|&b| u64::from(member.value(b, n).significant_bits())).max().unwrap_or(1);
    let (_, l) = card_blocks(bits);
    let mut ch = CardChain::new_three(card, member, bs, n, batch, l)?;
    fermat_with(&mut ch)
}

/// The card behind `kt-core`'s [`BaseDevice`] for a hunt of the base family: the batch per level n (from the
/// trial, or the table's row), the card behind a lock.
pub struct BaseCardDevice {
    card: Mutex<Card>,
    name: String,
    batches: Mutex<HashMap<u32, usize>>,
}

impl BaseCardDevice {
    pub fn new(card: Card) -> Self {
        let name = card.info().name.clone();
        BaseCardDevice { card: Mutex::new(card), name, batches: Mutex::new(HashMap::new()) }
    }

    /// The batch at level n is `batch` (the trial's).
    pub fn with_batch(self, n: u32, batch: usize) -> Self {
        self.batches.lock().expect("lock").insert(n, batch.max(1));
        self
    }

    /// Test hook: the batch of the chain the last call loaded on the card.
    #[doc(hidden)]
    pub fn chain_batch(&self) -> Option<usize> {
        self.card.lock().ok().and_then(|c| c.base_batch())
    }

    /// Test hook: the kernel programs the card has built so far.
    #[doc(hidden)]
    pub fn compiles(&self) -> u64 {
        self.card.lock().map(|c| c.compiles()).unwrap_or(0)
    }
}

impl FermatDevice for BaseCardDevice {
    fn name(&self) -> String {
        self.name.clone()
    }
    fn accepts(&self, _form: &Form) -> bool {
        false
    }
    fn fermat(&self, _forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        Err(format!("device {}: made for a hunt of the base family, it does not test K*2^m-1", self.name))
    }
    fn base(&self) -> Option<&dyn BaseDevice> {
        Some(self)
    }
}

impl BaseDevice for BaseCardDevice {
    fn base_name(&self) -> String {
        self.name.clone()
    }
    fn takes(&self, member: BaseMember, b: u64, n: u32) -> bool {
        card_takes(member, b, n)
    }
    fn batch(&self, _member: BaseMember, n: u32) -> usize {
        let set = self.batches.lock().expect("lock").get(&n).copied();
        set.or_else(|| base_arith(n).map(|a| a.batch)).unwrap_or(1)
    }
    fn fermat(&self, member: BaseMember, bs: &[u64], n: u32) -> Result<Vec<(bool, ArithStats)>> {
        // Each chunk of up to a batch gets a chain of `part_lanes` lanes: one number alone (the −1 member of cyclo
        // after a proved +1 member) one lane, a part-filled batch the least of a few fixed counts that holds it.
        let batch = self.batch(member, n);
        let mut card = self.card.lock().map_err(|_| "graphics card: lock poisoned".to_string())?;
        let mut out = Vec::with_capacity(bs.len());
        for chunk in bs.chunks(batch) {
            out.extend(fermat_checked_card(&mut card, member, chunk, n, part_lanes(chunk.len(), batch))?);
        }
        Ok(out)
    }
}

/// The lane counts a part-filled batch may take below the batch itself.
pub const PART_LANES: [usize; 3] = [1, 8, 64];

/// The lanes of the card's chain for `count` numbers in a device whose batch is `batch`: the least of
/// [`PART_LANES`] that holds them and is below the batch, else the batch. Until 0.8.0 a part-filled batch had every
/// lane of the batch (copies of its first b), so 40 numbers in a batch of 1024 cost as much as 1024. The lane count
/// is built into the kernels, so a few fixed counts keep the kernels a hunt builds to a few (at most four per batch),
/// whatever remainders its shuffled windows leave.
pub fn part_lanes(count: usize, batch: usize) -> usize {
    let batch = batch.max(1);
    PART_LANES.into_iter().find(|&l| l < batch && count <= l).unwrap_or(batch)
}

/// The batch sizes the trial tries: the table's batch, its half and its double where `fits`, none above the most
/// numbers the hunt can test (`most`, rounded up to a power of two); where every one is above it, that power of two
/// alone (if it fits).
pub fn trial_sizes(table: usize, most: usize, fits: impl Fn(usize) -> bool) -> Vec<usize> {
    let top = most.max(1).next_power_of_two();
    let sizes: Vec<usize> = [table / 2, table, 2 * table].into_iter().filter(|&b| b >= 1 && b <= top && fits(b)).collect();
    if sizes.is_empty() && top < table.max(1) {
        return [top].into_iter().filter(|&b| fits(b)).collect();
    }
    sizes
}

/// Seconds the trial times one row for: [`TRIAL_SHARE`] of the card's time for the hunt's `most` tests at this row's
/// speed (`per_step` seconds per step of a batch of `batch`, `bits` steps per test), within [`TRIAL_MIN`] and `secs`.
pub fn row_seconds(secs: f64, per_step: f64, bits: f64, batch: usize, most: usize) -> f64 {
    let work = per_step * bits * most.div_ceil(batch.max(1)) as f64;
    (TRIAL_SHARE * work).clamp(TRIAL_MIN.min(secs), secs)
}

/// The share of the tests' predicted time a row of the trial may take, and the least time of a row.
pub const TRIAL_SHARE: f64 = 0.01;
pub const TRIAL_MIN: f64 = 0.05;

/// Seconds of steps before the timed part (the card comes back to speed after a pause).
const WARM_UP: f64 = 0.3;

/// Whole tests per second as a share of what the steps alone stand for (the check's steps, the products and the
/// conversions on the processor); an estimate, which the hunt's measured rate corrects.
pub const WHOLE_TEST_FACTOR: f64 = 0.8;

/// A short check of the card's chain at the hunt's size before its trial: `steps` steps with random bits from
/// random residues of a batch of `b0`, `b0 + step`, … (each taken by the card), two lanes against GMP.
pub fn check_at(card: &mut Card, member: BaseMember, b0: u64, n: u32, steps: u64) -> Result<()> {
    let s = if member == BaseMember::GFermat { 2 } else { 1 };
    let bs: Vec<u64> = (0..4u64).map(|i| b0 + s * i).filter(|&b| card_takes(member, b, n)).collect();
    if bs.is_empty() {
        return Err(format!("graphics card: b = {b0} at n = {n} is outside the card's bound"));
    }
    let mut ch = CardChain::new(card, member, &bs, n, bs.len(), steps)?;
    let mut seed = b0 ^ (u64::from(n) << 40);
    let mut next = || {
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    let mut xs = Vec::new();
    for lane in 0..bs.len() {
        let m = ch.modulus(lane).clone();
        let words: Vec<u64> = (0..m.significant_bits() / 64 + 2).map(|_| next()).collect();
        let x = Integer::from_digits(&words, rug::integer::Order::Lsf) % &m;
        ch.set(lane, &x)?;
        xs.push(x);
    }
    let pattern: Vec<u64> = (0..bs.len()).map(|_| next()).collect();
    let bit = |lane: usize, i: u64| (pattern[lane] >> (i % 64)) & 1 == 1;
    ch.steps(0..steps, &bit)?;
    for lane in [0, bs.len() - 1] {
        let m = ch.modulus(lane).clone();
        let mut want = xs[lane].clone();
        for i in 0..steps {
            want.square_mut();
            if bit(lane, i) {
                want *= 3u32;
            }
            want %= &m;
        }
        if ch.failed(lane)? || ch.get(lane)? != want {
            return Err(format!(
                "graphics card: the base family's chain differs from GMP after {steps} steps ({} with b = {}, n = {n}); \
                 the card's arithmetic is not to be trusted",
                member.label(),
                bs[lane]
            ));
        }
    }
    Ok(())
}

/// The batch trial of the base family at the hunt's member, n and first b (`b0`): the arithmetic's batch, its half
/// and its double (those the card's memory holds; 0.8.0: none above `most`, the most numbers the hunt can test, see
/// [`trial_sizes`]), each stepping after a warm-up from random residues for [`row_seconds`] (at most `secs`, in
/// proportion to the hunt's tests); then two lanes of each against GMP. The fastest batch is taken; tests per second
/// are its steps per second over the exponent's bits, times [`WHOLE_TEST_FACTOR`].
pub fn base_trial(card: &mut Card, member: BaseMember, b0: u64, n: u32, secs: f64, most: usize) -> Result<DeviceReport> {
    let primes = card_primes(member, b0, n).ok_or_else(|| format!("graphics card: b = {b0} at n = {n} is outside the card's bound"))?;
    let a = base_arith_with(n, primes)
        .ok_or_else(|| format!("the graphics card takes n from {N_CARD_MIN} to {N_CARD_MAX} for the base family"))?;
    let bits = member.value(b0, n).significant_bits() as f64;
    let memory = card.info().memory_bytes;
    let s = if member == BaseMember::GFermat { 2 } else { 1 };
    let sizes = trial_sizes(a.batch, most, |b| base_memory_check(a.len, a.primes, b, 64, memory).is_ok());
    let mut rows = Vec::new();
    for &batch in &sizes {
        let bs: Vec<u64> = (0..batch as u64).map(|i| b0 + s * i).filter(|&b| card_takes(member, b, n)).collect();
        let block = 2048;
        let mut ch = CardChain::new(card, member, &bs, n, batch, block)?;
        let starts: Vec<Integer> = (0..bs.len()).map(|l| Integer::from(ch.modulus(l) / 3u32) + 7u32).collect();
        for (l, x) in starts.iter().enumerate() {
            ch.set(l, x)?;
        }
        let no = |_: usize, _: u64| false;
        let probe = 20u64;
        let t = Instant::now();
        ch.steps(0..probe, &no)?;
        ch.get(0)?;
        let per = t.elapsed().as_secs_f64() / probe as f64;
        let row = row_seconds(secs, per, bits, batch, most);
        let warm = ((WARM_UP.min(row) / per) as u64).max(1);
        ch.steps(0..warm, &no)?;
        ch.get(0)?;
        let steps = ((row / per) as u64).clamp(10, 1_000_000);
        let t = Instant::now();
        ch.steps(0..steps, &no)?;
        let pick = [0, bs.len() - 1];
        let got: Vec<Integer> = pick.iter().map(|&l| ch.get(l)).collect::<Result<_>>()?;
        let seconds = t.elapsed().as_secs_f64();
        let total = probe + warm + steps;
        for (&l, g) in pick.iter().zip(&got) {
            let m = ch.modulus(l);
            let want = starts[l].clone().pow_mod(&(Integer::from(1) << total as u32), m).expect("positive modulus");
            if ch.failed(l)? || *g != want {
                return Err(format!(
                    "graphics card: the base family's trial differs from GMP after {total} steps (batch {batch}, n = {n}); \
                     the card's arithmetic is not to be trusted"
                ));
            }
        }
        rows.push((batch, batch as f64 * steps as f64 / seconds / bits * WHOLE_TEST_FACTOR));
    }
    let &(batch, tests_per_second) =
        rows.iter().max_by(|x, y| x.1.total_cmp(&y.1)).ok_or("graphics card: no batch of the trial fits its memory")?;
    Ok(DeviceReport {
        name: card.info().name.clone(),
        batch,
        arith: format!(
            "base b digits, {} primes, length 2^{}, outer passes {:?}, {} local stages, work group {}",
            if a.primes == 3 { "three" } else { "two" },
            a.len.trailing_zeros(),
            a.outer,
            a.local,
            a.lwg
        ),
        trial: rows,
        tests_per_second,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A part-filled batch gets the least of a few fixed lane counts that holds it, not the whole batch (0.8.0); one
    /// number one lane.
    #[test]
    fn a_part_batch_has_its_own_lanes() {
        assert_eq!(part_lanes(1, 1024), 1);
        assert_eq!(part_lanes(2, 1024), 8);
        assert_eq!(part_lanes(40, 1024), 64);
        assert_eq!(part_lanes(65, 1024), 1024);
        assert_eq!(part_lanes(1024, 1024), 1024);
        assert_eq!(part_lanes(5, 4), 4);
        assert_eq!(part_lanes(0, 64), 1);
        assert_eq!(part_lanes(9, 64), 64);
    }

    /// Every remainder a shuffled window can leave builds kernels for at most four lane counts per batch (the card
    /// keeps [`crate::card::PROGRAMS_KEPT`] programs, at most three per count; a power of two per remainder would be
    /// eleven counts at a batch of 1024 and would rebuild kernels, some 5 s each, as the remainders vary).
    #[test]
    fn part_batches_build_few_kernels() {
        for batch in [1usize, 4, 8, 64, 256, 1024] {
            let counts: std::collections::BTreeSet<usize> = (0..=batch).map(|c| part_lanes(c, batch)).collect();
            assert!(counts.len() <= PART_LANES.len() + 1, "batch {batch}: {counts:?}");
            assert!((1..=batch).all(|c| part_lanes(c, batch) >= c), "batch {batch}");
            assert!(2 * 3 * counts.len() <= crate::card::PROGRAMS_KEPT, "two members' kernels for every count are kept");
        }
    }

    /// The trial tries no batch above what the hunt can test: 40 tests of a table batch of 1024 try 64 alone; 400
    /// try 512 (the half); a whole range of 100,000 tries all three. Memory still rules a size out.
    #[test]
    fn trial_sizes_follow_the_tests_ahead() {
        let all = |_: usize| true;
        assert_eq!(trial_sizes(1024, 100_000, all), vec![512, 1024, 2048]);
        assert_eq!(trial_sizes(1024, 1024, all), vec![512, 1024]);
        assert_eq!(trial_sizes(1024, 400, all), vec![512]);
        assert_eq!(trial_sizes(1024, 40, all), vec![64]);
        assert_eq!(trial_sizes(1024, 1, all), vec![1]);
        assert_eq!(trial_sizes(1024, 100_000, |b| b <= 1024), vec![512, 1024]);
        assert_eq!(trial_sizes(64, 0, all), vec![1]);
    }

    /// A row's time is a hundredth of the card's predicted time for the hunt's tests, at least 0.05 s and at most the
    /// time asked for: 40 tests of 58,000 steps at 1 ms a step (one batch, 58 s) time 0.58 s; three tests of 1,000
    /// steps at 0.1 ms, 0.05 s; a whole band, the full second.
    #[test]
    fn trial_time_follows_the_tests_ahead() {
        assert!((row_seconds(1.0, 1e-3, 58_000.0, 64, 40) - 0.58).abs() < 1e-9);
        assert_eq!(row_seconds(1.0, 1e-4, 1_000.0, 4, 3), TRIAL_MIN);
        assert_eq!(row_seconds(1.0, 1e-3, 58_000.0, 1024, 1_000_000), 1.0);
        assert_eq!(row_seconds(0.01, 1e-4, 1_000.0, 4, 3), 0.01);
    }
}
