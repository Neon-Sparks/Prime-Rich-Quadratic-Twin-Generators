//! The fast, checked Fermat test of the base family on the processor: residues modulo b^(2^n) + 1 (`gfermat`) and
//! modulo Φ_(3·2^n)(b) = b^(2^n) − b^(2^(n−1)) + 1 (`cyclo-plus`, and the +1 member of `cyclo`) kept as polynomials
//! in b, squared with the vertical transform of [`crate::vsq`] (W numbers side by side, one per vector lane).
//!
//! **Residues.** Write D = 2^n and M = D/2. A residue is a polynomial A(X) = Σ_{j<D} a_j·X^j with balanced
//! "digits" |a_j| ≤ b/2; its value is A(b). Let P(X) be X^D + 1 (gfermat) or Φ(X) = X^D − X^M + 1 (cyclo-plus), so
//! P(b) = N. A product taken modulo P(X) and evaluated at b is the product modulo N.
//!
//! **Squaring, gfermat.** X^D ≡ −1, so A² mod P is the negacyclic square of length D: the kernel
//! [`negacyclic_square`] with complex length D/2. Nothing is padded.
//!
//! **Squaring, cyclo-plus.** With Y = X^M, Y³ + 1 = (Y + 1)(Y² − Y + 1), so Φ(X) divides X^(3M) + 1. The square
//! is taken modulo X^(3M) + 1 (the kernel at complex length 3M/2 = 3·2^(n−2), a length it has), and that is
//! reduced modulo Φ: with the coefficients cut into three blocks C = C₀ + Y·C₁ + Y²·C₂ of M each, Y² ≡ Y − 1 gives
//! C ≡ (C₀ − C₂) + Y·(C₁ + C₂), additions only. The transform is 1.5 times the length of the ring transform of
//! the design (Section 3.5), which would need a first stage that the kernel does not have; this reuses the kernel
//! unchanged.
//!
//! **Carry.** The D coefficients are carried into balanced digits base b (with a multiplication by 3 folded in
//! where the exponent's bit is 1). The carry c out of the top digit is c·b^D ≡ −c (gfermat), or
//! c·(b^M − 1) (cyclo-plus): −c at digit 0, and also +c at digit M; it is spread again until nothing is left.
//!
//! **Exactness.** The kernel rounds every output and reports the largest rounding distance per lane, or 0.5 if an
//! output reached 2^49 in size (`fftsq::Y_LIMIT`). A square with an error above the threshold of the other
//! chains ([`crate::proof::FFT_MAX_ERROR`], 0.25) fails its lane. Below 2^49 every value of the fold
//! (< 2^50), the multiplication by 3 (< 3·2^50) and the carry (< 2^52 + b) is an integer below 2^53, so the f64
//! arithmetic after the kernel is exact.
//!
//! **Safe limit on b** ([`fast_limit`]). The kernel's round-off grows with the length and with the size of the
//! digits, and is not bounded in advance by a usable worst case: the worst case |c_k| ≤ D·(b/2)² would allow
//! only b < 2^((51 − n)/2). As for the other chains, the limit is measured: for each n, the largest b (in steps of
//! a quarter bit) whose largest round-off error stayed below 0.09 (and that of every smaller b measured), under
//! each of two independent seed streams, over 1,000 squarings with multiplications by 3 from random full-size
//! residues through this chain's own steps (`base_measure_limits`); a third seed re-measures every row at its limit
//! and must stay below 0.1 (`base_limit_margin`). The error grows about fourfold per bit of b, so the limit is
//! about a quarter to a half bit below where 0.1 is first reached. 0.1 is 2.5 times below the run-time threshold
//! 0.25, which stays the guard of every square: a b at or below the limit
//! whose square still errs above 0.25 fails its lane, and that number is tested with GMP. Above the limit, and
//! for n outside the table, the chain refuses and the caller uses GMP.
//!
//! **The error check** ([`fermat_checked`]): the Gerbicz–Li check for a power a^E by left-to-right binary
//! exponentiation (design, Section 3.6). See there.

use super::{lanes, negacyclic_square, AVec, VPlan};
use crate::fftsq::Simd;
use crate::kind::base::BaseMember;
use crate::proof::{fft_threshold, ArithStats};
use rug::Integer;

/// The largest b per level n of b^(2^n) + 1 (index n − 7, n = 7 to 16) at which the chain is used; see the
/// module notes ("Safe limit on b"). Measured 10 Dec 2026 (`base_measure_limits`, AVX2, 4 lanes, b = ⌊2^(q/4)⌋);
/// largest error of the two seeds at the limit, and the first quarter bit above it where either seed reached 0.09:
/// - n  7: 4987896 (0.0703); 2^22.50 (0.0938)    - n 12: 1763487 (0.0781); 2^21.00 (above 0.1)
/// - n  8: 4194304 (0.0801); 2^22.25 (above 0.1)  - n 13: 1482910 (0.0898); 2^20.75 (above 0.1)
/// - n  9: 3526975 (0.0859); 2^22.00 (above 0.1)  - n 14: 1048576 (0.0781); 2^20.25 (0.0947)
/// - n 10: 2493948 (0.0684); 2^21.50 (0.0977)     - n 15:  881743 (0.0723); 2^20.00 (above 0.1)
/// - n 11: 2097152 (0.0781); 2^21.25 (above 0.1)  - n 16:  741455 (0.0820); 2^19.75 (above 0.1)
const GFERMAT_LIMIT: [u64; 10] = [4_987_896, 4_194_304, 3_526_975, 2_493_948, 2_097_152, 1_763_487, 1_482_910, 1_048_576, 881_743, 741_455];
/// The same for Φ_(3·2^n)(b) (index n − 7, n = 7 to 16), measured the same way:
/// - n  7: 4987896 (0.0718); 2^22.50 (above 0.1)  - n 12: 1763487 (0.0767); 2^21.00 (above 0.1)
/// - n  8: 4194304 (0.0781); 2^22.25 (above 0.1)  - n 13: 1482910 (0.0859); 2^20.75 (above 0.1)
/// - n  9: 2965820 (0.0625); 2^21.75 (0.0938)     - n 14: 1048576 (0.0669); 2^20.25 (0.1055)
/// - n 10: 2493948 (0.0703); 2^21.50 (0.0938)     - n 15:  881743 (0.0886); 2^20.00 (0.0996)
/// - n 11: 2097152 (0.0830); 2^21.25 (above 0.1)  - n 16:  741455 (0.0742); 2^19.75 (above 0.1)
const CYCLO_LIMIT: [u64; 10] = [4_987_896, 4_194_304, 2_965_820, 2_493_948, 2_097_152, 1_763_487, 1_482_910, 1_048_576, 881_743, 741_455];

/// The least and the largest level n the chain takes.
pub const N_FAST_MIN: u32 = 7;
pub const N_FAST_MAX: u32 = 16;

/// The largest b at which the chain takes the member at level n, or None where it does not take the member at
/// that n at all (the −1 member N₋ never: X^D − X^M − 1 divides no X^k ± 1, so no wrap of this kind reduces
/// modulo it; design, Section 3.5).
pub fn fast_limit(member: BaseMember, n: u32) -> Option<u64> {
    if !(N_FAST_MIN..=N_FAST_MAX).contains(&n) {
        return None;
    }
    let i = (n - N_FAST_MIN) as usize;
    let limit = match member {
        BaseMember::GFermat => GFERMAT_LIMIT[i],
        BaseMember::CycloPlus => CYCLO_LIMIT[i],
        BaseMember::CycloMinus => return None,
    };
    (limit >= 2).then_some(limit)
}

/// Whether the chain takes this member, b and n on this processor (a vector level with lanes, and b within
/// [`fast_limit`]).
pub fn fast_takes(member: BaseMember, b: u64, n: u32) -> bool {
    lanes(crate::fftsq::simd_in_use()).is_some() && fast_limit(member, n).is_some_and(|l| b >= 2 && b <= l)
}

/// The kernel's complex length for the member at level n: D/2 for gfermat, 3M/2 for cyclo-plus.
fn transform_len(member: BaseMember, n: u32) -> usize {
    match member {
        BaseMember::GFermat => 1 << (n - 1),
        _ => 3 << (n - 2),
    }
}

/// W residues modulo the member's numbers for W values of b (one per lane) at one level n, in digit form.
pub struct BaseChain {
    level: Simd,
    w: usize,
    used: usize,
    cyclo: bool,
    /// D = 2^n digits per residue, M = D/2.
    d: usize,
    m: usize,
    plan: VPlan,
    b: [f64; 8],
    inv: [f64; 8],
    bi: [i64; 8],
    /// N per used lane.
    modulus: Vec<Integer>,
    /// b^(2^k) for k = 0..=n, per used lane (for the conversions).
    pows: Vec<Vec<Integer>>,
    x: AVec,
    c: AVec,
    failed: [bool; 8],
    stats: [ArithStats; 8],
    threshold: f64,
    /// Steps since the chain was made (the test-only fault hook counts by them).
    steps_done: u64,
    #[cfg(test)]
    faults: Vec<(usize, usize, f64)>,
}

impl BaseChain {
    /// A chain for the member at level n with the given b (1 to `lanes(level)` of them). Error where the level has
    /// no kernel, the member or n is not taken, or a b is outside [2, `fast_limit`].
    pub fn new(member: BaseMember, bs: &[u64], n: u32, level: Simd) -> Result<BaseChain, String> {
        let limit = fast_limit(member, n).ok_or_else(|| format!("vsq: the base chain does not take {} at n = {n}", member.label()))?;
        if let Some(&b) = bs.iter().find(|&&b| b < 2 || b > limit) {
            return Err(format!("vsq: b = {b} is outside the base chain's range [2, {limit}] at n = {n}"));
        }
        Self::build(member, bs, n, level)
    }

    fn build(member: BaseMember, bs: &[u64], n: u32, level: Simd) -> Result<BaseChain, String> {
        let w = lanes(level).ok_or("vsq: the chain needs AVX2 with FMA, or AVX-512")?;
        if bs.is_empty() || bs.len() > w {
            return Err(format!("vsq: {} numbers in a group of {w} lanes", bs.len()));
        }
        if !(N_FAST_MIN..=N_FAST_MAX).contains(&n) || member == BaseMember::CycloMinus {
            return Err(format!("vsq: the base chain does not take {} at n = {n}", member.label()));
        }
        let len = transform_len(member, n);
        let plan = VPlan::new(len)?;
        let d = 1usize << n;
        let (mut b, mut inv, mut bi) = ([2.0f64; 8], [0.5f64; 8], [2i64; 8]);
        for l in 0..w {
            let v = bs[if l < bs.len() { l } else { 0 }];
            b[l] = v as f64;
            inv[l] = 1.0 / v as f64;
            bi[l] = v as i64;
        }
        let modulus = bs.iter().map(|&v| member.value(v, n)).collect();
        let pows = bs
            .iter()
            .map(|&v| {
                let mut p = vec![Integer::from(v)];
                for k in 1..=n as usize {
                    let s = Integer::from(&p[k - 1] * &p[k - 1]);
                    p.push(s);
                }
                p
            })
            .collect();
        Ok(BaseChain {
            level,
            w,
            used: bs.len(),
            cyclo: member == BaseMember::CycloPlus,
            d,
            m: d / 2,
            plan,
            b,
            inv,
            bi,
            modulus,
            pows,
            x: AVec::new(d * w),
            c: AVec::new(2 * len * w),
            failed: [false; 8],
            stats: [ArithStats::default(); 8],
            threshold: fft_threshold(),
            steps_done: 0,
            #[cfg(test)]
            faults: Vec::new(),
        })
    }

    /// The modulus of a lane.
    pub fn modulus(&self, lane: usize) -> &Integer {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        &self.modulus[lane]
    }

    /// The lane's residue becomes x (0 ≤ x < N); a failed lane is usable again.
    pub fn set(&mut self, lane: usize, x: &Integer) {
        assert!(*x >= 0 && x < self.modulus(lane), "vsq: residue out of range");
        let top = &self.pows[lane][self.pows[lane].len() - 1];
        // x < N ≤ b^D + 1: the quotient by b^D is 0 or 1 (only b^D itself, for gfermat).
        let (q, r) = x.clone().div_rem_euc(top.clone());
        let mut digits = vec![0i64; self.d];
        split(&r, &self.pows[lane], &mut digits);
        let w = self.w;
        let xs = self.x.as_mut_slice();
        for (j, &v) in digits.iter().enumerate() {
            xs[j * w + lane] = v as f64;
        }
        self.failed[lane] = false;
        // Digits in [0, b): balance them from the bottom, then the quotient enters at the top.
        let ok = self.balance(lane) && self.spread(lane, self.d, q.to_i64().expect("q is 0 or 1"));
        assert!(ok, "vsq: a residue below N always settles");
    }

    /// The lane's residue becomes 1.
    pub fn set_one(&mut self, lane: usize) {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        let w = self.w;
        let xs = self.x.as_mut_slice();
        for j in 0..self.d {
            xs[j * w + lane] = 0.0;
        }
        xs[lane] = 1.0;
        self.failed[lane] = false;
    }

    /// The lane's residue in [0, N) (zero for a failed lane).
    pub fn get(&self, lane: usize) -> Integer {
        let n = self.modulus(lane);
        let w = self.w;
        let xs = self.x.as_slice();
        let digits: Vec<i64> = (0..self.d).map(|j| xs[j * w + lane] as i64).collect();
        let mut v = value_of(&digits, &self.pows[lane]);
        v %= n;
        if v < 0 {
            v += n;
        }
        v
    }

    /// Whether a check failed in this lane since its last `set`.
    pub fn failed(&self, lane: usize) -> bool {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        self.failed[lane]
    }

    pub fn all_failed(&self) -> bool {
        self.failed[..self.used].iter().all(|&f| f)
    }

    /// The lane's counts: steps taken while it was not failed (the failing one included) and the largest
    /// round-off error among its accepted squares.
    pub fn stats(&self, lane: usize) -> ArithStats {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        self.stats[lane]
    }

    /// x ← x²·3^(times3[l]) mod N in every lane l (`times3` has a value per used lane).
    pub fn step(&mut self, times3: &[bool]) {
        assert_eq!(times3.len(), self.used);
        let (w, d, m) = (self.w, self.d, self.m);
        let was = self.failed;
        #[allow(unused_mut)]
        let mut err = negacyclic_square(self.level, &self.plan, &self.x, d, &mut self.c);
        #[cfg(test)]
        for (lane, coefficient, delta) in self.faults.drain(..) {
            self.c.as_mut_slice()[coefficient * w + lane] += delta.round();
            err[lane] = err[lane].max((delta - delta.round()).abs());
        }
        for l in 0..w {
            if l >= self.used || was[l] {
                continue;
            }
            self.stats[l].fft_squarings += 1;
            if err[l] <= self.threshold {
                self.stats[l].max_error = self.stats[l].max_error.max(err[l]);
            } else {
                self.failed[l] = true;
            }
        }
        let cs = self.c.as_mut_slice();
        if self.cyclo {
            // Modulo X^(3M) + 1 to modulo Φ: (C₀ − C₂) + Y·(C₁ + C₂).
            for k in 0..m * w {
                let c2 = cs[2 * m * w + k];
                cs[k] -= c2;
                cs[m * w + k] += c2;
            }
        }
        let mut mul = [1.0f64; 8];
        for (l, &t) in times3.iter().enumerate() {
            if t {
                mul[l] = 3.0;
            }
        }
        let (b, inv) = (self.b, self.inv);
        let hb: [f64; 8] = std::array::from_fn(|l| b[l] * 0.5);
        let mut carry = [0.0f64; 8];
        let xs = self.x.as_mut_slice();
        for j in 0..d {
            let (row, out) = (&cs[j * w..j * w + w], &mut xs[j * w..j * w + w]);
            for l in 0..w {
                let v = row[l] * mul[l] + carry[l];
                let mut q = (v * inv[l]).round();
                let mut r = v - q * b[l];
                if r > hb[l] {
                    r -= b[l];
                    q += 1.0;
                } else if r < -hb[l] {
                    r += b[l];
                    q -= 1.0;
                }
                out[l] = r;
                carry[l] = q;
            }
        }
        for l in 0..self.used {
            if self.failed[l] {
                continue;
            }
            // |carry| < 2^53 / b: an exact integer.
            if !self.spread(l, d, carry[l] as i64) {
                self.failed[l] = true;
            }
        }
        for l in 0..self.used {
            if self.failed[l] && !was[l] {
                let xs = self.x.as_mut_slice();
                for j in 0..d {
                    xs[j * w + l] = 0.0;
                }
            }
        }
    }

    /// Adds v·b^p to the lane's residue (p ≤ D; p = D enters through the wrap) and carries until nothing is left,
    /// digits balanced. False if it does not settle within a few passes (a corrupt lane).
    fn spread(&mut self, lane: usize, p: usize, v: i64) -> bool {
        let (w, d, m, b) = (self.w, self.d, self.m, self.bi[lane]);
        let xs = self.x.as_mut_slice();
        let mut work = vec![(p, v)];
        let mut budget = 4 * d + 64;
        while let Some((mut p, mut v)) = work.pop() {
            while v != 0 {
                if budget == 0 {
                    return false;
                }
                budget -= 1;
                if p == d {
                    // v·b^D ≡ −v (gfermat) or v·b^M − v (cyclo-plus).
                    if self.cyclo {
                        work.push((m, v));
                    }
                    p = 0;
                    v = -v;
                }
                let Some(t) = (xs[p * w + lane] as i64).checked_add(v) else { return false };
                let (q, r) = balanced(t, b);
                xs[p * w + lane] = r as f64;
                v = q;
                p += 1;
            }
        }
        true
    }

    /// Digits in [0, b) become balanced ones, the carry out of the top wrapped in. False if it does not settle.
    fn balance(&mut self, lane: usize) -> bool {
        let (w, d, b) = (self.w, self.d, self.bi[lane]);
        let xs = self.x.as_mut_slice();
        let mut carry = 0i64;
        for j in 0..d {
            let (q, r) = balanced(xs[j * w + lane] as i64 + carry, b);
            xs[j * w + lane] = r as f64;
            carry = q;
        }
        self.spread(lane, d, carry)
    }

    /// Test only: at the next step, coefficient `coefficient` of the lane's square changes by `delta` rounded, and
    /// the part of `delta` lost in that rounding is reported as round-off error (as `VChain::inject`).
    #[cfg(test)]
    pub(crate) fn inject(&mut self, lane: usize, coefficient: usize, delta: f64) {
        assert!(lane < self.used && coefficient < self.d);
        self.faults.push((lane, coefficient, delta));
    }
}

#[cfg(test)]
thread_local! {
    /// Test only: (lane, step, coefficient, delta): at that step (counted over every chain step of a group, the
    /// check's included) [`fermat_checked`] on the calling thread changes that coefficient of that lane's square
    /// ([`BaseChain::inject`]): a round-off fault if `delta` is not whole, a silent wrong residue if it is.
    pub(crate) static BASE_FAULT: std::cell::Cell<Option<(usize, u64, usize, f64)>> = const { std::cell::Cell::new(None) };
}

/// The cost of one checkpoint product (two conversions of a residue and a GMP product modulo N) in squarings of
/// the chain, for choosing the blocks: measured 9.4 (Φ) and 11.3 (b^(2^n) + 1) steps at about 100,000 digits
/// (`base_timing`, AVX2, 10 Dec 2026).
const PRODUCT_COST: f64 = 10.0;

/// The blocks of a checked exponentiation with `bits` bits of exponent: (t, L) with t·L ≥ bits, t near
/// √(bits / PRODUCT_COST) so that the t checkpoint products and the L squarings of the check cost about the same.
pub fn blocks(bits: u64) -> (u64, u64) {
    let t = ((bits as f64 / PRODUCT_COST).sqrt().round() as u64).clamp(1, bits.max(1));
    (t, bits.div_ceil(t).max(1))
}

/// Checked Fermat tests to base 3 of the member at level n for each b of `bs` (b within [`fast_limit`], at most
/// as many as the lanes of this processor's vector level): per b, whether 3^(N−1) ≡ 1 (mod N), and the counts.
///
/// **The chain.** E = N − 1 (b^D for gfermat, x² − x for cyclo-plus) by left-to-right binary exponentiation:
/// y ← y²·3^(bit), all lanes in step, every exponent written with T bits (T the longest of the group; shorter ones
/// have leading zeros, under which y stays 1). With (t, L) = [`blocks`]`(T)`, the T bits are read as t·L bits from
/// the top (the leading t·L − T steps, where every lane holds 1, are skipped), cut into t chunks c_0..c_(t−1) of L
/// bits. The residue after chunk i is y_(i+1) = y_i^(2^L)·3^(c_i), with y_0 = 1.
///
/// **The check (Gerbicz–Li).** After each block, d_i = d_(i−1)·y_i mod N with GMP (d_0 = 1). Then
/// d_t = y_1···y_t = (y_0···y_(t−1))^(2^L)·3^S = d_(t−1)^(2^L)·3^S with S = Σ c_i. With S = S_hi·2^L + S_lo
/// (S_lo < 2^L): d_t = (d_(t−1)·3^(S_hi))^(2^L)·3^(S_lo), which is L more steps of the same chain from
/// d_(t−1)·3^(S_hi) (that start with GMP) with the bits of S_lo. A wrong residue anywhere in the blocks (in a
/// square, a carry or a conversion) changes the y_i of that block and not the rule that made the later ones from
/// it, and breaks the identity, as does a fault in the check's own L steps; it could survive only if the wrong
/// values happened to satisfy it (for a random fault a chance of about 1/N). A residue wiped to zero would give
/// 0 = 0, and 3 is prime to N (gfermat: N ≡ 1 or 2 mod 3; cyclo-plus: N ≡ 1 mod 3), so a zero d_t is a failed
/// check.
///
/// **Cost.** t GMP products and 2t conversions (about [`PRODUCT_COST`] squarings each), and L ≈ T/t more
/// squarings: about 2·√(PRODUCT_COST·T) squarings, under 3% of T from about 45,000 bits (13,500 digits) on and
/// about 1.1% at 100,000 digits.
///
/// **Verdicts.** Where a lane fails a check of the chain (round-off, size, carry) or the Gerbicz check fails, the
/// number is tested again with GMP (`fft_fallbacks` or `gerbicz_failures` = 1) and that is its verdict; otherwise
/// the verdict is y_t = 1 from a checked chain. So a number reported composite is composite, and a prime passes.
pub fn fermat_checked(member: BaseMember, bs: &[u64], n: u32) -> Result<Vec<(bool, ArithStats)>, String> {
    let mut ch = BaseChain::new(member, bs, n, crate::fftsq::simd_in_use())?;
    fermat_on(&mut ch)
}

/// One step of a group's chain (with the test-only fault of [`BASE_FAULT`]).
fn run(ch: &mut BaseChain, times3: &[bool], step: &mut u64) {
    #[cfg(test)]
    if let Some((lane, at, coefficient, delta)) = BASE_FAULT.with(|f| f.get()) {
        if at == *step && lane < ch.used {
            ch.inject(lane, coefficient, delta);
        }
    }
    ch.step(times3);
    *step += 1;
}

/// A group of residues modulo the members' numbers on some device, as the checked test needs them: the
/// processor's [`BaseChain`], or the graphics card's chain (crate `kt-gpu`). [`fermat_with`] runs the same test,
/// with the same check and fallbacks, on either.
pub trait BaseSteps {
    /// The numbers in the group.
    fn used(&self) -> usize;
    /// N of a lane.
    fn modulus(&self, lane: usize) -> &Integer;
    /// The lane's residue becomes x (0 ≤ x < N); a failed lane is usable again.
    fn set(&mut self, lane: usize, x: &Integer) -> Result<(), String>;
    /// The lane's residue becomes 1.
    fn set_one(&mut self, lane: usize) -> Result<(), String>;
    /// The lane's residue in [0, N).
    fn get(&mut self, lane: usize) -> Result<Integer, String>;
    /// Whether a check of the chain failed in this lane since its last `set`.
    fn failed(&mut self, lane: usize) -> Result<bool, String>;
    /// The lane's counts.
    fn stats(&self, lane: usize) -> ArithStats;
    /// Steps x ← x²·3^(bit(lane, i)) for i in `range`, in order, in every lane.
    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<(), String>;
    /// The blocks (t, L) of a test with `bits` bits of exponent: by default [`blocks`], the processor's balance of
    /// products and squarings. A device whose products cost another number of its steps gives its own; the check
    /// holds for any blocks.
    fn blocks(&self, bits: u64) -> (u64, u64) {
        blocks(bits)
    }
}

impl BaseSteps for BaseChain {
    fn used(&self) -> usize {
        self.used
    }
    fn modulus(&self, lane: usize) -> &Integer {
        BaseChain::modulus(self, lane)
    }
    fn set(&mut self, lane: usize, x: &Integer) -> Result<(), String> {
        BaseChain::set(self, lane, x);
        Ok(())
    }
    fn set_one(&mut self, lane: usize) -> Result<(), String> {
        BaseChain::set_one(self, lane);
        Ok(())
    }
    fn get(&mut self, lane: usize) -> Result<Integer, String> {
        Ok(BaseChain::get(self, lane))
    }
    fn failed(&mut self, lane: usize) -> Result<bool, String> {
        Ok(BaseChain::failed(self, lane))
    }
    fn stats(&self, lane: usize) -> ArithStats {
        BaseChain::stats(self, lane)
    }
    fn steps(&mut self, range: std::ops::Range<u64>, bit: &dyn Fn(usize, u64) -> bool) -> Result<(), String> {
        let mut times3 = vec![false; self.used];
        for i in range {
            for (lane, t) in times3.iter_mut().enumerate() {
                *t = bit(lane, i);
            }
            let mut step = self.steps_done;
            run(self, &times3, &mut step);
            self.steps_done = step;
        }
        Ok(())
    }
}

/// [`fermat_checked`] on a chain already made (the tests make one without the limit).
fn fermat_on(ch: &mut BaseChain) -> Result<Vec<(bool, ArithStats)>, String> {
    fermat_with(ch)
}

/// The checked Fermat test of [`fermat_checked`] on any [`BaseSteps`] (the processor's chain or the card's): the
/// same blocks, check, verdicts and fallbacks to GMP.
pub fn fermat_with<C: BaseSteps + ?Sized>(ch: &mut C) -> Result<Vec<(bool, ArithStats)>, String> {
    let used = ch.used();
    let moduli: Vec<Integer> = (0..used).map(|lane| ch.modulus(lane).clone()).collect();
    let exps: Vec<Integer> = moduli.iter().map(|v| Integer::from(v - 1u32)).collect();
    let bits = exps.iter().map(|e| u64::from(e.significant_bits())).max().unwrap_or(1);
    let (t, l) = ch.blocks(bits);
    let total = t * l;
    let skip = total - bits;
    // Bit i from the top of the padded exponent of a lane.
    let bit_of = |e: &Integer, i: u64| -> bool {
        let pos = total - 1 - i;
        pos < bits && e.get_bit(pos as u32)
    };
    for lane in 0..used {
        ch.set_one(lane)?;
    }
    let all_failed = |ch: &mut C| -> Result<bool, String> {
        for lane in 0..used {
            if !ch.failed(lane)? {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let mut d: Vec<Integer> = vec![Integer::from(1u32); used];
    let mut before = d.clone();
    let mut end = d.clone();
    // S = Σ c_i per lane.
    let mut sums: Vec<Integer> = vec![Integer::new(); used];
    for block in 0..t {
        ch.steps((block * l).max(skip)..(block + 1) * l, &|lane, i| bit_of(&exps[lane], i))?;
        if all_failed(ch)? {
            break;
        }
        for lane in 0..used {
            // Chunk `block`: bits [(t − 1 − block)·L, (t − block)·L) of the padded exponent.
            let lo = (t - 1 - block) * l;
            let chunk = Integer::from(&exps[lane] >> lo as u32).keep_bits(l as u32);
            sums[lane] += chunk;
            if ch.failed(lane)? {
                continue;
            }
            let y = ch.get(lane)?;
            if block == t - 1 {
                before[lane] = d[lane].clone();
                end[lane] = y.clone();
            }
            d[lane] *= &y;
            d[lane] %= &moduli[lane];
        }
    }
    let mut lost = vec![false; used];
    for (lane, x) in lost.iter_mut().enumerate() {
        *x = ch.failed(lane)?;
    }
    // The check's L steps: from d_(t−1)·3^(S_hi), the bits of S_lo.
    let s_lo: Vec<Integer> = sums.iter().map(|s| Integer::from(s.keep_bits_ref(l as u32))).collect();
    for lane in (0..used).filter(|&lane| !lost[lane]) {
        let s_hi = Integer::from(&sums[lane] >> l as u32);
        let n = &moduli[lane];
        let mut start = Integer::from(3u32).pow_mod(&s_hi, n).expect("positive modulus");
        start *= &before[lane];
        start %= n;
        ch.set(lane, &start)?;
    }
    if !all_failed(ch)? {
        ch.steps(0..l, &|lane, i| s_lo[lane].get_bit((l - 1 - i) as u32))?;
    }
    let mut out = Vec::with_capacity(used);
    for lane in 0..used {
        let mut stats = ch.stats(lane);
        let gmp = || crate::kind::base_proof::prp(&moduli[lane]);
        if lost[lane] || ch.failed(lane)? {
            stats.fft_fallbacks = 1;
            out.push((gmp(), stats));
            continue;
        }
        stats.gerbicz_checks = 1;
        let right = ch.get(lane)?;
        if right != d[lane] || d[lane].is_zero() {
            stats.gerbicz_failures = 1;
            out.push((gmp(), stats));
            continue;
        }
        out.push((end[lane] == 1u32, stats));
    }
    Ok(out)
}

/// The balanced digits (each in (−b/2, b/2]) of a residue 0 ≤ x < N of the member at level n, base b, D = 2^n of
/// them, whose value Σ d_j·b^j is x modulo N (the carry out of the top comes back as in the chain:
/// −c at place 0, and for `cyclo-plus` also +c at place D/2; +c at place 0 and at place D/2 for `cyclo-minus`). `pows[k]` = b^(2^k), k = 0..=n; b ≥ 3 (with b = 2
/// the digits 0 and 1 cannot hold every residue). For the card's chain.
pub fn residue_digits(member: BaseMember, x: &Integer, pows: &[Integer], n: u32) -> Vec<i64> {
    let d = 1usize << n;
    let b = pows[0].to_i64().expect("b fits");
    let top = &pows[n as usize];
    let (q, r) = x.clone().div_rem_euc(top.clone());
    let mut digits = vec![0i64; d];
    split(&r, pows, &mut digits);
    // q is 0, or 1 for x = b^D (gfermat): b^D ≡ −1. (N₋ < b^D, so there q is 0.)
    digits[0] -= q.to_i64().expect("q is 0 or 1");
    for _ in 0..64 {
        // One pass from the bottom, digits balanced; the carry c out of the top is c·b^D ≡ −c (gfermat),
        // c·(b^M − 1) (cyclo-plus) or c·(b^M + 1) (cyclo-minus), and the pass is made again until nothing leaves the
        // top. (D balanced digits hold b^D consecutive values, a whole class of each residue modulo N < b^D; for
        // cyclo-minus one turn takes x above that range to x − N inside it.)
        let mut c = 0i64;
        for v in digits.iter_mut() {
            let (q, r) = balanced(*v + c, b);
            *v = r;
            c = q;
        }
        if c == 0 {
            return digits;
        }
        match member {
            BaseMember::GFermat => digits[0] -= c,
            BaseMember::CycloPlus => {
                digits[0] -= c;
                digits[d / 2] += c;
            }
            BaseMember::CycloMinus => {
                digits[0] += c;
                digits[d / 2] += c;
            }
        }
    }
    panic!("vsq: a residue below N always settles");
}

/// The value Σ d_j·b^j of D = 2^n digits (`pows[k]` = b^(2^k)), not reduced. For the card's chain.
pub fn digits_value(digits: &[i64], pows: &[Integer]) -> Integer {
    value_of(digits, pows)
}

/// t = q·b + r with r in (−b/2, b/2].
fn balanced(t: i64, b: i64) -> (i64, i64) {
    let (mut q, mut r) = (t.div_euclid(b), t.rem_euclid(b));
    if 2 * r > b {
        r -= b;
        q += 1;
    }
    (q, r)
}

/// The value Σ d_j·b^j of a digit vector of length 2^k (pows[i] = b^(2^i)), by halves.
fn value_of(d: &[i64], pows: &[Integer]) -> Integer {
    if d.len() <= 4 {
        // |value| < 4·2^30·b^3 < 2^126 for b < 2^31.
        let b = pows[0].to_i128().expect("b fits");
        let v = d.iter().rev().fold(0i128, |acc, &x| acc * b + i128::from(x));
        return Integer::from(v);
    }
    let h = d.len() / 2;
    let mut hi = value_of(&d[h..], pows);
    hi *= &pows[h.trailing_zeros() as usize];
    hi += value_of(&d[..h], pows);
    hi
}

/// The digits in [0, b) of 0 ≤ x < b^len into `out` (len = out.len(), a power of two), by halves.
fn split(x: &Integer, pows: &[Integer], out: &mut [i64]) {
    if out.len() == 1 {
        out[0] = x.to_i64().expect("a digit fits");
        return;
    }
    let h = out.len() / 2;
    if x.significant_bits() < 64 {
        let (mut v, b) = (x.to_u64().expect("fits"), pows[0].to_u64().expect("fits"));
        for o in out.iter_mut() {
            *o = (v % b) as i64;
            v /= b;
        }
        return;
    }
    let (q, r) = x.clone().div_rem_euc(pows[h.trailing_zeros() as usize].clone());
    let (lo, hi) = out.split_at_mut(h);
    split(&r, pows, lo);
    split(&q, pows, hi);
}

#[cfg(test)]
mod tests {
    use super::super::tests::{levels, Rng};
    use super::*;
    use crate::kind::base::BaseMember::{CycloMinus, CycloPlus, GFermat};
    use crate::kind::base_proof::prp;

    fn random_below(rng: &mut Rng, n: &Integer) -> Integer {
        let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| rng.next()).collect();
        Integer::from_digits(&words, rug::integer::Order::Lsf) % n
    }

    /// x²·3^t mod N with GMP.
    fn step_gmp(x: &Integer, n: &Integer, times3: bool) -> Integer {
        let mut y = Integer::from(x * x);
        if times3 {
            y *= 3u32;
        }
        y % n
    }

    /// The b of a test row: the limit itself, just below it, a power of two, small ones and odd ones.
    fn bs_for(member: BaseMember, n: u32, w: usize) -> Vec<Vec<u64>> {
        let lim = fast_limit(member, n).expect("a limit at this n");
        let even = |b: u64| b & !1;
        let mut rows = vec![
            vec![even(lim), even(lim) - 2, 1 << (63 - lim.leading_zeros()), 2],
            vec![lim, lim - 1, 3, 1 << 10],
            vec![12, 1000, 65536, even(lim / 3)],
        ];
        for r in &mut rows {
            if member == GFermat {
                r.iter_mut().for_each(|b| *b = even(*b).max(2));
            }
            r.truncate(w);
        }
        rows
    }

    /// Set, get and every step agree with GMP, in every lane, for each member at every n the chain takes (the
    /// larger n with fewer steps), b from 2 to the limit (powers of two, odd b for Φ).
    #[test]
    fn steps_match_gmp() {
        for (level, w) in levels() {
            for member in [GFermat, CycloPlus] {
                for n in N_FAST_MIN..=N_FAST_MAX {
                    let steps = if n <= 10 { 12 } else if n <= 13 { 3 } else { 1 };
                    for bs in bs_for(member, n, w) {
                        let mut rng = Rng(u64::from(n) * 1000 + bs[0]);
                        let mut ch = BaseChain::new(member, &bs, n, level).unwrap();
                        let mut xs: Vec<Integer> = (0..bs.len()).map(|l| random_below(&mut rng, ch.modulus(l))).collect();
                        // N − 1 and 1 among the starts.
                        xs[0] = Integer::from(ch.modulus(0) - 1u32);
                        for (l, x) in xs.iter().enumerate() {
                            ch.set(l, x);
                            assert_eq!(&ch.get(l), x, "{level:?} {member:?} n {n} b {} round trip", bs[l]);
                        }
                        for s in 0..steps {
                            let t: Vec<bool> = (0..bs.len()).map(|l| (rng.next() >> (l + s)) & 1 == 1).collect();
                            ch.step(&t);
                            for l in 0..bs.len() {
                                xs[l] = step_gmp(&xs[l], ch.modulus(l), t[l]);
                                assert!(!ch.failed(l), "{level:?} {member:?} n {n} b {} step {s} failed", bs[l]);
                                assert_eq!(ch.get(l), xs[l], "{level:?} {member:?} n {n} b {} step {s}", bs[l]);
                            }
                        }
                    }
                }
            }
        }
    }

    /// The b in [lo, hi) of the right parity whose member is a probable prime, by GMP.
    fn gmp_primes(member: BaseMember, n: u32, lo: u64, hi: u64) -> Vec<u64> {
        use rayon::prelude::*;
        (lo..hi).into_par_iter().filter(|&b| (member != GFermat || b % 2 == 0) && prp(&member.value(b, n))).collect()
    }

    /// The checked test gives GMP's verdict for groups with primes and composites, at small and larger n, every
    /// group checked and no check failing.
    #[test]
    fn fermat_matches_gmp() {
        for (level, w) in levels() {
            let _ = level;
            for (member, n, lo, hi) in [(GFermat, 7, 2, 400), (CycloPlus, 7, 2, 300), (GFermat, 9, 2, 3000), (CycloPlus, 8, 2, 600)] {
                let primes = gmp_primes(member, n, lo, hi);
                assert!(primes.len() >= 2, "{member:?} n {n}: too few primes to test with");
                // Groups: the primes each with composites beside them, and one group of composites.
                let mut groups: Vec<Vec<u64>> = primes.iter().take(3).map(|&p| {
                    let mut g = vec![p];
                    let mut b = p + 2;
                    while g.len() < w {
                        if !primes.contains(&b) {
                            g.push(b);
                        }
                        b += 2;
                    }
                    g
                }).collect();
                groups.push((0..w as u64).map(|i| lo + 2 * i + 10).filter(|b| !primes.contains(b)).collect());
                for g in groups {
                    let got = fermat_checked(member, &g, n).unwrap();
                    for (&b, (prime, stats)) in g.iter().zip(&got) {
                        assert_eq!(*prime, primes.contains(&b), "{member:?} n {n} b {b}");
                        assert_eq!((stats.gerbicz_checks, stats.gerbicz_failures, stats.fft_fallbacks), (1, 0, 0), "{member:?} n {n} b {b}");
                        assert!(stats.max_error > 0.0 && stats.max_error < 0.1, "{member:?} n {n} b {b}: {}", stats.max_error);
                    }
                }
            }
        }
    }

    /// A wrong coefficient (whole: no round-off sign) in one lane's square, in a block or in the check's own steps,
    /// fails that lane's Gerbicz check; a round-off fault fails its chain. Both are tested again with GMP, so every
    /// verdict is still GMP's, and the other lanes are untouched.
    #[test]
    fn faults_are_caught() {
        if levels().is_empty() {
            return;
        }
        let n = 8;
        for member in [GFermat, CycloPlus] {
            let primes = gmp_primes(member, n, 2, 400);
            let p = primes[0];
            let bs: Vec<u64> = vec![p, p + 2, p + 4];
            let want: Vec<bool> = bs.iter().map(|&b| prp(&member.value(b, n))).collect();
            let bits = u64::from(member.value(p + 4, n).significant_bits());
            let (t, l) = blocks(bits);
            let skip = t * l - bits;
            let steps = t * l - skip;
            // In the first block, in the last block, and in the check's steps.
            for at in [3, steps - 2, steps + l / 2] {
                for (lane, delta, whole) in [(0usize, 1.0, true), (1, 5.0, true), (2, 0.4, false)] {
                    BASE_FAULT.with(|f| f.set(Some((lane, at, 17, delta))));
                    let got = fermat_checked(member, &bs, n);
                    BASE_FAULT.with(|f| f.set(None));
                    let got = got.unwrap();
                    for (i, (prime, stats)) in got.iter().enumerate() {
                        assert_eq!(*prime, want[i], "{member:?} at {at} lane {lane} b {}", bs[i]);
                        let caught = (stats.gerbicz_failures, stats.fft_fallbacks);
                        if i != lane {
                            assert_eq!(caught, (0, 0), "{member:?} at {at}: lane {i} touched");
                        } else if whole {
                            assert_eq!(caught, (1, 0), "{member:?} at {at} lane {lane}: the Gerbicz check missed it");
                        } else {
                            assert_eq!(caught, (0, 1), "{member:?} at {at} lane {lane}: round-off not seen");
                        }
                    }
                }
            }
        }
    }

    /// The digits handed to the card: balanced, and their value is the residue modulo N, for N − 1, b^D, 0, 1 and
    /// random residues, even and odd b (from 3), both members, small and large b.
    #[test]
    fn residue_digits_round_trip() {
        let mut rng = Rng(5);
        for member in [GFermat, CycloPlus, CycloMinus] {
            for (b, n) in [(4u64, 3u32), (10, 4), (1000, 6), (65_536, 7), (4_000_000, 5), (4_000_001, 6), (3, 8)] {
                if member == GFermat && b % 2 == 1 {
                    continue;
                }
                let modulus = member.value(b, n);
                let mut pows = vec![Integer::from(b)];
                for k in 1..=n as usize {
                    let s = Integer::from(&pows[k - 1] * &pows[k - 1]);
                    pows.push(s);
                }
                let mut xs = vec![Integer::new(), Integer::from(1u32), Integer::from(&modulus - 1u32)];
                if member == GFermat {
                    xs.push(pows[n as usize].clone());
                }
                xs.extend((0..20).map(|_| random_below(&mut rng, &modulus)));
                // Around N/2 and the top of the digits' range: the residues whose digits leave the top.
                let half = Integer::from(&modulus >> 1);
                xs.extend([Integer::from(&half - 1u32), half.clone(), Integer::from(&half + 1u32), Integer::from(&modulus - 2u32)]);
                xs.extend((0..20).map(|i| Integer::from(&half + &random_below(&mut rng, &pows[n as usize - 1])) + i));
                for x in xs.iter().filter(|x| **x < modulus) {
                    let d = residue_digits(member, x, &pows, n);
                    assert_eq!(d.len(), 1 << n);
                    assert!(d.iter().all(|&v| 2 * v.abs() <= b as i64), "{member:?} b {b} n {n}: {d:?}");
                    let v = (digits_value(&d, &pows) - x) % &modulus;
                    assert_eq!(v, 0, "{member:?} b {b} n {n} x {x}");
                }
            }
        }
    }

    /// The limit refuses beyond itself: a b one above it, n outside the table and the −1 member are not taken.
    #[test]
    fn limit_refuses_beyond_itself() {
        let level = crate::fftsq::simd_in_use();
        for member in [GFermat, CycloPlus] {
            for n in N_FAST_MIN..=N_FAST_MAX {
                let lim = fast_limit(member, n).expect("every n of the range has a limit");
                assert!((1 << 14..1 << 23).contains(&lim), "{member:?} n {n}: {lim}");
                if lanes(level).is_some() {
                    assert!(fast_takes(member, lim, n) && !fast_takes(member, lim + 1, n));
                    assert!(BaseChain::new(member, &[lim + 1], n, level).err().unwrap().contains("outside"));
                    assert!(fermat_checked(member, &[2, lim + 2], n).is_err());
                }
            }
            assert!(fast_limit(member, N_FAST_MIN - 1).is_none() && fast_limit(member, N_FAST_MAX + 1).is_none());
            assert!(!fast_takes(member, 10, 6));
        }
        assert!((1..30).all(|n| fast_limit(CycloMinus, n).is_none()));
    }

    /// The largest round-off error of `squarings` steps (random multiplications by 3) from random full-size
    /// residues, every lane with a b just at or below `b`, under seed `seed`, with no threshold.
    fn worst_error(level: Simd, member: BaseMember, n: u32, b: u64, squarings: usize, seed: u64) -> f64 {
        let w = lanes(level).unwrap();
        let bs: Vec<u64> = (0..w as u64).map(|i| if member == GFermat { (b - 2 * i) & !1 } else { b - i }).collect();
        let mut ch = BaseChain::build(member, &bs, n, level).unwrap();
        ch.threshold = f64::INFINITY;
        let mut rng = Rng(seed ^ (b << 8) ^ u64::from(n));
        for l in 0..w {
            let x = random_below(&mut rng, ch.modulus(l));
            ch.set(l, &x);
        }
        let mut worst = 0.0f64;
        for _ in 0..squarings {
            let t: Vec<bool> = (0..w).map(|_| rng.next() & 1 == 1).collect();
            ch.step(&t);
            for l in 0..w {
                worst = worst.max(ch.stats(l).max_error);
            }
            if worst >= 0.1 {
                break;
            }
        }
        worst
    }

    /// Measures the limit tables: for each member and n, b = 2^(q/4) rising from 2^14 (2^18 from n = 12) until the largest error of
    /// 1,000 steps reaches 0.1 under either of two seeds; prints the last b below. Run with --ignored --nocapture.
    #[test]
    #[ignore]
    fn base_measure_limits() {
        let level = crate::fftsq::simd_in_use();
        // KT_BASE_ROWS (for example "g15,c7"): only those rows (g: b^(2^n)+1, c: Φ).
        let rows = std::env::var("KT_BASE_ROWS").ok();
        for member in [GFermat, CycloPlus] {
            for n in N_FAST_MIN..=N_FAST_MAX {
                let name = format!("{}{n}", if member == GFermat { 'g' } else { 'c' });
                if rows.as_ref().is_some_and(|r| !r.split(',').any(|x| x == name)) {
                    continue;
                }
                let mut last = None;
                // From 2^18 at n >= 12 (every error there below 0.01 in the first measurement), else from 2^14.
                for q in (if n >= 12 { 72 } else { 56 })..=96u32 {
                    let b = 2f64.powf(f64::from(q) / 4.0).floor() as u64;
                    let e1 = worst_error(level, member, n, b, 1000, 1);
                    let e2 = if e1 < 0.1 { worst_error(level, member, n, b, 1000, 2) } else { 1.0 };
                    println!("{member:?} n {n} b 2^{:.2} = {b}: {e1:.4} / {e2:.4}", f64::from(q) / 4.0);
                    if e1 >= 0.1 || e2 >= 0.1 {
                        break;
                    }
                    last = Some(b);
                }
                println!("LIMIT {member:?} n {n}: {last:?}");
            }
        }
    }

    /// Re-measures every limit with a third seed: the largest error at the limit stays below 0.1.
    #[test]
    #[ignore]
    fn base_limit_margin() {
        let level = crate::fftsq::simd_in_use();
        for member in [GFermat, CycloPlus] {
            for n in N_FAST_MIN..=N_FAST_MAX {
                let lim = fast_limit(member, n).unwrap();
                let e = worst_error(level, member, n, lim, 1000, 3);
                println!("{member:?} n {n} limit {lim}: {e:.4}");
                assert!(e < 0.1, "{member:?} n {n}: {e}");
            }
        }
    }

    /// Seconds per Fermat test, fast chain against GMP, for (member, b, n) at about 1,000 to 100,000 digits: one
    /// thread (a group of W b on the chain, divided by W; GMP `pow_mod` per b) and all threads (tests per second).
    /// Full tests up to about 20,000 digits; above, `partial` steps of both, scaled to the exponent's bits (the
    /// check's share added for the chain). Run with --ignored --nocapture, nothing else running.
    #[test]
    #[ignore]
    fn base_timing() {
        use rayon::prelude::*;
        use std::time::Instant;
        let level = crate::fftsq::simd_in_use();
        let w = lanes(level).unwrap();
        let threads = rayon::current_num_threads();
        let rows: [(BaseMember, u64, u32); 10] = [
            (GFermat, 8100, 8),
            (GFermat, 76_000, 10),
            (GFermat, 76_000, 12),
            (GFermat, 1124, 15),
            (GFermat, 1_260_000, 14),
            (CycloPlus, 8101, 8),
            (CycloPlus, 76_001, 10),
            (CycloPlus, 76_001, 12),
            (CycloPlus, 1125, 15),
            (CycloPlus, 1_260_001, 14),
        ];
        for (member, b0, n) in rows {
            let step = if member == GFermat { 2 } else { 1 };
            let bs: Vec<u64> = (0..w as u64).map(|i| b0 + step * i).collect();
            let digits = crate::kind::base::digits_of(&member.value(b0, n));
            if !fast_takes(member, b0, n) {
                println!("{member:?} b {b0} n {n} ({digits} digits): above the limit {:?}; GMP only", fast_limit(member, n));
                continue;
            }
            let v = member.value(b0, n);
            let bits = u64::from(v.significant_bits());
            let full = digits <= 25_000;
            // One thread.
            let (fast1, gmp1) = if full {
                let t = Instant::now();
                fermat_checked(member, &bs, n).unwrap();
                let f = t.elapsed().as_secs_f64() / w as f64;
                let t = Instant::now();
                let _ = prp(&v);
                (f, t.elapsed().as_secs_f64())
            } else {
                let partial = 3000u64;
                let mut ch = BaseChain::new(member, &bs, n, level).unwrap();
                for l in 0..w {
                    ch.set_one(l);
                }
                let t3 = vec![true; w];
                let t = Instant::now();
                for _ in 0..partial {
                    ch.step(&t3);
                }
                let (tt, l) = blocks(bits);
                // Per step, then the steps of a test with the check (T + L) and t conversions and products.
                let per = t.elapsed().as_secs_f64() / partial as f64;
                let y = ch.get(0);
                let t = Instant::now();
                let mut d = y.clone();
                for l in 0..w {
                    d *= &ch.get(l);
                    d %= &v;
                }
                let prod = t.elapsed().as_secs_f64();
                let f = (per * (bits + l) as f64 + prod * tt as f64) / w as f64;
                let e = Integer::from(1u32) << partial as u32;
                let t = Instant::now();
                let _ = Integer::from(3u32).pow_mod(&e, &v);
                let g = t.elapsed().as_secs_f64() * bits as f64 / partial as f64;
                println!("  one checkpoint product (conversion and GMP product) = {:.1} steps of the chain", prod / per);
                (f, g)
            };
            // All threads: tests per second over a few groups per thread.
            let reps = threads;
            let (fast_all, gmp_all) = if full {
                let t = Instant::now();
                (0..reps).into_par_iter().for_each(|_| {
                    fermat_checked(member, &bs, n).unwrap();
                });
                let f = (reps * w) as f64 / t.elapsed().as_secs_f64();
                let t = Instant::now();
                (0..reps).into_par_iter().for_each(|_| {
                    let _ = prp(&v);
                });
                (f, reps as f64 / t.elapsed().as_secs_f64())
            } else {
                (f64::NAN, f64::NAN)
            };
            println!(
                "{member:?} b {b0} n {n} ({digits} digits{}): one thread fast {fast1:.4} s, GMP {gmp1:.4} s, ratio {:.2}; {threads} threads: fast {fast_all:.2} tests/s, GMP {gmp_all:.2} tests/s",
                if full { "" } else { ", scaled from partial chains" },
                gmp1 / fast1
            );
        }
    }
}
