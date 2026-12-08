//! The digit-domain chain (see `vsq`).
//!
//! A `VChain` holds W residues (one per vector lane) modulo N_l = K_l·2^m − 1 (the −1 side) or K_l·2^m + 1, all
//! with the same m, as digits of b bits stored in f64, and squares all of them in one step without leaving that
//! form: the transform, the wrap-around recovery, the reduction and the carries all work on W numbers at once.
//!
//! Notation: B = 2^b, m = q0·b + e with e < b, s = q0·b, K' = K·2^e, so N = K'·2^s ∓ 1 and s is a digit
//! boundary. K' has at most `taps` ≤ 4 digits k_i. A residue has nd = q0 + taps digits: q0 low ones (balanced,
//! in [−B/2, B/2); the lowest taps + 1 may be up to about B in size) and `taps` top ones (in [0, B)). The value
//! x of a residue may be negative; |x| < N.
//!
//! The chain keeps z = x·2^s mod N (Montgomery form with R = 2^s). One step, z ← z²/2^s mod N:
//!
//! 1. Square: the negacyclic square of the digits (`kernel`), then the wrapped coefficients are restored by a
//!    short exact product. T = z² = Σ c_j·B^j.
//! 2. Low carry: c_0..c_{q0−1} become balanced digits t_j with a carry out c_low: T = (H + c_low)·2^s + Lo with
//!    Lo = Σ t_j·B^j and H = Σ_{j≥q0} c_j·B^(j−q0).
//! 3. Montgomery step: N ≡ ∓1 (mod 2^s), so T ∓ Lo·N is divisible by 2^s, and the quotient is
//!    V + c_low with V = H ± K'·Lo (+ on the −1 side). In digits V_j = c_{q0+j} ± Σ_i k_i·t_{j−i}: a
//!    three- or four-term sum per digit, exact in f64.
//! 4. High carry: V_0..V_{q0−1} become the balanced low digits v_j of the new residue, with a carry out c_high.
//! 5. Top (scalar, per lane): A = c_high + Σ_{i} V_{q0+i}·B^i is everything above 2^s, about K'² in size. With
//!    A = (q·K + r)·2^e + a (0 ≤ r < K, 0 ≤ a < 2^e): V = q·K·2^m + (r·2^e + a)·2^s + Σ v_j·B^j, and
//!    K·2^m ≡ ±1 (mod N), so the new residue is (r·2^e + a)·2^s + Σ v_j·B^j ± q + c_low. The top digits are the
//!    digits of r·2^e + a < K'; the small number ±q + c_low is spread over the lowest taps + 1 digits without a
//!    further carry. For an LLR step, 2 is subtracted from A first (z − 2·2^s).
//!
//! Sizes: |Lo| ≤ 2^s·(1/2 + 2^−b), so |V| < N²/2^s + K'·2^s ≈ K'²·2^s and |A| < K'² + K' < 2^123, which is why
//! K' is limited to `MAX_KP_BITS` bits; q is between −2 and K' + 2. The new residue is below
//! (K' − 1)·2^s + 2^s·(1/2 + 2^−b) + K' + 2^31 < N in size.
//!
//! Checks, per lane and step: the round-off error of the square against the threshold (and the size guard of the
//! transform's outputs, reported as an error of 0.5); the size of the restored coefficients, or, when nothing
//! wraps, that the unused coefficients are zero; that A is below 2^125 in size. A lane that fails is marked,
//! set to zero and left out from then on; its test has to be repeated another way. The other lanes go on.

use super::kernel::{self, CarryOut};
use super::{geometry, lanes, negacyclic_square, vlayout_for, AVec, Geometry, VLayout, VPlan};
use crate::family::Form;
use crate::fftsq::Simd;
use crate::proof::{fft_threshold, ArithStats};
use rug::integer::Order;
use rug::Integer;

/// A restored coefficient at or above this size fails its lane: the carry pass needs every value below 2^51.
const C_LIMIT: f64 = (1u64 << 50) as f64;

/// W residues modulo K_l·2^m ∓ 1 in digit form, squared together (see the module text).
pub struct VChain {
    level: Simd,
    /// Lanes of the kernel.
    w: usize,
    /// Lanes that carry a caller's number (the others repeat lane 0's modulus and are not reported).
    used: usize,
    minus: bool,
    layout: VLayout,
    g: Geometry,
    plan: VPlan,
    k: [u64; 8],
    /// K' = K·2^e per lane.
    kp: [u64; 8],
    n: Vec<Integer>,
    /// Row i: digit i of K' per lane, negated on the +1 side (4 rows).
    kf: AVec,
    /// The residues: nd rows.
    x: AVec,
    /// The square's coefficients: 2·len + wrap rows.
    c: AVec,
    failed: [bool; 8],
    stats: [ArithStats; 8],
    threshold: f64,
    #[cfg(test)]
    faults: Vec<(usize, usize, f64)>,
}

impl VChain {
    /// A chain for the given forms (1 to `lanes(level)` of them, all with the same m, K odd and below 2^m) on the
    /// −1 side (`minus`) or the +1 side, in the shortest layout that holds them. Error if the level has no
    /// kernel on this CPU or no layout holds the numbers (see `geometry`).
    pub fn new(forms: &[Form], minus: bool, level: Simd) -> Result<VChain, String> {
        let (m, k_bits) = group_shape(forms)?;
        let layout = vlayout_for(m, k_bits)
            .ok_or_else(|| format!("vsq: no layout holds K·2^{m} ∓ 1 with K of {k_bits} bits"))?;
        VChain::with_layout(forms, minus, level, layout)
    }

    /// `new` with a given layout (for measuring the table and for tests).
    pub fn with_layout(forms: &[Form], minus: bool, level: Simd, layout: VLayout) -> Result<VChain, String> {
        let w = lanes(level).ok_or("vsq: the chain needs AVX2 with FMA, or AVX-512")?;
        let (m, k_bits) = group_shape(forms)?;
        if forms.len() > w {
            return Err(format!("vsq: {} numbers in a group of {w} lanes", forms.len()));
        }
        let g = geometry(layout, m, k_bits)
            .ok_or_else(|| format!("vsq: layout {layout:?} does not hold K·2^{m} ∓ 1 with K of {k_bits} bits"))?;
        let b = layout.digit_bits;
        assert!(b <= 22, "vsq: digits above 22 bits are not covered by the exactness bounds");
        let plan = VPlan::new(layout.len)?;
        let (mut k, mut kp, mut n) = ([0u64; 8], [0u64; 8], Vec::with_capacity(w));
        let mut kf = AVec::new(4 * w);
        for l in 0..w {
            let f = &forms[if l < forms.len() { l } else { 0 }];
            k[l] = f.k.to_u64().expect("K has at most 61 bits");
            kp[l] = k[l] << g.e;
            let km = Integer::from(&f.k << m);
            n.push(if minus { km - 1u32 } else { km + 1u32 });
            for i in 0..g.taps {
                let d = ((kp[l] >> (b as usize * i)) & ((1 << b) - 1)) as f64;
                kf.as_mut_slice()[i * w + l] = if minus { d } else { -d };
            }
        }
        Ok(VChain {
            level,
            w,
            used: forms.len(),
            minus,
            layout,
            g,
            plan,
            k,
            kp,
            n,
            kf,
            x: AVec::new(g.nd * w),
            c: AVec::new((2 * layout.len + g.wrap) * w),
            failed: [false; 8],
            stats: [ArithStats::default(); 8],
            threshold: fft_threshold(),
            #[cfg(test)]
            faults: Vec::new(),
        })
    }

    /// How many numbers the chain holds (the forms it was made with).
    pub fn lanes_used(&self) -> usize {
        self.used
    }

    pub fn layout(&self) -> VLayout {
        self.layout
    }

    /// The modulus of a lane.
    pub fn modulus(&self, lane: usize) -> &Integer {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        &self.n[lane]
    }

    /// The lane's residue becomes x (0 ≤ x < N); a failed lane is usable again.
    pub fn set(&mut self, lane: usize, x: &Integer) {
        let n = self.modulus(lane);
        assert!(*x >= 0 && x < n, "vsq: residue out of range");
        let (w, g, b) = (self.w, self.g, self.layout.digit_bits as usize);
        let s = (g.q0 * b) as u32;
        let z = Integer::from(x << s) % n;
        let limbs = z.to_digits::<u64>(Order::Lsf);
        let mask = (1u64 << b) - 1;
        let limb = |i: usize| limbs.get(i).copied().unwrap_or(0);
        let half = 1i64 << (b - 1);
        let xs = self.x.as_mut_slice();
        let mut carry = 0i64;
        for j in 0..g.q0 {
            let (li, sh) = (j * b / 64, j * b % 64);
            let raw = if sh + b > 64 { limb(li) >> sh | limb(li + 1) << (64 - sh) } else { limb(li) >> sh };
            let mut d = (raw & mask) as i64 + carry;
            carry = 0;
            if d >= half {
                d -= 1 << b;
                carry = 1;
            }
            xs[j * w + lane] = d as f64;
        }
        // z < N ≤ K'·2^s + 1, so the part above 2^s is at most K' also with the carry.
        let top = Integer::from(&z >> s).to_u64().expect("z < N") + carry as u64;
        for i in 0..g.taps {
            xs[(g.q0 + i) * w + lane] = ((top >> (b * i)) & mask) as f64;
        }
        self.failed[lane] = false;
    }

    /// The lane's residue x in [0, N) (for the end of a test and for checks). Zero for a failed lane.
    pub fn get(&self, lane: usize) -> Integer {
        let n = self.modulus(lane);
        let (w, g, b) = (self.w, self.g, self.layout.digit_bits as usize);
        let mask = (1i64 << b) - 1;
        let xs = self.x.as_slice();
        let mut limbs = vec![0u64; g.nd * b / 64 + 2];
        let mut carry = 0i64;
        for j in 0..g.nd {
            let v = xs[j * w + lane] as i64 + carry;
            let d = (v & mask) as u64;
            carry = v >> b;
            let (li, sh) = (j * b / 64, j * b % 64);
            limbs[li] |= d << sh;
            if sh + b > 64 {
                limbs[li + 1] |= d >> (64 - sh);
            }
        }
        let mut z = Integer::from_digits(&limbs, Order::Lsf);
        z += Integer::from(carry) << (g.nd * b) as u32;
        // x = z·2^(−s) mod N, and K'·2^s ≡ ±1 (mod N): 2^(−s) ≡ K' on the −1 side, −K' on the +1 side.
        z *= self.kp[lane];
        if !self.minus {
            z = -z;
        }
        z %= n;
        if z < 0 {
            z += n;
        }
        z
    }

    /// x ← x² mod N in every lane.
    pub fn square(&mut self) {
        self.step(false);
    }

    /// x ← x² − 2 mod N in every lane (one LLR step).
    pub fn square_sub2(&mut self) {
        self.step(true);
    }

    /// Whether a check failed in this lane since its last `set`: its residue is then meaningless (zero).
    pub fn failed(&self, lane: usize) -> bool {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        self.failed[lane]
    }

    /// Whether every lane in use has failed (nothing is left to compute).
    pub fn all_failed(&self) -> bool {
        self.failed[..self.used].iter().all(|&f| f)
    }

    /// The lane's counts: steps taken while it was not failed (the failing step included) and the largest
    /// round-off error among its accepted squares. `fft_fallbacks` is left at zero (the caller counts the
    /// repeated test).
    pub fn stats(&self, lane: usize) -> ArithStats {
        assert!(lane < self.used, "vsq: lane {lane} of {}", self.used);
        self.stats[lane]
    }

    fn step(&mut self, llr: bool) {
        let (w, g, len) = (self.w, self.g, self.layout.len);
        let was = self.failed;
        #[allow(unused_mut)]
        let mut err = negacyclic_square(self.level, &self.plan, &self.x, g.nd, &mut self.c);
        #[cfg(test)]
        for (lane, coefficient, delta) in self.faults.drain(..) {
            self.c.as_mut_slice()[coefficient * w + lane] += delta.round();
            err[lane] = err[lane].max((delta - delta.round()).abs());
        }
        // Either the wrapped coefficients are restored (and their size is checked), or nothing wrapped and the
        // coefficients above the square's last one must be zero.
        let side = if g.wrap > 0 {
            kernel::wrap_recover(self.level, &self.x, g.nd, len, &mut self.c)
        } else {
            kernel::tail_max(self.level, &self.c, 2 * g.nd - 1, 2 * len)
        };
        for l in 0..w {
            if was[l] {
                continue;
            }
            self.stats[l].fft_squarings += 1;
            let size_ok = if g.wrap > 0 { side[l] < C_LIMIT } else { side[l] == 0.0 };
            if err[l] <= self.threshold && size_ok {
                self.stats[l].max_error = self.stats[l].max_error.max(err[l]);
            } else {
                self.failed[l] = true;
            }
        }
        let co = kernel::reduce_carry(self.level, &self.c, g.q0, g.taps, &self.kf, self.layout.digit_bits, &mut self.x);
        self.finish(llr, &co);
        for l in 0..w {
            if self.failed[l] && !was[l] {
                let xs = self.x.as_mut_slice();
                for j in 0..g.nd {
                    xs[j * w + l] = 0.0;
                }
            }
        }
    }

    /// The scalar end of a step (point 5 of the module text) for every lane that has not failed.
    fn finish(&mut self, llr: bool, co: &CarryOut) {
        let (w, g, b) = (self.w, self.g, self.layout.digit_bits as usize);
        let mask = (1u64 << b) - 1;
        let half = 1i64 << (b - 1);
        let sign: i128 = if self.minus { 1 } else { -1 };
        for l in 0..w {
            if self.failed[l] {
                continue;
            }
            let (k, kp) = (self.k[l], self.kp[l]);
            // A = c_high + Σ V_{q0+i}·B^i by Horner's rule from the top, where
            // V_{q0+i} = c_{2·q0+i} ± Σ_{t>i} k_t·t_{q0+i−t} (the low digits end at q0 − 1).
            let cs = self.c.as_slice();
            let mut a = Some(0i128);
            for i in (0..2 * g.taps - 1).rev() {
                let mut v = cs[(2 * g.q0 + i) * w + l] as i128;
                for t in i + 1..g.taps {
                    let kd = ((kp >> (b * t)) & mask) as i128;
                    v += sign * kd * i128::from(co.tail[t - i - 1][l]);
                }
                a = a.and_then(|a| a.checked_mul(1 << b)).and_then(|a| a.checked_add(v));
            }
            let a = a.and_then(|a| a.checked_add(i128::from(co.high[l]) - if llr { 2 } else { 0 }));
            let Some(a) = a.filter(|a| a.unsigned_abs() < 1 << 125) else {
                self.failed[l] = true;
                continue;
            };
            let a_low = (a & ((1 << g.e) - 1)) as u64;
            let vh = a >> g.e;
            let q = vh.div_euclid(i128::from(k));
            let r = (vh - q * i128::from(k)) as u64;
            let q = i64::try_from(q).ok();
            let adj = q.and_then(|q| if self.minus { co.low[l].checked_add(q) } else { co.low[l].checked_sub(q) });
            let Some(mut adj) = adj else {
                self.failed[l] = true;
                continue;
            };
            let top = r << g.e | a_low;
            let xs = self.x.as_mut_slice();
            for i in 0..g.taps {
                xs[(g.q0 + i) * w + l] = ((top >> (b * i)) & mask) as f64;
            }
            for i in 0..g.taps {
                let d = (adj.wrapping_add(half) & mask as i64) - half;
                xs[i * w + l] += d as f64;
                adj = adj.wrapping_sub(d) >> b;
            }
            xs[g.taps * w + l] += adj as f64;
        }
    }

    /// Test only: at the next step, coefficient `coefficient` of the lane's square is changed by `delta` rounded
    /// to an integer, and the part of `delta` lost in that rounding is reported as round-off error. 0.4 looks
    /// like a square whose rounding cannot be trusted; 1.0 is a wrong coefficient that no check sees.
    #[cfg(test)]
    pub(crate) fn inject(&mut self, lane: usize, coefficient: usize, delta: f64) {
        assert!(lane < self.used && coefficient < 2 * self.layout.len);
        self.faults.push((lane, coefficient, delta));
    }

    /// Test only: the lane's nd digits, as given (the value is Σ d_j·B^j in Montgomery form).
    #[cfg(test)]
    pub(crate) fn set_digits(&mut self, lane: usize, digits: &[i64]) {
        assert!(lane < self.used && digits.len() == self.g.nd);
        for (j, &d) in digits.iter().enumerate() {
            self.x.as_mut_slice()[j * self.w + lane] = d as f64;
        }
        self.failed[lane] = false;
    }
}

/// The common m and the largest bit length of K of a group; an error for an empty group, different m, or a K
/// that is not odd, positive, below 2^m and below 2^64.
fn group_shape(forms: &[Form]) -> Result<(u32, u32), String> {
    let first = forms.first().ok_or("vsq: an empty group")?;
    let mut k_bits = 0;
    for f in forms {
        f.check_proth_range()?;
        if f.m != first.m {
            return Err(format!("vsq: a group needs one m (got {} and {})", first.m, f.m));
        }
        if f.k.to_u64().is_none() {
            return Err("vsq: K does not fit 64 bits".into());
        }
        k_bits = k_bits.max(f.k.significant_bits());
    }
    Ok((first.m, k_bits))
}

#[cfg(test)]
mod tests {
    use super::super::tests::{levels, Rng};
    use super::super::{geometry, max_wrap, vlayout_for, VLayout, VLAYOUTS};
    use super::*;
    use crate::family::Form;
    use crate::fftsq::Simd;
    use rug::Integer;

    fn modulus(f: &Form, minus: bool) -> Integer {
        let n = Integer::from(&f.k << f.m);
        if minus {
            n - 1u32
        } else {
            n + 1u32
        }
    }

    /// A random odd K of exactly `bits` bits (bits ≥ 2).
    fn random_k(rng: &mut Rng, bits: u32) -> Integer {
        let top = 1u64 << (bits - 1);
        Integer::from((rng.next() & (top - 1)) | top | 1)
    }

    fn random_below(rng: &mut Rng, n: &Integer) -> Integer {
        let words: Vec<u64> = (0..n.significant_bits() / 64 + 2).map(|_| rng.next()).collect();
        Integer::from_digits(&words, rug::integer::Order::Lsf) % n
    }

    fn forms(rng: &mut Rng, count: usize, m: u32, k_bits: u32) -> Vec<Form> {
        (0..count).map(|_| Form { k: random_k(rng, k_bits), m }).collect()
    }

    fn step_gmp(x: &Integer, n: &Integer, llr: bool) -> Integer {
        let mut y = Integer::from(x * x);
        if llr {
            y -= 2u32;
        }
        y %= n;
        if y < 0 {
            y += n;
        }
        y
    }

    /// Runs `steps` plain squarings and then `steps` LLR steps from the residues `xs`, checking every lane
    /// against GMP after each step.
    fn check_steps(ch: &mut VChain, fs: &[Form], minus: bool, xs: &[Integer], steps: usize, what: &str) {
        let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, minus)).collect();
        let mut want = xs.to_vec();
        for (l, x) in xs.iter().enumerate() {
            ch.set(l, x);
            assert_eq!(ch.get(l), *x, "{what}: lane {l} does not come back after set");
        }
        for i in 0..2 * steps {
            let llr = i >= steps;
            if llr {
                ch.square_sub2();
            } else {
                ch.square();
            }
            for l in 0..xs.len() {
                want[l] = step_gmp(&want[l], &ns[l], llr);
                assert!(!ch.failed(l), "{what}: lane {l} failed at step {i}");
                assert_eq!(ch.get(l), want[l], "{what}: lane {l} step {i} (llr {llr})");
            }
        }
    }

    /// Step by step the residues equal GMP's, on both sides, at 90 to 10,000 digits, for random residues and for
    /// 0, 1 and N − 1.
    #[test]
    fn step_matches_gmp() {
        for (level, w) in levels() {
            for m in [300u32, 956, 3280, 16568, 33178] {
                for minus in [true, false] {
                    let mut rng = Rng(u64::from(m) + u64::from(minus));
                    let fs = forms(&mut rng, w, m, 40);
                    let mut ch = VChain::new(&fs, minus, level).unwrap();
                    assert_eq!(ch.lanes_used(), w);
                    let what = format!("{level:?} m {m} minus {minus}");
                    for round in 0..3 {
                        let mut xs: Vec<Integer> =
                            fs.iter().map(|f| random_below(&mut rng, &modulus(f, minus))).collect();
                        if round == 0 {
                            xs[0] = Integer::new();
                            xs[1] = Integer::from(1);
                            xs[2] = modulus(&fs[2], minus) - 1u32;
                            xs[3] = Integer::from(2);
                        }
                        check_steps(&mut ch, &fs, minus, &xs, if round == 0 { 5 } else { 2 }, &what);
                    }
                    for l in 0..w {
                        let st = ch.stats(l);
                        assert_eq!(st.fft_squarings, 2 * (5 + 2 + 2), "{what}");
                        assert_eq!(st.fft_fallbacks, 0);
                        assert!(st.max_error > 0.0 && st.max_error < 0.25, "{what}: error {}", st.max_error);
                    }
                }
            }
        }
    }

    /// m at both ends of a digit (e = 0 and e = b − 1), K from 3 to 61 bits, and K of different sizes in one group.
    #[test]
    fn edge_m_and_k() {
        for (level, w) in levels() {
            let mut rng = Rng(77);
            let mut seen = [false; 2];
            for m in 2990u32..3040 {
                let b = vlayout_for(m, 40).unwrap().digit_bits;
                let e = m % b;
                if e != 0 && e != b - 1 {
                    continue;
                }
                seen[usize::from(e != 0)] = true;
                for minus in [true, false] {
                    for k_bits in [3u32, 20, 40] {
                        let fs = forms(&mut rng, w, m, k_bits);
                        let mut ch = VChain::new(&fs, minus, level).unwrap();
                        let xs: Vec<Integer> = fs.iter().map(|f| random_below(&mut rng, &modulus(f, minus))).collect();
                        check_steps(&mut ch, &fs, minus, &xs, 3, &format!("{level:?} m {m} e {e} K {k_bits} bits"));
                    }
                    // A group of K of different sizes (family mode has them).
                    let fs: Vec<Form> =
                        (0..w).map(|l| Form { k: random_k(&mut rng, [2, 3, 11, 20, 33, 40, 41, 30][l]), m }).collect();
                    let mut ch = VChain::new(&fs, minus, level).unwrap();
                    let xs: Vec<Integer> = fs.iter().map(|f| random_below(&mut rng, &modulus(f, minus))).collect();
                    check_steps(&mut ch, &fs, minus, &xs, 3, &format!("{level:?} m {m} mixed K"));
                }
            }
            assert_eq!(seen, [true, true], "no m with e = 0 or no m with e = b − 1 in the range");
            // K = 1 and K of 61 bits at e = 0.
            let b = VLAYOUTS.iter().find(|l| l.len == 256).unwrap().digit_bits;
            let m = 150 * b;
            assert_eq!(vlayout_for(m, 61).map(|l| l.digit_bits), Some(b));
            for minus in [true, false] {
                let mut fs = forms(&mut rng, w, m, 61);
                fs[0].k = Integer::from(1);
                let mut ch = VChain::new(&fs, minus, level).unwrap();
                let xs: Vec<Integer> = fs.iter().map(|f| random_below(&mut rng, &modulus(f, minus))).collect();
                check_steps(&mut ch, &fs, minus, &xs, 3, &format!("{level:?} 61-bit K"));
            }
        }
    }

    /// What the chain refuses: K too large for the digit arithmetic, an m too small, groups it cannot hold.
    #[test]
    fn refusals() {
        let mut rng = Rng(3);
        for m in [3000u32, 3003, 33178] {
            assert!(vlayout_for(m, 62).is_none(), "m {m}");
            assert!(vlayout_for(m, 64).is_none(), "m {m}");
        }
        assert!(vlayout_for(40, 3).is_none(), "an m of two digits has no room for the quotient digits");
        assert!(vlayout_for(u32::MAX, 40).is_none(), "above the table");
        for (level, w) in levels() {
            let e = VChain::new(&forms(&mut rng, 1, 3000, 62), true, level).err().expect("62-bit K accepted");
            assert!(e.contains("vsq"), "{e}");
            assert!(VChain::new(&[], true, level).is_err());
            assert!(VChain::new(&forms(&mut rng, w + 1, 3000, 40), true, level).is_err());
            let mut fs = forms(&mut rng, 2, 3000, 40);
            fs[1].m = 3002;
            assert!(VChain::new(&fs, true, level).is_err(), "different m in one group");
            let even = [Form { k: Integer::from(6), m: 3000 }];
            assert!(VChain::new(&even, true, level).is_err(), "even K");
        }
        assert!(VChain::new(&forms(&mut rng, 1, 3000, 40), true, Simd::Scalar).is_err());
    }

    /// The smallest m with a given digit count `nd` at layout `l` for 40-bit K (three top digits).
    fn m_for_digits(l: VLayout, nd: usize) -> u32 {
        let m = (nd as u32 - 3) * l.digit_bits + 5;
        assert_eq!(geometry(l, m, 40).unwrap().nd, nd);
        m
    }

    /// Sizes with no wrap-around, with one wrapped coefficient and with the most the table allows.
    #[test]
    fn no_wrap_and_full_wrap() {
        for (level, w) in levels() {
            for len in [64usize, 96, 1536] {
                let l = *VLAYOUTS.iter().find(|l| l.len == len).unwrap();
                let most = max_wrap(len);
                for (nd, wrap) in [(len - 1, 0), (len, 0), (len + 1, 1), (len + 2, 3), (len + most / 2, most - 1)] {
                    let m = m_for_digits(l, nd);
                    assert_eq!(geometry(l, m, 40).unwrap().wrap, wrap);
                    assert!(geometry(l, m_for_digits(l, len + most / 2) + l.digit_bits, 40).is_none(), "one digit more");
                    for minus in [true, false] {
                        let mut rng = Rng((len * 1000 + nd) as u64);
                        let fs = forms(&mut rng, w, m, 40);
                        let mut ch = VChain::with_layout(&fs, minus, level, l).unwrap();
                        let xs: Vec<Integer> = fs.iter().map(|f| random_below(&mut rng, &modulus(f, minus))).collect();
                        check_steps(&mut ch, &fs, minus, &xs, 3, &format!("{level:?} len {len} nd {nd} minus {minus}"));
                    }
                }
            }
        }
    }

    /// Residues whose digits are all at the ends of the digit range: the step is either exact or the lane is
    /// marked failed (the size guard), never silently wrong; at the smallest length it is exact.
    #[test]
    fn extreme_digits() {
        for (level, w) in levels() {
            for (m, must_pass) in [(956u32, true), (33178, false)] {
                let l = vlayout_for(m, 40).unwrap();
                let g = geometry(l, m, 40).unwrap();
                let h = 1i64 << (l.digit_bits - 1);
                let patterns: Vec<Box<dyn Fn(usize) -> i64>> = vec![
                    Box::new(move |_| -h),
                    Box::new(move |_| h - 1),
                    Box::new(move |j| if j % 2 == 0 { -h } else { h - 1 }),
                    Box::new(move |j| if j % 3 == 0 { h - 1 } else { -h }),
                ];
                for minus in [true, false] {
                    let mut rng = Rng(u64::from(m));
                    let fs = forms(&mut rng, w, m, 40);
                    let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, minus)).collect();
                    let mut ch = VChain::new(&fs, minus, level).unwrap();
                    for lane in 0..w {
                        // Low digits by the pattern; the top digits stay zero, so the value is below N in size.
                        let d: Vec<i64> = (0..g.nd).map(|j| if j < g.q0 { patterns[lane % 4](j) } else { 0 }).collect();
                        ch.set_digits(lane, &d);
                    }
                    let before: Vec<Integer> = (0..w).map(|lane| ch.get(lane)).collect();
                    ch.square();
                    let mut exact = 0;
                    for lane in 0..w {
                        if !ch.failed(lane) {
                            assert_eq!(ch.get(lane), step_gmp(&before[lane], &ns[lane], false), "{level:?} m {m} lane {lane}");
                            exact += 1;
                        }
                    }
                    if must_pass {
                        assert_eq!(exact, w, "{level:?} m {m}: a lane failed at the smallest length");
                    }
                }
            }
        }
    }

    /// A round-off fault injected into one lane marks that lane failed and leaves the others exact.
    #[test]
    fn injected_fault_fails_one_lane() {
        for (level, w) in levels() {
            let mut rng = Rng(8);
            let fs = forms(&mut rng, w, 3280, 40);
            let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, true)).collect();
            let mut ch = VChain::new(&fs, true, level).unwrap();
            let mut want: Vec<Integer> = ns.iter().map(|n| random_below(&mut rng, n)).collect();
            for (l, x) in want.iter().enumerate() {
                ch.set(l, x);
            }
            ch.square();
            ch.inject(3, 17, 0.4);
            ch.square_sub2();
            for l in 0..w {
                assert_eq!(ch.failed(l), l == 3, "{level:?} lane {l}");
                want[l] = step_gmp(&step_gmp(&want[l], &ns[l], false), &ns[l], true);
            }
            // The other lanes go on exactly.
            for _ in 0..5 {
                ch.square();
                for l in 0..w {
                    want[l] = step_gmp(&want[l], &ns[l], false);
                }
            }
            for l in (0..w).filter(|&l| l != 3) {
                assert!(!ch.failed(l));
                assert_eq!(ch.get(l), want[l], "{level:?} lane {l} after the fault");
                assert_eq!(ch.stats(l).fft_squarings, 7);
            }
            // The failed lane stopped counting at the faulty step and keeps no error from it.
            assert!(ch.failed(3));
            assert_eq!(ch.stats(3).fft_squarings, 2);
            assert!(ch.stats(3).max_error < 0.25);
            // A new residue makes the lane usable again.
            ch.set(3, &Integer::from(5));
            ch.square();
            assert!(!ch.failed(3));
            assert_eq!(ch.get(3), Integer::from(25));
        }
    }

    /// A wrong coefficient with no round-off sign (a silent fault) gives a wrong residue: the round-off check is
    /// the only guard inside the chain (the hunts add the spot checks on top).
    #[test]
    fn silent_fault_changes_the_residue() {
        for (level, w) in levels() {
            let mut rng = Rng(21);
            let fs = forms(&mut rng, w, 3280, 40);
            let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, true)).collect();
            let mut ch = VChain::new(&fs, true, level).unwrap();
            let xs: Vec<Integer> = ns.iter().map(|n| random_below(&mut rng, n)).collect();
            for (l, x) in xs.iter().enumerate() {
                ch.set(l, x);
            }
            ch.inject(1, 200, 1.0);
            ch.square();
            for l in 0..w {
                assert!(!ch.failed(l));
                assert_eq!(ch.get(l) == step_gmp(&xs[l], &ns[l], false), l != 1, "{level:?} lane {l}");
            }
        }
    }

    /// The two guards beside the round-off check each fail their lane and no other: a coefficient too large for
    /// the carry pass (at a size where coefficients wrap), and a non-zero coefficient above the square's last one
    /// (at a size where nothing wraps).
    #[test]
    fn size_and_tail_guards() {
        for (level, w) in levels() {
            for (m, wraps) in [(33178u32, true), (956, false)] {
                let l = vlayout_for(m, 40).unwrap();
                let g = geometry(l, m, 40).unwrap();
                assert_eq!(g.wrap > 0, wraps, "m {m}: {g:?}");
                let (coefficient, delta) = if wraps { (1, (5u64 << 48) as f64) } else { (2 * l.len - 1, 1.0) };
                assert!(wraps || coefficient > 2 * g.nd - 2);
                let mut rng = Rng(u64::from(m) + 5);
                let fs = forms(&mut rng, w, m, 40);
                let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, true)).collect();
                let mut ch = VChain::new(&fs, true, level).unwrap();
                let xs: Vec<Integer> = ns.iter().map(|n| random_below(&mut rng, n)).collect();
                for (lane, x) in xs.iter().enumerate() {
                    ch.set(lane, x);
                }
                ch.inject(2, coefficient, delta);
                ch.square();
                for lane in 0..w {
                    assert_eq!(ch.failed(lane), lane == 2, "{level:?} m {m} lane {lane}");
                    if lane != 2 {
                        assert_eq!(ch.get(lane), step_gmp(&xs[lane], &ns[lane], false), "{level:?} m {m} lane {lane}");
                    }
                }
                assert_eq!(ch.get(2), 0, "a failed lane is set to zero");
            }
        }
    }

    /// Fewer forms than lanes: the group works, and the lanes above are not there for the caller.
    #[test]
    fn partial_group() {
        for (level, w) in levels() {
            for count in [1usize, 3, w - 1] {
                let mut rng = Rng(count as u64);
                let fs = forms(&mut rng, count, 3280, 40);
                let mut ch = VChain::new(&fs, false, level).unwrap();
                assert_eq!(ch.lanes_used(), count);
                let xs: Vec<Integer> = fs.iter().map(|f| random_below(&mut rng, &modulus(f, false))).collect();
                check_steps(&mut ch, &fs, false, &xs, 3, &format!("{level:?} {count} forms"));
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| ch.get(count)));
                assert!(r.is_err(), "lane {count} of {count} forms answered");
            }
        }
    }

    /// Whole chains (m − 2 LLR steps on the −1 side, m − 1 squarings on the +1 side) end where GMP's end.
    #[test]
    fn long_chains_match_gmp() {
        for (level, w) in levels() {
            for m in [126u32, 956] {
                for minus in [true, false] {
                    let mut rng = Rng(u64::from(m) * 2 + u64::from(minus));
                    let fs = forms(&mut rng, w, m, if m < 200 { 3 } else { 40 });
                    let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, minus)).collect();
                    let mut ch = VChain::new(&fs, minus, level).unwrap();
                    let mut want: Vec<Integer> = ns.iter().map(|n| random_below(&mut rng, n)).collect();
                    for (l, x) in want.iter().enumerate() {
                        ch.set(l, x);
                    }
                    let steps = if minus { m - 2 } else { m - 1 };
                    for _ in 0..steps {
                        if minus {
                            ch.square_sub2();
                        } else {
                            ch.square();
                        }
                    }
                    for l in 0..w {
                        for _ in 0..steps {
                            want[l] = step_gmp(&want[l], &ns[l], minus);
                        }
                        assert!(!ch.failed(l));
                        assert_eq!(ch.get(l), want[l], "{level:?} m {m} minus {minus} lane {l}");
                        assert_eq!(ch.stats(l).fft_squarings, u64::from(steps));
                    }
                }
            }
        }
    }

    /// The m of the largest number layout `l` takes with a 40-bit K: e = b − 1 and the most digits allowed.
    fn full_size(l: VLayout) -> u32 {
        let b = l.digit_bits;
        let taps = (40 + b - 1).div_ceil(b) as usize;
        let nd = l.len + max_wrap(l.len) / 2;
        let m = (nd - taps) as u32 * b + b - 1;
        let g = geometry(l, m, 40).expect("the full size fits");
        assert_eq!((g.nd, g.wrap), (nd, max_wrap(l.len) - 1));
        m
    }

    /// The largest round-off error over at least `inputs` squarings of full-size residues in layout `l`: random
    /// residues, each followed by one plain and one LLR step (so that the digits also have the form the steps
    /// leave them in). 0.5 if a lane failed.
    fn layout_error(level: Simd, l: VLayout, inputs: usize, seed: u64) -> f64 {
        let w = crate::vsq::lanes(level).unwrap();
        let mut rng = Rng(seed);
        let fs = forms(&mut rng, w, full_size(l), 40);
        let ns: Vec<Integer> = fs.iter().map(|f| modulus(f, true)).collect();
        let mut ch = VChain::with_layout(&fs, true, level, l).unwrap();
        let mut done = 0;
        while done < inputs {
            for (lane, n) in ns.iter().enumerate() {
                ch.set(lane, &random_below(&mut rng, n));
            }
            ch.square();
            ch.square_sub2();
            done += 2 * w;
            if (0..w).any(|lane| ch.failed(lane)) {
                return 0.5;
            }
        }
        (0..w).map(|lane| ch.stats(lane).max_error).fold(0.0, f64::max)
    }

    fn seed_for(l: VLayout, stream: u64) -> u64 {
        // Wrapping on purpose: stream 3 exceeds 64 bits, which a build with overflow checks (the plain test
        // profile) would stop on; the wrapped value is the one release builds have always used.
        (l.len as u64 * 64 + u64::from(l.digit_bits)) ^ stream.wrapping_mul(0x5851_F42D_4C95_7F2D)
    }

    /// Measures the largest error per length and digit size (sets the layout table).
    /// `cargo test -p kt-core --release vsq_measure_layouts -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn vsq_measure_layouts() {
        let Some(&(level, _)) = levels().last() else { return };
        let mut len = 64;
        while len <= 1 << 15 {
            for len in [len, len / 2 * 3] {
                let mut line = format!("len {len:6}:");
                let mut best = 0;
                for b in 16..=22u32 {
                    let l = VLayout { len, digit_bits: b };
                    let (e1, e2) = (layout_error(level, l, 1000, seed_for(l, 1)), layout_error(level, l, 1000, seed_for(l, 2)));
                    line += &format!(" b{b}={e1:.4}/{e2:.4}");
                    if e1 < 0.1 && e2 < 0.1 {
                        best = b;
                    } else {
                        break;
                    }
                }
                println!("{line} -> chosen b {best}");
            }
            len *= 2;
        }
    }

    /// Every table entry, measured again with a third seed, stays below the 0.1 of the table's rule.
    #[test]
    fn vsq_layout_error_margin() {
        let Some(&(level, _)) = levels().last() else { return };
        for &l in VLAYOUTS {
            let e = layout_error(level, l, 200, seed_for(l, 3));
            assert!(e < 0.1, "layout {l:?}: largest error {e}");
        }
    }

    /// µs per LLR step per number on one thread (median of 3 rounds), per vector level (T33).
    /// `cargo test -p kt-core --release vsq_step_time -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn vsq_step_time() {
        for (level, w) in levels() {
            for m in [9924u32, 16568, 33178, 66398] {
                let mut rng = Rng(1);
                let fs = forms(&mut rng, w, m, 40);
                let mut ch = VChain::new(&fs, true, level).unwrap();
                for (lane, f) in fs.iter().enumerate() {
                    ch.set(lane, &random_below(&mut rng, &modulus(f, true)));
                }
                let steps = 40_000_000 / m as usize;
                for _ in 0..steps / 10 {
                    ch.square_sub2();
                }
                let mut rounds = [0.0f64; 3];
                for r in rounds.iter_mut() {
                    let t = std::time::Instant::now();
                    for _ in 0..steps {
                        ch.square_sub2();
                    }
                    *r = t.elapsed().as_secs_f64() / steps as f64 / w as f64 * 1e6;
                }
                rounds.sort_by(|a, b| a.partial_cmp(b).unwrap());
                assert!((0..w).all(|lane| !ch.failed(lane)));
                let (l, g) = (ch.layout(), geometry(ch.layout(), m, 40).unwrap());
                println!(
                    "{level:?} m {m}: length {} b {} digits {} wrap {}: {:.3} µs per step per number ({} lanes)",
                    l.len, l.digit_bits, g.nd, g.wrap, rounds[1], w
                );
            }
        }
    }

    /// Where a step goes (T33): µs per number on one thread, median of 3 rounds, at 5,000, 10,000 and 20,000
    /// digits. The parts are timed on a fixed residue, each as the difference to the part before: the transform
    /// with the pointwise square, the inverse and the rounding; the wrapped coefficients (or the zero-tail check);
    /// the Montgomery sum with the two carry chains; and the rest of a whole step (checks, the scalar end per lane).
    /// `cargo test -p kt-core --release vsq_step_breakdown -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn vsq_step_breakdown() {
        fn median3(mut f: impl FnMut() -> f64) -> f64 {
            let mut r = [f(), f(), f()];
            r.sort_by(|a, b| a.partial_cmp(b).unwrap());
            r[1]
        }
        println!("digits    len   b wrap    simd |  square    wrap   carry    rest |   whole");
        for (digits, m) in [(5000u32, 16568u32), (10000, 33178), (20000, 66398)] {
            for (level, w) in levels() {
                let mut rng = Rng(1);
                let fs = forms(&mut rng, w, m, 40);
                let mut ch = VChain::new(&fs, true, level).unwrap();
                for (lane, f) in fs.iter().enumerate() {
                    ch.set(lane, &random_below(&mut rng, &modulus(f, true)));
                }
                let steps = 150_000_000 / m as usize;
                for _ in 0..steps / 10 {
                    ch.square_sub2();
                }
                let (g, len, b) = (ch.g, ch.layout.len, ch.layout.digit_bits);
                let per = |t: std::time::Instant| t.elapsed().as_secs_f64() / steps as f64 / w as f64 * 1e6;
                let mut scratch = AVec::new(ch.x.len());
                let mut sink = 0.0;
                let mut part = |upto: u32, ch: &mut VChain| {
                    let t = std::time::Instant::now();
                    for _ in 0..steps {
                        let e = negacyclic_square(level, &ch.plan, &ch.x, g.nd, &mut ch.c);
                        sink += e[0];
                        if upto >= 1 {
                            let side = if g.wrap > 0 {
                                kernel::wrap_recover(level, &ch.x, g.nd, len, &mut ch.c)
                            } else {
                                kernel::tail_max(level, &ch.c, 2 * g.nd - 1, 2 * len)
                            };
                            sink += side[0];
                        }
                        if upto >= 2 {
                            let co = kernel::reduce_carry(level, &ch.c, g.q0, g.taps, &ch.kf, b, &mut scratch);
                            sink += co.low[0] as f64;
                        }
                    }
                    per(t)
                };
                let square = median3(|| part(0, &mut ch));
                let wrap = median3(|| part(1, &mut ch));
                let carry = median3(|| part(2, &mut ch));
                let whole = median3(|| {
                    let t = std::time::Instant::now();
                    for _ in 0..steps {
                        ch.square_sub2();
                    }
                    per(t)
                });
                assert!((0..w).all(|lane| !ch.failed(lane)) && sink.is_finite());
                println!(
                    "{digits:>6} {len:>6} {b:>3} {:>4} {:>7} | {square:>7.3} {:>7.3} {:>7.3} {:>7.3} | {whole:>7.3}",
                    g.wrap,
                    format!("{level:?}"),
                    wrap - square,
                    carry - wrap,
                    whole - carry
                );
            }
        }
    }

    /// The table: lengths rise, digits are at most 22 bits, and `vlayout_for` picks the first row that holds the
    /// number with at most MAX_WRAP wrapped coefficients.
    #[test]
    fn layout_table_and_choice() {
        for p in VLAYOUTS.windows(2) {
            assert!(p[0].len < p[1].len);
        }
        for l in VLAYOUTS {
            assert!((16..=22).contains(&l.digit_bits), "{l:?}");
            assert!(crate::vsq::VPlan::new(l.len).is_ok(), "{l:?}");
        }
        for (m, k_bits) in [(126u32, 2u32), (956, 40), (3280, 40), (16568, 40), (33178, 40), (66398, 40), (200_000, 40)] {
            let l = vlayout_for(m, k_bits).unwrap_or_else(|| panic!("no layout for m {m}"));
            let g = geometry(l, m, k_bits).unwrap();
            assert!(g.wrap <= max_wrap(l.len) && g.nd == g.q0 + g.taps && g.q0 >= g.taps + 2, "{g:?}");
            assert_eq!(g.q0 as u32 * l.digit_bits + g.e, m);
            let earlier = VLAYOUTS.iter().take_while(|x| x.len < l.len).filter(|x| geometry(**x, m, k_bits).is_some());
            assert_eq!(earlier.count(), 0, "m {m}: an earlier row fits");
        }
        assert_eq!(vlayout_for(33178, 40).unwrap().len, 1536, "10,000 digits use length 1,536");
    }
}
