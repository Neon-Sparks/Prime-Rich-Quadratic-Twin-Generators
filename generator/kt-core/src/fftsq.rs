
//! Squaring of large non-negative integers with a floating-point FFT.
//!
//! The number is cut into balanced digits of `b` bits (each in [−2^(b−1), 2^(b−1))), zero-padded to
//! the real length 2·len and packed two reals per complex value. One complex FFT of length `len`,
//! the standard real-FFT post-processing, a pointwise square of the half-length spectrum, the
//! matching pre-processing and one inverse FFT give the acyclic square of the digit vector. Every
//! output coefficient is rounded; the largest distance to the nearest integer is returned, so a
//! caller can throw away any squaring whose error is too large. The carry then runs in i64 into
//! u64 limbs, and the result is written into a `rug::Integer` with one assignment.

use rug::integer::Order;
use rug::Integer;
use rustfft::num_complex::Complex64;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;

/// A transform length and digit size. `len` is the complex transform length; the real
/// convolution length is 2·len.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Layout {
    pub len: usize,
    pub digit_bits: u32,
}

impl Layout {
    /// Largest `bits` whose square this layout holds: 2·len·b ≥ 2·bits + 2·b, so bits ≤ (len − 1)·b.
    ///
    /// Why the rule suffices: x < 2^bits has n = ⌈bits/b⌉ chunks, and balancing may carry one more
    /// digit, so at most n + 1 digits and 2n + 1 product coefficients. With bits = q·b + r
    /// (0 ≤ r < b) the rule gives 2·len ≥ 2q + 2 + 2r/b, which is ≥ 2n + 1 in both cases r = 0 and
    /// r > 0, so the cyclic convolution of real length 2·len never wraps.
    pub fn capacity_bits(&self) -> u64 {
        (self.len as u64 - 1) * self.digit_bits as u64
    }
}

/// Table lengths: 2^j, 3·2^j and 5·2^j from 64 to 2^17, increasing.
pub fn table_lengths() -> Vec<usize> {
    let mut v = Vec::new();
    for m in [1usize, 3, 5] {
        let mut l = m;
        while l <= 1 << 17 {
            if l >= 64 {
                v.push(l);
            }
            l *= 2;
        }
    }
    v.sort_unstable();
    v
}

/// The layout table: for each length the largest digit size b whose largest round-off error over
/// 1,000 random full-size inputs was below 0.1.
///
/// Measured 7 Dec 2026 (i5-11400F, rustfft 6.4.1, `fftsq_measure_layouts`, one seed per length
/// and digit size, which `fftsq_layout_error_margin` repeats); largest error at the chosen b and
/// at b + 1:
/// - len     64: b 23 (0.0977), b 24 (0.5)
/// - len     80: b 22 (0.0273), b 23 (0.125)
/// - len     96: b 22 (0.0527), b 23 (0.2188)
/// - len    128: b 22 (0.0391), b 23 (0.1328)
/// - len    160: b 22 (0.0547), b 23 (0.1641)
/// - len    192: b 22 (0.0859), b 23 (0.2969)
/// - len    256: b 22 (0.0625), b 23 (0.25)
/// - len    320: b 22 (0.0781), b 23 (0.25)
/// - len    384: b 21 (0.0234), b 22 (0.1094)
/// - len    512: b 22 (0.0781), b 23 (0.5)
/// - len    640: b 21 (0.0312), b 22 (0.125)
/// - len    768: b 21 (0.0527), b 22 (0.25)
/// - len   1024: b 21 (0.0352), b 22 (0.1406)
/// - len   1280: b 21 (0.0469), b 22 (0.1562)
/// - len   1536: b 21 (0.082), b 22 (0.2734)
/// - len   2048: b 21 (0.0625), b 22 (0.2188)
/// - len   2560: b 21 (0.0625), b 22 (0.25)
/// - len   3072: b 20 (0.0273), b 21 (0.1406)
/// - len   4096: b 21 (0.0781), b 22 (0.25)
/// - len   5120: b 20 (0.0273), b 21 (0.1094)
/// - len   6144: b 20 (0.043), b 21 (0.1719)
/// - len   8192: b 20 (0.0352), b 21 (0.1562)
/// - len  10240: b 20 (0.041), b 21 (0.1719)
/// - len  12288: b 20 (0.0811), b 21 (0.2552)
/// - len  16384: b 20 (0.0469), b 21 (0.1875)
/// - len  20480: b 20 (0.0625), b 21 (0.2344)
/// - len  24576: b 19 (0.0283), b 20 (0.1133)
/// - len  32768: b 20 (0.0781), b 21 (0.25)
/// - len  40960: b 20 (0.0938), b 21 (0.25)
/// - len  49152: b 19 (0.0391), b 20 (0.1562)
/// - len  65536: b 19 (0.0312), b 20 (0.125)
/// - len  81920: b 19 (0.0332), b 20 (0.125)
/// - len  98304: b 19 (0.0781), b 20 (0.25)
/// - len 131072: b 19 (0.0469), b 20 (0.1875)
pub const LAYOUTS: &[Layout] = &[
    Layout { len: 64, digit_bits: 23 },
    Layout { len: 80, digit_bits: 22 },
    Layout { len: 96, digit_bits: 22 },
    Layout { len: 128, digit_bits: 22 },
    Layout { len: 160, digit_bits: 22 },
    Layout { len: 192, digit_bits: 22 },
    Layout { len: 256, digit_bits: 22 },
    Layout { len: 320, digit_bits: 22 },
    Layout { len: 384, digit_bits: 21 },
    Layout { len: 512, digit_bits: 22 },
    Layout { len: 640, digit_bits: 21 },
    Layout { len: 768, digit_bits: 21 },
    Layout { len: 1024, digit_bits: 21 },
    Layout { len: 1280, digit_bits: 21 },
    Layout { len: 1536, digit_bits: 21 },
    Layout { len: 2048, digit_bits: 21 },
    Layout { len: 2560, digit_bits: 21 },
    Layout { len: 3072, digit_bits: 20 },
    Layout { len: 4096, digit_bits: 21 },
    Layout { len: 5120, digit_bits: 20 },
    Layout { len: 6144, digit_bits: 20 },
    Layout { len: 8192, digit_bits: 20 },
    Layout { len: 10240, digit_bits: 20 },
    Layout { len: 12288, digit_bits: 20 },
    Layout { len: 16384, digit_bits: 20 },
    Layout { len: 20480, digit_bits: 20 },
    Layout { len: 24576, digit_bits: 19 },
    Layout { len: 32768, digit_bits: 20 },
    Layout { len: 40960, digit_bits: 20 },
    Layout { len: 49152, digit_bits: 19 },
    Layout { len: 65536, digit_bits: 19 },
    Layout { len: 81920, digit_bits: 19 },
    Layout { len: 98304, digit_bits: 19 },
    Layout { len: 131072, digit_bits: 19 },
];

/// The smallest table layout whose capacity holds the square of a `bits`-bit number; `None` above
/// the table.
pub fn layout_for(bits: u64) -> Option<Layout> {
    LAYOUTS.iter().copied().find(|l| l.capacity_bits() >= bits)
}

/// Output coefficients at or above 2^49 in size are reported with error 0.5. There the spacing of
/// f64 values is 1/8 or more, so the distance to the nearest integer no longer shows a wrong
/// rounding (from 2^52 on every f64 is an integer and the measured error would read 0). Random
/// inputs stay below it (estimated largest about 2^48, at the shortest lengths, where digits are
/// largest; no random input in the tests was flagged). Inputs whose digits are all near the same
/// extreme value can reach it and are then sent to the caller's fallback.
pub const Y_LIMIT: f64 = (1u64 << 49) as f64;

const ROUND_MAGIC: f64 = 6755399441055744.0; // 1.5 · 2^52

/// A complex FFT of fixed length. `inverse` is unscaled, like rustfft's.
pub trait Transform: Send {
    fn len(&self) -> usize;
    fn forward(&mut self, buf: &mut [Complex64]);
    fn inverse(&mut self, buf: &mut [Complex64]);
}

/// The rustfft transform.
pub struct RustFft {
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
    scratch: Vec<Complex64>,
}

impl RustFft {
    pub fn new(len: usize) -> RustFft {
        let mut planner = FftPlanner::<f64>::new();
        let fwd = planner.plan_fft_forward(len);
        let inv = planner.plan_fft_inverse(len);
        let n = fwd.get_inplace_scratch_len().max(inv.get_inplace_scratch_len());
        RustFft { fwd, inv, scratch: vec![Complex64::new(0.0, 0.0); n] }
    }
}

impl Transform for RustFft {
    fn len(&self) -> usize {
        self.fwd.len()
    }
    fn forward(&mut self, buf: &mut [Complex64]) {
        self.fwd.process_with_scratch(buf, &mut self.scratch);
    }
    fn inverse(&mut self, buf: &mut [Complex64]) {
        self.inv.process_with_scratch(buf, &mut self.scratch);
    }
}

/// Squares numbers below 2^bits with a fixed layout and transform.
pub struct FftSquarer {
    layout: Layout,
    bits: u64,
    t: Box<dyn Transform>,
    buf: Vec<Complex64>,
    /// w^k = exp(−2πi·k/(2·len)) for k = 0..=len/2.
    tw: Vec<Complex64>,
    limbs: Vec<u64>,
    /// Balanced input digits (2·len) and rounded output coefficients (2·len).
    digits: Vec<f64>,
    ints: Vec<i64>,
}

impl FftSquarer {
    /// Picks the smallest table layout for `bits` and builds a rustfft transform.
    pub fn new(bits: u64) -> Result<FftSquarer, String> {
        let l = layout_for(bits).ok_or_else(|| format!("fftsq: {bits} bits is above the layout table"))?;
        let mut s = FftSquarer::with_layout(l, Box::new(RustFft::new(l.len)))?;
        s.bits = bits;
        Ok(s)
    }

    /// Like `new`, with a given transform of the layout's length.
    pub fn with_transform(bits: u64, t: Box<dyn Transform>) -> Result<FftSquarer, String> {
        let l = layout_for(bits).ok_or_else(|| format!("fftsq: {bits} bits is above the layout table"))?;
        let mut s = FftSquarer::with_layout(l, t)?;
        s.bits = bits;
        Ok(s)
    }

    /// Any layout (used to measure the table and to test oversized digits); accepts inputs up
    /// to the layout's capacity.
    pub fn with_layout(layout: Layout, t: Box<dyn Transform>) -> Result<FftSquarer, String> {
        let len = layout.len;
        if len < 4 || !len.is_multiple_of(2) {
            return Err(format!("fftsq: length {len} must be even and at least 4"));
        }
        if !(2..=30).contains(&layout.digit_bits) {
            return Err(format!("fftsq: digit size {} outside 2..=30", layout.digit_bits));
        }
        if t.len() != len {
            return Err(format!("fftsq: transform length {} differs from layout length {len}", t.len()));
        }
        let n2 = 2.0 * len as f64;
        let tw = (0..=len / 2)
            .map(|k| {
                let a = -2.0 * std::f64::consts::PI * k as f64 / n2;
                Complex64::new(a.cos(), a.sin())
            })
            .collect();
        let out_limbs = (2 * len * layout.digit_bits as usize).div_ceil(64) + 1;
        Ok(FftSquarer {
            layout,
            bits: layout.capacity_bits(),
            t,
            buf: vec![Complex64::new(0.0, 0.0); len],
            tw,
            limbs: vec![0; out_limbs],
            digits: vec![0.0; 2 * len],
            ints: vec![0; 2 * len],
        })
    }

    pub fn layout(&self) -> Layout {
        self.layout
    }

    /// Sets `out = x²` and returns the largest round-off error max |y − round(y)| over all output
    /// coefficients. Requires 0 ≤ x < 2^bits (panics otherwise). Returns 0.5 when an output
    /// coefficient reached `Y_LIMIT`, or when the carry does not end at zero (only possible when
    /// rounding went wrong), so the caller discards `out`. `out` is exact whenever the returned
    /// error is at most 0.25 (the caller's threshold).
    pub fn square(&mut self, x: &Integer, out: &mut Integer) -> f64 {
        assert!(
            *x >= 0 && x.significant_bits() as u64 <= self.bits,
            "fftsq: input must satisfy 0 <= x < 2^{}",
            self.bits
        );
        let len = self.layout.len;
        let b = self.layout.digit_bits;
        self.load(x.as_limbs(), x.significant_bits() as u64);
        self.t.forward(&mut self.buf);
        self.square_spectrum();
        self.t.inverse(&mut self.buf);
        let (e, carry_ok) = self.carry(0.125 / len as f64, b);
        let used = self.used_limbs();
        out.assign_digits(&self.limbs[..used], Order::Lsf);
        if carry_ok {
            e
        } else {
            0.5
        }
    }

    /// Splits the limbs into balanced b-bit digits and packs digit 2k + i·digit 2k+1 into buf[k].
    fn load(&mut self, xl: &[u64], top_bits: u64) {
        let b = self.layout.digit_bits;
        let mask = (1u64 << b) - 1;
        let half = 1i64 << (b - 1);
        let digits = &mut self.digits;
        let nd = top_bits.div_ceil(b as u64) as usize;
        let mut carry = 0i64;
        for (i, slot) in digits[..nd].iter_mut().enumerate() {
            let off = i as u64 * b as u64;
            let (li, sh) = ((off / 64) as usize, (off % 64) as u32);
            let lo = xl[li] >> sh;
            let hi = if sh + b > 64 { xl.get(li + 1).copied().unwrap_or(0) << (64 - sh) } else { 0 };
            let chunk = ((lo | hi) & mask) as i64;
            // Balanced digit in [−2^(b−1), 2^(b−1)); a digit at or above 2^(b−1) borrows 2^b
            // from itself and carries 1 into the next digit.
            let d = chunk + carry;
            carry = (d >= half) as i64;
            *slot = (d - (carry << b)) as f64;
        }
        let mut n = nd;
        if carry != 0 {
            digits[n] = 1.0;
            n += 1;
        }
        if n % 2 == 1 {
            digits[n] = 0.0;
            n += 1;
        }
        let k = n / 2;
        for (c, p) in self.buf[..k].iter_mut().zip(digits[..n].chunks_exact(2)) {
            *c = Complex64::new(p[0], p[1]);
        }
        for c in &mut self.buf[k..] {
            *c = Complex64::new(0.0, 0.0);
        }
    }

    /// Turns the complex spectrum Z of the packed sequence into the half spectrum A of the real
    /// sequence, squares it, and packs the squared half spectrum back for the inverse transform.
    ///
    /// For 1 ≤ k ≤ len/2, j = len − k, w = w^k:
    /// E = (Z[k] + conj Z[j])/2, O = (Z[k] − conj Z[j])/(2i), A[k] = E + w·O, A[j] = conj(E − w·O).
    /// After squaring, D = (S[k] − conj S[j])/2, Y[k] = (S[k] + conj S[j])/2 + i·D·conj w and
    /// Y[j] = conj((S[k] + conj S[j])/2) + i·conj(D·conj w). The inverse of Y holds the square's
    /// even coefficients in the real parts and the odd ones in the imaginary parts, times len.
    fn square_spectrum(&mut self) {
        let len = self.layout.len;
        let buf = &mut self.buf;
        // k = 0: A[0] = Re Z0 + Im Z0, A[len] = Re Z0 − Im Z0 (both real), Y[0] = E + i·O with
        // E = (S0 + S_len)/2, O = (S0 − S_len)/2.
        {
            let z = buf[0];
            let a0 = z.re + z.im;
            let al = z.re - z.im;
            let (s0, sl) = (a0 * a0, al * al);
            // 8 times Y[0], like every other Y (see `pair`).
            buf[0] = Complex64::new(4.0 * (s0 + sl), 4.0 * (s0 - sl));
        }
        let half = len / 2;
        // lo = buf[0..=half], hi = buf[half+1..len]; k runs up from 1 while j = len − k runs
        // down from len − 1, so hi is walked in reverse. k = half pairs with itself.
        let (lo, hi) = buf.split_at_mut(half + 1);
        for ((zk, zj), w) in lo[1..half].iter_mut().zip(hi.iter_mut().rev()).zip(&self.tw[1..half]) {
            let (yk, yj) = Self::pair(*zk, *zj, *w);
            *zk = yk;
            *zj = yj;
        }
        let (yk, _) = Self::pair(lo[half], lo[half], self.tw[half]);
        lo[half] = yk;
    }

    /// One step of `square_spectrum` for the pair k, j = len − k (z = Z[k], zj = Z[j], w = w^k).
    #[inline(always)]
    fn pair(z: Complex64, zj: Complex64, w: Complex64) -> (Complex64, Complex64) {
        let (a, b, c, d) = (z.re, z.im, zj.re, zj.im);
        let (wr, wi) = (w.re, w.im);
        // Every value here is 2 times (E, O, A) or 8 times (F, G, Y) the one in the formulas
        // above; the powers of two are exact and are removed in `carry` (scale 1/(8·len)).
        let (er, ei) = (a + c, b - d);
        let (or, oi) = (b + d, c - a);
        let (p, q) = (wr * or - wi * oi, wr * oi + wi * or);
        // A[k] = (er + p, ei + q), A[j] = (er − p, q − ei).
        let (akr, aki) = (er + p, ei + q);
        let (ajr, aji) = (er - p, q - ei);
        let (skr, ski) = (akr * akr - aki * aki, 2.0 * akr * aki);
        let (sjr, sji) = (ajr * ajr - aji * aji, 2.0 * ajr * aji);
        // F = (S[k] + conj S[j])/2, D = (S[k] − conj S[j])/2, G = D·conj w.
        let (fr, fi) = (skr + sjr, ski - sji);
        let (dr, di) = (skr - sjr, ski + sji);
        let (gr, gi) = (dr * wr + di * wi, di * wr - dr * wi);
        // Y[k] = F + i·G, Y[j] = conj F + i·conj G.
        (Complex64::new(fr - gi, fi + gr), Complex64::new(fr + gi, gr - fi))
    }

    /// Rounds the 2·len real outputs (scaled by `scale`), carries them into b-bit digits written
    /// as u64 limbs. Returns the largest round-off error (0.5 if an output reached `Y_LIMIT`) and
    /// whether the final carry was zero.
    fn carry(&mut self, scale: f64, b: u32) -> (f64, bool) {
        let mask = (1i64 << b) - 1;
        let magic_bits = ROUND_MAGIC.to_bits() as i64;
        // Pass 1: round. Adding and removing 1.5·2^52 rounds to nearest (exact for |y| < 2^51;
        // ties go to even, and a tie is an error of 0.5, which is flagged anyway); the integer is
        // then the low bits of the sum's bit pattern. `f64::round` is a library call on this
        // target and was several times slower. The largest error and size are kept in four
        // independent lanes so the maxima do not form one long dependency chain.
        let mut el = [0.0f64; 4];
        let mut yl = [0.0f64; 4];
        let vals = &mut self.ints;
        for (c, v) in self.buf.chunks_exact(2).zip(vals.chunks_exact_mut(4)) {
            let y = [c[0].re * scale, c[0].im * scale, c[1].re * scale, c[1].im * scale];
            for l in 0..4 {
                let t = y[l] + ROUND_MAGIC;
                let r = t - ROUND_MAGIC;
                let e = (y[l] - r).abs();
                let a = r.abs();
                el[l] = if e > el[l] { e } else { el[l] };
                yl[l] = if a > yl[l] { a } else { yl[l] };
                v[l] = t.to_bits() as i64 - magic_bits;
            }
        }
        let mut emax = el[0].max(el[1]).max(el[2].max(el[3]));
        let ymax = yl[0].max(yl[1]).max(yl[2].max(yl[3]));
        if ymax >= Y_LIMIT {
            // The integers above may then be wrong; the carry still runs so `out` gets some
            // value, which the caller discards. (Digits are finite and below 2^30, so no output
            // can be NaN or infinite.)
            emax = 0.5;
        }
        // Pass 2: carry into b-bit digits (each in [0, 2^b)) and pack them into u64 limbs.
        let mut carry: i64 = 0;
        let mut acc: u64 = 0;
        let mut acc_bits = 0u32;
        let mut li = 0usize;
        let limbs = &mut self.limbs;
        for &r in vals.iter() {
            let v = r.wrapping_add(carry);
            carry = v >> b;
            let d = (v & mask) as u64;
            acc |= d << acc_bits;
            if acc_bits + b >= 64 {
                // Here acc_bits ≥ 64 − b > 0, so the shift 64 − acc_bits is in 1..=b.
                limbs[li] = acc;
                li += 1;
                acc = d >> (64 - acc_bits);
                acc_bits = acc_bits + b - 64;
            } else {
                acc_bits += b;
            }
        }
        if acc_bits > 0 {
            limbs[li] = acc;
            li += 1;
        }
        for l in &mut limbs[li..] {
            *l = 0;
        }
        (emax, carry == 0)
    }

    fn used_limbs(&self) -> usize {
        let mut n = self.limbs.len();
        while n > 0 && self.limbs[n - 1] == 0 {
            n -= 1;
        }
        n
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::Assign;
    use std::time::Instant;

    /// SplitMix64: a small seeded generator, so the tests need no extra rug feature.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// Uniform x in [0, 2^bits).
        fn below_pow2(&mut self, bits: u64) -> Integer {
            let n = bits.div_ceil(64) as usize;
            let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
            let r = bits % 64;
            if r != 0 {
                limbs[n - 1] &= (1u64 << r) - 1;
            }
            Integer::from_digits(&limbs, Order::Lsf)
        }
        /// Random x with exactly `bits` bits (top bit set): a full-size input.
        fn full(&mut self, bits: u64) -> Integer {
            let mut x = self.below_pow2(bits);
            x.set_bit((bits - 1) as u32, true);
            x
        }
    }

    /// The seed of the measurement for one length and digit size, so the margin test repeats it.
    fn seed_for(l: Layout) -> u64 {
        20_261_207_000 + 100 * l.len as u64 + l.digit_bits as u64
    }

    const SIZES: [u64; 9] = [64, 1_000, 3_300, 10_000, 22_000, 33_300, 55_000, 100_000, 250_000];

    fn check(sq: &mut FftSquarer, x: &Integer, what: &str) -> f64 {
        let mut out = Integer::new();
        let e = sq.square(x, &mut out);
        let want = Integer::from(x.square_ref());
        assert!(out == want, "{what}: square differs from GMP (bits {}, layout {:?})", x.significant_bits(), sq.layout());
        assert!(e < 0.25, "{what}: error {e} >= 0.25 (layout {:?})", sq.layout());
        e
    }

    #[test]
    fn fftsq_square_matches_gmp_random() {
        let mut rng = Rng(15);
        for &bits in &SIZES {
            let mut sq = FftSquarer::new(bits).unwrap();
            let mut emax = 0.0f64;
            for i in 0..50 {
                let x = if i % 2 == 0 { rng.below_pow2(bits) } else { rng.full(bits) };
                emax = emax.max(check(&mut sq, &x, "random"));
            }
            println!("bits {bits}: layout {:?}, largest error {emax:.4}", sq.layout());
        }
    }

    /// Edge inputs at n bits for a squarer whose digit size is b.
    fn edges(n: u64, b: u32) -> Vec<(String, Integer)> {
        let all = (Integer::from(1) << n as u32) - 1u32;
        let mut v = vec![
            ("0".to_string(), Integer::new()),
            ("1".to_string(), Integer::from(1)),
            ("2^n-1".to_string(), all.clone()),
            ("2^(n-1)".to_string(), Integer::from(1) << (n - 1) as u32),
            ("(2^n-1)/3".to_string(), Integer::from(&all / 3u32)),
        ];
        // Balanced digits all -2^(b-1): chunk 0 = 2^(b-1), every later chunk = 2^(b-1) - 1,
        // so each later chunk plus the incoming carry 1 is again 2^(b-1). Cut to n bits.
        let half = Integer::from(1) << (b - 1);
        let mut x = half.clone();
        let mut pos = b;
        while (pos as u64) < n {
            x += Integer::from(&half - 1u32) << pos;
            pos += b;
        }
        x.keep_bits_mut(n as u32);
        v.push(("negative-extreme digits".to_string(), x));
        // Every chunk 2^(b-1) (each digit balances to -2^(b-1) + carry), cut to n bits.
        let mut y = Integer::new();
        let mut pos = 0u32;
        while (pos as u64) < n {
            y += Integer::from(&half) << pos;
            pos += b;
        }
        y.keep_bits_mut(n as u32);
        v.push(("chunks all 2^(b-1)".to_string(), y));
        v
    }

    #[test]
    fn fftsq_square_matches_gmp_edges() {
        let mut sizes: Vec<u64> = SIZES.to_vec();
        // The largest size each layout used here allows.
        for &bits in &SIZES {
            let l = layout_for(bits).unwrap();
            sizes.push(l.capacity_bits());
        }
        let mut flagged = 0;
        for &bits in &sizes {
            // Table layout: the square is exact, or the error is above 0.25 (the caller then
            // falls back to GMP). A wrong square with a small error fails.
            let mut sq = FftSquarer::new(bits).unwrap();
            let l = sq.layout();
            let mut out = Integer::new();
            for (name, x) in edges(bits, l.digit_bits) {
                let e = sq.square(&x, &mut out);
                if e > 0.25 {
                    flagged += 1;
                    println!("{name} at {bits} bits, {l:?}: flagged (error {e})");
                } else {
                    assert!(out == Integer::from(x.square_ref()), "{name} at {bits} bits, {l:?}: wrong square, error {e}");
                }
            }
            // Same length, digits 4 bits smaller: every edge square must be exact and unflagged,
            // so the digit split, the balanced carry and the output carry are always exercised.
            let small = Layout { len: l.len, digit_bits: l.digit_bits - 4 };
            let mut sq = FftSquarer::with_layout(small, Box::new(RustFft::new(small.len))).unwrap();
            let n = bits.min(small.capacity_bits());
            for (name, x) in edges(n, small.digit_bits).into_iter().chain(edges(small.capacity_bits(), small.digit_bits)) {
                check(&mut sq, &x, &format!("{name} at {} bits, {small:?}", x.significant_bits()));
            }
        }
        println!("{flagged} edge inputs flagged at table layouts");
    }

    #[test]
    fn fftsq_layout_error_margin() {
        for l in LAYOUTS {
            let mut rng = Rng(seed_for(*l));
            let bits = l.capacity_bits();
            let mut sq = FftSquarer::new(bits).unwrap();
            assert_eq!(sq.layout(), *l);
            let mut out = Integer::new();
            let mut emax = 0.0f64;
            for _ in 0..1000 {
                let x = rng.full(bits);
                emax = emax.max(sq.square(&x, &mut out));
            }
            println!("len {:6} b {:2}: largest error {emax:.4}", l.len, l.digit_bits);
            assert!(emax < 0.1, "layout {l:?}: largest error {emax}");
        }
    }

    #[test]
    fn fftsq_oversized_digits_are_caught() {
        let mut rng = Rng(3);
        let base = *LAYOUTS.iter().find(|l| l.len == 1 << 16).unwrap();
        let big = Layout { len: base.len, digit_bits: base.digit_bits + 3 };
        let mut sq = FftSquarer::with_layout(big, Box::new(RustFft::new(big.len))).unwrap();
        let bits = big.capacity_bits();
        let mut out = Integer::new();
        let x = rng.full(bits);
        let e = sq.square(&x, &mut out);
        println!("oversized layout {big:?}: error {e:.4}");
        assert!(e > 0.25, "oversized digits not caught: error {e}");
    }

    #[test]
    fn fftsq_layout_for_capacity() {
        for w in LAYOUTS.windows(2) {
            assert!(w[0].len < w[1].len, "lengths must increase: {:?}", w);
        }
        for l in LAYOUTS {
            let (len, b) = (l.len as u64, l.digit_bits as u64);
            let cap = l.capacity_bits();
            assert!(2 * len * b >= 2 * cap + 2 * b, "{l:?}");
            assert!(2 * len * b < 2 * (cap + 1) + 2 * b, "{l:?}: capacity not the largest");
            assert_eq!(layout_for(cap), Some(*l), "full-size input of {l:?}");
        }
        let top = LAYOUTS.last().unwrap().capacity_bits();
        assert_eq!(layout_for(top + 1), None);
        for bits in (1..=top).step_by(997).chain([1, 2, 63, 64, 65, 33_300, 250_000]) {
            let got = layout_for(bits).unwrap();
            assert!(got.capacity_bits() >= bits);
            for l in LAYOUTS.iter().filter(|l| l.len < got.len) {
                assert!(l.capacity_bits() < bits, "{bits} bits: {l:?} fits but {got:?} chosen");
            }
        }
    }

    /// Measures the largest error per length and digit size (sets the layout table).
    /// `cargo test -p kt-core --release measure_layouts -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn fftsq_measure_layouts() {
        for len in table_lengths() {
            let mut line = format!("len {len:6}:");
            let mut best = 0;
            for b in 12..=26u32 {
                let l = Layout { len, digit_bits: b };
                let mut rng = Rng(seed_for(l));
                let mut sq = FftSquarer::with_layout(l, Box::new(RustFft::new(len))).unwrap();
                let bits = l.capacity_bits();
                let mut out = Integer::new();
                let mut emax = 0.0f64;
                for _ in 0..1000 {
                    let x = rng.full(bits);
                    emax = emax.max(sq.square(&x, &mut out));
                    if emax >= 0.25 {
                        break;
                    }
                }
                if emax < 0.1 {
                    best = b;
                    line += &format!(" b{b}={emax:.4}");
                } else {
                    line += &format!(" b{b}={emax:.4} -> chosen b {best}");
                    break;
                }
            }
            println!("{line}");
        }
    }

    /// Median of 1,000 squarings against GMP.
    /// `cargo test -p kt-core --release fftsq_timing -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn fftsq_timing() {
        let mut rng = Rng(77);
        for digits in [1_000u64, 3_000, 10_000, 30_000, 70_000] {
            let bits = (digits as f64 * std::f64::consts::LOG2_10).ceil() as u64;
            let mut sq = FftSquarer::new(bits).unwrap();
            let x = rng.full(bits);
            let mut out = Integer::new();
            let mut tf = Vec::with_capacity(1000);
            let mut tg = Vec::with_capacity(1000);
            for _ in 0..50 {
                sq.square(&x, &mut out);
                out.assign(x.square_ref());
            }
            for _ in 0..1000 {
                let t = Instant::now();
                sq.square(&x, &mut out);
                tf.push(t.elapsed().as_secs_f64());
                let t = Instant::now();
                out.assign(x.square_ref());
                tg.push(t.elapsed().as_secs_f64());
            }
            tf.sort_by(|a, b| a.partial_cmp(b).unwrap());
            tg.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let (f, g) = (tf[500] * 1e6, tg[500] * 1e6);
            println!(
                "{digits:6} digits ({bits} bits) layout {:?}: fftsq {f:8.2} us, GMP {g:8.2} us, ratio {:.2}",
                sq.layout(),
                g / f
            );
        }
    }
}
