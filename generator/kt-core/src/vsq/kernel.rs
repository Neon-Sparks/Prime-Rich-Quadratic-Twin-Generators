//! The vertical transform kernel (see `vsq`): the right-angle negacyclic squaring of W numbers side by side.
//!
//! One squaring: the digits d_j (j < 2·len) of a number are packed two per complex value and weighted,
//! z_j = (d_j + i·d_{j+len})·θ^j with θ = e^(iπ/(2·len)), so θ^len = i. A cyclic complex transform of length `len`,
//! a pointwise square and the inverse then give, after the weights are taken off, the square of the digit
//! polynomial modulo x^(2·len) + 1: coefficient k of the square minus coefficient k + 2·len (the "negacyclic"
//! square). No spectrum pairing pass is needed, and a product longer than 2·len wraps in a way the caller can undo.
//!
//! The transform is decimation in frequency with radix-4 passes (one radix-3 pass first for lengths 3·2^j, one
//! radix-2 pass for odd powers of two); the forward output is in scrambled order, which the pointwise square does
//! not mind and the inverse takes back. Blocks that fit the first-level cache are finished pass by pass.
//!
//! All unsafe code of `vsq` is here. Every `#[target_feature]` function is reached only through
//! [`negacyclic_square`], which takes its lane count from [`lanes`], and `lanes` names a kernel only after
//! `is_x86_feature_detected!` has confirmed its features.
#![allow(unsafe_code)]

use crate::fftsq::{Simd, ROUND_MAGIC, Y_LIMIT};
use std::f64::consts::PI;

/// f64 storage aligned to 64 bytes (the size of a row of 8 lanes).
pub struct AVec {
    raw: Vec<Line>,
    len: usize,
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Line([f64; 8]);

impl AVec {
    /// `len` zeros.
    pub fn new(len: usize) -> AVec {
        AVec { raw: vec![Line([0.0; 8]); len.div_ceil(8)], len }
    }
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn as_slice(&self) -> &[f64] {
        // SAFETY: `Line` is exactly 8 f64 (repr(C), size and alignment 64), so `raw` is ⌈len/8⌉·8 ≥ len f64 in
        // one allocation, all initialised.
        unsafe { std::slice::from_raw_parts(self.raw.as_ptr() as *const f64, self.len) }
    }
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        // SAFETY: as in `as_slice`; the borrow of `self` is unique.
        unsafe { std::slice::from_raw_parts_mut(self.raw.as_mut_ptr() as *mut f64, self.len) }
    }
}

/// One pass of a transform on blocks of `n` values: `radix` 2, 3 or 4, with its twiddles w^j (w = e^(−2πi/n)):
/// radix 2: w^j for j < n/2; radix 3: (w^j, w^2j) for j < n/3; radix 4: (w^j, w^2j, w^3j) for j < n/4; each as a
/// (re, im) pair.
struct Pass {
    radix: usize,
    n: usize,
    tw: Vec<f64>,
}

/// The plan of a transform of complex length `len` (2·len digits): passes, weights and the scale.
pub struct VPlan {
    /// Complex length; the negacyclic square has 2·len coefficients.
    pub len: usize,
    /// Forward passes, largest block first. The inverse runs them backwards with conjugate twiddles.
    passes: Vec<Pass>,
    /// θ^j as (re, im) pairs, j < len.
    weights: Vec<f64>,
    /// θ^j / len as (re, im) pairs: taking the weights off and scaling the inverse in one multiplication.
    unweights: Vec<f64>,
}

impl VPlan {
    /// A plan for `len` = 2^j or 3·2^j with 64 ≤ len ≤ 2^16; an error for any other length.
    pub fn new(len: usize) -> Result<VPlan, String> {
        let odd = len >> len.trailing_zeros().min(63);
        if !(64..=1 << 16).contains(&len) || (odd != 1 && odd != 3) {
            return Err(format!("vsq: no transform of length {len} (lengths are 2^j and 3·2^j from 64 to 65536)"));
        }
        let cis = |k: usize, n: usize| {
            let a = -2.0 * PI * k as f64 / n as f64;
            [a.cos(), a.sin()]
        };
        let mut passes = Vec::new();
        let mut n = len;
        if odd == 3 {
            let tw = (0..n / 3).flat_map(|j| [cis(j, n), cis(2 * j, n)]).flatten().collect();
            passes.push(Pass { radix: 3, n, tw });
            n /= 3;
        }
        if n.trailing_zeros() % 2 == 1 {
            let tw = (0..n / 2).flat_map(|j| cis(j, n)).collect();
            passes.push(Pass { radix: 2, n, tw });
            n /= 2;
        }
        while n >= 4 {
            let tw = (0..n / 4).flat_map(|j| [cis(j, n), cis(2 * j, n), cis(3 * j, n)]).flatten().collect();
            passes.push(Pass { radix: 4, n, tw });
            n /= 4;
        }
        debug_assert_eq!(n, 1);
        let theta = |j: usize| {
            let a = PI * j as f64 / (2.0 * len as f64);
            [a.cos(), a.sin()]
        };
        let weights = (0..len).flat_map(theta).collect();
        let unweights = (0..len).flat_map(theta).map(|x| x / len as f64).collect();
        Ok(VPlan { len, passes, weights, unweights })
    }
}

/// How many numbers the vertical transform squares at once at this vector level on this CPU: 8 with AVX-512
/// (F and DQ), 4 with AVX2 and FMA (also for `Avx512` on a CPU without DQ), `None` where neither exists and for
/// `Scalar`. Each row of a digit buffer then holds that many values.
pub fn lanes(level: Simd) -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    {
        let wide = is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512dq");
        let narrow = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
        match level {
            Simd::Avx512 if wide => return Some(8),
            Simd::Avx512 | Simd::Avx2 if narrow => return Some(4),
            _ => {}
        }
    }
    let _ = level;
    None
}

/// The rounded negacyclic square of W = `lanes(level)` numbers at once.
///
/// `digits` holds rows of W values: row j is digit j of every number (integers of any sign stored as f64). The
/// first `n` rows are read (n ≤ 2·plan.len); higher digits count as zero. `out` gets 2·plan.len rows: row k is,
/// for every number, c_k − c_{k + 2·len} of its square's coefficients c, rounded to an integer (as f64).
///
/// Returns per lane the largest distance of an output from the integer it was rounded to, or 0.5 if an output
/// of that lane reached `fftsq::Y_LIMIT` in size (rounding is not trustworthy there). Lanes above W report 0.
///
/// Panics if the level has no kernel on this CPU or a buffer is too short.
pub fn negacyclic_square(level: Simd, plan: &VPlan, digits: &AVec, n: usize, out: &mut AVec) -> [f64; 8] {
    let w = lanes(level).expect("vsq: this vector level has no kernel on this CPU");
    let len = plan.len;
    assert!(n <= 2 * len, "vsq: {n} digits do not fit a transform of length {len}");
    assert!(digits.len() >= n * w && out.len() >= 2 * len * w, "vsq: buffer too short");
    #[cfg(target_arch = "x86_64")]
    {
        let (d, o) = (digits.as_slice().as_ptr(), out.as_mut_slice().as_mut_ptr());
        // SAFETY: `lanes` returned w only after detecting the features of the kernel with that many lanes. The
        // kernels read rows 0..n of `d` and read and write rows 0..2·len of `o` (W values each), which the asserts
        // above keep inside the two buffers; the plan's tables have the sizes `VPlan::new` gave them for `len`.
        unsafe {
            if w == 8 {
                k512::negacyclic(plan, d, n, o)
            } else {
                k256::negacyclic(plan, d, n, o)
            }
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = (digits, out, n, len, w);
        unreachable!("vsq: `lanes` is None off x86_64")
    }
}

/// What the carry pass leaves for the scalar end of a step, per lane (lanes above the kernel's count stay zero).
#[derive(Default)]
pub(super) struct CarryOut {
    /// The carry out of the low chain (it belongs to coefficient q0).
    pub low: [i64; 8],
    /// The carry out of the high chain (it belongs to V's coefficient q0).
    pub high: [i64; 8],
    /// The last low digits t_{q0−1}, t_{q0−2}, t_{q0−3}.
    pub tail: [[i64; 8]; 3],
}

/// The bias of the carry chains: a multiple of every digit size, large enough to make every biased sum positive.
#[cfg(target_arch = "x86_64")]
const BIAS: i64 = 1 << 62;

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx512f")]
unsafe fn storei512(p: *mut i64, v: std::arch::x86_64::__m512i) {
    std::arch::x86_64::_mm512_storeu_si512(p.cast(), v)
}

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn storei256(p: *mut i64, v: std::arch::x86_64::__m256i) {
    std::arch::x86_64::_mm256_storeu_si256(p.cast(), v)
}

/// Runs `$call` in the kernel with `$w` lanes. SAFETY (for every use below): `$w` came from `lanes`, which names
/// a kernel only after detecting its features; the caller has asserted the buffer sizes the call needs.
macro_rules! dispatch {
    ($w:expr, $($call:tt)*) => {{
        #[cfg(target_arch = "x86_64")]
        {
            unsafe {
                if $w == 8 {
                    k512::$($call)*
                } else {
                    k256::$($call)*
                }
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            unreachable!("vsq: `lanes` is None off x86_64")
        }
    }};
}

fn width(level: Simd) -> usize {
    lanes(level).expect("vsq: this vector level has no kernel on this CPU")
}

/// Undoes the wrap-around of a negacyclic square whose input had `nd` > `len` digit rows (so 2·nd − 1 − 2·len
/// coefficients wrapped): computes each wrapped coefficient c_{2·len + j} exactly from the digits `x`, stores it
/// in row 2·len + j of `c` and adds it to row j. Afterwards rows 0..2·nd − 1 of `c` are the plain square's
/// coefficients. Returns per lane the largest size among the values written.
///
/// Exact as long as the products of one coefficient sum to less than 2^53 in size (the caller's digit bounds).
pub(super) fn wrap_recover(level: Simd, x: &AVec, nd: usize, len: usize, c: &mut AVec) -> [f64; 8] {
    let w = width(level);
    assert!(2 * nd - 1 > 2 * len && nd <= 2 * len, "vsq: nothing wrapped, or too many digits");
    assert!(x.len() >= nd * w && c.len() >= (2 * nd - 1) * w, "vsq: buffer too short");
    let (xp, cp) = (x.as_slice().as_ptr(), c.as_mut_slice().as_mut_ptr());
    // Rows read: x rows s + 1 − nd ≤ i ≤ nd − 1; rows written: c rows j and 2·len + j ≤ 2·nd − 2.
    dispatch!(w, wrap(xp, nd, len, cp))
}

/// Per lane the largest size among rows from..to of `c`.
pub(super) fn tail_max(level: Simd, c: &AVec, from: usize, to: usize) -> [f64; 8] {
    let w = width(level);
    assert!(from <= to && c.len() >= to * w, "vsq: buffer too short");
    let cp = c.as_slice().as_ptr();
    dispatch!(w, max_abs(cp, from, to))
}

/// The carry and reduction pass of a step, for digits of `b` bits (B = 2^b).
///
/// `c` holds the square's coefficients (rows 0..2·q0 are read). Rows 0..q0 are carried into balanced digits t_j
/// (the low part Lo of the square, as a number of q0 digits); then V_j = c_{q0+j} + Σ_{i<4} k_i·t_{j−i} for
/// j < q0, where row i of `k` holds k_i per lane (the digits of K·2^e with the sign of the side already on them,
/// zero above the digits in use; the fourth is used only if `taps` is 4), and the V_j are carried into balanced
/// digits written to rows 0..q0 of `x`. Returns both chains' final carries and the last three t_j.
///
/// Every value must be an integer below 2^51 in size (the caller's checks see to it); other values give
/// meaningless digits in that lane but nothing worse.
pub(super) fn reduce_carry(level: Simd, c: &AVec, q0: usize, taps: usize, k: &AVec, b: u32, x: &mut AVec) -> CarryOut {
    let w = width(level);
    assert!((1..=30).contains(&b) && (1..=4).contains(&taps), "vsq: digit size or tap count out of range");
    assert!(c.len() >= 2 * q0 * w && x.len() >= q0 * w && k.len() >= 4 * w, "vsq: buffer too short");
    let (cp, kp, xp) = (c.as_slice().as_ptr(), k.as_slice().as_ptr(), x.as_mut_slice().as_mut_ptr());
    let mut co = CarryOut::default();
    dispatch!(w, reduce(cp, q0, taps, kp, b, xp, &mut co));
    co
}

/// Blocks at most this large (bytes of one group's block) are finished pass by pass; larger ones are split first,
/// so that the work stays in the first-level cache (the value of the T32 spike).
#[cfg(target_arch = "x86_64")]
const BLOCK_BYTES: usize = 16 * 1024;

#[cfg(target_arch = "x86_64")]
macro_rules! lane_kernel {
    ($name:ident, $feat:literal, $V:ty, $W:expr, $load:ident, $store:ident, $set1:ident, $zero:ident, $add:ident,
     $sub:ident, $mul:ident, $fmadd:ident, $fnmadd:ident, $max:ident, $casti:ident, $castd:ident, $seti:ident,
     $addi:ident, $subi:ident, $andi:ident, $srl:ident, $storei:ident) => {
        /// The transform of W numbers side by side: `re` and `im` point to rows of W values. Safety of every
        /// function: the CPU has the module's features, and the pointers are valid for the rows named.
        mod $name {
            use super::{$storei, CarryOut, Pass, VPlan, BIAS, BLOCK_BYTES, ROUND_MAGIC, Y_LIMIT};
            use std::arch::x86_64::*;
            const W: usize = $W;

            /// a·b
            #[inline]
            #[target_feature(enable = $feat)]
            unsafe fn cmul(ar: $V, ai: $V, br: $V, bi: $V) -> ($V, $V) {
                ($fnmadd(ai, bi, $mul(ar, br)), $fmadd(ar, bi, $mul(ai, br)))
            }

            /// a·conj(b)
            #[inline]
            #[target_feature(enable = $feat)]
            unsafe fn cmulc(ar: $V, ai: $V, br: $V, bi: $V) -> ($V, $V) {
                ($fmadd(ai, bi, $mul(ar, br)), $fnmadd(ar, bi, $mul(ai, br)))
            }

            /// One forward pass on one block of p.n rows.
            #[inline]
            #[target_feature(enable = $feat)]
            unsafe fn fwd_pass(p: &Pass, re: *mut f64, im: *mut f64) {
                let tw = p.tw.as_ptr();
                match p.radix {
                    4 => {
                        let q = p.n / 4;
                        let s = q * W;
                        for j in 0..q {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (a0r, a0i) = ($load(r0), $load(i0));
                            let (a1r, a1i) = ($load(r0.add(s)), $load(i0.add(s)));
                            let (a2r, a2i) = ($load(r0.add(2 * s)), $load(i0.add(2 * s)));
                            let (a3r, a3i) = ($load(r0.add(3 * s)), $load(i0.add(3 * s)));
                            let (t0r, t0i) = ($add(a0r, a2r), $add(a0i, a2i));
                            let (t2r, t2i) = ($sub(a0r, a2r), $sub(a0i, a2i));
                            let (t1r, t1i) = ($add(a1r, a3r), $add(a1i, a3i));
                            let (dr, di) = ($sub(a1r, a3r), $sub(a1i, a3i)); // t3 = −i·d = (di, −dr)
                            $store(r0, $add(t0r, t1r));
                            $store(i0, $add(t0i, t1i));
                            if q == 1 {
                                // The last pass: every twiddle is 1.
                                $store(r0.add(s), $sub(t0r, t1r));
                                $store(i0.add(s), $sub(t0i, t1i));
                                $store(r0.add(2 * s), $add(t2r, di));
                                $store(i0.add(2 * s), $sub(t2i, dr));
                                $store(r0.add(3 * s), $sub(t2r, di));
                                $store(i0.add(3 * s), $add(t2i, dr));
                            } else {
                                let w = tw.add(6 * j);
                                let (y1r, y1i) =
                                    cmul($sub(t0r, t1r), $sub(t0i, t1i), $set1(*w.add(2)), $set1(*w.add(3)));
                                let (y2r, y2i) = cmul($add(t2r, di), $sub(t2i, dr), $set1(*w), $set1(*w.add(1)));
                                let (y3r, y3i) =
                                    cmul($sub(t2r, di), $add(t2i, dr), $set1(*w.add(4)), $set1(*w.add(5)));
                                $store(r0.add(s), y1r);
                                $store(i0.add(s), y1i);
                                $store(r0.add(2 * s), y2r);
                                $store(i0.add(2 * s), y2i);
                                $store(r0.add(3 * s), y3r);
                                $store(i0.add(3 * s), y3i);
                            }
                        }
                    }
                    2 => {
                        let h = p.n / 2;
                        let s = h * W;
                        for j in 0..h {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (ar, ai) = ($load(r0), $load(i0));
                            let (br, bi) = ($load(r0.add(s)), $load(i0.add(s)));
                            let w = tw.add(2 * j);
                            let (vr, vi) = cmul($sub(ar, br), $sub(ai, bi), $set1(*w), $set1(*w.add(1)));
                            $store(r0, $add(ar, br));
                            $store(i0, $add(ai, bi));
                            $store(r0.add(s), vr);
                            $store(i0.add(s), vi);
                        }
                    }
                    3 => {
                        let t = p.n / 3;
                        let s = t * W;
                        let half = $set1(0.5);
                        let c = $set1(0.75f64.sqrt()); // √3/2
                        for j in 0..t {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (a0r, a0i) = ($load(r0), $load(i0));
                            let (a1r, a1i) = ($load(r0.add(s)), $load(i0.add(s)));
                            let (a2r, a2i) = ($load(r0.add(2 * s)), $load(i0.add(2 * s)));
                            let (sr, si) = ($add(a1r, a2r), $add(a1i, a2i));
                            let (dr, di) = ($sub(a1r, a2r), $sub(a1i, a2i));
                            let (mr, mi) = ($fnmadd(half, sr, a0r), $fnmadd(half, si, a0i)); // a0 − s/2
                            let (nr, ni) = ($mul(c, di), $mul(c, dr)); // (−i·c)·d = (c·di, −c·dr): n = (nr, −ni)
                            let w = tw.add(4 * j);
                            let (y1r, y1i) = cmul($add(mr, nr), $sub(mi, ni), $set1(*w), $set1(*w.add(1)));
                            let (y2r, y2i) = cmul($sub(mr, nr), $add(mi, ni), $set1(*w.add(2)), $set1(*w.add(3)));
                            $store(r0, $add(a0r, sr));
                            $store(i0, $add(a0i, si));
                            $store(r0.add(s), y1r);
                            $store(i0.add(s), y1i);
                            $store(r0.add(2 * s), y2r);
                            $store(i0.add(2 * s), y2i);
                        }
                    }
                    _ => unreachable!(),
                }
            }

            /// The inverse of `fwd_pass` (times the radix).
            #[inline]
            #[target_feature(enable = $feat)]
            unsafe fn inv_pass(p: &Pass, re: *mut f64, im: *mut f64) {
                let tw = p.tw.as_ptr();
                match p.radix {
                    4 => {
                        let q = p.n / 4;
                        let s = q * W;
                        for j in 0..q {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (s0r, s0i) = ($load(r0), $load(i0));
                            let (s1r, s1i) = ($load(r0.add(s)), $load(i0.add(s)));
                            let (s2r, s2i) = ($load(r0.add(2 * s)), $load(i0.add(2 * s)));
                            let (s3r, s3i) = ($load(r0.add(3 * s)), $load(i0.add(3 * s)));
                            let (b1r, b1i, b2r, b2i, b3r, b3i);
                            if q == 1 {
                                (b1r, b1i, b2r, b2i, b3r, b3i) = (s1r, s1i, s2r, s2i, s3r, s3i);
                            } else {
                                let w = tw.add(6 * j);
                                (b1r, b1i) = cmulc(s1r, s1i, $set1(*w.add(2)), $set1(*w.add(3)));
                                (b2r, b2i) = cmulc(s2r, s2i, $set1(*w), $set1(*w.add(1)));
                                (b3r, b3i) = cmulc(s3r, s3i, $set1(*w.add(4)), $set1(*w.add(5)));
                            }
                            let (pr, pi) = ($add(s0r, b1r), $add(s0i, b1i));
                            let (qr, qi) = ($sub(s0r, b1r), $sub(s0i, b1i));
                            let (rr, ri) = ($add(b2r, b3r), $add(b2i, b3i));
                            let (zr, zi) = ($sub(b2r, b3r), $sub(b2i, b3i)); // S; i·S = (−zi, zr)
                            $store(r0, $add(pr, rr));
                            $store(i0, $add(pi, ri));
                            $store(r0.add(s), $sub(qr, zi));
                            $store(i0.add(s), $add(qi, zr));
                            $store(r0.add(2 * s), $sub(pr, rr));
                            $store(i0.add(2 * s), $sub(pi, ri));
                            $store(r0.add(3 * s), $add(qr, zi));
                            $store(i0.add(3 * s), $sub(qi, zr));
                        }
                    }
                    2 => {
                        let h = p.n / 2;
                        let s = h * W;
                        for j in 0..h {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (ur, ui) = ($load(r0), $load(i0));
                            let w = tw.add(2 * j);
                            let (br, bi) = cmulc($load(r0.add(s)), $load(i0.add(s)), $set1(*w), $set1(*w.add(1)));
                            $store(r0, $add(ur, br));
                            $store(i0, $add(ui, bi));
                            $store(r0.add(s), $sub(ur, br));
                            $store(i0.add(s), $sub(ui, bi));
                        }
                    }
                    3 => {
                        let t = p.n / 3;
                        let s = t * W;
                        let half = $set1(0.5);
                        let c = $set1(0.75f64.sqrt());
                        for j in 0..t {
                            let (r0, i0) = (re.add(j * W), im.add(j * W));
                            let (y0r, y0i) = ($load(r0), $load(i0));
                            let w = tw.add(4 * j);
                            let (b1r, b1i) = cmulc($load(r0.add(s)), $load(i0.add(s)), $set1(*w), $set1(*w.add(1)));
                            let (b2r, b2i) = cmulc(
                                $load(r0.add(2 * s)),
                                $load(i0.add(2 * s)),
                                $set1(*w.add(2)),
                                $set1(*w.add(3)),
                            );
                            let (mr, mi) = ($add(b1r, b2r), $add(b1i, b2i)); // 2a0 − s
                            let (nr, ni) = ($sub(b1r, b2r), $sub(b1i, b2i)); // −i·√3·d
                            let (hr, hi) = ($fnmadd(half, mr, y0r), $fnmadd(half, mi, y0i)); // 3s/2
                            let (dr, di) = ($mul(c, ni), $mul(c, nr)); // 3d/2 = (√3/2)·(−ni, nr) = (−dr, di)
                            $store(r0, $add(y0r, mr));
                            $store(i0, $add(y0i, mi));
                            $store(r0.add(s), $sub(hr, dr));
                            $store(i0.add(s), $add(hi, di));
                            $store(r0.add(2 * s), $add(hr, dr));
                            $store(i0.add(2 * s), $sub(hi, di));
                        }
                    }
                    _ => unreachable!(),
                }
            }

            /// Forward transform of one block of passes[0].n rows (scrambled output order), unscaled.
            #[target_feature(enable = $feat)]
            unsafe fn fwd_rec(passes: &[Pass], re: *mut f64, im: *mut f64) {
                let Some(p) = passes.first() else { return };
                if p.n * W * 16 <= BLOCK_BYTES {
                    for q in passes {
                        for b in 0..p.n / q.n {
                            fwd_pass(q, re.add(b * q.n * W), im.add(b * q.n * W));
                        }
                    }
                    return;
                }
                fwd_pass(p, re, im);
                let sub = p.n / p.radix;
                for b in 0..p.radix {
                    fwd_rec(&passes[1..], re.add(b * sub * W), im.add(b * sub * W));
                }
            }

            /// The inverse of `fwd_rec`, times the block length.
            #[target_feature(enable = $feat)]
            unsafe fn inv_rec(passes: &[Pass], re: *mut f64, im: *mut f64) {
                let Some(p) = passes.first() else { return };
                if p.n * W * 16 <= BLOCK_BYTES {
                    for q in passes.iter().rev() {
                        for b in 0..p.n / q.n {
                            inv_pass(q, re.add(b * q.n * W), im.add(b * q.n * W));
                        }
                    }
                    return;
                }
                let sub = p.n / p.radix;
                for b in 0..p.radix {
                    inv_rec(&passes[1..], re.add(b * sub * W), im.add(b * sub * W));
                }
                inv_pass(p, re, im);
            }

            /// (re, im) rows p < len ← (d_p + i·d_{p+len})·θ^p, where digit rows from `n` on count as zero.
            #[target_feature(enable = $feat)]
            unsafe fn weight(len: usize, n: usize, d: *const f64, re: *mut f64, im: *mut f64, w: *const f64) {
                let both = n.saturating_sub(len); // rows with a digit in both parts
                let low = n.min(len); // rows with a digit in the real part
                for p in 0..both {
                    let (r, i) =
                        cmul($load(d.add(p * W)), $load(d.add((p + len) * W)), $set1(*w.add(2 * p)), $set1(*w.add(2 * p + 1)));
                    $store(re.add(p * W), r);
                    $store(im.add(p * W), i);
                }
                for p in both..low {
                    let x = $load(d.add(p * W));
                    $store(re.add(p * W), $mul(x, $set1(*w.add(2 * p))));
                    $store(im.add(p * W), $mul(x, $set1(*w.add(2 * p + 1))));
                }
                for p in low..len {
                    $store(re.add(p * W), $zero());
                    $store(im.add(p * W), $zero());
                }
            }

            /// z ← z² on `len` rows.
            #[target_feature(enable = $feat)]
            unsafe fn square(len: usize, re: *mut f64, im: *mut f64) {
                for p in 0..len {
                    let (r, i) = ($load(re.add(p * W)), $load(im.add(p * W)));
                    $store(re.add(p * W), $mul($add(r, i), $sub(r, i)));
                    let ri = $mul(r, i);
                    $store(im.add(p * W), $add(ri, ri));
                }
            }

            /// z ← round(z·conj(u)) on `len` rows (u = θ^p / len), with per lane the largest rounding distance,
            /// or 0.5 where a rounded value reached `Y_LIMIT`.
            ///
            /// Rounding adds and removes 1.5·2^52 (to nearest, exact below 2^51 in size), as `fftsq::round_scalar`.
            #[target_feature(enable = $feat)]
            unsafe fn unweight_round(len: usize, re: *mut f64, im: *mut f64, u: *const f64) -> [f64; 8] {
                let magic = $set1(ROUND_MAGIC);
                let (mut er, mut ei, mut yr, mut yi) = ($zero(), $zero(), $zero(), $zero());
                for p in 0..len {
                    let (r, i) =
                        cmulc($load(re.add(p * W)), $load(im.add(p * W)), $set1(*u.add(2 * p)), $set1(*u.add(2 * p + 1)));
                    let (rr, ri) = ($sub($add(r, magic), magic), $sub($add(i, magic), magic));
                    er = $max(er, $max($sub(r, rr), $sub(rr, r)));
                    ei = $max(ei, $max($sub(i, ri), $sub(ri, i)));
                    yr = $max(yr, $max(rr, $sub($zero(), rr)));
                    yi = $max(yi, $max(ri, $sub($zero(), ri)));
                    $store(re.add(p * W), rr);
                    $store(im.add(p * W), ri);
                }
                let (mut e, mut y) = ([0.0f64; 8], [0.0f64; 8]);
                $store(e.as_mut_ptr(), $max(er, ei));
                $store(y.as_mut_ptr(), $max(yr, yi));
                for l in 0..W {
                    if y[l] >= Y_LIMIT {
                        e[l] = 0.5;
                    }
                }
                e
            }


            /// The wrapped coefficients c_{2·len + j} (j < 2·nd − 1 − 2·len) of the square of the nd digit rows
            /// of `x`, by the exact short product; each is stored in row 2·len + j of `c` and added to row j.
            /// Returns per lane the largest size among the values written.
            ///
            /// c_s = Σ x_i·x_{s−i} over the pairs with both indices below nd: twice the sum over i < s − i, plus
            /// the middle square when s is even. Four running sums keep the additions from forming one chain.
            #[target_feature(enable = $feat)]
            pub(super) unsafe fn wrap(x: *const f64, nd: usize, len: usize, c: *mut f64) -> [f64; 8] {
                let mut big = $zero();
                for j in 0..2 * nd - 1 - 2 * len {
                    let s = 2 * len + j;
                    let end = s.div_ceil(2); // pairs (i, s − i) for s − nd < i < end
                    let (mut a0, mut a1, mut a2, mut a3) = ($zero(), $zero(), $zero(), $zero());
                    let mut i = s + 1 - nd;
                    while i + 4 <= end {
                        a0 = $fmadd($load(x.add(i * W)), $load(x.add((s - i) * W)), a0);
                        a1 = $fmadd($load(x.add((i + 1) * W)), $load(x.add((s - i - 1) * W)), a1);
                        a2 = $fmadd($load(x.add((i + 2) * W)), $load(x.add((s - i - 2) * W)), a2);
                        a3 = $fmadd($load(x.add((i + 3) * W)), $load(x.add((s - i - 3) * W)), a3);
                        i += 4;
                    }
                    while i < end {
                        a0 = $fmadd($load(x.add(i * W)), $load(x.add((s - i) * W)), a0);
                        i += 1;
                    }
                    let mut a = $add($add(a0, a1), $add(a2, a3));
                    a = $add(a, a);
                    if s % 2 == 0 {
                        let mid = $load(x.add(s / 2 * W));
                        a = $fmadd(mid, mid, a);
                    }
                    let low = $add($load(c.add(j * W)), a);
                    $store(c.add(s * W), a);
                    $store(c.add(j * W), low);
                    big = $max(big, $max($max(a, $sub($zero(), a)), $max(low, $sub($zero(), low))));
                }
                let mut out = [0.0f64; 8];
                $store(out.as_mut_ptr(), big);
                out
            }

            /// Per lane the largest size among rows from..to of `c`.
            #[target_feature(enable = $feat)]
            pub(super) unsafe fn max_abs(c: *const f64, from: usize, to: usize) -> [f64; 8] {
                let mut big = $zero();
                for j in from..to {
                    let v = $load(c.add(j * W));
                    big = $max(big, $max(v, $sub($zero(), v)));
                }
                let mut out = [0.0f64; 8];
                $store(out.as_mut_ptr(), big);
                out
            }

            /// The carry and reduction pass: see `reduce_carry`.
            ///
            /// Two carry chains run in the same loop, both in 64-bit integers. For a value v and the carry so
            /// far, the new carry is ⌊(v + carry + B/2) / B⌋ and the digit is the rest, in [−B/2, B/2). The
            /// chain variable is kept with a bias so that a logical shift does the floor: u = carry + BIAS/B,
            /// sum = v + B/2 + BIAS − BIAS/B + u ≥ 0, new u = sum >> b, digit = (sum mod B) − B/2. Only one
            /// addition and one shift lie between a row's carry and the next row's.
            ///
            /// Integers go between f64 and i64 through the bit pattern of v + 1.5·2^52 (exact below 2^51).
            #[target_feature(enable = $feat)]
            pub(super) unsafe fn reduce(
                c: *const f64,
                q0: usize,
                taps: usize,
                k: *const f64,
                b: u32,
                x: *mut f64,
                co: &mut CarryOut,
            ) {
                let magic = $set1(ROUND_MAGIC);
                let mbits = ROUND_MAGIC.to_bits() as i64;
                let half = 1i64 << (b - 1);
                let zb = BIAS >> b;
                let d_in = $seti((half + BIAS - zb).wrapping_sub(mbits));
                let d_out = $seti(mbits - half);
                let mask = $seti((1i64 << b) - 1);
                let cnt = _mm_cvtsi64_si128(i64::from(b));
                let (k0, k1, k2, k3) = ($load(k), $load(k.add(W)), $load(k.add(2 * W)), $load(k.add(3 * W)));
                let (mut u1, mut u2) = ($seti(zb), $seti(zb));
                let (mut t1, mut t2, mut t3) = ($zero(), $zero(), $zero());
                let hi = c.add(q0 * W);
                for j in 0..q0 {
                    // Low chain: coefficient j becomes the digit t_j.
                    let s1 = $addi($addi($casti($add($load(c.add(j * W)), magic)), d_in), u1);
                    u1 = $srl(s1, cnt);
                    let t0 = $sub($castd($addi($andi(s1, mask), d_out)), magic);
                    // V_j = c_{q0+j} ± (k0·t_j + k1·t_{j−1} + k2·t_{j−2} + k3·t_{j−3}), exact.
                    let mut a = $fmadd(k0, t0, $load(hi.add(j * W)));
                    a = $fmadd(k1, t1, a);
                    a = $fmadd(k2, t2, a);
                    if taps > 3 {
                        a = $fmadd(k3, t3, a);
                    }
                    // High chain: V_j becomes digit j of the new residue.
                    let s2 = $addi($addi($casti($add(a, magic)), d_in), u2);
                    u2 = $srl(s2, cnt);
                    $store(x.add(j * W), $sub($castd($addi($andi(s2, mask), d_out)), magic));
                    t3 = t2;
                    t2 = t1;
                    t1 = t0;
                }
                let (zbv, mb) = ($seti(zb), $seti(mbits));
                $storei(co.low.as_mut_ptr(), $subi(u1, zbv));
                $storei(co.high.as_mut_ptr(), $subi(u2, zbv));
                $storei(co.tail[0].as_mut_ptr(), $subi($casti($add(t1, magic)), mb));
                $storei(co.tail[1].as_mut_ptr(), $subi($casti($add(t2, magic)), mb));
                $storei(co.tail[2].as_mut_ptr(), $subi($casti($add(t3, magic)), mb));
            }

            /// See `negacyclic_square`: `d` has n rows, `out` 2·plan.len rows (the real parts, then the imaginary).
            #[target_feature(enable = $feat)]
            pub(super) unsafe fn negacyclic(plan: &VPlan, d: *const f64, n: usize, out: *mut f64) -> [f64; 8] {
                let len = plan.len;
                let (re, im) = (out, out.add(len * W));
                weight(len, n, d, re, im, plan.weights.as_ptr());
                fwd_rec(&plan.passes, re, im);
                square(len, re, im);
                inv_rec(&plan.passes, re, im);
                unweight_round(len, re, im, plan.unweights.as_ptr())
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
lane_kernel!(
    k512, "avx512f", __m512d, 8, _mm512_loadu_pd, _mm512_storeu_pd, _mm512_set1_pd, _mm512_setzero_pd, _mm512_add_pd,
    _mm512_sub_pd, _mm512_mul_pd, _mm512_fmadd_pd, _mm512_fnmadd_pd, _mm512_max_pd, _mm512_castpd_si512,
    _mm512_castsi512_pd, _mm512_set1_epi64, _mm512_add_epi64, _mm512_sub_epi64, _mm512_and_si512, _mm512_srl_epi64,
    storei512
);
#[cfg(target_arch = "x86_64")]
lane_kernel!(
    k256, "avx2,fma", __m256d, 4, _mm256_loadu_pd, _mm256_storeu_pd, _mm256_set1_pd, _mm256_setzero_pd, _mm256_add_pd,
    _mm256_sub_pd, _mm256_mul_pd, _mm256_fmadd_pd, _mm256_fnmadd_pd, _mm256_max_pd, _mm256_castpd_si256,
    _mm256_castsi256_pd, _mm256_set1_epi64x, _mm256_add_epi64, _mm256_sub_epi64, _mm256_and_si256, _mm256_srl_epi64,
    storei256
);
