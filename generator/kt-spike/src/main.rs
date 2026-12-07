//! T32 spike: transform layouts for squaring (a throwaway benchmark, see TESTS.md, T32). Not used by `kt`.
//!
//! One squaring here is: weight the digits, forward transform, pointwise square, inverse transform, unweight. The
//! digits are packed two reals per complex value and weighted by θ^j (θ^len = i), so that a cyclic complex
//! transform of length `len` gives the negacyclic product of 2·len real digits (the "right-angle" form: no
//! spectrum pairing pass, and the product may wrap, which the wrap-around recovery of the roadmap's C4 needs).
//!
//! Layouts:
//! - `vertical`: W numbers per thread, one per vector lane (W = 8 with AVX-512, 4 with AVX2). Every pass is the
//!   scalar algorithm W wide; the data of the W numbers is W times larger than one number's.
//! - `sectioned`: one number per thread. Vector p, lane l holds digit l·M + p (M = len / 8). A length-8 transform
//!   inside each vector (constant twiddles), a twist, then 8 independent length-M transforms, one per lane, which
//!   is the same kernel as `vertical` with length M. A carry pass in this layout would run 8 chains side by side.
//! - `rustfft`: the present library's forward and inverse transforms of the same length, with a plain pointwise
//!   square (the yardstick of the go/stop rule).
//!
//! Every layout is first checked against the exact negacyclic square of the same digits (integer arithmetic).
//!
//!     cargo run --release -p kt-spike            # all sizes, 1 / 6 / 12 threads
#![allow(unsafe_code)]
#![allow(clippy::too_many_arguments, clippy::missing_safety_doc)]

use std::f64::consts::PI;
use std::sync::{Arc, Barrier};
use std::time::Instant;

/// f64 storage aligned to 64 bytes.
pub struct AVec {
    raw: Vec<Line>,
    len: usize,
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Line([f64; 8]);

impl AVec {
    pub fn new(len: usize) -> AVec {
        AVec { raw: vec![Line([0.0; 8]); len.div_ceil(8)], len }
    }
    pub fn as_slice(&self) -> &[f64] {
        unsafe { std::slice::from_raw_parts(self.raw.as_ptr() as *const f64, self.len) }
    }
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        unsafe { std::slice::from_raw_parts_mut(self.raw.as_mut_ptr() as *mut f64, self.len) }
    }
    pub fn ptr(&self) -> *const f64 {
        self.raw.as_ptr() as *const f64
    }
    pub fn mut_ptr(&mut self) -> *mut f64 {
        self.raw.as_mut_ptr() as *mut f64
    }
}

/// One pass of a transform of length `n` blocks: `radix` 2, 3 or 4, with its twiddles w^j (w = e^(−2πi/n)):
/// radix 2: (w^j) for j < n/2; radix 3: (w^j, w^2j) for j < n/3; radix 4: (w^j, w^2j, w^3j) for j < n/4;
/// each as (re, im) pairs.
pub struct Pass {
    pub radix: usize,
    pub n: usize,
    pub tw: Vec<f64>,
}

/// The passes of a forward transform of length m = 2^a or 3·2^a (a ≥ 2), largest block first. The inverse runs the
/// same passes backwards with conjugate twiddles. Output order of the forward transform is scrambled; the inverse
/// takes that order.
pub struct Plan {
    pub m: usize,
    pub passes: Vec<Pass>,
}

impl Plan {
    pub fn new(m: usize) -> Plan {
        let mut passes = Vec::new();
        let mut n = m;
        let cis = |k: usize, n: usize| {
            let a = -2.0 * PI * k as f64 / n as f64;
            [a.cos(), a.sin()]
        };
        if n % 3 == 0 {
            let tw = (0..n / 3).flat_map(|j| [cis(j, n), cis(2 * j, n)]).flatten().collect();
            passes.push(Pass { radix: 3, n, tw });
            n /= 3;
        }
        assert!(n.is_power_of_two() && n >= 4, "length {m} is not 2^a or 3·2^a");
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
        Plan { m, passes }
    }
}

/// Blocks at most this large (bytes of one number set) are finished pass by pass; larger ones are split first, so
/// that the work stays in the first-level cache.
const BLOCK_BYTES: usize = 16 * 1024;

macro_rules! lane_kernel {
    ($name:ident, $feat:literal, $V:ty, $W:expr, $load:ident, $store:ident, $set1:ident, $add:ident, $sub:ident,
     $mul:ident, $fmadd:ident, $fnmadd:ident) => {
        /// Transforms of W numbers side by side: `re` and `im` hold `m` vectors of W lanes each.
        pub mod $name {
            use super::{Pass, Plan, BLOCK_BYTES};
            use std::arch::x86_64::*;
            pub const W: usize = $W;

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
                            let (br, bi) =
                                cmulc($load(r0.add(s)), $load(i0.add(s)), $set1(*w), $set1(*w.add(1)));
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
                            let (b1r, b1i) =
                                cmulc($load(r0.add(s)), $load(i0.add(s)), $set1(*w), $set1(*w.add(1)));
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

            /// Forward transform (scrambled output order), unscaled.
            #[target_feature(enable = $feat)]
            pub unsafe fn forward(plan: &Plan, re: *mut f64, im: *mut f64) {
                fwd_rec(&plan.passes, re, im)
            }

            /// Inverse of `forward`, times plan.m.
            #[target_feature(enable = $feat)]
            pub unsafe fn inverse(plan: &Plan, re: *mut f64, im: *mut f64) {
                inv_rec(&plan.passes, re, im)
            }

            /// z ← z² on `m` vectors.
            #[target_feature(enable = $feat)]
            pub unsafe fn square(m: usize, re: *mut f64, im: *mut f64) {
                for p in 0..m {
                    let (r, i) = ($load(re.add(p * W)), $load(im.add(p * W)));
                    $store(re.add(p * W), $mul($add(r, i), $sub(r, i)));
                    let ri = $mul(r, i);
                    $store(im.add(p * W), $add(ri, ri));
                }
            }

            /// dst ← src·w, one (re, im) pair of doubles of `w` per vector, the same for every lane.
            #[target_feature(enable = $feat)]
            pub unsafe fn weight_broadcast(
                m: usize,
                sr: *const f64,
                si: *const f64,
                dr: *mut f64,
                di: *mut f64,
                w: *const f64,
            ) {
                for p in 0..m {
                    let (r, i) =
                        cmul($load(sr.add(p * W)), $load(si.add(p * W)), $set1(*w.add(2 * p)), $set1(*w.add(2 * p + 1)));
                    $store(dr.add(p * W), r);
                    $store(di.add(p * W), i);
                }
            }

            /// z ← z·conj(w)·scale in place, `w` as in `weight_broadcast`.
            #[target_feature(enable = $feat)]
            pub unsafe fn unweight_broadcast(m: usize, re: *mut f64, im: *mut f64, w: *const f64, scale: f64) {
                let sc = $set1(scale);
                for p in 0..m {
                    let (r, i) =
                        cmulc($load(re.add(p * W)), $load(im.add(p * W)), $set1(*w.add(2 * p)), $set1(*w.add(2 * p + 1)));
                    $store(re.add(p * W), $mul(r, sc));
                    $store(im.add(p * W), $mul(i, sc));
                }
            }
        }
    };
}

lane_kernel!(
    k512, "avx512f", __m512d, 8, _mm512_loadu_pd, _mm512_storeu_pd, _mm512_set1_pd, _mm512_add_pd, _mm512_sub_pd,
    _mm512_mul_pd, _mm512_fmadd_pd, _mm512_fnmadd_pd
);
lane_kernel!(
    k256, "avx2,fma", __m256d, 4, _mm256_loadu_pd, _mm256_storeu_pd, _mm256_set1_pd, _mm256_add_pd, _mm256_sub_pd,
    _mm256_mul_pd, _mm256_fmadd_pd, _mm256_fnmadd_pd
);

/// The sectioned layout (AVX-512): the passes inside each vector.
mod sect {
    use std::arch::x86_64::*;

    const R: f64 = std::f64::consts::FRAC_1_SQRT_2;
    /// Lanes 4..8 times e^(−2πi·l/8), l = 0..4; lanes 0..4 times 1.
    const K1R: [f64; 8] = [1.0, 1.0, 1.0, 1.0, 1.0, R, 0.0, -R];
    const K1I: [f64; 8] = [0.0, 0.0, 0.0, 0.0, 0.0, -R, -1.0, -R];

    /// dst ← twist · DFT8(src · weight) for each of `m` vectors (weights and twists: 8 re then 8 im per vector).
    #[target_feature(enable = "avx512f")]
    pub unsafe fn enter(
        m: usize,
        sr: *const f64,
        si: *const f64,
        dr: *mut f64,
        di: *mut f64,
        wt: *const f64,
        tw: *const f64,
    ) {
        let (k1r, k1i) = (_mm512_loadu_pd(K1R.as_ptr()), _mm512_loadu_pd(K1I.as_ptr()));
        let zero = _mm512_setzero_pd();
        for p in 0..m {
            let (ar, ai) = (_mm512_loadu_pd(sr.add(8 * p)), _mm512_loadu_pd(si.add(8 * p)));
            let (wr, wi) = (_mm512_loadu_pd(wt.add(16 * p)), _mm512_loadu_pd(wt.add(16 * p + 8)));
            let r = _mm512_fnmadd_pd(ai, wi, _mm512_mul_pd(ar, wr));
            let i = _mm512_fmadd_pd(ar, wi, _mm512_mul_pd(ai, wr));
            // Level 1: lanes l and l + 4.
            let (hr, hi) = (_mm512_shuffle_f64x2(r, r, 0x4E), _mm512_shuffle_f64x2(i, i, 0x4E));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xF0, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xF0, hi, i);
            let (r, i) = (
                _mm512_fnmadd_pd(i, k1i, _mm512_mul_pd(r, k1r)),
                _mm512_fmadd_pd(r, k1i, _mm512_mul_pd(i, k1r)),
            );
            // Level 2: lanes l and l + 2 in each half; then lanes 3 and 7 times −i.
            let (hr, hi) = (_mm512_permutex_pd(r, 0x4E), _mm512_permutex_pd(i, 0x4E));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xCC, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xCC, hi, i);
            let (r, i) = (_mm512_mask_blend_pd(0x88, r, i), _mm512_mask_sub_pd(i, 0x88, zero, r));
            // Level 3: neighbours.
            let (hr, hi) = (_mm512_permute_pd(r, 0x55), _mm512_permute_pd(i, 0x55));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xAA, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xAA, hi, i);
            // Twist.
            let (tr, ti) = (_mm512_loadu_pd(tw.add(16 * p)), _mm512_loadu_pd(tw.add(16 * p + 8)));
            _mm512_storeu_pd(dr.add(8 * p), _mm512_fnmadd_pd(i, ti, _mm512_mul_pd(r, tr)));
            _mm512_storeu_pd(di.add(8 * p), _mm512_fmadd_pd(r, ti, _mm512_mul_pd(i, tr)));
        }
    }

    /// The inverse of `enter` in place, times `scale`·8.
    #[target_feature(enable = "avx512f")]
    pub unsafe fn leave(m: usize, re: *mut f64, im: *mut f64, wt: *const f64, tw: *const f64, scale: f64) {
        let (k1r, k1i) = (_mm512_loadu_pd(K1R.as_ptr()), _mm512_loadu_pd(K1I.as_ptr()));
        let zero = _mm512_setzero_pd();
        let sc = _mm512_set1_pd(scale);
        for p in 0..m {
            let (ar, ai) = (_mm512_loadu_pd(re.add(8 * p)), _mm512_loadu_pd(im.add(8 * p)));
            let (tr, ti) = (_mm512_loadu_pd(tw.add(16 * p)), _mm512_loadu_pd(tw.add(16 * p + 8)));
            let r = _mm512_fmadd_pd(ai, ti, _mm512_mul_pd(ar, tr));
            let i = _mm512_fnmadd_pd(ar, ti, _mm512_mul_pd(ai, tr));
            // Level 3.
            let (hr, hi) = (_mm512_permute_pd(r, 0x55), _mm512_permute_pd(i, 0x55));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xAA, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xAA, hi, i);
            // Level 2: lanes 3 and 7 times +i, then the pairs.
            let (r, i) = (_mm512_mask_sub_pd(r, 0x88, zero, i), _mm512_mask_blend_pd(0x88, i, r));
            let (hr, hi) = (_mm512_permutex_pd(r, 0x4E), _mm512_permutex_pd(i, 0x4E));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xCC, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xCC, hi, i);
            // Level 1: the upper half times the conjugate constants, then the pairs.
            let (r, i) = (
                _mm512_fmadd_pd(i, k1i, _mm512_mul_pd(r, k1r)),
                _mm512_fnmadd_pd(r, k1i, _mm512_mul_pd(i, k1r)),
            );
            let (hr, hi) = (_mm512_shuffle_f64x2(r, r, 0x4E), _mm512_shuffle_f64x2(i, i, 0x4E));
            let r = _mm512_mask_sub_pd(_mm512_add_pd(r, hr), 0xF0, hr, r);
            let i = _mm512_mask_sub_pd(_mm512_add_pd(i, hi), 0xF0, hi, i);
            // Unweight and scale.
            let (wr, wi) = (_mm512_loadu_pd(wt.add(16 * p)), _mm512_loadu_pd(wt.add(16 * p + 8)));
            _mm512_storeu_pd(re.add(8 * p), _mm512_mul_pd(_mm512_fmadd_pd(i, wi, _mm512_mul_pd(r, wr)), sc));
            _mm512_storeu_pd(im.add(8 * p), _mm512_mul_pd(_mm512_fnmadd_pd(r, wi, _mm512_mul_pd(i, wr)), sc));
        }
    }
}

/// A squarer of `count()` numbers at once: `load` takes the 2·len digits of number c, `run` squares, `output`
/// gives product coefficient k of number c.
trait Layout: Send {
    fn name(&self) -> String;
    fn count(&self) -> usize;
    fn load(&mut self, c: usize, digits: &[f64]);
    fn run(&mut self);
    fn output(&self, c: usize, k: usize) -> f64;
}

/// θ^j as (re, im), θ = e^(iπ/(2·len)).
fn theta(j: usize, len: usize) -> [f64; 2] {
    let a = PI * j as f64 / (2.0 * len as f64);
    [a.cos(), a.sin()]
}

struct Vertical {
    len: usize,
    w: usize,
    plan: Plan,
    weights: Vec<f64>,
    src_re: AVec,
    src_im: AVec,
    re: AVec,
    im: AVec,
}

impl Vertical {
    fn new(len: usize, w: usize) -> Vertical {
        assert!(w == 8 || w == 4);
        let weights = (0..len).flat_map(|j| theta(j, len)).collect();
        let a = || AVec::new(len * w);
        Vertical { len, w, plan: Plan::new(len), weights, src_re: a(), src_im: a(), re: a(), im: a() }
    }
}

impl Layout for Vertical {
    fn name(&self) -> String {
        format!("vertical x{}", self.w)
    }
    fn count(&self) -> usize {
        self.w
    }
    fn load(&mut self, c: usize, digits: &[f64]) {
        let (len, w) = (self.len, self.w);
        for j in 0..len {
            self.src_re.as_mut_slice()[j * w + c] = digits[j];
            self.src_im.as_mut_slice()[j * w + c] = digits[j + len];
        }
    }
    fn run(&mut self) {
        let len = self.len;
        let scale = 1.0 / len as f64;
        let (sr, si, re, im, wt) =
            (self.src_re.ptr(), self.src_im.ptr(), self.re.mut_ptr(), self.im.mut_ptr(), self.weights.as_ptr());
        unsafe {
            if self.w == 8 {
                k512::weight_broadcast(len, sr, si, re, im, wt);
                k512::forward(&self.plan, re, im);
                k512::square(len, re, im);
                k512::inverse(&self.plan, re, im);
                k512::unweight_broadcast(len, re, im, wt, scale);
            } else {
                k256::weight_broadcast(len, sr, si, re, im, wt);
                k256::forward(&self.plan, re, im);
                k256::square(len, re, im);
                k256::inverse(&self.plan, re, im);
                k256::unweight_broadcast(len, re, im, wt, scale);
            }
        }
    }
    fn output(&self, c: usize, k: usize) -> f64 {
        if k < self.len {
            self.re.as_slice()[k * self.w + c]
        } else {
            self.im.as_slice()[(k - self.len) * self.w + c]
        }
    }
}

struct Sectioned {
    len: usize,
    m: usize,
    plan: Plan,
    /// Per vector p: θ^(l·m + p) for the 8 lanes, 8 re then 8 im.
    weights: Vec<f64>,
    /// Per vector p: e^(−2πi·p·rev3(q)/len) for lane q, 8 re then 8 im.
    twists: Vec<f64>,
    src_re: AVec,
    src_im: AVec,
    re: AVec,
    im: AVec,
}

impl Sectioned {
    fn new(len: usize) -> Sectioned {
        let m = len / 8;
        let rev3 = [0usize, 4, 2, 6, 1, 5, 3, 7];
        let mut weights = vec![0.0; 16 * m];
        let mut twists = vec![0.0; 16 * m];
        for p in 0..m {
            for l in 0..8 {
                let [c, s] = theta(l * m + p, len);
                weights[16 * p + l] = c;
                weights[16 * p + 8 + l] = s;
                let a = -2.0 * PI * ((p * rev3[l]) % len) as f64 / len as f64;
                twists[16 * p + l] = a.cos();
                twists[16 * p + 8 + l] = a.sin();
            }
        }
        let a = || AVec::new(len);
        Sectioned { len, m, plan: Plan::new(m), weights, twists, src_re: a(), src_im: a(), re: a(), im: a() }
    }
}

impl Layout for Sectioned {
    fn name(&self) -> String {
        "sectioned".into()
    }
    fn count(&self) -> usize {
        1
    }
    fn load(&mut self, _c: usize, digits: &[f64]) {
        let (len, m) = (self.len, self.m);
        for j in 0..len {
            let at = (j % m) * 8 + j / m;
            self.src_re.as_mut_slice()[at] = digits[j];
            self.src_im.as_mut_slice()[at] = digits[j + len];
        }
    }
    fn run(&mut self) {
        let m = self.m;
        let (re, im) = (self.re.mut_ptr(), self.im.mut_ptr());
        unsafe {
            sect::enter(m, self.src_re.ptr(), self.src_im.ptr(), re, im, self.weights.as_ptr(), self.twists.as_ptr());
            k512::forward(&self.plan, re, im);
            k512::square(m, re, im);
            k512::inverse(&self.plan, re, im);
            sect::leave(m, re, im, self.weights.as_ptr(), self.twists.as_ptr(), 1.0 / self.len as f64);
        }
    }
    fn output(&self, _c: usize, k: usize) -> f64 {
        let (j, part) = if k < self.len { (k, self.re.as_slice()) } else { (k - self.len, self.im.as_slice()) };
        part[(j % self.m) * 8 + j / self.m]
    }
}

/// The yardstick: rustfft forward, plain pointwise square, rustfft inverse, with the same weights (scalar).
struct Rust {
    len: usize,
    fwd: Arc<dyn rustfft::Fft<f64>>,
    inv: Arc<dyn rustfft::Fft<f64>>,
    scratch: Vec<rustfft::num_complex::Complex64>,
    weights: Vec<rustfft::num_complex::Complex64>,
    src: Vec<rustfft::num_complex::Complex64>,
    buf: Vec<rustfft::num_complex::Complex64>,
}

impl Rust {
    fn new(len: usize) -> Rust {
        use rustfft::num_complex::Complex64;
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let (fwd, inv) = (planner.plan_fft_forward(len), planner.plan_fft_inverse(len));
        let n = fwd.get_inplace_scratch_len().max(inv.get_inplace_scratch_len());
        let zero = Complex64::new(0.0, 0.0);
        let weights = (0..len).map(|j| Complex64::new(theta(j, len)[0], theta(j, len)[1])).collect();
        Rust { len, fwd, inv, scratch: vec![zero; n], weights, src: vec![zero; len], buf: vec![zero; len] }
    }
}

impl Layout for Rust {
    fn name(&self) -> String {
        "rustfft".into()
    }
    fn count(&self) -> usize {
        1
    }
    fn load(&mut self, _c: usize, digits: &[f64]) {
        for j in 0..self.len {
            self.src[j] = rustfft::num_complex::Complex64::new(digits[j], digits[j + self.len]);
        }
    }
    fn run(&mut self) {
        let scale = 1.0 / self.len as f64;
        for ((b, s), w) in self.buf.iter_mut().zip(&self.src).zip(&self.weights) {
            *b = s * w;
        }
        self.fwd.process_with_scratch(&mut self.buf, &mut self.scratch);
        for b in self.buf.iter_mut() {
            *b = *b * *b;
        }
        self.inv.process_with_scratch(&mut self.buf, &mut self.scratch);
        for (b, w) in self.buf.iter_mut().zip(&self.weights) {
            *b = *b * w.conj() * scale;
        }
    }
    fn output(&self, _c: usize, k: usize) -> f64 {
        if k < self.len {
            self.buf[k].re
        } else {
            self.buf[k - self.len].im
        }
    }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// `nd` random balanced digits of `b` bits in the low places of 2·len, the rest zero.
fn random_digits(rng: &mut Rng, len: usize, nd: usize, b: u32) -> Vec<i64> {
    let mut d = vec![0i64; 2 * len];
    for x in d.iter_mut().take(nd) {
        *x = (rng.next() >> (64 - b)) as i64 - (1i64 << (b - 1));
    }
    d
}

/// The exact negacyclic square of the digits (coefficients k ≥ 2·len wrap to k − 2·len with a minus sign).
fn exact_square(d: &[i64]) -> Vec<i64> {
    let n = d.len();
    let mut c = vec![0i64; n];
    let used = d.iter().rposition(|&x| x != 0).map_or(0, |p| p + 1);
    for i in 0..used {
        for j in 0..used {
            let p = d[i] * d[j];
            if i + j < n {
                c[i + j] += p;
            } else {
                c[i + j - n] -= p;
            }
        }
    }
    c
}

fn make(kind: &str, len: usize) -> Box<dyn Layout> {
    match kind {
        "rustfft" => Box::new(Rust::new(len)),
        "vertical8" => Box::new(Vertical::new(len, 8)),
        "vertical4" => Box::new(Vertical::new(len, 4)),
        "sectioned" => Box::new(Sectioned::new(len)),
        _ => unreachable!(),
    }
}

/// Largest distance of an output from the exact product coefficient, over all numbers of the layout.
fn check(kind: &str, len: usize, nd: usize, b: u32) -> f64 {
    let mut lay = make(kind, len);
    let mut rng = Rng(len as u64 * 1000 + nd as u64);
    let sets: Vec<Vec<i64>> = (0..lay.count()).map(|_| random_digits(&mut rng, len, nd, b)).collect();
    for (c, d) in sets.iter().enumerate() {
        lay.load(c, &d.iter().map(|&x| x as f64).collect::<Vec<_>>());
    }
    lay.run();
    let mut worst = 0.0f64;
    for (c, d) in sets.iter().enumerate() {
        let want = exact_square(d);
        for (k, &w) in want.iter().enumerate() {
            worst = worst.max((lay.output(c, k) - w as f64).abs());
        }
    }
    worst
}

/// µs per squaring per number with `threads` threads working at once (mean over the threads of the median of 3
/// rounds of `iters` squarings).
fn time(kind: &'static str, len: usize, nd: usize, b: u32, threads: usize, iters: u32) -> f64 {
    let gate = Arc::new(Barrier::new(threads));
    let handles: Vec<_> = (0..threads)
        .map(|t| {
            let gate = gate.clone();
            std::thread::spawn(move || {
                let mut lay = make(kind, len);
                let mut rng = Rng(7 + t as u64);
                for c in 0..lay.count() {
                    let d = random_digits(&mut rng, len, nd, b);
                    lay.load(c, &d.iter().map(|&x| x as f64).collect::<Vec<_>>());
                }
                for _ in 0..iters / 10 {
                    lay.run();
                }
                gate.wait();
                let mut rounds = [0.0f64; 3];
                for r in rounds.iter_mut() {
                    let s = Instant::now();
                    for _ in 0..iters {
                        lay.run();
                    }
                    *r = s.elapsed().as_secs_f64();
                }
                std::hint::black_box(lay.output(0, 1));
                rounds.sort_by(|a, b| a.partial_cmp(b).unwrap());
                rounds[1] / f64::from(iters) / lay.count() as f64 * 1e6
            })
        })
        .collect();
    let v: Vec<f64> = handles.into_iter().map(|h| h.join().unwrap()).collect();
    v.iter().sum::<f64>() / v.len() as f64
}

fn main() {
    assert!(is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("fma"), "needs AVX-512F and FMA");
    let b = 21u32;
    // (label, digits of 21 bits in the number, lengths tried). A length shorter than the digit count wraps.
    let sizes: [(&str, usize, &[usize]); 3] =
        [("3,000", 475, &[512]), ("5,000", 791, &[768, 1024]), ("10,000", 1582, &[1536, 2048])];
    let kinds: [&'static str; 4] = ["rustfft", "sectioned", "vertical8", "vertical4"];
    println!("largest error against the exact product (b = {b}, random digits)");
    for (label, nd, lens) in sizes {
        for &len in lens {
            let errs: Vec<String> = kinds.iter().map(|k| format!("{k} {:.4}", check(k, len, nd, b))).collect();
            println!("  {label} digits, length {len}: {}", errs.join(", "));
        }
    }
    let quick = std::env::args().any(|a| a == "--quick");
    println!("\nµs per squaring per number (weight, forward, square, inverse, unweight)");
    println!("| digits | length | layout | 1 thread | 6 threads | 12 threads |");
    println!("|---|---|---|---|---|---|");
    for (label, nd, lens) in sizes {
        for &len in lens {
            for kind in kinds {
                let iters = if quick { 2_000 } else { (300_000_000 / len) as u32 / if kind == "rustfft" { 4 } else { 1 } };
                let iters = if kind.starts_with("vertical") { iters / 4 } else { iters };
                let t: Vec<String> =
                    [1usize, 6, 12].iter().map(|&n| format!("{:.3}", time(kind, len, nd, b, n, iters))).collect();
                println!("| {label} | {len} | {kind} | {} |", t.join(" | "));
            }
        }
    }
}
