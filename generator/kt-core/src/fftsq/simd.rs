//! Vector versions of the passes around the transform (AVX2 and AVX-512), chosen at run time.
//!
//! Every function here gives bit-identical results to its scalar version in `fftsq` (same operations in the same
//! order, no fused multiply-add), checked by `simd_passes_match_scalar`. The unsafe code of the crate is only in
//! this module: each `#[target_feature]` function is called only for a `Simd` level whose features
//! `is_x86_feature_detected!` confirmed (`assert_level`, a cached check, runs before every call).
#![allow(unsafe_code)]

use super::{chunk_at, load_scalar, round_scalar, spectrum_ends, spectrum_range, spectrum_scalar, Simd, ROUND_MAGIC};
use rustfft::num_complex::Complex64;

/// The best level this CPU supports.
pub(super) fn detect() -> Simd {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx512f") {
            return Simd::Avx512;
        }
        if is_x86_feature_detected!("avx2") {
            return Simd::Avx2;
        }
    }
    Simd::Scalar
}

/// The vector levels this CPU can run (`KT_SIMD` checks against it; the tests check each against the scalar passes).
pub(crate) fn available() -> Vec<Simd> {
    let mut v = Vec::new();
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            v.push(Simd::Avx2);
        }
        if is_x86_feature_detected!("avx512f") {
            v.push(Simd::Avx512);
        }
    }
    v
}

/// Panics unless the CPU has the features of `level` (a cheap cached check; keeps the unsafe calls below sound
/// even if a caller passes a level by hand).
#[inline]
fn assert_level(level: Simd) {
    #[cfg(target_arch = "x86_64")]
    match level {
        Simd::Scalar => {}
        Simd::Avx2 => assert!(is_x86_feature_detected!("avx2"), "AVX2 not available"),
        Simd::Avx512 => assert!(is_x86_feature_detected!("avx512f"), "AVX-512F not available"),
    }
    #[cfg(not(target_arch = "x86_64"))]
    assert_eq!(level, Simd::Scalar, "vector levels exist only on x86_64");
}

pub(crate) fn load(level: Simd, xl: &[u64], nd: usize, b: u32, buf: &mut [Complex64]) {
    assert_level(level);
    assert!(nd < 2 * buf.len() && (2..=30).contains(&b));
    if level != Simd::Scalar {
        assert!(xl.len() >= nd * b as usize / 64 + 9, "vector digit split: input too short");
    }
    match level {
        Simd::Scalar => load_scalar(xl, nd, b, buf),
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX2; xl and buf are long enough (checked above).
        Simd::Avx2 => unsafe { x86::load_avx2(xl, nd, b, buf) },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX-512F; xl and buf are long enough (checked above).
        Simd::Avx512 => unsafe { x86::load_avx512(xl, nd, b, buf) },
        #[allow(unreachable_patterns)]
        _ => unreachable!(),
    }
}

/// Digits `from..nd` of the digit split as in `load_scalar`, starting with the balancing carry `carry`, then the
/// final carry digit and zeros (buf seen as 2·len reals: re of buf[0], im of buf[0], re of buf[1], …).
fn load_tail(xl: &[u64], from: usize, nd: usize, b: u32, mut carry: i64, buf: &mut [Complex64]) {
    let half = 1i64 << (b - 1);
    let set = |buf: &mut [Complex64], j: usize, v: f64| {
        if j.is_multiple_of(2) {
            buf[j / 2].re = v;
        } else {
            buf[j / 2].im = v;
        }
    };
    for i in from..nd {
        let d = chunk_at(xl, i, b) + carry;
        carry = (d >= half) as i64;
        set(buf, i, (d - (carry << b)) as f64);
    }
    set(buf, nd, carry as f64);
    let first = nd + 1;
    if first % 2 == 1 {
        buf[first / 2].im = 0.0;
    }
    for c in &mut buf[first.div_ceil(2)..] {
        *c = Complex64::new(0.0, 0.0);
    }
}

/// Balancing carries of a block of lanes (bit k of each mask is lane k): `g` lanes whose chunk is at least
/// 2^(b−1) (they carry out whatever comes in), `p` lanes whose chunk is 2^(b−1) − 1 (they carry out an incoming
/// carry). The carries are those of the binary sum g + (g | p) + cin. Returns (carry into each lane, carry out of
/// each lane, carry out of the block).
#[inline(always)]
fn block_carries(g: u32, p: u32, cin: u32, lanes: u32) -> (u32, u32, u32) {
    let (a, bm) = (g, g | p);
    let c = (a + bm + cin) ^ a ^ bm; // bit k: carry into lane k
    let all = (1u32 << lanes) - 1;
    (c & all, (c >> 1) & all, (c >> lanes) & 1)
}

pub(crate) fn spectrum(level: Simd, buf: &mut [Complex64], tw: &[Complex64]) {
    assert_level(level);
    assert!(tw.len() > buf.len() / 2 && buf.len() >= 4);
    match level {
        Simd::Scalar => spectrum_scalar(buf, tw),
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX2; the lengths were checked above.
        Simd::Avx2 => unsafe { x86::spectrum_avx2(buf, tw) },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX-512F; the lengths were checked above.
        Simd::Avx512 => unsafe { x86::spectrum_avx512(buf, tw) },
        #[allow(unreachable_patterns)]
        _ => unreachable!(),
    }
}

pub(crate) fn round(level: Simd, buf: &[Complex64], n: usize, scale: f64, ints: &mut [i64]) -> (f64, f64) {
    assert_level(level);
    assert!(n.is_multiple_of(2) && n <= 2 * buf.len() && n <= ints.len());
    match level {
        Simd::Scalar => round_scalar(buf, n, scale, ints),
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX2; n is within buf and ints (checked above).
        Simd::Avx2 => unsafe { x86::round_avx2(buf, n, scale, ints) },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: assert_level checked that the CPU has AVX-512F; n is within buf and ints (checked above).
        Simd::Avx512 => unsafe { x86::round_avx512(buf, n, scale, ints) },
        #[allow(unreachable_patterns)]
        _ => unreachable!(),
    }
}

/// Output j of the rounding pass (re of buf[j/2] for even j, im for odd) rounded as in `round_scalar`:
/// (rounded integer, error, |rounded|).
#[inline(always)]
fn round_at(buf: &[Complex64], j: usize, scale: f64) -> (i64, f64, f64) {
    let c = buf[j / 2];
    let v = if j.is_multiple_of(2) { c.re } else { c.im };
    let y = v * scale;
    let t = y + ROUND_MAGIC;
    let r = t - ROUND_MAGIC;
    (t.to_bits() as i64 - ROUND_MAGIC.to_bits() as i64, (y - r).abs(), r.abs())
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::*;
    use std::arch::x86_64::*;

    /// The spectrum pass, four pairs k, len − k at a time. Lanes hold k, k+2, k+1, k+3 (the order unpack gives);
    /// the j side and the twiddles are loaded into the same lane order, and the stores undo it.
    ///
    /// # Safety
    /// The CPU must have AVX2; buf.len() >= 4 and tw.len() > buf.len() / 2.
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn spectrum_avx2(buf: &mut [Complex64], tw: &[Complex64]) {
        spectrum_ends(buf, tw);
        let len = buf.len();
        let half = len / 2;
        let p = buf.as_mut_ptr() as *mut f64;
        let w = tw.as_ptr() as *const f64;
        let two = _mm256_set1_pd(2.0);
        let mut k = 1;
        // Blocks k..k+4 (below half) and len−k−3..=len−k (above half) never overlap.
        while k + 4 <= half {
            let j0 = len - k - 3;
            // SAFETY: k + 3 < half and j0 + 3 = len − k < len, so every load and store is inside buf (2·len f64);
            // k + 3 < half < tw.len() for the twiddles. Complex64 is two f64 (repr(C)).
            unsafe {
                let l0 = _mm256_loadu_pd(p.add(2 * k));
                let l1 = _mm256_loadu_pd(p.add(2 * k + 4));
                let a = _mm256_unpacklo_pd(l0, l1);
                let b = _mm256_unpackhi_pd(l0, l1);
                let m0 = _mm256_loadu_pd(p.add(2 * j0));
                let m1 = _mm256_loadu_pd(p.add(2 * j0 + 4));
                let r1 = _mm256_permute2f128_pd(m1, m1, 1); // z[j0+3], z[j0+2]
                let r0 = _mm256_permute2f128_pd(m0, m0, 1); // z[j0+1], z[j0]
                let c = _mm256_unpacklo_pd(r1, r0); // re of j0+3, j0+1, j0+2, j0
                let d = _mm256_unpackhi_pd(r1, r0);
                let t0 = _mm256_loadu_pd(w.add(2 * k));
                let t1 = _mm256_loadu_pd(w.add(2 * k + 4));
                let wr = _mm256_unpacklo_pd(t0, t1);
                let wi = _mm256_unpackhi_pd(t0, t1);
                let (ykr, yki, yjr, yji) = pair4(a, b, c, d, wr, wi, two);
                _mm256_storeu_pd(p.add(2 * k), _mm256_unpacklo_pd(ykr, yki));
                _mm256_storeu_pd(p.add(2 * k + 4), _mm256_unpackhi_pd(ykr, yki));
                let hi = _mm256_unpacklo_pd(yjr, yji); // z[j0+3], z[j0+2]
                let lo = _mm256_unpackhi_pd(yjr, yji); // z[j0+1], z[j0]
                _mm256_storeu_pd(p.add(2 * j0 + 4), _mm256_permute2f128_pd(hi, hi, 1));
                _mm256_storeu_pd(p.add(2 * j0), _mm256_permute2f128_pd(lo, lo, 1));
            }
            k += 4;
        }
        spectrum_range(buf, tw, k, half);
    }

    /// The digit split, four digits at a time: each lane takes its chunk from a 4-limb window (shifts by 64 give 0),
    /// the balancing carries of the block come from `block_carries`, and the digits become f64 exactly by the
    /// 1.5·2^52 trick (|digit| < 2^30).
    ///
    /// # Safety
    /// The CPU must have AVX2; nd < 2·buf.len(), 2 <= b <= 30 and xl.len() >= nd·b/64 + 9.
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn load_avx2(xl: &[u64], nd: usize, b: u32, buf: &mut [Complex64]) {
        let p = buf.as_mut_ptr() as *mut f64;
        let x = xl.as_ptr();
        let bb = i64::from(b);
        let lane_off = _mm256_set_epi64x(3 * bb, 2 * bb, bb, 0);
        let mask = _mm256_set1_epi64x((1i64 << b) - 1);
        let halfm1 = _mm256_set1_epi64x((1i64 << (b - 1)) - 1);
        let one = _mm256_set1_epi64x(1);
        let two_b = _mm256_set1_epi64x(1i64 << b);
        let c63 = _mm256_set1_epi64x(63);
        let c64 = _mm256_set1_epi64x(64);
        let lanebits = _mm256_set_epi64x(8, 4, 2, 1);
        let mb = _mm256_set1_epi64x(ROUND_MAGIC.to_bits() as i64);
        let magic = _mm256_set1_pd(ROUND_MAGIC);
        // A 64-bit lane permute from 32-bit indices 2r, 2r + 1.
        let idx = |r: __m256i| {
            let t = _mm256_slli_epi64(r, 1);
            _mm256_or_si256(t, _mm256_slli_epi64(_mm256_add_epi64(t, one), 32))
        };
        let lanes_of = |m: u32| _mm256_cmpeq_epi64(_mm256_and_si256(_mm256_set1_epi64x(i64::from(m)), lanebits), lanebits);
        let mut cin = 0u32;
        let n4 = nd / 4 * 4;
        let mut i = 0;
        while i < n4 {
            let base = i * b as usize;
            let li0 = base / 64;
            let pos = _mm256_add_epi64(_mm256_set1_epi64x((base % 64) as i64), lane_off); // < 64 + 3·30
            let rel = _mm256_srli_epi64(pos, 6); // 0..=2
            let sh = _mm256_and_si256(pos, c63);
            // SAFETY: li0 + 4 <= nd·b/64 + 4 <= xl.len(); i + 3 < nd < 2·buf.len().
            unsafe {
                let win = _mm256_loadu_si256(x.add(li0) as *const __m256i);
                let lo = _mm256_permutevar8x32_epi32(win, idx(rel));
                let hi = _mm256_permutevar8x32_epi32(win, idx(_mm256_add_epi64(rel, one)));
                let chunk = _mm256_and_si256(
                    _mm256_or_si256(_mm256_srlv_epi64(lo, sh), _mm256_sllv_epi64(hi, _mm256_sub_epi64(c64, sh))),
                    mask,
                );
                let g = _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpgt_epi64(chunk, halfm1))) as u32;
                let pm = _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpeq_epi64(chunk, halfm1))) as u32;
                let (cm, om, c) = block_carries(g, pm, cin, 4);
                cin = c;
                // −(−1) adds the incoming carry; the outgoing one takes 2^b off.
                let v = _mm256_sub_epi64(chunk, lanes_of(cm));
                let v = _mm256_sub_epi64(v, _mm256_and_si256(lanes_of(om), two_b));
                let f = _mm256_sub_pd(_mm256_castsi256_pd(_mm256_add_epi64(v, mb)), magic);
                _mm256_storeu_pd(p.add(i), f);
            }
            i += 4;
        }
        load_tail(xl, n4, nd, b, i64::from(cin), buf);
    }

    /// The digit split, eight digits at a time, as `load_avx2` with an 8-limb window and mask registers.
    ///
    /// # Safety
    /// The CPU must have AVX-512F; nd < 2·buf.len(), 2 <= b <= 30 and xl.len() >= nd·b/64 + 9.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn load_avx512(xl: &[u64], nd: usize, b: u32, buf: &mut [Complex64]) {
        let p = buf.as_mut_ptr() as *mut f64;
        let x = xl.as_ptr();
        let bb = i64::from(b);
        let lane_off = _mm512_set_epi64(7 * bb, 6 * bb, 5 * bb, 4 * bb, 3 * bb, 2 * bb, bb, 0);
        let mask = _mm512_set1_epi64((1i64 << b) - 1);
        let halfm1 = _mm512_set1_epi64((1i64 << (b - 1)) - 1);
        let one = _mm512_set1_epi64(1);
        let two_b = _mm512_set1_epi64(1i64 << b);
        let c63 = _mm512_set1_epi64(63);
        let c64 = _mm512_set1_epi64(64);
        let mb = _mm512_set1_epi64(ROUND_MAGIC.to_bits() as i64);
        let magic = _mm512_set1_pd(ROUND_MAGIC);
        let mut cin = 0u32;
        let n8 = nd / 8 * 8;
        let mut i = 0;
        while i < n8 {
            let base = i * b as usize;
            let li0 = base / 64;
            let pos = _mm512_add_epi64(_mm512_set1_epi64((base % 64) as i64), lane_off); // < 64 + 7·30
            let rel = _mm512_srli_epi64(pos, 6); // 0..=4
            let sh = _mm512_and_si512(pos, c63);
            // SAFETY: li0 + 8 <= nd·b/64 + 8 < xl.len(); i + 7 < nd < 2·buf.len().
            unsafe {
                let win = _mm512_loadu_si512(x.add(li0) as *const __m512i);
                let lo = _mm512_permutexvar_epi64(rel, win);
                let hi = _mm512_permutexvar_epi64(_mm512_add_epi64(rel, one), win);
                let chunk = _mm512_and_si512(
                    _mm512_or_si512(_mm512_srlv_epi64(lo, sh), _mm512_sllv_epi64(hi, _mm512_sub_epi64(c64, sh))),
                    mask,
                );
                let g = u32::from(_mm512_cmpgt_epi64_mask(chunk, halfm1));
                let pm = u32::from(_mm512_cmpeq_epi64_mask(chunk, halfm1));
                let (cm, om, c) = block_carries(g, pm, cin, 8);
                cin = c;
                let v = _mm512_mask_add_epi64(chunk, cm as __mmask8, chunk, one);
                let v = _mm512_mask_sub_epi64(v, om as __mmask8, v, two_b);
                let f = _mm512_sub_pd(_mm512_castsi512_pd(_mm512_add_epi64(v, mb)), magic);
                _mm512_storeu_pd(p.add(i), f);
            }
            i += 8;
        }
        load_tail(xl, n8, nd, b, i64::from(cin), buf);
    }

    /// `pair` of fftsq on four lanes, the same operations in the same order.
    #[target_feature(enable = "avx2")]
    #[inline]
    fn pair4(a: __m256d, b: __m256d, c: __m256d, d: __m256d, wr: __m256d, wi: __m256d, two: __m256d) -> (__m256d, __m256d, __m256d, __m256d) {
        let (add, sub, mul) = (_mm256_add_pd, _mm256_sub_pd, _mm256_mul_pd);
        let (er, ei) = (add(a, c), sub(b, d));
        let (or, oi) = (add(b, d), sub(c, a));
        let p = sub(mul(wr, or), mul(wi, oi));
        let q = add(mul(wr, oi), mul(wi, or));
        let (akr, aki) = (add(er, p), add(ei, q));
        let (ajr, aji) = (sub(er, p), sub(q, ei));
        let skr = sub(mul(akr, akr), mul(aki, aki));
        let ski = mul(mul(two, akr), aki);
        let sjr = sub(mul(ajr, ajr), mul(aji, aji));
        let sji = mul(mul(two, ajr), aji);
        let (fr, fi) = (add(skr, sjr), sub(ski, sji));
        let (dr, di) = (sub(skr, sjr), add(ski, sji));
        let gr = add(mul(dr, wr), mul(di, wi));
        let gi = sub(mul(di, wr), mul(dr, wi));
        (sub(fr, gi), add(fi, gr), add(fr, gi), sub(gr, fi))
    }

    /// An index vector for `_mm512_permutex2var_pd` (indices 0-7 pick from the first table, 8-15 from the second).
    #[target_feature(enable = "avx512f")]
    #[inline]
    fn idx(i: [i64; 8]) -> __m512i {
        _mm512_set_epi64(i[7], i[6], i[5], i[4], i[3], i[2], i[1], i[0])
    }

    /// The spectrum pass, eight pairs at a time, lanes in natural order (k + i ↔ len − k − i).
    ///
    /// # Safety
    /// The CPU must have AVX-512F; buf.len() >= 4 and tw.len() > buf.len() / 2.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn spectrum_avx512(buf: &mut [Complex64], tw: &[Complex64]) {
        spectrum_ends(buf, tw);
        let len = buf.len();
        let half = len / 2;
        let p = buf.as_mut_ptr() as *mut f64;
        let w = tw.as_ptr() as *const f64;
        let re = idx([0, 2, 4, 6, 8, 10, 12, 14]);
        let im = idx([1, 3, 5, 7, 9, 11, 13, 15]);
        let rev_re = idx([14, 12, 10, 8, 6, 4, 2, 0]);
        let rev_im = idx([15, 13, 11, 9, 7, 5, 3, 1]);
        let lo = idx([0, 8, 1, 9, 2, 10, 3, 11]);
        let hi = idx([4, 12, 5, 13, 6, 14, 7, 15]);
        let rlo = idx([7, 15, 6, 14, 5, 13, 4, 12]);
        let rhi = idx([3, 11, 2, 10, 1, 9, 0, 8]);
        let two = _mm512_set1_pd(2.0);
        let (add, sub, mul) = (_mm512_add_pd, _mm512_sub_pd, _mm512_mul_pd);
        let mut k = 1;
        while k + 8 <= half {
            let j0 = len - k - 7;
            // SAFETY: k + 7 < half and j0 + 7 = len − k < len, so every load and store is inside buf; k + 7 < half <
            // tw.len(). Complex64 is two f64 (repr(C)).
            unsafe {
                let l0 = _mm512_loadu_pd(p.add(2 * k));
                let l1 = _mm512_loadu_pd(p.add(2 * k + 8));
                let a = _mm512_permutex2var_pd(l0, re, l1);
                let b = _mm512_permutex2var_pd(l0, im, l1);
                let m0 = _mm512_loadu_pd(p.add(2 * j0));
                let m1 = _mm512_loadu_pd(p.add(2 * j0 + 8));
                let c = _mm512_permutex2var_pd(m0, rev_re, m1);
                let d = _mm512_permutex2var_pd(m0, rev_im, m1);
                let t0 = _mm512_loadu_pd(w.add(2 * k));
                let t1 = _mm512_loadu_pd(w.add(2 * k + 8));
                let wr = _mm512_permutex2var_pd(t0, re, t1);
                let wi = _mm512_permutex2var_pd(t0, im, t1);
                let (er, ei) = (add(a, c), sub(b, d));
                let (or, oi) = (add(b, d), sub(c, a));
                let pp = sub(mul(wr, or), mul(wi, oi));
                let q = add(mul(wr, oi), mul(wi, or));
                let (akr, aki) = (add(er, pp), add(ei, q));
                let (ajr, aji) = (sub(er, pp), sub(q, ei));
                let skr = sub(mul(akr, akr), mul(aki, aki));
                let ski = mul(mul(two, akr), aki);
                let sjr = sub(mul(ajr, ajr), mul(aji, aji));
                let sji = mul(mul(two, ajr), aji);
                let (fr, fi) = (add(skr, sjr), sub(ski, sji));
                let (dr, di) = (sub(skr, sjr), add(ski, sji));
                let gr = add(mul(dr, wr), mul(di, wi));
                let gi = sub(mul(di, wr), mul(dr, wi));
                let (ykr, yki, yjr, yji) = (sub(fr, gi), add(fi, gr), add(fr, gi), sub(gr, fi));
                _mm512_storeu_pd(p.add(2 * k), _mm512_permutex2var_pd(ykr, lo, yki));
                _mm512_storeu_pd(p.add(2 * k + 8), _mm512_permutex2var_pd(ykr, hi, yki));
                _mm512_storeu_pd(p.add(2 * j0), _mm512_permutex2var_pd(yjr, rlo, yji));
                _mm512_storeu_pd(p.add(2 * j0 + 8), _mm512_permutex2var_pd(yjr, rhi, yji));
            }
            k += 8;
        }
        spectrum_range(buf, tw, k, half);
    }

    /// Rounding, four outputs at a time; the tail (fewer than 4) as in the scalar version.
    ///
    /// # Safety
    /// The CPU must have AVX2; n is even, n <= 2·buf.len() and n <= ints.len().
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn round_avx2(buf: &[Complex64], n: usize, scale: f64, ints: &mut [i64]) -> (f64, f64) {
        let p = buf.as_ptr() as *const f64;
        let q = ints.as_mut_ptr();
        let magic = _mm256_set1_pd(ROUND_MAGIC);
        let mb = _mm256_set1_epi64x(ROUND_MAGIC.to_bits() as i64);
        let sc = _mm256_set1_pd(scale);
        let abs = _mm256_castsi256_pd(_mm256_set1_epi64x(i64::MAX));
        let (mut em, mut ym) = (_mm256_setzero_pd(), _mm256_setzero_pd());
        let n4 = n / 4 * 4;
        let mut i = 0;
        while i < n4 {
            // SAFETY: i + 3 < n <= 2·buf.len() f64 and <= ints.len().
            unsafe {
                let y = _mm256_mul_pd(_mm256_loadu_pd(p.add(i)), sc);
                let t = _mm256_add_pd(y, magic);
                let r = _mm256_sub_pd(t, magic);
                em = _mm256_max_pd(_mm256_and_pd(_mm256_sub_pd(y, r), abs), em);
                ym = _mm256_max_pd(_mm256_and_pd(r, abs), ym);
                _mm256_storeu_si256(q.add(i) as *mut __m256i, _mm256_sub_epi64(_mm256_castpd_si256(t), mb));
            }
            i += 4;
        }
        let (mut e4, mut y4) = ([0.0f64; 4], [0.0f64; 4]);
        // SAFETY: stores into local arrays of four f64.
        unsafe {
            _mm256_storeu_pd(e4.as_mut_ptr(), em);
            _mm256_storeu_pd(y4.as_mut_ptr(), ym);
        }
        let (mut e, mut ymax) = (e4[0].max(e4[1]).max(e4[2].max(e4[3])), y4[0].max(y4[1]).max(y4[2].max(y4[3])));
        for (j, v) in ints.iter_mut().enumerate().take(n).skip(n4) {
            let (r, ej, aj) = round_at(buf, j, scale);
            *v = r;
            e = e.max(ej);
            ymax = ymax.max(aj);
        }
        (e, ymax)
    }

    /// Rounding, eight outputs at a time; the tail as in the scalar version.
    ///
    /// # Safety
    /// The CPU must have AVX-512F; n is even, n <= 2·buf.len() and n <= ints.len().
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn round_avx512(buf: &[Complex64], n: usize, scale: f64, ints: &mut [i64]) -> (f64, f64) {
        let p = buf.as_ptr() as *const f64;
        let q = ints.as_mut_ptr();
        let magic = _mm512_set1_pd(ROUND_MAGIC);
        let mb = _mm512_set1_epi64(ROUND_MAGIC.to_bits() as i64);
        let sc = _mm512_set1_pd(scale);
        let (mut em, mut ym) = (_mm512_setzero_pd(), _mm512_setzero_pd());
        let n8 = n / 8 * 8;
        let mut i = 0;
        while i < n8 {
            // SAFETY: i + 7 < n <= 2·buf.len() f64 and <= ints.len().
            unsafe {
                let y = _mm512_mul_pd(_mm512_loadu_pd(p.add(i)), sc);
                let t = _mm512_add_pd(y, magic);
                let r = _mm512_sub_pd(t, magic);
                em = _mm512_max_pd(_mm512_abs_pd(_mm512_sub_pd(y, r)), em);
                ym = _mm512_max_pd(_mm512_abs_pd(r), ym);
                _mm512_storeu_si512(q.add(i) as *mut __m512i, _mm512_sub_epi64(_mm512_castpd_si512(t), mb));
            }
            i += 8;
        }
        let (mut e, mut ymax) = (_mm512_reduce_max_pd(em), _mm512_reduce_max_pd(ym));
        for (j, v) in ints.iter_mut().enumerate().take(n).skip(n8) {
            let (r, ej, aj) = round_at(buf, j, scale);
            *v = r;
            e = e.max(ej);
            ymax = ymax.max(aj);
        }
        (e, ymax)
    }
}
