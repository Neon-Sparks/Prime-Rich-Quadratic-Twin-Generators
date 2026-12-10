//! Own squaring transform, "vertical" layout (T33): several numbers are squared at once, one per vector lane.
//!
//! Row j of a digit buffer holds digit j of every number of the group (8 numbers with AVX-512, 4 with AVX2), so
//! each pass of the transform is the one-number algorithm with every operation done on a whole vector. Numbers of
//! a group never mix. The layout was chosen by the T32 spike (`kt-spike`, TESTS.md).
//!
//! `kernel` holds the transform and all of the module's unsafe code.

pub mod base;
pub mod chain;
pub mod kernel;

pub use chain::VChain;
pub use kernel::{lanes, negacyclic_square, AVec, VPlan};

/// A transform length (complex; the negacyclic square has 2·len coefficients) and the bits per digit used with it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VLayout {
    pub len: usize,
    pub digit_bits: u32,
}

/// The layouts of the chain, shortest first: for each length the largest digit size b ≤ 22 whose largest round-off
/// error stayed below 0.1 under both of two independent seed streams, each over 1,000 squarings of residues of
/// the largest size the length takes (the most wrap-around [`max_wrap`] allows), measured through the chain's
/// own steps. The rule is that of `fftsq::LAYOUTS`; 22 bits is the most the chain's exactness bounds cover.
///
/// Measured 7 Dec 2026 on the same PC as `fftsq::LAYOUTS` (`vsq_measure_layouts`); largest error at the chosen b
/// and at b + 1, as (first seed / second seed). `vsq_layout_error_margin` re-measures every entry with a third
/// seed. The errors are lower than the rustfft table's at the same length and digit size (0.059 against 0.082 at
/// length 1,536 with 21 bits), which is why lengths 3,072 and 4,096 carry 21 bits here.
/// - len     64: b 22 (0.0234 / 0.0254)
/// - len     96: b 22 (0.0410 / 0.0469)
/// - len    128: b 22 (0.0391 / 0.0469)
/// - len    192: b 22 (0.0615 / 0.0547)
/// - len    256: b 22 (0.0625 / 0.0664)
/// - len    384: b 21 (0.0225 / 0.0244), b 22 (0.1055 / 0.1016)
/// - len    512: b 22 (0.0938 / 0.0938)
/// - len    768: b 21 (0.0341 / 0.0371), b 22 (0.1562 / 0.1484)
/// - len   1024: b 21 (0.0352 / 0.0381), b 22 (0.1464 / 0.1562)
/// - len   1536: b 21 (0.0586 / 0.0596), b 22 (0.2285 / 0.2188)
/// - len   2048: b 21 (0.0566 / 0.0547), b 22 (0.2344 / 0.2266)
/// - len   3072: b 21 (0.0881 / 0.0869), b 22 (above 0.25)
/// - len   4096: b 21 (0.0859 / 0.0859), b 22 (above 0.25)
/// - len   6144: b 20 (0.0317 / 0.0330), b 21 (0.1309 / 0.1289)
/// - len   8192: b 20 (0.0376 / 0.0349), b 21 (0.1367 / 0.1398)
/// - len  12288: b 20 (0.0508 / 0.0566), b 21 (0.1807 / 0.2109)
/// - len  16384: b 20 (0.0518 / 0.0518), b 21 (0.2031 / above 0.25)
/// - len  24576: b 20 (0.0723 / 0.0830), b 21 (above 0.25)
/// - len  32768: b 20 (0.0801 / 0.0830), b 21 (above 0.25)
/// - len  49152: b 19 (0.0277 / 0.0304), b 20 (0.1175 / 0.1091)
pub const VLAYOUTS: &[VLayout] = &[
    VLayout { len: 64, digit_bits: 22 },
    VLayout { len: 96, digit_bits: 22 },
    VLayout { len: 128, digit_bits: 22 },
    VLayout { len: 192, digit_bits: 22 },
    VLayout { len: 256, digit_bits: 22 },
    VLayout { len: 384, digit_bits: 21 },
    VLayout { len: 512, digit_bits: 22 },
    VLayout { len: 768, digit_bits: 21 },
    VLayout { len: 1024, digit_bits: 21 },
    VLayout { len: 1536, digit_bits: 21 },
    VLayout { len: 2048, digit_bits: 21 },
    VLayout { len: 3072, digit_bits: 21 },
    VLayout { len: 4096, digit_bits: 21 },
    VLayout { len: 6144, digit_bits: 20 },
    VLayout { len: 8192, digit_bits: 20 },
    VLayout { len: 12288, digit_bits: 20 },
    VLayout { len: 16384, digit_bits: 20 },
    VLayout { len: 24576, digit_bits: 20 },
    VLayout { len: 32768, digit_bits: 20 },
    VLayout { len: 49152, digit_bits: 19 },
];

/// The most product coefficients that may wrap around at any length (see [`max_wrap`]).
pub const MAX_WRAP: usize = 128;

/// The most product coefficients that may wrap around at this length. Undoing the wrap costs about w²/4
/// multiplications for w wrapped coefficients, against a transform that grows by a third or a half at the next
/// length; an eighth of the length, and at most [`MAX_WRAP`], keeps the short product well below that.
pub fn max_wrap(len: usize) -> usize {
    (len / 8).min(MAX_WRAP)
}

/// K·2^e (see [`Geometry`]) may have at most this many bits: its square, about the size of the top part of a
/// step's result, must fit an i128 with room to spare.
pub const MAX_KP_BITS: u32 = 61;

/// How a number K·2^m ∓ 1 sits in a layout with digits of b bits: m = q0·b + e with e < b, and K·2^e takes
/// `taps` digits; a residue has nd = q0 + taps digits, and `wrap` coefficients of its square wrap around.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Geometry {
    pub q0: usize,
    pub e: u32,
    pub taps: usize,
    pub nd: usize,
    pub wrap: usize,
}

/// The geometry of K·2^m ∓ 1 (K of `k_bits` bits) in layout `l`, or `None` if the chain cannot hold it there:
/// K·2^e above [`MAX_KP_BITS`] bits, fewer than taps + 2 digits below the top ones (the quotient's digits go
/// there), or more wrap-around than [`max_wrap`] allows.
pub fn geometry(l: VLayout, m: u32, k_bits: u32) -> Option<Geometry> {
    let b = l.digit_bits;
    let (q0, e) = ((m / b) as usize, m % b);
    let kp_bits = k_bits.checked_add(e)?;
    if k_bits == 0 || kp_bits > MAX_KP_BITS {
        return None;
    }
    let taps = kp_bits.div_ceil(b) as usize;
    if taps > 4 || q0 < taps + 2 {
        return None;
    }
    let nd = q0 + taps;
    let wrap = (2 * nd - 1).saturating_sub(2 * l.len);
    (wrap <= max_wrap(l.len)).then_some(Geometry { q0, e, taps, nd, wrap })
}

/// The shortest table layout that holds K·2^m ∓ 1 for K of `k_bits` bits; `None` if no row does.
pub fn vlayout_for(m: u32, k_bits: u32) -> Option<VLayout> {
    VLAYOUTS.iter().copied().find(|&l| geometry(l, m, k_bits).is_some())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::fftsq::{simd_available, Simd};

    pub(crate) struct Rng(pub u64);
    impl Rng {
        pub(crate) fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
    }

    /// The vector levels of this CPU that the vertical transform can use, with their lane counts.
    pub(crate) fn levels() -> Vec<(Simd, usize)> {
        let v: Vec<_> = simd_available().into_iter().filter_map(|l| lanes(l).map(|w| (l, w))).collect();
        if v.is_empty() {
            eprintln!("vsq tests: this CPU has no vector level for the vertical transform; nothing is checked");
        }
        v
    }

    /// `n` random balanced digits of `b` bits.
    fn random_digits(rng: &mut Rng, n: usize, b: u32) -> Vec<i64> {
        (0..n).map(|_| (rng.next() >> (64 - b)) as i64 - (1i64 << (b - 1))).collect()
    }

    /// The exact negacyclic square of the digits: coefficient k of the square for k < len2, minus coefficient
    /// k + len2.
    fn exact(d: &[i64], len2: usize) -> Vec<i128> {
        assert!(d.len() <= len2);
        let mut c = vec![0i128; len2];
        for (i, &a) in d.iter().enumerate() {
            for (j, &b) in d.iter().enumerate() {
                let p = i128::from(a) * i128::from(b);
                if i + j < len2 {
                    c[i + j] += p;
                } else {
                    c[i + j - len2] -= p;
                }
            }
        }
        c
    }

    /// Squares one group (`sets[l]` are the digits of lane l, all of one length n; `rows` ≥ n rows are allocated
    /// and the rows from n on are filled with `filler`). Returns the outputs per lane and the errors.
    fn square_with(level: Simd, len: usize, sets: &[Vec<i64>], rows: usize, filler: f64) -> (Vec<Vec<f64>>, [f64; 8]) {
        let w = lanes(level).unwrap();
        assert_eq!(sets.len(), w);
        let n = sets[0].len();
        let plan = VPlan::new(len).unwrap();
        let mut digits = AVec::new(rows * w);
        digits.as_mut_slice().fill(filler);
        for (l, s) in sets.iter().enumerate() {
            assert_eq!(s.len(), n);
            for (j, &d) in s.iter().enumerate() {
                digits.as_mut_slice()[j * w + l] = d as f64;
            }
        }
        let mut out = AVec::new(2 * len * w);
        out.as_mut_slice().fill(f64::NAN); // every row must be written
        let err = negacyclic_square(level, &plan, &digits, n, &mut out);
        let got = (0..w).map(|l| (0..2 * len).map(|j| out.as_slice()[j * w + l]).collect()).collect();
        (got, err)
    }

    fn square(level: Simd, len: usize, sets: &[Vec<i64>]) -> (Vec<Vec<f64>>, [f64; 8]) {
        square_with(level, len, sets, sets[0].len(), 0.0)
    }

    /// Every output is the exact negacyclic square coefficient, for lengths 2^j and 3·2^j, with no wrap (n = len),
    /// a partial wrap (an odd n between) and a full wrap (n = 2·len), a different number in every lane.
    #[test]
    fn negacyclic_matches_exact() {
        for (level, w) in levels() {
            for len in [64usize, 96, 512, 768, 1536] {
                for n in [len, len + len / 2 + 1, 2 * len] {
                    let mut rng = Rng((len * 10 + n) as u64);
                    let sets: Vec<Vec<i64>> = (0..w).map(|_| random_digits(&mut rng, n, 21)).collect();
                    let (got, err) = square(level, len, &sets);
                    for l in 0..w {
                        let want = exact(&sets[l], 2 * len);
                        for (k, (&g, &x)) in got[l].iter().zip(&want).enumerate() {
                            assert_eq!(g as i128, x, "{level:?} len {len} n {n} lane {l} coefficient {k}");
                            assert_eq!(g.fract(), 0.0);
                        }
                        assert!(err[l] < 0.1, "{level:?} len {len} n {n} lane {l}: error {}", err[l]);
                        assert!(err[l] > 0.0, "an error of exactly zero is not believable");
                    }
                    assert!(err[w..].iter().all(|&e| e == 0.0), "unused lanes report no error");
                }
            }
        }
    }

    /// Changing the number in one lane changes that lane's outputs and error only (bit for bit).
    #[test]
    fn lanes_do_not_mix() {
        for (level, w) in levels() {
            let (len, n) = (96usize, 150usize);
            let mut rng = Rng(5);
            let a: Vec<Vec<i64>> = (0..w).map(|_| random_digits(&mut rng, n, 21)).collect();
            let mut b = a.clone();
            b[2] = random_digits(&mut rng, n, 21);
            let (ga, ea) = square(level, len, &a);
            let (gb, eb) = square(level, len, &b);
            for l in 0..w {
                let same = ga[l].iter().zip(&gb[l]).all(|(x, y)| x.to_bits() == y.to_bits());
                assert_eq!(same, l != 2, "{level:?} lane {l}");
                assert_eq!(ea[l].to_bits() == eb[l].to_bits(), l != 2, "{level:?} lane {l} error");
            }
        }
    }

    /// The 4-lane kernel gives the same integers and errors as the first four lanes of the 8-lane kernel.
    #[test]
    fn avx2_matches_avx512() {
        let lv = levels();
        if !(lv.contains(&(Simd::Avx512, 8)) && lv.contains(&(Simd::Avx2, 4))) {
            eprintln!("avx2_matches_avx512: needs both levels; skipped");
            return;
        }
        for (len, n) in [(64usize, 128usize), (768, 1000), (2048, 3200)] {
            let mut rng = Rng(len as u64);
            let sets: Vec<Vec<i64>> = (0..8).map(|_| random_digits(&mut rng, n, 21)).collect();
            let (g8, e8) = square(Simd::Avx512, len, &sets);
            let (g4, e4) = square(Simd::Avx2, len, &sets[..4]);
            for l in 0..4 {
                assert!(g8[l].iter().zip(&g4[l]).all(|(x, y)| x.to_bits() == y.to_bits()), "len {len} lane {l}");
                assert_eq!(e8[l].to_bits(), e4[l].to_bits(), "len {len} lane {l}");
            }
        }
    }

    /// Only lengths 2^j and 3·2^j from 64 to 2^16 are planned.
    #[test]
    fn plan_refuses_other_lengths() {
        for len in [0usize, 1, 32, 48, 60, 80, 100, 9 * 64, 5 * 64, (1 << 16) + 1, 3 << 15, 1 << 17] {
            let e = VPlan::new(len).err().unwrap_or_else(|| panic!("length {len} was accepted"));
            assert!(e.contains(&len.to_string()), "{e}");
        }
        for len in [64usize, 96, 128, 192, 1536, 2048, 3 << 14, 1 << 16] {
            assert_eq!(VPlan::new(len).unwrap().len, len);
        }
    }

    /// Only the first n rows of the digit buffer are read.
    #[test]
    fn rows_above_n_are_ignored() {
        for (level, w) in levels() {
            for (len, n) in [(64usize, 40usize), (64, 100), (96, 96)] {
                let mut rng = Rng(n as u64);
                let sets: Vec<Vec<i64>> = (0..w).map(|_| random_digits(&mut rng, n, 21)).collect();
                let (clean, _) = square(level, len, &sets);
                let (dirty, _) = square_with(level, len, &sets, 2 * len + 3, 12345.0);
                assert_eq!(clean, dirty, "{level:?} len {len} n {n}");
            }
        }
    }

    /// A lane whose coefficients reach the size limit (2^49: rounding is no longer checked by the error there)
    /// reports 0.5; the other lanes are not affected.
    #[test]
    fn size_guard_reports_half_for_that_lane() {
        for (level, w) in levels() {
            let (len, n) = (512usize, 600usize);
            let mut rng = Rng(9);
            let mut sets: Vec<Vec<i64>> = (0..w).map(|_| random_digits(&mut rng, n, 21)).collect();
            sets[1] = vec![1 << 20; n]; // coefficient n − 1 is 600·2^40 > 2^49
            let (_, err) = square(level, len, &sets);
            for (l, &e) in err.iter().enumerate().take(w) {
                if l == 1 {
                    assert_eq!(e, 0.5, "{level:?}");
                } else {
                    assert!(e < 0.1, "{level:?} lane {l}: {e}");
                }
            }
        }
    }
}
