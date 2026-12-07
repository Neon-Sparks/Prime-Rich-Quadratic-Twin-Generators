//! Own squaring transform, "vertical" layout (T33): several numbers are squared at once, one per vector lane.
//!
//! Row j of a digit buffer holds digit j of every number of the group (8 numbers with AVX-512, 4 with AVX2), so
//! each pass of the transform is the one-number algorithm with every operation done on a whole vector. Numbers of
//! a group never mix. The layout was chosen by the T32 spike (`kt-spike`, TESTS.md).
//!
//! `kernel` holds the transform and all of the module's unsafe code.

pub mod kernel;

pub use kernel::{lanes, negacyclic_square, AVec, VPlan};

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
