//! The processor's model of what the card's kernels compute, entry for entry (from the trial program's
//! `model_conv`, `model_fold`, `model_top`, `model_step`). The kernels are checked against it word for word,
//! and it is checked against GMP (check 1 of the spec). See [`crate::arith`] for the arithmetic.
//!
//! The convolution's coefficients are the exact ones that the card rebuilds from its two (or three) primes; the
//! model gets them by one GMP product (each digit in a 128-bit word; a coefficient stays below the product of
//! the primes, below 2^93, so no word overflows into the next), not by the schoolbook sum of the trial
//! program, which is far too slow at 100,448 digits. The two agree (`model_convolution_equals_schoolbook`).

use crate::arith::{layout, prime_product, Arith, Layout, J2, NK};
use rug::integer::Order;
use rug::Integer;

/// The digits of K' = K·2^e for m, NK of d bits. Panics if K is even or not below 2^47.
pub fn kdigits(a: &Arith, k: u64, m: u32) -> [u32; NK] {
    assert!(k & 1 == 1 && k < (1u64 << crate::arith::K_BITS), "K must be odd and below 2^47");
    let (d, e) = (a.d, layout(a.d, m).e);
    let kp = (k as u128) << e;
    assert!(kp >> (NK as u32 * d) == 0, "K' does not fit {NK} digits");
    let mask = (1u128 << d) - 1;
    let mut out = [0u32; NK];
    for (l, o) in out.iter_mut().enumerate() {
        *o = ((kp >> (l as u32 * d)) & mask) as u32;
    }
    out
}

/// The exact product of the digit polynomials x and y (their digits below index n + 2), `a.len` coefficients.
/// Panics if a coefficient could reach the product of the arithmetic's primes (the card would then be wrong).
pub fn coefficients(a: &Arith, m: u32, x: &[u32], y: &[u32]) -> Vec<u128> {
    let l = layout(a.d, m);
    assert!(x.len() == a.len && y.len() == a.len, "digit vectors must have the length {}", a.len);
    let used = l.n + 2;
    let (mx, my) = (x[..used].iter().max().copied().unwrap_or(0), y[..used].iter().max().copied().unwrap_or(0));
    assert!(
        (used as u128) * (mx as u128) * (my as u128) < prime_product(a.primes),
        "digits too large: a coefficient could pass the product of the primes"
    );
    let words = |v: &[u32]| Integer::from_digits(&v[..used].iter().map(|&d| u128::from(d)).collect::<Vec<u128>>(), Order::Lsf);
    let p = Integer::from(&words(x) * &words(y));
    let mut c = p.to_digits::<u128>(Order::Lsf);
    assert!(c.len() <= a.len, "the product does not fit the length");
    c.resize(a.len, 0);
    c
}

/// [`coefficients`] in 64-bit words, as two primes leave them (their product is below 2^62).
pub fn convolution(a: &Arith, m: u32, x: &[u32], y: &[u32]) -> Vec<u64> {
    coefficients(a, m, x, y).into_iter().map(|c| u64::try_from(c).expect("a coefficient of two primes fits 64 bits")).collect()
}

/// The fold: T = Lo + H·2^s → V = H + K'·Lo, after two carry passes over T's coefficients (nvp digits). The
/// first pass splits each coefficient into its low d bits and the rest, each a 64-bit word on the card. With
/// `plus` (N = K'·2^s + 1, where −K' ≡ 2^(−s)): V = H + 2 + K'·(2·2^s − Lo) = H − K'·Lo + 2N ≡ −K'·T ≡ T·2^(−s),
/// every term non-negative.
fn fold(d: u32, l: &Layout, len: usize, kd: &[u32; NK], plus: bool, c: &[u128]) -> Vec<u64> {
    let mask = (1u64 << d) - 1;
    let len = len as i64;
    let cg = |x: i64| if x < 0 || x >= len { 0 } else { c[x as usize] };
    let word = |x: u128| u64::try_from(x).expect("a coefficient shifted by d fits 64 bits");
    let u = |x: i64| word(cg(x) & u128::from(mask)) + word(cg(x - 1) >> d);
    let t = |x: i64| (u(x) & mask) + (u(x - 1) >> d);
    // Lo's values as the fold takes them: t itself, or for N = K'·2^s + 1 the digits of E = 2·B^q0 − Lo,
    // 2B − t(0) and 2(B − 1) − t(x) above (no value may pass 2(B − 1): the subtraction would panic).
    let lo = |x: i64| {
        if !plus {
            t(x)
        } else if x == 0 {
            (2u64 << d) - t(x)
        } else {
            2 * mask - t(x)
        }
    };
    let mut v = vec![0u64; l.nvp];
    for (j, vj) in v.iter_mut().enumerate() {
        let mut s = t((l.q0 + j) as i64);
        if plus && j == 0 {
            s += 2;
        }
        for (i, &k) in kd.iter().enumerate() {
            let x = j as i64 - i as i64;
            if x >= 0 && x < l.q0 as i64 {
                s += k as u64 * lo(x);
            }
        }
        *vj = s;
    }
    v
}

/// The second step: W = (V − mlow)/B^J2 + mlow·K'·B^(q0 − J2) with mlow = V mod B^J2, then two carry passes
/// into digits of the length. With `plus`: W = (V + m)/B^J2 + m·K'·B^(q0 − J2) with m = B^J2 − (V mod B^J2)
/// (in 1 ..= B^J2), which is V/B^J2 modulo K'·2^s + 1 as the other is modulo K'·2^s − 1.
fn top(d: u32, l: &Layout, len: usize, kd: &[u32; NK], plus: bool, v: &[u64]) -> Vec<u32> {
    let mask = (1u64 << d) - 1;
    let mut cym = 0u64;
    let mut md = [0u64; J2];
    for (q, mq) in md.iter_mut().enumerate() {
        let t = v[q] + cym;
        // For N = K'·2^s + 1, m = B^J2 − (V mod B^J2): each digit's complement, one more at q = 0.
        *mq = if plus { mask - (t & mask) + u64::from(q == 0) } else { t & mask };
        cym = t >> d;
    }
    // (V + m)/B^J2 for N = K'·2^s + 1: one more than V's digits from J2 up and the carry out of the low ones.
    if plus {
        cym += 1;
    }
    let cn = J2 + NK - 1;
    let mut conv = vec![0u64; cn];
    for (q, &mq) in md.iter().enumerate() {
        for (i, &k) in kd.iter().enumerate() {
            conv[q + i] += mq * k as u64;
        }
    }
    let ca = (l.q0 - J2) as i64;
    let wget = |i: i64| -> u64 {
        if i < 0 || i + J2 as i64 >= l.nvp as i64 {
            return 0;
        }
        let mut w = v[(i + J2 as i64) as usize];
        if i == 0 {
            w += cym;
        }
        if i >= ca && i < ca + cn as i64 {
            w += conv[(i - ca) as usize];
        }
        w
    };
    let mut z = vec![0u32; len];
    for (i, zi) in z.iter_mut().enumerate() {
        let i = i as i64;
        let u = (wget(i) & mask) + (wget(i - 1) >> d);
        let up = (wget(i - 1) & mask) + (wget(i - 2) >> d);
        *zi = ((u & mask) + (up >> d)) as u32;
    }
    z
}

/// x·y·R⁻¹ mod N (N = K·2^m − 1, R = 2^[`crate::arith::r_bits`]) in digits, as the card computes it; the
/// result is congruent, not reduced (digits a little above 2^d, the value below about 1.04·N).
pub fn model_product(a: &Arith, k: u64, m: u32, x: &[u32], y: &[u32]) -> Vec<u32> {
    model_product_signed(a, k, m, false, x, y)
}

/// One step of the card: z → z²·R⁻¹ mod N in digits.
pub fn model_square(a: &Arith, k: u64, m: u32, z: &[u32]) -> Vec<u32> {
    model_product(a, k, m, z, z)
}

/// [`model_product`] for N = K·2^m − 1, or with `plus` for N = K·2^m + 1 (the same R).
pub fn model_product_signed(a: &Arith, k: u64, m: u32, plus: bool, x: &[u32], y: &[u32]) -> Vec<u32> {
    let l = layout(a.d, m);
    let kd = kdigits(a, k, m);
    let c = coefficients(a, m, x, y);
    top(a.d, &l, a.len, &kd, plus, &fold(a.d, &l, a.len, &kd, plus, &c))
}

/// [`model_square`] for N = K·2^m − 1, or with `plus` for N = K·2^m + 1.
pub fn model_square_signed(a: &Arith, k: u64, m: u32, plus: bool, z: &[u32]) -> Vec<u32> {
    model_product_signed(a, k, m, plus, z, z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::tests::{form, modulus, Rng, SIZES};
    use crate::arith::{arith_for, digits_to_int, int_to_digits, layout, r_bits, DIGIT_SLACK, K_BITS};
    use rug::Integer;

    /// x·y·R⁻¹ ≡ got (mod N), checked as got·R ≡ x·y without an inverse.
    fn agrees(got: &Integer, x: &Integer, y: &Integer, n: &Integer, rbits: u32) -> bool {
        (Integer::from(got << rbits) - Integer::from(x * y)).is_divisible(n)
    }

    /// The step's output keeps the shape the next step (and the card) assumes: no digit at or beyond n, no
    /// digit above 2^d + DIGIT_SLACK, and the value below 2N.
    fn in_shape(a: &Arith, m: u32, z: &[u32], n: &Integer) -> bool {
        let l = layout(a.d, m);
        z.len() == a.len
            && z[l.n..].iter().all(|&v| v == 0)
            && z.iter().all(|&v| u64::from(v) <= (1u64 << a.d) + DIGIT_SLACK)
            && digits_to_int(z, a.d) < Integer::from(n * 2u32)
    }

    /// A random odd K of 40 bits.
    fn random_k(rng: &mut Rng) -> u64 {
        (rng.next() >> 24) | 1 | (1 << 39)
    }

    /// Steps per size for `model_square_equals_gmp`: 10,000 in all, spread so the test stays short (a step at
    /// 100,448 digits costs about 15 times one at 10,000).
    const STEPS: [usize; 3] = [7000, 2000, 1000];

    #[test]
    fn model_square_equals_gmp() {
        let mut rng = Rng(3);
        for (&m, &steps) in SIZES.iter().zip(&STEPS) {
            // Chains of 250 steps, each from a fresh K and a random start.
            for _ in 0..steps / 250 {
                let k = random_k(&mut rng);
                let a = arith_for(&form(k, m)).unwrap();
                let (n, rbits) = (modulus(k, m), r_bits(&a, m));
                let mut z = int_to_digits(&rng.below(&n), a.d, a.len);
                for _ in 0..250 {
                    let x = digits_to_int(&z, a.d);
                    z = model_square(&a, k, m, &z);
                    assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}: out of shape");
                    assert!(agrees(&digits_to_int(&z, a.d), &x, &x, &n, rbits), "m = {m}, K = {k}: differs from GMP");
                }
            }
        }
    }

    #[test]
    fn model_product_equals_gmp() {
        let mut rng = Rng(4);
        for (&m, count) in SIZES.iter().zip([700, 200, 100]) {
            let k = random_k(&mut rng);
            let a = arith_for(&form(k, m)).unwrap();
            let (n, rbits) = (modulus(k, m), r_bits(&a, m));
            // One factor a running product (digits above 2^d as the card leaves them), the other a fresh residue.
            let mut x = int_to_digits(&rng.below(&n), a.d, a.len);
            for _ in 0..count {
                let y = int_to_digits(&rng.below(&n), a.d, a.len);
                let (xv, yv) = (digits_to_int(&x, a.d), digits_to_int(&y, a.d));
                x = model_product(&a, k, m, &x, &y);
                assert!(in_shape(&a, m, &x, &n));
                assert!(agrees(&digits_to_int(&x, a.d), &xv, &yv, &n, rbits), "m = {m}, K = {k}");
            }
        }
    }

    #[test]
    fn model_edges() {
        let kmax = (1u64 << K_BITS) - 1;
        for m in SIZES {
            for k in [kmax, kmax - 2, 3] {
                let a = arith_for(&form(k, m)).unwrap();
                let (n, rbits) = (modulus(k, m), r_bits(&a, m));
                let l = layout(a.d, m);
                let s = l.q0 as u32 * a.d;
                let starts = [
                    Integer::new(),
                    Integer::from(1),
                    Integer::from(&n - 1u32),
                    // Every digit below 2^s at its largest value.
                    &n - (Integer::from(1) << s),
                    // A value above N, as a step may leave it (below 1.04·N).
                    &n + Integer::from(&n >> 5),
                ];
                for x in &starts {
                    let mut z = int_to_digits(x, a.d, a.len);
                    // Ten steps from the edge, and one product of the edge with each of the others.
                    for _ in 0..10 {
                        let v = digits_to_int(&z, a.d);
                        z = model_square(&a, k, m, &z);
                        assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}, start {}", x.significant_bits());
                        assert!(agrees(&digits_to_int(&z, a.d), &v, &v, &n, rbits), "m = {m}, K = {k}");
                    }
                    if *x == 0 {
                        assert!(digits_to_int(&z, a.d).is_divisible(&n), "zero stays zero");
                    }
                    let zx = int_to_digits(x, a.d, a.len);
                    for y in &starts {
                        let zy = int_to_digits(y, a.d, a.len);
                        let p = model_product(&a, k, m, &zx, &zy);
                        assert!(in_shape(&a, m, &p, &n));
                        assert!(agrees(&digits_to_int(&p, a.d), x, y, &n, rbits), "m = {m}, K = {k}");
                    }
                }
                // Every digit in use at its largest allowed value (2^d + DIGIT_SLACK): the convolution stays
                // below the product of the two primes, so the step is still exact.
                let mut big = vec![0u32; a.len];
                big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
                let v = digits_to_int(&big, a.d);
                let p = model_square(&a, k, m, &big);
                assert!(agrees(&digits_to_int(&p, a.d), &v, &v, &n, rbits), "m = {m}, K = {k}: largest digits");
            }
        }
    }

    /// The exact convolution (by one GMP product) equals the trial program's schoolbook one.
    #[test]
    fn model_convolution_equals_schoolbook() {
        let mut rng = Rng(5);
        for m in [SIZES[0], SIZES[1]] {
            let a = arith_for(&form(tests_k(), m)).unwrap();
            let l = layout(a.d, m);
            let mut x = vec![0u32; a.len];
            let mut y = vec![0u32; a.len];
            for i in 0..l.n {
                x[i] = (rng.next() % ((1 << a.d) + DIGIT_SLACK + 1)) as u32;
                y[i] = (rng.next() % ((1 << a.d) + DIGIT_SLACK + 1)) as u32;
            }
            let mut c = vec![0u64; a.len];
            for i in 0..l.n + 2 {
                for j in 0..l.n + 2 {
                    c[i + j] += x[i] as u64 * y[j] as u64;
                }
            }
            assert_eq!(convolution(&a, m, &x, &y), c, "m = {m}");
        }
    }

    fn tests_k() -> u64 {
        crate::arith::tests::K
    }

    /// The three-prime arithmetic of K·2^m − 1 (settings only; no table row yet).
    fn arith3(k: u64, m: u32) -> Arith {
        let a = crate::arith::arith_tuned(&form(k, m), &crate::arith::Tuning { primes: Some(3), ..Default::default() }).unwrap();
        assert_eq!((a.primes, a.d), (3, 30));
        a
    }

    /// 500,000 digits for a 40-bit K: length 2^17 with three primes (2^18 with two).
    const M500K: u32 = 1_660_927;

    /// Three primes: chains of squarings, and running products, as GMP at 10,000, 100,448 and 500,000 digits
    /// (lengths 2^12, 2^15 and 2^17 at 30 bits per digit), every step's output in shape.
    #[test]
    fn model_three_primes_equal_gmp() {
        let mut rng = Rng(6);
        for (m, steps) in [(SIZES[0], 400), (SIZES[2], 80), (M500K, 16)] {
            let k = random_k(&mut rng);
            let a = arith3(k, m);
            let (n, rbits) = (modulus(k, m), r_bits(&a, m));
            let mut z = int_to_digits(&rng.below(&n), a.d, a.len);
            for _ in 0..steps {
                let x = digits_to_int(&z, a.d);
                z = model_square(&a, k, m, &z);
                assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}: out of shape");
                assert!(agrees(&digits_to_int(&z, a.d), &x, &x, &n, rbits), "m = {m}, K = {k}: square differs from GMP");
            }
            for _ in 0..steps / 4 {
                let y = int_to_digits(&rng.below(&n), a.d, a.len);
                let (zv, yv) = (digits_to_int(&z, a.d), digits_to_int(&y, a.d));
                z = model_product(&a, k, m, &z, &y);
                assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}: product out of shape");
                assert!(agrees(&digits_to_int(&z, a.d), &zv, &yv, &n, rbits), "m = {m}, K = {k}: product differs from GMP");
            }
        }
    }

    /// Three primes at the edges: K near 2^47 and near 2^40 and K = 3; residues 0, 1, N − 1, every digit below
    /// 2^s at its largest, a value above N; every digit in use all ones (2^d − 1) and at its largest allowed value
    /// (2^d + DIGIT_SLACK), squared and multiplied, as GMP.
    #[test]
    fn model_three_primes_edges() {
        let kmax = (1u64 << K_BITS) - 1;
        for m in [SIZES[0], SIZES[2]] {
            for k in [kmax, kmax - 2, (1 << 40) - 1, (1 << 40) + 1, 3] {
                let a = arith3(k, m);
                let (n, rbits) = (modulus(k, m), r_bits(&a, m));
                let l = layout(a.d, m);
                let s = l.q0 as u32 * a.d;
                let mut ones = vec![0u32; a.len];
                ones[..l.n].fill(((1u64 << a.d) - 1) as u32);
                let mut big = vec![0u32; a.len];
                big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
                let starts: Vec<Vec<u32>> = [
                    Integer::new(),
                    Integer::from(1),
                    Integer::from(&n - 1u32),
                    &n - (Integer::from(1) << s),
                    &n + Integer::from(&n >> 5),
                ]
                .iter()
                .map(|x| int_to_digits(x, a.d, a.len))
                .chain([ones, big])
                .collect();
                for (i, z0) in starts.iter().enumerate() {
                    let mut z = z0.clone();
                    // The all-ones and largest digits stand for values far above N (no step leaves them): one
                    // step, exact, as the two-prime `model_edges` does with its largest digits.
                    for _ in 0..if i < 5 { 6 } else { 1 } {
                        let v = digits_to_int(&z, a.d);
                        z = model_square(&a, k, m, &z);
                        assert!(agrees(&digits_to_int(&z, a.d), &v, &v, &n, rbits), "m = {m}, K = {k}, start {i}");
                        assert!(i >= 5 || in_shape(&a, m, &z, &n), "m = {m}, K = {k}, start {i}: out of shape");
                    }
                    for (j, y) in starts.iter().enumerate() {
                        let p = model_product(&a, k, m, z0, y);
                        let (xv, yv) = (digits_to_int(z0, a.d), digits_to_int(y, a.d));
                        assert!(agrees(&digits_to_int(&p, a.d), &xv, &yv, &n, rbits), "m = {m}, K = {k}, {i}·{j}");
                    }
                }
            }
        }
    }

    /// N = K·2^m + 1: chains of squarings and running products as GMP, every output in shape, with two primes at
    /// the trial program's three sizes and with three primes at 10,000 and 100,448 digits; and the edges (K near
    /// 2^47 and K = 3; residues 0, 1, N − 1, every digit below 2^s at its largest, a value above N, every digit in
    /// use at 2^d + DIGIT_SLACK) squared and multiplied, as GMP.
    #[test]
    fn model_plus_equals_gmp() {
        let mut rng = Rng(8);
        let plus_n = |k: u64, m: u32| (Integer::from(k) << m) + 1u32;
        let cases: [(u32, Option<u32>, usize); 5] =
            [(SIZES[0], None, 300), (SIZES[1], None, 80), (SIZES[2], None, 40), (SIZES[0], Some(3), 200), (SIZES[2], Some(3), 30)];
        for (m, primes, steps) in cases {
            let k = random_k(&mut rng);
            let a = match primes {
                Some(3) => arith3(k, m),
                _ => arith_for(&form(k, m)).unwrap(),
            };
            let (n, rbits) = (plus_n(k, m), r_bits(&a, m));
            let mut z = int_to_digits(&rng.below(&n), a.d, a.len);
            for _ in 0..steps {
                let x = digits_to_int(&z, a.d);
                z = model_square_signed(&a, k, m, true, &z);
                assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}, {} primes: out of shape", a.primes);
                assert!(agrees(&digits_to_int(&z, a.d), &x, &x, &n, rbits), "m = {m}, K = {k}, {} primes: square", a.primes);
            }
            for _ in 0..steps / 4 {
                let y = int_to_digits(&rng.below(&n), a.d, a.len);
                let (zv, yv) = (digits_to_int(&z, a.d), digits_to_int(&y, a.d));
                z = model_product_signed(&a, k, m, true, &z, &y);
                assert!(in_shape(&a, m, &z, &n), "m = {m}, K = {k}: product out of shape");
                assert!(agrees(&digits_to_int(&z, a.d), &zv, &yv, &n, rbits), "m = {m}, K = {k}: product");
            }
        }
        let kmax = (1u64 << K_BITS) - 1;
        for (m, three) in [(SIZES[0], false), (SIZES[2], false), (SIZES[0], true), (SIZES[2], true)] {
            for k in [kmax, kmax - 2, 3] {
                let a = if three { arith3(k, m) } else { arith_for(&form(k, m)).unwrap() };
                let (n, rbits) = (plus_n(k, m), r_bits(&a, m));
                let l = layout(a.d, m);
                let mut big = vec![0u32; a.len];
                big[..l.n].fill(((1u64 << a.d) + DIGIT_SLACK) as u32);
                let starts: Vec<Vec<u32>> = [
                    Integer::new(),
                    Integer::from(1),
                    Integer::from(&n - 1u32),
                    // (K' − 1)·2^s + 2^s − 1: every digit below 2^s at its largest.
                    Integer::from(&n - 2u32),
                    &n + Integer::from(&n >> 5),
                ]
                .iter()
                .map(|x| int_to_digits(x, a.d, a.len))
                .chain([big])
                .collect();
                for (i, z0) in starts.iter().enumerate() {
                    let mut z = z0.clone();
                    for _ in 0..if i < 5 { 6 } else { 1 } {
                        let v = digits_to_int(&z, a.d);
                        z = model_square_signed(&a, k, m, true, &z);
                        assert!(agrees(&digits_to_int(&z, a.d), &v, &v, &n, rbits), "m = {m}, K = {k}, start {i}");
                        assert!(i >= 5 || in_shape(&a, m, &z, &n), "m = {m}, K = {k}, start {i}: out of shape");
                    }
                    for (j, y) in starts.iter().enumerate() {
                        let p = model_product_signed(&a, k, m, true, z0, y);
                        let (xv, yv) = (digits_to_int(z0, a.d), digits_to_int(y, a.d));
                        assert!(agrees(&digits_to_int(&p, a.d), &xv, &yv, &n, rbits), "m = {m}, K = {k}, {i}·{j}");
                    }
                }
            }
        }
    }

    /// With three primes the coefficients pass 64 bits (up to about 2^70 here), and the GMP product still equals
    /// the schoolbook sum.
    #[test]
    fn model_three_primes_coefficients_equal_schoolbook() {
        let mut rng = Rng(7);
        let m = SIZES[0];
        let a = arith3(tests_k(), m);
        let l = layout(a.d, m);
        let mut x = vec![0u32; a.len];
        for v in &mut x[..l.n] {
            *v = (rng.next() % ((1 << a.d) + DIGIT_SLACK + 1)) as u32;
        }
        let mut c = vec![0u128; a.len];
        for i in 0..l.n + 2 {
            for j in 0..l.n + 2 {
                c[i + j] += x[i] as u128 * x[j] as u128;
            }
        }
        assert!(c.iter().any(|&v| v >> 64 != 0), "some coefficient passes 64 bits");
        assert_eq!(coefficients(&a, m, &x, &x), c);
    }
}
