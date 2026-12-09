//! The processor's model of what the card's kernels compute, entry for entry (from the trial program's
//! `model_conv`, `model_fold`, `model_top`, `model_step`). The kernels are checked against it word for word,
//! and it is checked against GMP (check 1 of the spec). See [`crate::arith`] for the arithmetic.
//!
//! The convolution's coefficients are the exact ones that the card rebuilds from its two primes; the model
//! gets them by one GMP product (each digit in a 64-bit word; a coefficient stays below the product of the
//! two primes, below 2^62, so no word overflows into the next), not by the schoolbook sum of the trial
//! program, which is far too slow at 100,448 digits. The two agree (`model_convolution_equals_schoolbook`).

use crate::arith::{layout, Arith, Layout, J2, NK, PRIMES};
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
/// Panics if a coefficient could reach the product of the two primes (the card would then be wrong).
pub fn convolution(a: &Arith, m: u32, x: &[u32], y: &[u32]) -> Vec<u64> {
    let l = layout(a.d, m);
    assert!(x.len() == a.len && y.len() == a.len, "digit vectors must have the length {}", a.len);
    let used = l.n + 2;
    let (mx, my) = (x[..used].iter().max().copied().unwrap_or(0), y[..used].iter().max().copied().unwrap_or(0));
    assert!(
        (used as u128) * (mx as u128) * (my as u128) < PRIMES[0] as u128 * PRIMES[1] as u128,
        "digits too large: a coefficient could pass the product of the two primes"
    );
    let words = |v: &[u32]| Integer::from_digits(&v[..used].iter().map(|&d| u64::from(d)).collect::<Vec<u64>>(), Order::Lsf);
    let p = Integer::from(&words(x) * &words(y));
    let mut c = p.to_digits::<u64>(Order::Lsf);
    assert!(c.len() <= a.len, "the product does not fit the length");
    c.resize(a.len, 0);
    c
}

/// The fold: T = Lo + H·2^s → V = H + K'·Lo, after two carry passes over T's coefficients (nvp digits).
fn fold(d: u32, l: &Layout, len: usize, kd: &[u32; NK], c: &[u64]) -> Vec<u64> {
    let mask = (1u64 << d) - 1;
    let len = len as i64;
    let cg = |x: i64| if x < 0 || x >= len { 0 } else { c[x as usize] };
    let u = |x: i64| (cg(x) & mask) + (cg(x - 1) >> d);
    let t = |x: i64| (u(x) & mask) + (u(x - 1) >> d);
    let mut v = vec![0u64; l.nvp];
    for (j, vj) in v.iter_mut().enumerate() {
        let mut s = t((l.q0 + j) as i64);
        for (i, &k) in kd.iter().enumerate() {
            let x = j as i64 - i as i64;
            if x >= 0 && x < l.q0 as i64 {
                s += k as u64 * t(x);
            }
        }
        *vj = s;
    }
    v
}

/// The second step: W = (V − mlow)/B^J2 + mlow·K'·B^(q0 − J2) with mlow = V mod B^J2, then two carry passes
/// into digits of the length.
fn top(d: u32, l: &Layout, len: usize, kd: &[u32; NK], v: &[u64]) -> Vec<u32> {
    let mask = (1u64 << d) - 1;
    let mut cym = 0u64;
    let mut md = [0u64; J2];
    for (q, mq) in md.iter_mut().enumerate() {
        let t = v[q] + cym;
        *mq = t & mask;
        cym = t >> d;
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
    let l = layout(a.d, m);
    let kd = kdigits(a, k, m);
    let c = convolution(a, m, x, y);
    top(a.d, &l, a.len, &kd, &fold(a.d, &l, a.len, &kd, &c))
}

/// One step of the card: z → z²·R⁻¹ mod N in digits.
pub fn model_square(a: &Arith, k: u64, m: u32, z: &[u32]) -> Vec<u32> {
    model_product(a, k, m, z, z)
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
}
