//! The card's arithmetic (T45, as T49 tuned it and T50 chose it): a residue of N = K·2^m − 1 is kept as
//! unsigned digits of d bits in a zero-padded vector of a power-of-two length; the square is exact by a
//! transform modulo two 31-bit primes. With s = q0·d ≤ m (q0 = ⌊m/d⌋), e = m − s and K' = K·2^e,
//! N = K'·2^s − 1, so 2^(−s) ≡ K'. One step: T = z², the fold T = Lo + H·2^s → V = H + K'·Lo ≡ T·2^(−s), then a
//! short second step that takes the factor K' out again (J2 digits). The step computes z → z²·R⁻¹ mod N with
//! R = 2^(d·(q0 + J2)): the card works on residues times R ("R-form"), and the processor converts at the start
//! and at the end with one GMP product each. Digits are left a little above 2^d; every value stays exact and
//! nothing is negative.

use kt_core::family::Form;
use rug::integer::Order;
use rug::Integer;

/// The two primes of the transform (T50's choice).
pub const PRIMES: [u64; 2] = [2130706433, 2013265921];
/// Digits of K' = K·2^e.
pub const NK: usize = 4;
/// Digits of the second, short step.
pub const J2: usize = 5;
/// The fold's output is padded to a multiple of this many digits (the fold kernel's work item).
pub const LB: usize = 16;
/// K must be below 2^47.
pub const K_BITS: u32 = 47;
/// The smallest size the card takes, in decimal digits.
pub const MIN_DIGITS: u64 = 5_000;
/// How far above 2^d a digit may be on the card (the bound the table is sized with).
pub const DIGIT_SLACK: u64 = 1 << 12;

/// The arithmetic of one size: digit size `d`, transform length `len`, the transform's outer passes (stages
/// each) and the stages done in local memory, the local kernel's work-group size, and the batch.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arith {
    pub d: u32,
    pub len: usize,
    pub outer: Vec<u32>,
    pub local: u32,
    pub lwg: usize,
    pub batch: usize,
}

/// The settings of T51's joined kernels (rebuild and carries in the last inverse pass, fold in the next
/// squaring's first forward pass): columns per work group, digits per fold item, threads per group,
/// coefficients per rebuild item; and the work-group size of the kernels that have none of their own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Join {
    pub jw: usize,
    pub jlb: usize,
    pub jlwg: usize,
    pub jtj: usize,
    pub lws: usize,
}

/// T51 screened one setting and used it at every size (`--jw 64 --jlb 8 --jlwg 132 --jtj 4`, `--lws 64`).
const JOIN: Join = Join { jw: 64, jlb: 8, jlwg: 132, jtj: 4, lws: 64 };

impl Arith {
    /// The joined kernels' settings for this size.
    pub fn join(&self) -> Join {
        JOIN
    }
}

/// A row of the table: d, length, outer passes, local stages, work group, batch.
type Row = (u32, usize, &'static [u32], u32, usize, usize);

/// The card's size table: T49's tuned rows (10,000, 50,000 and 100,448 digits), by length.
const TABLE: [Row; 3] = [
    (17, 1 << 12, &[], 12, 256, 1024),
    (21, 1 << 14, &[4], 10, 64, 128),
    (21, 1 << 15, &[4], 11, 128, 64),
];

/// Where a residue sits for one m: q0 digits below 2^s, e = m − s, n digits in use (the residue's digits can
/// reach index n − 1), and nvp digits of the fold's output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Layout {
    pub q0: usize,
    pub e: u32,
    pub n: usize,
    pub nvp: usize,
}

/// The layout of `m` at digit size `d`.
pub fn layout(d: u32, m: u32) -> Layout {
    let q0 = (m / d) as usize;
    Layout { q0, e: m - q0 as u32 * d, n: q0 + NK + 1, nvp: (q0 + 12).div_ceil(LB) * LB }
}

/// Whether residues of size m fit a length `len` at digit size `d`: the square's coefficients fit the length,
/// the rebuilt coefficients stay below the product of the two primes with digits up to 2^d + [`DIGIT_SLACK`],
/// K' fits NK digits and the second step is long enough.
pub(crate) fn fits(d: u32, len: usize, m: u32) -> bool {
    let l = layout(d, m);
    let zmax = (1u128 << d) + DIGIT_SLACK as u128;
    l.q0 > J2
        && 2 * l.n + 2 <= len
        && (l.n as u128) * zmax * zmax < (PRIMES[0] as u128) * (PRIMES[1] as u128)
        && K_BITS + d - 1 <= NK as u32 * d
        && J2 as u32 * d >= K_BITS + d - 1 + 5
}

/// The arithmetic for a form, or None when the card's table has no row for it (below 5,000 digits, or above
/// the longest length) or K is 2^47 or more. A size between two rows takes the smallest length whose digits fit.
pub fn arith_for(form: &Form) -> Option<Arith> {
    if form.k <= 0 || form.k.is_even() || form.k.significant_bits() > K_BITS || form.digits() < MIN_DIGITS {
        return None;
    }
    TABLE.iter().find(|r| fits(r.0, r.1, form.m)).map(|&(d, len, outer, local, lwg, batch)| Arith {
        d,
        len,
        outer: outer.to_vec(),
        local,
        lwg,
        batch,
    })
}

/// The largest m the card's table takes: that of the longest length built.
pub fn largest_m() -> u32 {
    let &(d, len, ..) = TABLE.last().expect("the table has rows");
    // Every m above (len / 2)·d has more than len / 2 digits in use, which do not fit.
    (1..=(len / 2) as u32 * d).rev().find(|&m| fits(d, len, m)).expect("the longest row takes some m")
}

/// Bits of R = 2^(d·(q0 + J2)), the factor of the R-form for m.
pub fn r_bits(a: &Arith, m: u32) -> u32 {
    (layout(a.d, m).q0 + J2) as u32 * a.d
}

/// x·R mod n, R = 2^rbits.
pub fn to_r_form(x: &Integer, n: &Integer, rbits: u32) -> Integer {
    let mut y = Integer::from(x << rbits);
    y %= n;
    if y < 0 {
        y += n;
    }
    y
}

/// x·R⁻¹ mod n, R = 2^rbits (n odd).
pub fn from_r_form(x: &Integer, n: &Integer, rbits: u32) -> Integer {
    let rinv = (Integer::from(1) << rbits).invert(n).expect("R is a power of two and n is odd");
    let mut y = Integer::from(x * &rinv);
    y %= n;
    if y < 0 {
        y += n;
    }
    y
}

/// The value of a digit vector (digits may be above 2^d).
pub fn digits_to_int(z: &[u32], d: u32) -> Integer {
    let mask = (1u64 << d) - 1;
    let nbits = (z.len() + 4) * d as usize;
    let mut limbs = vec![0u64; nbits / 64 + 2];
    let put = |i: usize, dig: u64, limbs: &mut Vec<u64>| {
        let bit = i * d as usize;
        let (w, s) = (bit / 64, bit % 64);
        if w >= limbs.len() {
            limbs.resize(w + 2, 0);
        }
        limbs[w] |= dig << s;
        if s + d as usize > 64 {
            limbs[w + 1] |= dig >> (64 - s);
        }
    };
    let mut carry = 0u64;
    for (i, &x) in z.iter().enumerate() {
        let t = x as u64 + carry;
        put(i, t & mask, &mut limbs);
        carry = t >> d;
    }
    let mut i = z.len();
    while carry > 0 {
        put(i, carry & mask, &mut limbs);
        carry >>= d;
        i += 1;
    }
    Integer::from_digits(&limbs, Order::Lsf)
}

/// Canonical digits (each below 2^d) of a value 0 ≤ x < 2^(d·len), zero-padded to `len`. Panics on a value
/// outside that range.
pub fn int_to_digits(x: &Integer, d: u32, len: usize) -> Vec<u32> {
    assert!(*x >= 0 && x.significant_bits() as usize <= len * d as usize, "value does not fit {len} digits of {d} bits");
    let limbs = x.to_digits::<u64>(Order::Lsf);
    let mask = (1u64 << d) - 1;
    let mut out = vec![0u32; len];
    for (i, o) in out.iter_mut().enumerate() {
        let bit = i * d as usize;
        let (w, s) = (bit / 64, bit % 64);
        if w >= limbs.len() {
            break;
        }
        let mut v = limbs[w] >> s;
        if s + d as usize > 64 && w + 1 < limbs.len() {
            v |= limbs[w + 1] << (64 - s);
        }
        *o = (v & mask) as u32;
    }
    out
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use kt_core::family::Form;
    use rug::integer::Order;
    use rug::Integer;

    /// splitmix64, as the trial program's.
    pub(crate) struct Rng(pub u64);
    impl Rng {
        pub(crate) fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            z ^ (z >> 31)
        }
        /// A random residue modulo n.
        pub(crate) fn below(&mut self, n: &Integer) -> Integer {
            let words: Vec<u64> = (0..n.significant_bits() as usize / 64 + 2).map(|_| self.next()).collect();
            Integer::from_digits(&words, Order::Lsf) % n
        }
    }

    pub(crate) const K: u64 = 15898321815;
    /// The exponents of the trial program's three sizes: 10,000, 50,000 and 100,448 digits.
    pub(crate) const SIZES: [u32; 3] = [33178, 166096, 333645];

    pub(crate) fn form(k: u64, m: u32) -> Form {
        Form { k: Integer::from(k), m }
    }

    pub(crate) fn modulus(k: u64, m: u32) -> Integer {
        (Integer::from(k) << m) - 1u32
    }

    #[test]
    fn r_form_round_trip() {
        let mut rng = Rng(1);
        for m in SIZES {
            let a = arith_for(&form(K, m)).unwrap();
            let rbits = r_bits(&a, m);
            assert_eq!(rbits, (m / a.d + 5) * a.d);
            let n = modulus(K, m);
            let r = Integer::from(1) << rbits;
            // 1,000 residues over the three sizes (most at the smallest, where GMP is fastest).
            let count = match m { 33178 => 600, 166096 => 250, _ => 150 };
            for i in 0..count {
                let x = match i {
                    0 => Integer::new(),
                    1 => Integer::from(&n - 1u32),
                    _ => rng.below(&n),
                };
                let y = to_r_form(&x, &n, rbits);
                assert!(y >= 0 && y < n);
                if i < 20 {
                    assert_eq!(y, Integer::from(&x * &r) % &n);
                }
                assert_eq!(from_r_form(&y, &n, rbits), x);
            }
        }
    }

    #[test]
    fn digits_round_trip() {
        let mut rng = Rng(2);
        for m in SIZES {
            let a = arith_for(&form(K, m)).unwrap();
            let n = modulus(K, m);
            let used = (m / a.d) as usize + 5;
            for i in 0..20 {
                // Canonical digits of a residue.
                let x = if i == 0 { Integer::from(&n - 1u32) } else { rng.below(&n) };
                let z = int_to_digits(&x, a.d, a.len);
                assert_eq!(z.len(), a.len);
                assert!(z.iter().all(|&v| v < 1 << a.d));
                assert_eq!(digits_to_int(&z, a.d), x);
                // Digits a little above 2^d (as the card leaves them): the value is kept, and its canonical
                // digits give it back.
                let mut w = vec![0u32; a.len];
                for v in &mut w[..used] {
                    *v = (rng.next() % ((1 << a.d) + (1 << 12) + 1)) as u32;
                }
                if i == 1 {
                    w[..used].fill((1 << a.d) + (1 << 12));
                }
                let mut want = Integer::new();
                for &v in w.iter().rev() {
                    want <<= a.d;
                    want += v;
                }
                let got = digits_to_int(&w, a.d);
                assert_eq!(got, want);
                assert_eq!(digits_to_int(&int_to_digits(&got, a.d, a.len), a.d), got);
            }
        }
    }

    #[test]
    fn arith_for_known_sizes() {
        let row = |d, len, outer: &[u32], local, lwg, batch| Arith { d, len, outer: outer.to_vec(), local, lwg, batch };
        assert_eq!(arith_for(&form(800339819235, 33178)), Some(row(17, 1 << 12, &[], 12, 256, 1024)));
        assert_eq!(arith_for(&form(K, 166096)), Some(row(21, 1 << 14, &[4], 10, 64, 128)));
        assert_eq!(arith_for(&form(K, 333645)), Some(row(21, 1 << 15, &[4], 11, 128, 64)));
        // A size between two rows takes the smallest length whose digits fit; 5,000 digits the first row.
        assert_eq!(arith_for(&form(1037982114183, 16568)).map(|a| a.len), Some(1 << 12));
        assert_eq!(arith_for(&form(K, 100_000)).map(|a| a.len), Some(1 << 14));
        assert_eq!(arith_for(&form(K, 200_000)).map(|a| a.len), Some(1 << 15));
        // K just below 2^47.
        assert!(arith_for(&form((1 << 47) - 1, 33178)).is_some());
        for m in SIZES {
            let a = arith_for(&form(K, m)).unwrap();
            assert_eq!(a.outer.iter().sum::<u32>() + a.local, a.len.trailing_zeros(), "the passes make the length");
        }
    }

    #[test]
    fn arith_for_refuses() {
        // K = 2^47 (and above).
        assert_eq!(arith_for(&form(1 << 47, 33178)), None);
        assert_eq!(arith_for(&form((1 << 47) + 1, 33178)), None);
        // 3,000 digits: below the table (5,000 digits).
        assert_eq!(arith_for(&form(K, 9_930)), None);
        // Above the longest length built (2^15 at 21 bits: about 103,500 digits).
        assert_eq!(arith_for(&form(K, 400_000)), None);
        let top = (1..=400_000u32).rev().find(|&m| arith_for(&form(K, m)).is_some()).unwrap();
        assert!(top > 333645 && top < 350_000, "{top}");
    }
}
