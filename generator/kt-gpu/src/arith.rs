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
/// each, outermost first; at most two) and the stages done in local memory, the local kernel's work-group size,
/// and the batch.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arith {
    pub d: u32,
    pub len: usize,
    pub outer: Vec<u32>,
    pub local: u32,
    pub lwg: usize,
    pub batch: usize,
    /// The joined kernels' settings.
    pub join: Join,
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
        self.join
    }
}

/// Settings given on the command line of `kt bench --device gpu`: each one given replaces the table's.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tuning {
    pub outer: Option<Vec<u32>>,
    pub local: Option<u32>,
    pub lwg: Option<usize>,
    pub batch: Option<usize>,
    pub jw: Option<usize>,
    pub jlb: Option<usize>,
    pub jlwg: Option<usize>,
    pub jtj: Option<usize>,
}

/// The longest length the card's arithmetic is built for.
pub const MAX_LEN_LOG: u32 = 18;

/// The arithmetic for a form with the settings `t`: the table's row, each setting given replacing the row's. An
/// error in plain words when K or the size is out of range (above the table no length fits) or the stages do not
/// make the length. Only `kt bench` uses this; the hunt takes [`arith_for`].
pub fn arith_tuned(form: &Form, t: &Tuning) -> Result<Arith, String> {
    if form.k <= 0 || form.k.is_even() || form.k.significant_bits() > K_BITS {
        return Err(format!("the card takes odd K below 2^{K_BITS}"));
    }
    if form.digits() < MIN_DIGITS {
        return Err(format!("the card takes sizes from {MIN_DIGITS} digits"));
    }
    let mut a = arith_for(form).ok_or_else(|| {
        format!(
            "m = {} does not fit the card's longest length, 2^{MAX_LEN_LOG} at 21 bits per digit (the largest m it takes is {})",
            form.m,
            largest_m()
        )
    })?;
    if let Some(o) = &t.outer {
        a.outer = o.clone();
    }
    a.local = t.local.unwrap_or(a.local);
    a.lwg = t.lwg.unwrap_or(a.lwg);
    a.batch = t.batch.unwrap_or(a.batch);
    let j = &mut a.join;
    j.jw = t.jw.unwrap_or(j.jw);
    j.jlb = t.jlb.unwrap_or(j.jlb);
    j.jlwg = t.jlwg.unwrap_or(j.jlwg);
    j.jtj = t.jtj.unwrap_or(j.jtj);
    let len_log = a.len.trailing_zeros();
    if a.outer.len() > 2 {
        return Err(format!("outer passes {:?}: the card takes at most two outer passes", a.outer));
    }
    if a.outer.iter().sum::<u32>() + a.local != len_log || a.outer.contains(&0) {
        return Err(format!(
            "outer passes {:?} and {} local stages do not make length 2^{len_log} (they must add up to {len_log})",
            a.outer, a.local
        ));
    }
    if a.lwg == 0 || a.batch == 0 {
        return Err("the work group and the batch must be at least 1".into());
    }
    if let Some(&r) = a.outer.first() {
        let (j, cols) = (a.join, a.len >> r);
        if j.jw == 0 || j.jlb == 0 || j.jtj == 0 || j.jlwg == 0 || !cols.is_multiple_of(j.jw) || !j.jw.is_multiple_of(j.jlb) || !j.jw.is_multiple_of(j.jtj) {
            return Err(format!(
                "the joined kernels' columns do not fit: --jw {} must divide the {cols} columns, and --jlb {} and --jtj {} must divide --jw",
                j.jw, j.jlb, j.jtj
            ));
        }
    }
    Ok(a)
}

/// The largest local memory a kernel of the arithmetic `a` declares, in bytes: the local kernel's block of
/// LNP = 2^local + 2^local/32 words per prime (one prime per work group with an outer pass, both without one;
/// the product's local kernel holds one block too),
/// and with an outer pass the joined kernels' `invr` (two rows of RR·(JW + 2) words, RR = 2^outer) and
/// `foldtfwd` ((RR/2)·JW words). With two outer passes the joined kernels take the outermost; the middle pass
/// uses no local memory.
pub fn local_memory_need(a: &Arith) -> u64 {
    let lnp = (1u64 << a.local) + ((1u64 << a.local) >> 5);
    match a.outer.first() {
        None => 8 * lnp,
        Some(&r) => {
            let (rr, jw) = (1u64 << r, a.join.jw as u64);
            (4 * lnp).max(8 * rr * (jw + 2)).max(4 * (rr / 2) * jw)
        }
    }
}

/// A row of the table: d, length, outer passes, local stages, work group, batch.
type Row = (u32, usize, &'static [u32], u32, usize, usize);

/// The card's size table, by length: T49's tuned rows (10,000, 50,000 and 100,448 digits) and T53's (200,700,
/// 388,342 and 500,000 digits). The longest row is of length 2^[`MAX_LEN_LOG`].
const TABLE: [Row; 6] = [
    (17, 1 << 12, &[], 12, 256, 1024),
    (21, 1 << 14, &[4], 10, 64, 128),
    (21, 1 << 15, &[4], 11, 128, 64),
    (21, 1 << 16, &[4], 12, 256, 32),
    (21, 1 << 17, &[4], 13, 128, 16),
    (21, 1 << 18, &[4, 2], 12, 128, 8),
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
        join: JOIN,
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
        let row = |d, len, outer: &[u32], local, lwg, batch| Arith { d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN };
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

    /// T53's rows: 200,700, 388,342 and 500,000 digits take lengths 2^16, 2^17 and 2^18 with the measured
    /// settings; 103,552 digits still the 2^15 row; the first m above [`largest_m`] none. `kt bench` with no
    /// settings takes the same rows.
    #[test]
    fn arith_for_record_sizes() {
        let row = |d, len, outer: &[u32], local, lwg, batch| Arith { d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN };
        let rows = [
            (200_700, row(21, 1 << 16, &[4], 12, 256, 32)),
            (388_342, row(21, 1 << 17, &[4], 13, 128, 16)),
            (500_000, row(21, 1 << 18, &[4, 2], 12, 128, 8)),
        ];
        for (digits, want) in rows {
            let f = form(K, m_for(K, digits));
            assert_eq!(arith_for(&f), Some(want.clone()), "{digits} digits");
            assert_eq!(arith_tuned(&f, &Tuning::default()), Ok(want), "{digits} digits, kt bench without settings");
        }
        assert_eq!(arith_for(&form(K, m_for(K, 103_552))).map(|a| a.len), Some(1 << 15));
        let top = largest_m();
        assert_eq!(arith_for(&form(K, top)).map(|a| a.len), Some(1 << MAX_LEN_LOG));
        assert_eq!(arith_for(&form(K, top + 1)), None);
        assert_eq!(TABLE.last().map(|r| r.1), Some(1 << MAX_LEN_LOG), "the longest row is the longest length built");
    }

    /// The smallest m whose K·2^m − 1 has at least `digits` decimal digits.
    fn m_for(k: u64, digits: u64) -> u32 {
        let guess = ((digits as f64 - (k as f64).log10()) / std::f64::consts::LOG10_2) as u32;
        (guess.saturating_sub(10)..).find(|&m| form(k, m).digits() >= digits).unwrap()
    }

    #[test]
    fn arith_tuned_settings() {
        let t = |outer: &[u32], local| Tuning { outer: Some(outer.to_vec()), local: Some(local), ..Tuning::default() };
        // Without settings, the table's rows.
        for m in SIZES {
            let f = form(K, m);
            assert_eq!(arith_tuned(&f, &Tuning::default()), Ok(arith_for(&f).unwrap()), "m = {m}");
        }
        // A given setting replaces the row's, the others stay.
        let a = arith_tuned(&form(K, SIZES[2]), &Tuning { batch: Some(8), jw: Some(32), ..Tuning::default() }).unwrap();
        assert_eq!((a.batch, a.join.jw, a.join.jlb, a.lwg), (8, 32, 8, 128));
        // Stages given in place of the row's, at T53's rows.
        let m200 = m_for(K, 200_700);
        let a = arith_tuned(&form(K, m200), &t(&[2, 2], 12)).unwrap();
        assert_eq!((a.d, a.len, a.outer.clone(), a.local, a.lwg, a.batch), (21, 1 << 16, vec![2, 2], 12, 256, 32));
        assert_eq!(a.join, arith_for(&form(K, SIZES[2])).unwrap().join);
        assert_eq!(arith_tuned(&form(K, m_for(K, 388_342)), &t(&[5], 12)).map(|a| a.len), Ok(1 << 17));
        assert_eq!(arith_tuned(&form(K, m_for(K, 500_000)), &t(&[5], 13)).map(|a| a.len), Ok(1 << 18));
        // Two outer passes: the outermost first, then the middle one.
        let a = arith_tuned(&form(K, m_for(K, 500_000)), &t(&[3, 3], 12)).unwrap();
        assert_eq!((a.len, a.outer.clone(), a.local), (1 << 18, vec![3, 3], 12));
        let a = arith_tuned(&form(K, m_for(K, 388_342)), &t(&[3, 2], 12)).unwrap();
        assert_eq!((a.len, a.outer.clone(), a.local), (1 << 17, vec![3, 2], 12));
        // Stages that do not make the length, more than two outer passes, above the table (no length fits, with
        // settings or without), K or size out of range: plain errors.
        let e = arith_tuned(&form(K, m200), &t(&[4], 11)).unwrap_err();
        assert!(e.contains("[4]") && e.contains("11 local stages") && e.contains("2^16"), "{e}");
        let e = arith_tuned(&form(K, m200), &t(&[2, 2, 2], 10)).unwrap_err();
        assert!(e.contains("[2, 2, 2]") && e.contains("at most two outer passes"), "{e}");
        let e = arith_tuned(&form(K, m200), &t(&[3, 2], 12)).unwrap_err();
        assert!(e.contains("[3, 2]") && e.contains("12 local stages") && e.contains("2^16"), "{e}");
        let e = arith_tuned(&form(K, m200), &t(&[3, 0], 13)).unwrap_err();
        assert!(e.contains("[3, 0]"), "{e}");
        for tuning in [t(&[5], 13), Tuning::default()] {
            let e = arith_tuned(&form(K, m_for(K, 900_000)), &tuning).unwrap_err();
            assert!(e.contains("2^18") && e.contains(&largest_m().to_string()), "{e}");
        }
        assert!(arith_tuned(&form(1 << 47, 33178), &Tuning::default()).unwrap_err().contains("2^47"));
        assert!(arith_tuned(&form(K, 9_930), &Tuning::default()).unwrap_err().contains("5000 digits"));
        // Joined kernels' columns that do not divide.
        let e = arith_tuned(&form(K, m200), &Tuning { jw: Some(48), ..t(&[4], 12) }).unwrap_err();
        assert!(e.contains("48"), "{e}");
    }

    #[test]
    fn local_memory_needs() {
        let need = |m: u32, outer: &[u32], local, jw| {
            let t = Tuning { outer: Some(outer.to_vec()), local: Some(local), jw: Some(jw), ..Tuning::default() };
            local_memory_need(&arith_tuned(&form(K, m), &t).unwrap())
        };
        // The local kernel at 13 stages (one prime per group): 4·(8192 + 256).
        assert_eq!(need(m_for(K, 388_342), &[4], 13, 64), 33_792);
        // invr at an outer radix of 64: 8·64·(64 + 2).
        assert_eq!(need(m_for(K, 500_000), &[6], 12, 64), 33_792);
        // Two outer passes: the joined kernels take the outermost (radix 8); the middle pass needs none.
        assert_eq!(need(m_for(K, 500_000), &[3, 3], 12, 64), 4 * (4096 + 128));
        assert_eq!(need(m_for(K, 500_000), &[6, 1], 11, 64), 33_792);
        // Without an outer pass the local kernel holds both primes: 8·(4096 + 128).
        assert_eq!(local_memory_need(&arith_for(&form(800339819235, 33178)).unwrap()), 33_792);
        // Today's rows.
        assert_eq!(local_memory_need(&arith_for(&form(K, SIZES[2])).unwrap()), 8 * 16 * 66);
    }

    #[test]
    fn arith_for_refuses() {
        // K = 2^47 (and above).
        assert_eq!(arith_for(&form(1 << 47, 33178)), None);
        assert_eq!(arith_for(&form((1 << 47) + 1, 33178)), None);
        // 3,000 digits: below the table (5,000 digits).
        assert_eq!(arith_for(&form(K, 9_930)), None);
        // Above the longest length built (2^18 at 21 bits: about 828,500 digits).
        assert_eq!(arith_for(&form(K, 3_000_000)), None);
        let top = largest_m();
        assert!(arith_for(&form(K, top)).is_some() && arith_for(&form(K, top + 1)).is_none());
        assert!(top > m_for(K, 800_000) && top < m_for(K, 850_000), "{top}");
    }
}
