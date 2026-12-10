//! The card's arithmetic (T45, as T49 tuned it and T50 chose it): a residue of N = K·2^m − 1 is kept as
//! unsigned digits of d bits in a zero-padded vector of a power-of-two length; the square is exact by a
//! transform modulo two 31-bit primes. With s = q0·d ≤ m (q0 = ⌊m/d⌋), e = m − s and K' = K·2^e,
//! N = K'·2^s − 1, so 2^(−s) ≡ K'. One step: T = z², the fold T = Lo + H·2^s → V = H + K'·Lo ≡ T·2^(−s), then a
//! short second step that takes the factor K' out again (J2 digits). The step computes z → z²·R⁻¹ mod N with
//! R = 2^(d·(q0 + J2)): the card works on residues times R ("R-form"), and the processor converts at the start
//! and at the end with one GMP product each. Digits are left a little above 2^d; every value stays exact and
//! nothing is negative.
//!
//! The same with three primes (T49's variant B made exact; in the table since T55, where it halves the length): the
//! product of the primes is about 2^92.6 in place of 2^61.9, so the bound of the square's coefficients
//! ([`coefficients_fit`]) no longer limits the digits at the lengths built. What limits them then is that a digit must stay
//! below the smallest prime (it goes into the transform as it is) and that the fold's sums of products of two
//! digits stay within 64 bits: d = 30 at every length, against 19 to 21 with two primes.

use kt_core::family::Form;
use rug::integer::Order;
use rug::Integer;

/// The primes of the transform: T50's two, and the third of the three-prime arithmetic (T49's variant B),
/// 51·2^25 + 1. Each is c·2^k + 1 with k ≥ 24, so each has the roots of unity of every length up to 2^24.
pub const PRIMES: [u64; 3] = [2130706433, 2013265921, 1711276033];

/// The product of the first `primes` primes: the square's coefficients must stay below it.
pub fn prime_product(primes: u32) -> u128 {
    PRIMES[..primes as usize].iter().map(|&p| p as u128).product()
}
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

/// The arithmetic of one size: the number of primes of the transform (2 or 3), digit size `d`, transform length
/// `len`, the transform's outer passes (stages each, outermost first; at most two) and the stages done in local
/// memory, the local kernel's work-group size, and the batch.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arith {
    pub primes: u32,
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

/// Settings given on the command line of `kt bench --device gpu`: each one given replaces the table's. `primes`
/// (2 or 3) chooses the rows of that many primes; `d` replaces the row's digit size where it still fits.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tuning {
    pub primes: Option<u32>,
    pub d: Option<u32>,
    pub outer: Option<Vec<u32>>,
    pub local: Option<u32>,
    pub lwg: Option<usize>,
    pub batch: Option<usize>,
    pub jw: Option<usize>,
    pub jlb: Option<usize>,
    pub jlwg: Option<usize>,
    pub jtj: Option<usize>,
}

/// The longest length the card's arithmetic is built for, and the longest these primes allow: the transform is a
/// zero-padded cyclic one of length 2^k with no weighting, so it needs a root of unity of order 2^k modulo each
/// prime, and the first prime, 127·2^24 + 1, has them up to 2^24 only (the second has them up to 2^27, the third up
/// to 2^25). A longer length needs other primes, each c·2^k + 1 with k above 24.
pub const MAX_LEN_LOG: u32 = 24;

/// The arithmetic for a form with the settings `t`: the table's row (with `t.primes`, the rows of that many
/// primes, [`rows`]), each setting given replacing the row's. An error in plain words when K or the size is out of
/// range (above the table no length fits), the digit size given does not fit, or the stages do not make the
/// length. Only `kt bench` and tests use this; the hunt takes [`arith_for`].
pub fn arith_tuned(form: &Form, t: &Tuning) -> Result<Arith, String> {
    if form.k <= 0 || form.k.is_even() || form.k.significant_bits() > K_BITS {
        return Err(format!("the card takes odd K below 2^{K_BITS}"));
    }
    if form.digits() < MIN_DIGITS {
        return Err(format!("the card takes sizes from {MIN_DIGITS} digits"));
    }
    if let Some(p) = t.primes.filter(|p| !(2..=3).contains(p)) {
        return Err(format!("the card's transform takes two or three primes, not {p}"));
    }
    let found = match t.primes {
        None => arith_for(form),
        Some(p) => rows(p).into_iter().find(|a| fits(a.primes, a.d, a.len, form.m)),
    };
    let mut a = found.ok_or_else(|| {
        let p = t.primes.unwrap_or_else(table_top_primes);
        let top = rows(p).pop().expect("the table has rows");
        let why = if top.len == 1 << MAX_LEN_LOG {
            format!(
                "2^{MAX_LEN_LOG} is the longest length whose roots of unity the first prime, 127*2^24 + 1, has: a longer one \
                 needs other primes"
            )
        } else {
            format!(
                "above it two primes leave too few bits per digit for K*2^m+1; three primes go on to length 2^{MAX_LEN_LOG} \
                 (m = {})",
                largest_m_with(3)
            )
        };
        format!(
            "m = {} does not fit the card's longest length{}, 2^{} at {} bits per digit (the largest m it takes is {}); {why}",
            form.m,
            if p == 3 { " with three primes" } else { " with two primes" },
            top.len.trailing_zeros(),
            top.d,
            largest_m_with(p)
        )
    })?;
    if let Some(d) = t.d {
        if !fits(a.primes, d, a.len, form.m) {
            let widest = (1..=32).rev().find(|&w| fits(a.primes, w, a.len, form.m)).unwrap_or(a.d);
            return Err(format!(
                "{d} bits per digit do not fit length 2^{} with {} primes at m = {} (the widest that fits is {widest})",
                a.len.trailing_zeros(),
                a.primes,
                form.m
            ));
        }
        a.d = d;
    }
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
/// LNP = 2^local + 2^local/32 words per prime (one prime per work group with an outer pass; two blocks without
/// one, both primes in the two-prime squaring `lnum` and both factors in the product; three primes have no
/// `lnum`, their squaring without an outer pass is the local kernel, one prime per group, and `foldtop`),
/// and with an outer pass the joined kernels' `invr` (one row of RR·(JW + 2) words per prime, RR = 2^outer) and
/// `foldtfwd` ((RR/2)·JW words). With two outer passes the joined kernels take the outermost; the middle pass
/// uses no local memory.
pub fn local_memory_need(a: &Arith) -> u64 {
    let lnp = (1u64 << a.local) + ((1u64 << a.local) >> 5);
    match a.outer.first() {
        None => 8 * lnp,
        Some(&r) => {
            let (rr, jw) = (1u64 << r, a.join.jw as u64);
            (4 * lnp).max(4 * u64::from(a.primes) * rr * (jw + 2)).max(4 * (rr / 2) * jw)
        }
    }
}

/// A row of the table: primes, d, length, outer passes, local stages, work group, batch.
type Row = (u32, u32, usize, &'static [u32], u32, usize, usize);

/// The card's size table, by length: T49's tuned rows (10,000, 50,000 and 100,448 digits) and T53's (200,700,
/// 388,342 and 500,000 digits), of two primes; and T55's rows of three primes at 30 bits per digit, from 2^14 to
/// 2^18 (outer passes, local stages, work group and batch measured at 60,000, 125,000, 250,000, 500,000 and
/// 1,000,000 digits; the joined kernels' settings are [`JOIN`], as in every row). [`arith_for`] says which row a
/// size takes. The longest rows are of length 2^[`MAX_LEN_LOG`].
///
/// The rows from 2^19 to 2^24 (three primes) and of 2^19 and 2^20 (two primes) are not tuned: their outer passes,
/// local stages, work group and batch were picked from a few seconds' timing of a handful of splits per length on
/// a shared card (two outer passes, the local stages at 12 or 13, the middle pass at most five stages). Their
/// digits are the widest [`fits`] allows: 30 bits with three primes, 21 with two. Two primes have no row from 2^21:
/// there the coefficients' bound leaves at most 20 bits per digit, and with so few K·2^m + 1 no longer fits
/// ([`fits_signed`]: a value after the carries, up to 2^d + len, must stay at most 2(2^d − 1)), so those sizes take
/// the three-prime rows, which hold both signs.
const TABLE: [Row; 19] = [
    (2, 17, 1 << 12, &[], 12, 256, 1024),
    (2, 21, 1 << 14, &[4], 10, 64, 128),
    (2, 21, 1 << 15, &[4], 11, 128, 64),
    (2, 21, 1 << 16, &[4], 12, 256, 32),
    (2, 21, 1 << 17, &[4], 13, 128, 16),
    (2, 21, 1 << 18, &[4, 2], 12, 128, 8),
    (2, 21, 1 << 19, &[4, 3], 12, 128, 4),
    (2, 21, 1 << 20, &[4, 4], 12, 256, 2),
    (3, 30, 1 << 14, &[3], 11, 128, 128),
    (3, 30, 1 << 15, &[4], 11, 128, 32),
    (3, 30, 1 << 16, &[4], 12, 256, 32),
    (3, 30, 1 << 17, &[4], 13, 256, 16),
    (3, 30, 1 << 18, &[4, 2], 12, 256, 4),
    (3, 30, 1 << 19, &[3, 4], 12, 256, 2),
    (3, 30, 1 << 20, &[4, 4], 12, 256, 2),
    (3, 30, 1 << 21, &[4, 4], 13, 256, 1),
    (3, 30, 1 << 22, &[4, 5], 13, 256, 1),
    (3, 30, 1 << 23, &[5, 5], 13, 256, 1),
    (3, 30, 1 << 24, &[5, 6], 13, 256, 1),
];

fn row_arith(&(primes, d, len, outer, local, lwg, batch): &Row) -> Arith {
    Arith { primes, d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN }
}

/// The rows of `primes` primes by length: the table's; with three primes, where the table has no row of three
/// primes at a length, the two-prime row's settings at that length with the digits of [`widest_d`].
pub fn rows(primes: u32) -> Vec<Arith> {
    let mut out: Vec<Arith> = TABLE.iter().filter(|r| r.0 == primes).map(row_arith).collect();
    if primes == 3 {
        for r in TABLE.iter().filter(|r| r.0 == 2) {
            if !out.iter().any(|a| a.len == r.2) {
                out.push(Arith { primes: 3, d: widest_d(3, r.2), ..row_arith(r) });
            }
        }
        out.sort_by_key(|a| a.len);
    }
    out
}

/// The widest digits `primes` primes take at length `len`: the largest d at which every m whose digits fill the
/// length fits (the bounds of [`fits`] grow with the digits in use, so the fullest m is the hardest). With two
/// primes the product of the primes limits d (22 at 2^18); with three it no longer does (it would allow 38 at
/// 2^17), the digits below the smallest prime do: 30 at every length.
pub fn widest_d(primes: u32, len: usize) -> u32 {
    let full = |d: u32| ((len / 2).saturating_sub(NK + 2) as u32) * d + d - 1;
    (1..=32).rev().find(|&d| fits(primes, d, len, full(d))).unwrap_or(0)
}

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

/// Whether the largest coefficient of a product of two residues of n digits in use, each digit up to
/// 2^d + [`DIGIT_SLACK`], stays below the product of `primes` primes: n·(2^d + DIGIT_SLACK)² < P1·…·Pk, the
/// worst case with every digit at its largest (no margin of chance: the rebuild is exact for every input that
/// keeps the digits' bound, and every step's output keeps it).
pub fn coefficients_fit(primes: u32, d: u32, n: usize) -> bool {
    let zmax = (1u128 << d) + DIGIT_SLACK as u128;
    (n as u128).checked_mul(zmax * zmax).is_some_and(|c| c < prime_product(primes))
}

/// Whether residues of size m fit a length `len` at digit size `d` with `primes` primes: the square's
/// coefficients fit the length, the rebuilt coefficients stay below the product of the primes with digits up to
/// 2^d + [`DIGIT_SLACK`] ([`coefficients_fit`]), K' fits NK digits and the second step is long enough. And the
/// words: a digit is below the smallest prime (it enters the transform as a residue), a coefficient shifted by d
/// fits 64 bits (the carries take it so), and the fold's and second step's sums, at most 2·NK + 1 products of
/// two values up to 2^d + len (a value after the two rounds of carries) fit 64 bits. With two primes at the
/// table's d these last three always hold.
pub(crate) fn fits(primes: u32, d: u32, len: usize, m: u32) -> bool {
    if !(2..=3).contains(&primes) || !(1..=32).contains(&d) {
        return false;
    }
    let l = layout(d, m);
    let zmax = (1u128 << d) + DIGIT_SLACK as u128;
    let tmax = (1u128 << d) + len as u128;
    let smallest = PRIMES[..primes as usize].iter().min().copied().unwrap_or(0) as u128;
    l.q0 > J2
        && 2 * l.n + 2 <= len
        && coefficients_fit(primes, d, l.n)
        && zmax < smallest
        && ((l.n as u128) * zmax * zmax) >> d < 1u128 << 64
        && (2 * NK as u128 + 1) * tmax * tmax < 1u128 << 64
        && K_BITS + d - 1 <= NK as u32 * d
        && J2 as u32 * d >= K_BITS + d - 1 + 5
}

/// Whether residues of size m fit as [`fits`] says and the arithmetic also holds N = K·2^m + 1 (`plus`). There
/// the fold takes 2(2^d − 1) − t in place of each value t below 2^s (2^(d+1) − t at the lowest), so a value after
/// the two rounds of carries, at most 2^d + len, must stay at most 2(2^d − 1); and the fold's sums gain the
/// products of K' with those values, up to 2^(d+1), so at most 3·NK + 1 products of two values up to 2^d + len
/// must fit 64 bits. Every row of the table holds both (`every_row_takes_plus`); without `plus`, [`fits`].
pub fn fits_signed(primes: u32, d: u32, len: usize, m: u32, plus: bool) -> bool {
    let tmax = (1u128 << d.min(32)) + len as u128;
    fits(primes, d, len, m) && (!plus || (tmax <= 2 * ((1u128 << d) - 1) && (3 * NK as u128 + 1) * tmax * tmax < 1u128 << 64))
}

/// The arithmetic for a form, or None when the card's table has no row for it (below 5,000 digits, or above
/// the longest length) or K is 2^47 or more. With two primes a size takes the smallest length whose digits fit.
/// Three primes are taken where their row (the first of the table's three-prime rows that fits) is half the length
/// of that two-prime row (T55's rule, which the timings of the rows from 2^19 to 2^24 bear out at every length),
/// and above the two-prime rows up to what the three-prime row of 2^24 holds; every other size takes its two-prime
/// row. The choice depends on m alone, so the forms of one m share a row.
pub fn arith_for(form: &Form) -> Option<Arith> {
    if form.k <= 0 || form.k.is_even() || form.k.significant_bits() > K_BITS || form.digits() < MIN_DIGITS {
        return None;
    }
    let first = |primes: u32| TABLE.iter().find(|r| r.0 == primes && fits(r.0, r.1, r.2, form.m));
    match (first(2), first(3)) {
        (Some(two), Some(three)) if 2 * three.2 == two.2 => Some(row_arith(three)),
        (Some(two), _) => Some(row_arith(two)),
        (None, three) => three.map(row_arith),
    }
}

/// The largest m the card's table takes: that of the three-prime row of the longest length, 2^24 (about 75.7
/// million digits), or of the two-prime row should that one ever hold more.
pub fn largest_m() -> u32 {
    largest_m_with(table_top_primes())
}

/// The primes of the table's row that holds the largest m.
fn table_top_primes() -> u32 {
    if largest_m_with(3) > largest_m_with(2) { 3 } else { 2 }
}

/// The largest m the rows of `primes` primes take ([`rows`]): that of the longest length built.
pub fn largest_m_with(primes: u32) -> u32 {
    largest_m_of(rows(primes).last().expect("the table has rows"))
}

fn largest_m_of(a: &Arith) -> u32 {
    // Every m above (len / 2)·d has more than len / 2 digits in use, which do not fit.
    (1..=(a.len / 2) as u32 * a.d).rev().find(|&m| fits(a.primes, a.d, a.len, m)).expect("the longest row takes some m")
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
        let row = |d, len, outer: &[u32], local, lwg, batch| Arith { primes: 2, d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN };
        assert_eq!(arith_for(&form(800339819235, 33178)), Some(row(17, 1 << 12, &[], 12, 256, 1024)));
        assert_eq!(arith_for(&form(K, 166096)), Some(row(21, 1 << 14, &[4], 10, 64, 128)));
        assert_eq!(arith_for(&form(K, 333645)), Some(row(21, 1 << 15, &[4], 11, 128, 64)));
        // A size between two rows takes the smallest length whose digits fit; 5,000 digits the first row.
        assert_eq!(arith_for(&form(1037982114183, 16568)).map(|a| a.len), Some(1 << 12));
        assert_eq!(arith_for(&form(K, 100_000)).map(|a| a.len), Some(1 << 14));
        // m = 200,000 lies in T55's band of 2^14: three primes at half the two-prime length 2^15.
        assert_eq!(arith_for(&form(K, 200_000)).map(|a| (a.primes, a.len)), Some((3, 1 << 14)));
        // K just below 2^47.
        assert!(arith_for(&form((1 << 47) - 1, 33178)).is_some());
        for m in SIZES {
            let a = arith_for(&form(K, m)).unwrap();
            assert_eq!(a.outer.iter().sum::<u32>() + a.local, a.len.trailing_zeros(), "the passes make the length");
        }
    }

    /// T53's rows: 200,700 and 388,342 digits take lengths 2^16 and 2^17 with the measured settings; 500,000
    /// digits T55's three-prime row of 2^17 (two primes would need 2^18); 103,552 digits still the 2^15 row; the
    /// first m above [`largest_m`] none. `kt bench` with no settings takes the same rows.
    #[test]
    fn arith_for_record_sizes() {
        let row = |d, len, outer: &[u32], local, lwg, batch| Arith { primes: 2, d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN };
        let rows = [
            (200_700, row(21, 1 << 16, &[4], 12, 256, 32)),
            (388_342, row(21, 1 << 17, &[4], 13, 128, 16)),
            (500_000, Arith { primes: 3, ..row(30, 1 << 17, &[4], 13, 256, 16) }),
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
        assert_eq!(TABLE.last().map(|r| r.2), Some(1 << MAX_LEN_LOG), "the longest row is the longest length built");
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
        assert_eq!(arith_tuned(&form(K, m_for(K, 700_000)), &t(&[5], 13)).map(|a| a.len), Ok(1 << 18));
        // Two outer passes: the outermost first, then the middle one.
        let a = arith_tuned(&form(K, m_for(K, 700_000)), &t(&[3, 3], 12)).unwrap();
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
            let e = arith_tuned(&form(K, m_for(K, 80_000_000)), &tuning).unwrap_err();
            assert!(e.contains("2^24") && e.contains(&largest_m().to_string()) && e.contains("roots of unity"), "{e}");
        }
        assert!(arith_tuned(&form(1 << 47, 33178), &Tuning::default()).unwrap_err().contains("2^47"));
        assert!(arith_tuned(&form(K, 9_930), &Tuning::default()).unwrap_err().contains("5000 digits"));
        // Joined kernels' columns that do not divide.
        let e = arith_tuned(&form(K, m200), &Tuning { jw: Some(48), ..t(&[4], 12) }).unwrap_err();
        assert!(e.contains("48"), "{e}");
    }

    /// Three primes through the settings (`kt bench --primes 3`): d = 30 at every length, the smallest of the
    /// lengths with a three-prime row that holds m (half the two-prime length at 500,000 digits, the same at the
    /// other sizes), with T55's measured settings from 2^14 and the two-prime row's settings at 2^12; up to about
    /// 75.7 million digits at 2^24. `--primes 2` gives the two-prime rows, up to about 3.31 million digits at 2^20.
    #[test]
    fn arith_tuned_three_primes() {
        let three = Tuning { primes: Some(3), ..Tuning::default() };
        let two_row = |len_log: u32| TABLE.iter().find(|r| r.0 == 2 && r.2 == 1 << len_log).map(row_arith).unwrap();
        let f = form(K, m_for(K, 10_000));
        assert_eq!(arith_tuned(&f, &three), Ok(Arith { primes: 3, d: 30, ..two_row(12) }), "10,000 digits");
        for (digits, len_log) in [(100_448, 15), (200_700, 16), (388_342, 17), (500_000, 17)] {
            let f = form(K, m_for(K, digits));
            let row = TABLE.iter().find(|r| r.0 == 3 && r.2 == 1 << len_log).map(row_arith).unwrap();
            assert_eq!(arith_tuned(&f, &three), Ok(row), "{digits} digits");
            let two = arith_tuned(&f, &Tuning { primes: Some(2), ..Tuning::default() }).unwrap();
            assert_eq!(two.primes, 2, "{digits} digits");
            assert_eq!(Some(two), TABLE.iter().filter(|r| r.0 == 2).find(|r| fits(2, r.1, r.2, f.m)).map(row_arith));
        }
        for len_log in 10..=MAX_LEN_LOG {
            assert_eq!(widest_d(3, 1 << len_log), 30, "2^{len_log}");
        }
        assert_eq!(widest_d(2, 1 << 18), 22);
        // Two primes: 21 bits up to 2^20, 20 at 2^21 and 2^22, 19 at 2^23 and 2^24 (the coefficients' bound).
        for (len_log, d) in [(19, 21), (20, 21), (21, 20), (22, 20), (23, 19), (24, 19)] {
            assert_eq!(widest_d(2, 1 << len_log), d, "2^{len_log}");
        }
        // 1,000,000 digits: three primes at 2^18 for the hunt (the band where the length halves), two at 2^19.
        let f = form(K, m_for(K, 1_000_000));
        assert_eq!(arith_tuned(&f, &three).map(|a| (a.d, a.len)), Ok((30, 1 << 18)));
        assert_eq!(arith_for(&f).map(|a| (a.primes, a.len)), Some((3, 1 << 18)));
        assert_eq!(arith_tuned(&f, &Tuning { primes: Some(2), ..Tuning::default() }).map(|a| (a.d, a.len)), Ok((21, 1 << 19)));
        // Above the two-prime rows (3.31 million digits): three primes alone, with or without --primes 3.
        let f = form(K, m_for(K, 4_000_000));
        assert_eq!(arith_for(&f).map(|a| (a.primes, a.len)), Some((3, 1 << 20)));
        assert!(arith_tuned(&f, &Tuning { primes: Some(2), ..Tuning::default() }).unwrap_err().contains("2^24"));
        let top = largest_m_with(3);
        assert!(top > m_for(K, 75_700_000) && top < m_for(K, 75_800_000), "{top}");
        assert_eq!(largest_m_with(3), largest_m());
        assert!(largest_m_with(2) > m_for(K, 3_314_000) && largest_m_with(2) < m_for(K, 3_315_000));
        assert!(arith_tuned(&form(K, top), &three).is_ok());
        let e = arith_tuned(&form(K, top + 1), &three).unwrap_err();
        assert!(e.contains("2^24") && e.contains("30 bits") && e.contains("three primes") && e.contains(&top.to_string()), "{e}");
        // The joined kernels' rebuild holds one row per prime: 4·3·64·66 bytes at an outer radix of 64.
        let wide = Tuning { outer: Some(vec![6]), local: Some(11), ..three.clone() };
        assert_eq!(local_memory_need(&arith_tuned(&form(K, m_for(K, 500_000)), &wide).unwrap()), 50_688);
        // Four primes, or one: refused.
        for p in [4, 1] {
            let e = arith_tuned(&form(K, SIZES[0]), &Tuning { primes: Some(p), ..Tuning::default() }).unwrap_err();
            assert!(e.contains("two or three primes"), "{e}");
        }
    }

    /// The bound: a digit size one bit above the widest that fits is refused. With three primes at 500,000 digits
    /// (length 2^17) 30 bits fit and 31 do not (a digit would pass the smallest prime); with two primes at 2^18,
    /// 22 fit and 23 do not (the square's coefficients would pass the product of the two primes). The product of
    /// three primes alone would take 38 bits at 2^16 digits in use, not 39.
    #[test]
    fn digit_size_one_bit_too_wide_is_refused() {
        let t = |p, d| Tuning { primes: Some(p), d: Some(d), ..Tuning::default() };
        let f = form(K, m_for(K, 500_000));
        assert_eq!(arith_tuned(&f, &t(3, 30)).map(|a| (a.d, a.len)), Ok((30, 1 << 17)));
        let e = arith_tuned(&f, &t(3, 31)).unwrap_err();
        assert!(e.contains("31 bits per digit") && e.contains("2^17") && e.contains("the widest that fits is 30"), "{e}");
        assert_eq!(arith_tuned(&f, &t(2, 22)).map(|a| (a.d, a.len)), Ok((22, 1 << 18)));
        let e = arith_tuned(&f, &t(2, 23)).unwrap_err();
        assert!(e.contains("23 bits per digit") && e.contains("the widest that fits is 22"), "{e}");
        assert!(!coefficients_fit(2, 23, layout(23, f.m).n) && coefficients_fit(2, 22, layout(22, f.m).n));
        assert!(coefficients_fit(3, 38, 1 << 16) && !coefficients_fit(3, 39, 1 << 16));
        assert!(coefficients_fit(3, 30, 1 << 17));
    }

    /// Every row of the table, of two primes and of three, holds N = K·2^m + 1 up to its largest m (the extra
    /// bounds of [`fits_signed`] do not depend on m); 16 bits per digit at length 2^17 hold K·2^m − 1 but not
    /// K·2^m + 1 (a value after the carries could pass 2(2^16 − 1)). Two primes at 2^21, whose widest digits are
    /// 20 bits, hold K·2^m − 1 but not K·2^m + 1: why the two-prime rows stop at 2^20.
    #[test]
    fn every_row_takes_plus() {
        for a in rows(2).into_iter().chain(rows(3)) {
            let top = largest_m_of(&a);
            assert!(fits_signed(a.primes, a.d, a.len, top, true), "{a:?} at m = {top}");
            assert!(fits_signed(a.primes, a.d, a.len, top, false));
        }
        assert!(fits_signed(2, 16, 1 << 17, 16_000, false) && !fits_signed(2, 16, 1 << 17, 16_000, true));
        let m21 = largest_m_of(&Arith { d: 20, len: 1 << 21, ..row_arith(&TABLE[0]) });
        assert!(fits_signed(2, 20, 1 << 21, m21, false) && !fits_signed(2, 20, 1 << 21, m21, true));
        assert!(rows(2).iter().all(|a| a.len <= 1 << 20));
    }

    /// Every row, the new ones of 2^19 to 2^24 among them, is one the card can run: its passes make the length
    /// (at most two outer passes, at most 13 local stages, the joined kernels' columns dividing), its kernels' local
    /// memory is within 48 KB (the card measured has 48 KB, and every row before 2^19 needs 33,792 bytes at most),
    /// its digits are the widest [`fits`] allows at its length (the two-prime rows below 2^19 keep T49's and T53's
    /// narrower digits), it holds both signs at its smallest and
    /// largest m, and its smallest m is the first above the row before it of the same primes.
    #[test]
    fn every_row_is_sound() {
        for p in [2, 3] {
            let mut below = 0;
            for a in rows(p) {
                let len_log = a.len.trailing_zeros();
                assert!(a.outer.len() <= 2 && a.local <= 13 && a.outer.iter().sum::<u32>() + a.local == len_log, "{a:?}");
                if let Some(&r) = a.outer.first() {
                    assert!((a.len >> r).is_multiple_of(a.join.jw), "{a:?}");
                }
                assert!(local_memory_need(&a) <= 49_152, "{a:?}: {} bytes", local_memory_need(&a));
                assert!(a.d == widest_d(p, a.len) || (p == 2 && a.len < 1 << 19), "{a:?}");
                let top = largest_m_of(&a);
                let first = (below + 1..=top).find(|&m| fits(p, a.d, a.len, m)).expect("the row takes some m");
                assert!(a.len == 1 << 12 || first == below + 1, "{a:?}: m from {first}, the row before ends at {below}");
                for m in [first, top] {
                    assert!(fits_signed(p, a.d, a.len, m, false) && fits_signed(p, a.d, a.len, m, true), "{a:?} at m = {m}");
                }
                below = top;
            }
        }
        assert!((PRIMES[0] - 1).trailing_zeros() == MAX_LEN_LOG, "the first prime's roots end the table");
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
        assert_eq!(need(m_for(K, 700_000), &[6], 12, 64), 33_792);
        // Two outer passes: the joined kernels take the outermost (radix 8); the middle pass needs none.
        assert_eq!(need(m_for(K, 700_000), &[3, 3], 12, 64), 4 * (4096 + 128));
        assert_eq!(need(m_for(K, 700_000), &[6, 1], 11, 64), 33_792);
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
        // Above the longest length built (2^24 at 30 bits with three primes: about 75.7 million digits).
        assert_eq!(arith_for(&form(K, 300_000_000)), None);
        let top = largest_m();
        assert!(arith_for(&form(K, top)).is_some() && arith_for(&form(K, top + 1)).is_none());
        assert!(top > m_for(K, 75_700_000) && top < m_for(K, 75_800_000), "{top}");
    }

    /// The largest m of the table's row of `primes` primes at length `len`.
    fn limit(primes: u32, len: usize) -> u32 {
        largest_m_of(&TABLE.iter().filter(|r| r.0 == primes && r.2 == len).map(row_arith).next().expect("a row"))
    }

    /// T55's bands: from the first m two primes no longer hold at length 2^k (k = 14 to 19) to the last m three
    /// primes hold at 2^k, the table takes the three-prime row of 2^k in place of the two-prime row of 2^(k+1);
    /// above the two-prime rows (2^20), the three-prime rows of 2^20 to 2^24 alone, each up to its last m; one m
    /// outside each band, the two-prime row (or above 2^24 none). Below 2^14 (where three primes would need 2^13, not
    /// measured) two primes throughout. The rows of T49, T53 and T55 are unchanged, and `--primes 2` still gives the
    /// two-prime rows inside the bands.
    #[test]
    fn three_prime_bands() {
        let at = |m: u32| arith_for(&form(K, m));
        let two = Tuning { primes: Some(2), ..Tuning::default() };
        let measured: [(u32, &[u32], u32, usize, usize); 11] = [
            (14, &[3], 11, 128, 128),
            (15, &[4], 11, 128, 32),
            (16, &[4], 12, 256, 32),
            (17, &[4], 13, 256, 16),
            (18, &[4, 2], 12, 256, 4),
            (19, &[3, 4], 12, 256, 2),
            (20, &[4, 4], 12, 256, 2),
            (21, &[4, 4], 13, 256, 1),
            (22, &[4, 5], 13, 256, 1),
            (23, &[5, 5], 13, 256, 1),
            (24, &[5, 6], 13, 256, 1),
        ];
        let row3 = |len_log: u32| {
            let &(_, outer, local, lwg, batch) = measured.iter().find(|r| r.0 == len_log).expect("a measured row");
            Arith { primes: 3, d: 30, len: 1 << len_log, outer: outer.to_vec(), local, lwg, batch, join: JOIN }
        };
        let row2 = |len: usize| TABLE.iter().find(|r| r.0 == 2 && r.2 == len).map(row_arith).expect("a two-prime row");
        let digits = |m: u32| form(K, m).digits();
        for len_log in 14..=19u32 {
            let len = 1usize << len_log;
            let (lo, hi) = (limit(2, len) + 1, limit(3, len));
            assert!(lo < hi, "2^{len_log}: a band");
            println!("2^{len_log}: three primes from {} to {} digits (m = {lo} to {hi})", digits(lo), digits(hi));
            assert_eq!(at(lo - 1), Some(row2(len)), "2^{len_log}: just below the band");
            for m in [lo, (lo + hi) / 2, hi] {
                assert_eq!(at(m), Some(row3(len_log)), "2^{len_log}: m = {m} inside the band");
                assert_eq!(arith_tuned(&form(K, m), &two), Ok(row2(2 * len)), "--primes 2 at m = {m}");
            }
            assert_eq!(at(hi + 1), Some(row2(2 * len)), "2^{len_log}: just above the band");
        }
        // Above the two-prime rows: three primes alone, from the first m two primes do not hold at 2^20.
        let lo = largest_m_with(2) + 1;
        assert_eq!(lo - 1, limit(2, 1 << 20));
        assert_eq!(at(lo - 1), Some(row2(1 << 20)));
        assert_eq!(at(lo), Some(row3(20)));
        for len_log in 20..=MAX_LEN_LOG {
            let hi = limit(3, 1 << len_log);
            println!("2^{len_log}: three primes up to {} digits (m = {hi})", digits(hi));
            assert_eq!(at(hi), Some(row3(len_log)), "2^{len_log}: the last m");
            assert_eq!(at(hi + 1), (len_log < MAX_LEN_LOG).then(|| row3(len_log + 1)), "2^{len_log}: the next m");
        }
        assert_eq!(largest_m(), limit(3, 1 << MAX_LEN_LOG));
        // Below the bands: three primes would need 2^13, which has no row; two primes from 5,000 digits up.
        for m in [16_700, limit(2, 1 << 12), limit(2, 1 << 12) + 1, limit(2, 1 << 14)] {
            assert_eq!(at(m).map(|a| a.primes), Some(2), "m = {m}");
        }
        // The two-prime rows bit for bit (T49's and T53's, then the two rows of 2^19 and 2^20).
        let old = [
            (17, 1 << 12, &[][..], 12, 256, 1024),
            (21, 1 << 14, &[4][..], 10, 64, 128),
            (21, 1 << 15, &[4][..], 11, 128, 64),
            (21, 1 << 16, &[4][..], 12, 256, 32),
            (21, 1 << 17, &[4][..], 13, 128, 16),
            (21, 1 << 18, &[4, 2][..], 12, 128, 8),
            (21, 1 << 19, &[4, 3][..], 12, 128, 4),
            (21, 1 << 20, &[4, 4][..], 12, 256, 2),
        ];
        let want: Vec<Arith> = old
            .iter()
            .map(|&(d, len, outer, local, lwg, batch)| Arith { primes: 2, d, len, outer: outer.to_vec(), local, lwg, batch, join: JOIN })
            .collect();
        assert_eq!(rows(2), want);
        assert_eq!(rows(3).iter().filter(|a| a.len >= 1 << 14).cloned().collect::<Vec<_>>(), (14..=24).map(row3).collect::<Vec<_>>());
    }
}
