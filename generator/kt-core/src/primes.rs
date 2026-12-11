//! Segmented prime generators (u64).
//!
//! * [`PrimeChunks`]: every prime of a range. Odd-only segmented sieve of Eratosthenes.
//! * [`Progression`]: only the primes p ≡ 1 (mod M) of a range, for the sieves whose factor law admits no other
//!   prime. It sieves the k of p = k·M + 1: an odd prime s ∤ M divides k·M + 1 exactly when k ≡ −M⁻¹ (mod s), so
//!   each base prime strikes one class of k, from the first k with k·M + 1 >= s² (a composite k·M + 1 has a prime
//!   factor s <= its square root, and that s is prime to M). The slots to sieve fall from (hi − lo)/2 odd numbers
//!   to (hi − lo)/M values of k.
//!
//! **Base primes and memory.** Both need the odd primes up to sqrt(hi) ([`BasePrimes`]). Those up to
//! [`BASE_CACHE`] = 2^26 are kept as a list of 4-byte numbers (at most 3.9 million, 16 MB); those above as half
//! the gap to the previous prime, one byte each (a gap below 2^32 is far below 510), so the primes up to 2^31 (the
//! base of a bound of 2^62) take about 101 MB more. One list serves every worker and every later call in the process
//! ([`BasePrimes::shared`]: the largest built so far is kept). Where the large ones are in use, a segment covers
//! 2^23 odd numbers (8 MB per worker) or 2^23 values of k, so that the walk over the large primes, each of which
//! hits a segment at most a few times, is spread over many numbers; below that, segments of 1 MB stay in cache.
//! A [`Progression`] also keeps the class of each prime up to 2^26 (8 bytes each, at most 31 MB) and works out the
//! class of a larger one when it meets it, from the inverse of s modulo M (cheap: M is a power of 2 times a small
//! odd number). So the generation of primes up to 2^62 needs about 150 MB shared plus 8 MB per worker, whatever the
//! range. Above [`SIEVE_LIMIT`] = 2^62 the sieves refuse a bound: their modular arithmetic (Montgomery form, and
//! sums of two residues) needs primes below 2^63, with room.

use std::sync::{Arc, Mutex, OnceLock};

/// Odd numbers covered by one sieve segment (one byte each, 1 MiB, fits in L2 cache).
const SEG_ODDS: u64 = 1 << 20;
/// Odd numbers (bytes) of one segment when base primes above [`BASE_CACHE`] are in use.
const BIG_SEG: u64 = 1 << 23;
/// A chunk is closed once it holds at least this many primes.
const CHUNK_PRIMES: usize = 1 << 20;

/// Base primes up to this are kept as 4-byte numbers; those above as one-byte half-gaps.
pub const BASE_CACHE: u64 = 1 << 26;
/// The deepest sieve bound taken (see the module notes).
pub const SIEVE_LIMIT: u64 = 1 << 62;

/// Whether a sieve below `hi` needs base primes above [`BASE_CACHE`] (and so uses the large segments).
pub fn uses_large_base(hi: u64) -> bool {
    hi > 2 && isqrt(hi - 1) > BASE_CACHE
}

/// Largest r with r*r <= n.
pub(crate) fn isqrt(n: u64) -> u64 {
    let mut r = (n as f64).sqrt() as u64;
    while r.checked_mul(r).is_none_or(|x| x > n) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).is_some_and(|x| x <= n) {
        r += 1;
    }
    r
}

/// All primes <= limit (plain sieve), for small limits only.
fn small_primes_plain(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut composite = vec![false; n + 1];
    let mut out = Vec::new();
    for i in 2..=n {
        if !composite[i] {
            out.push(i as u64);
            let mut j = i * i;
            while j <= n {
                composite[j] = true;
                j += i;
            }
        }
    }
    out
}

/// The odd primes <= limit (< 2^32): a plain sieve up to 2^16, above that the segmented generator itself (whose own
/// base primes are then below 2^16), so no array of `limit` bytes is built.
fn odd_base_primes(limit: u64) -> Vec<u32> {
    assert!(limit < 1 << 32, "base primes must fit 32 bits");
    if limit <= 1 << 16 {
        return small_primes_plain(limit).into_iter().filter(|&p| p > 2).map(|p| p as u32).collect();
    }
    let mut out = Vec::new();
    for chunk in PrimeChunks::new(3, limit + 1) {
        out.extend(chunk.into_iter().map(|p| p as u32));
    }
    out
}

/// The odd primes up to a limit (below 2^32): those up to a cache bound as numbers, the rest as half-gaps.
#[derive(Debug)]
pub struct BasePrimes {
    limit: u64,
    small: Vec<u32>,
    /// The last odd prime of `small` (1 when there is none): the start of the half-gaps.
    last_small: u64,
    gaps: Vec<u8>,
}

impl BasePrimes {
    /// The odd primes up to `limit` with the default cache bound [`BASE_CACHE`].
    pub fn new(limit: u64) -> BasePrimes {
        BasePrimes::with_cache(limit, BASE_CACHE)
    }

    /// The odd primes up to `limit`, those up to `cache` as numbers.
    pub fn with_cache(limit: u64, cache: u64) -> BasePrimes {
        assert!(limit < 1 << 32, "base primes must fit 32 bits");
        let c = limit.min(cache);
        let small = odd_base_primes(c);
        let last_small = small.last().map_or(1, |&p| u64::from(p));
        let mut gaps = Vec::new();
        if limit > c {
            let mut prev = last_small;
            for chunk in PrimeChunks::new(c + 1, limit + 1) {
                for p in chunk.into_iter().filter(|&p| p > 2) {
                    gaps.push(u8::try_from((p - prev) / 2).expect("a prime gap below 2^32 is below 510"));
                    prev = p;
                }
            }
        }
        BasePrimes { limit, small, last_small, gaps }
    }

    /// The odd primes up to at least `limit`, shared: the largest list built so far in the process is kept and
    /// handed out again while it reaches far enough (small limits are built afresh, cheaply).
    pub fn shared(limit: u64) -> Arc<BasePrimes> {
        if limit <= 1 << 16 {
            return Arc::new(BasePrimes::new(limit));
        }
        static KEPT: OnceLock<Mutex<Option<Arc<BasePrimes>>>> = OnceLock::new();
        let mut kept = KEPT.get_or_init(|| Mutex::new(None)).lock().unwrap_or_else(|e| e.into_inner());
        if let Some(b) = kept.as_ref().filter(|b| b.limit >= limit) {
            return b.clone();
        }
        let b = Arc::new(BasePrimes::new(limit));
        *kept = Some(b.clone());
        b
    }

    /// The bound the list reaches.
    pub fn limit(&self) -> u64 {
        self.limit
    }

    /// Bytes held.
    pub fn bytes(&self) -> usize {
        self.small.len() * 4 + self.gaps.len()
    }

    /// The primes above the cache bound, increasing.
    fn large(&self) -> impl Iterator<Item = u64> + '_ {
        let mut p = self.last_small;
        self.gaps.iter().map(move |&g| {
            p += 2 * u64::from(g);
            p
        })
    }

    /// Whether primes above the cache bound are needed below `root` (the square root of the sieve's bound).
    fn needs_large(&self, root: u64) -> bool {
        !self.gaps.is_empty() && root > self.last_small
    }

    /// Calls `f` on every odd prime of the list, increasing.
    pub fn for_each(&self, mut f: impl FnMut(u64)) {
        for &p in &self.small {
            f(u64::from(p));
        }
        for p in self.large() {
            f(p);
        }
    }
}

/// Primes in [lo, hi), any hi <= 2^63.
pub fn primes_in(lo: u64, hi: u64) -> Vec<u64> {
    PrimeChunks::new(lo, hi).flatten().collect()
}

/// Iterator of chunks of primes covering [lo, hi), each about 2^20 primes long (the last may be shorter).
pub struct PrimeChunks {
    /// Next number not yet sieved.
    next_lo: u64,
    hi: u64,
    /// Odd primes up to sqrt(hi) at least.
    base: Arc<BasePrimes>,
    seg_odds: u64,
    seg: Vec<u8>,
}

impl PrimeChunks {
    pub fn new(lo: u64, hi: u64) -> Self {
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        let base = if hi > 2 && lo < hi { BasePrimes::shared(isqrt(hi - 1)) } else { Arc::new(BasePrimes::new(0)) };
        PrimeChunks::with_base(lo, hi, base)
    }

    /// The generator with these base primes (which must reach sqrt(hi)).
    pub fn with_base(lo: u64, hi: u64, base: Arc<BasePrimes>) -> Self {
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        assert!(lo >= hi || hi <= 2 || base.limit >= isqrt(hi - 1), "the base primes must reach the square root of hi");
        let seg_odds = if hi > 2 && base.needs_large(isqrt(hi - 1)) { BIG_SEG } else { SEG_ODDS };
        PrimeChunks { next_lo: lo, hi, base, seg_odds, seg: Vec::new() }
    }

    /// Sieve the odd numbers of [first, first + 2·seg_odds) cut at hi (first is odd); append primes to out.
    fn sieve_segment(&mut self, first: u64, out: &mut Vec<u64>) -> u64 {
        let end = first.saturating_add(2 * self.seg_odds).min(self.hi); // exclusive
        let count = (end - first).div_ceil(2) as usize; // odd numbers first, first+2, ... < end
        if self.seg.len() < count {
            self.seg.resize(count, 0);
        }
        let seg = &mut self.seg[..count];
        seg.fill(1);
        let mut strike = |p: u64| -> bool {
            let p2 = p * p;
            if p2 >= end {
                return false;
            }
            // First odd multiple of p that is >= max(p*p, first).
            let mut m = if p2 >= first { p2 } else { first.div_ceil(p) * p };
            if m % 2 == 0 {
                m += p;
            }
            let mut idx = ((m - first) / 2) as usize;
            while idx < count {
                seg[idx] = 0;
                idx += p as usize;
            }
            true
        };
        let mut more = true;
        for &p in &self.base.small {
            if !strike(u64::from(p)) {
                more = false;
                break;
            }
        }
        if more {
            for p in self.base.large() {
                if !strike(p) {
                    break;
                }
            }
        }
        for (i, &b) in seg.iter().enumerate() {
            if b != 0 {
                out.push(first + 2 * i as u64);
            }
        }
        end
    }
}

impl Iterator for PrimeChunks {
    type Item = Vec<u64>;

    fn next(&mut self) -> Option<Vec<u64>> {
        let mut out = Vec::new();
        while self.next_lo < self.hi && out.len() < CHUNK_PRIMES {
            let mut lo = self.next_lo;
            if lo <= 2 {
                if self.hi > 2 {
                    out.push(2);
                }
                lo = 3;
            }
            if lo >= self.hi {
                self.next_lo = self.hi;
                break;
            }
            let first = lo | 1; // odd numbers only; 3 is odd, an even lo > 2 starts at lo + 1
            if first >= self.hi {
                self.next_lo = self.hi;
                break;
            }
            self.next_lo = self.sieve_segment(first, &mut out);
        }
        if out.is_empty() {
            None
        } else {
            Some(out)
        }
    }
}

/// Values of k covered by one segment of a [`Progression`] at least (one byte each).
const SEG_K: usize = 1 << 20;

/// The class −M⁻¹ (mod s) of k struck by an odd prime s ∤ M, from the inverse of s modulo M: with M = 2^e·c,
/// s⁻¹ mod 2^e by Newton's iteration and s⁻¹ mod c from a table; then x = (1 + s·v)/M with v = −s⁻¹ mod M is M⁻¹
/// mod s (M·x = 1 + s·v).
struct ClassOf {
    m: u64,
    e: u32,
    c: u64,
    /// r⁻¹ mod c for r < c (0 where none), when c is at most 2^20.
    inv_c: Vec<u32>,
    /// (2^e)⁻¹ mod c.
    inv2e_c: u64,
}

impl ClassOf {
    fn new(m: u64) -> ClassOf {
        let e = m.trailing_zeros();
        let c = m >> e;
        let (inv_c, inv2e_c) = if c > 1 && c <= 1 << 20 {
            let t = (0..c).map(|r| crate::modp::inv(r, c).unwrap_or(0) as u32).collect();
            (t, crate::modp::inv((1u64 << e) % c, c).expect("2^e is prime to the odd c"))
        } else {
            (Vec::new(), 0)
        };
        ClassOf { m, e, c, inv_c, inv2e_c }
    }

    /// The class t (s | k·M + 1 ⇔ k ≡ t mod s) of the odd prime s; None when s divides M.
    #[inline]
    fn class(&self, s: u64) -> Option<u64> {
        if self.m.is_multiple_of(s) {
            return None;
        }
        if self.c > 1 << 20 {
            let x = crate::modp::inv(self.m % s, s).expect("s is a prime not dividing m");
            return Some((s - x) % s);
        }
        let mut i = s;
        for _ in 0..6 {
            i = i.wrapping_mul(2u64.wrapping_sub(s.wrapping_mul(i)));
        }
        let a = if self.e >= 64 { i } else { i & ((1u64 << self.e) - 1) };
        let w = if self.c == 1 {
            a
        } else {
            let b = u64::from(self.inv_c[(s % self.c) as usize]);
            let d = (b + self.c - a % self.c) % self.c * self.inv2e_c % self.c;
            a + (d << self.e)
        };
        let v = (self.m - w) % self.m;
        let x = ((1 + u128::from(s) * u128::from(v)) / u128::from(self.m)) as u64;
        Some((s - x % s) % s)
    }
}

/// The primes p = k·M + 1 below a bound, M even (see the module notes).
pub struct Progression {
    m: u64,
    hi: u64,
    /// (s, t) for each odd prime s ∤ M up to the cache bound with s² < hi, increasing: s divides k·M + 1 exactly
    /// when k ≡ t (mod s).
    small: Vec<(u32, u32)>,
    /// The base primes; those above the cache bound get their class when met.
    base: Arc<BasePrimes>,
    class: ClassOf,
}

impl Progression {
    /// The generator of the primes ≡ 1 (mod m) below `hi` (m even, m >= 2, hi <= 2^63).
    pub fn new(m: u64, hi: u64) -> Progression {
        let base = if hi > 2 { BasePrimes::shared(isqrt(hi - 1)) } else { Arc::new(BasePrimes::new(0)) };
        Progression::with_base(m, hi, base)
    }

    /// As [`Progression::new`] with base primes of this cache bound (for the tests).
    pub fn with_cache(m: u64, hi: u64, cache: u64) -> Progression {
        let limit = if hi > 2 { isqrt(hi - 1) } else { 0 };
        Progression::with_base(m, hi, Arc::new(BasePrimes::with_cache(limit, cache)))
    }

    fn with_base(m: u64, hi: u64, base: Arc<BasePrimes>) -> Progression {
        assert!(m >= 2 && m.is_multiple_of(2), "the modulus of a progression must be even");
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        let class = ClassOf::new(m);
        let root = if hi > 2 { isqrt(hi - 1) } else { 0 };
        let small = base
            .small
            .iter()
            .take_while(|&&s| u64::from(s) <= root)
            .filter_map(|&s| class.class(u64::from(s)).map(|t| (s, t as u32)))
            .collect();
        Progression { m, hi, small, base, class }
    }

    pub fn modulus(&self) -> u64 {
        self.m
    }

    /// The k with lo <= k·M + 1 < min(hi, the generator's bound), k >= 1: [k_lo, k_hi).
    pub fn k_range(&self, lo: u64, hi: u64) -> (u64, u64) {
        let hi = hi.min(self.hi);
        let k_lo = lo.saturating_sub(1).div_ceil(self.m).max(1);
        let k_hi = hi.saturating_sub(1).div_ceil(self.m);
        (k_lo, k_hi.max(k_lo))
    }

    /// Calls `f(p)` for every prime p = k·M + 1 with k in [k_lo, k_hi) (and p below the generator's bound), in
    /// increasing order.
    pub fn for_each(&self, k_lo: u64, k_hi: u64, mut f: impl FnMut(u64)) {
        let k_hi = k_hi.min(self.k_range(0, self.hi).1);
        let k_lo = k_lo.max(1);
        if k_lo >= k_hi {
            return;
        }
        let root = if self.hi > 2 { isqrt(self.hi - 1) } else { 0 };
        let large = self.base.needs_large(root);
        let seg_len = if large { BIG_SEG as usize } else { SEG_K.max(self.small.len().next_power_of_two()).min(1 << 24) };
        let mut seg = vec![0u8; seg_len.min((k_hi - k_lo) as usize)];
        let m = self.m;
        let mut k0 = k_lo;
        while k0 < k_hi {
            let k1 = k0.saturating_add(seg.len() as u64).min(k_hi);
            let len = (k1 - k0) as usize;
            let seg = &mut seg[..len];
            seg.fill(1);
            // Strikes the class t of s from the first k whose k·M + 1 is at least s²; false once s² is past k1.
            let mut strike = |s: u64, t: u64| -> bool {
                let k_sq = (s * s - 1).div_ceil(m);
                if k_sq >= k1 {
                    return false;
                }
                let start = k0.max(k_sq);
                let mut i = (start - k0 + (t + s - start % s) % s) as usize;
                while i < len {
                    seg[i] = 0;
                    i += s as usize;
                }
                true
            };
            let mut more = true;
            for &(s, t) in &self.small {
                if !strike(u64::from(s), u64::from(t)) {
                    more = false;
                    break;
                }
            }
            if more && large {
                for s in self.base.large() {
                    if s > root {
                        break;
                    }
                    let Some(t) = self.class.class(s) else { continue };
                    if !strike(s, t) {
                        break;
                    }
                }
            }
            for (i, &b) in seg.iter().enumerate() {
                if b != 0 {
                    f((k0 + i as u64) * m + 1);
                }
            }
            k0 = k1;
        }
    }
}

/// The primes p ≡ 1 (mod m) in [lo, hi), m even.
pub fn primes_1_mod(m: u64, lo: u64, hi: u64) -> Vec<u64> {
    let g = Progression::new(m, hi);
    let (a, b) = g.k_range(lo, hi);
    let mut out = Vec::new();
    g.for_each(a, b, |p| out.push(p));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The progression generator against the filtered plain generator, over many moduli and ranges (low, crossing
    /// segments, and high windows), and every value it gives is prime by the deterministic Miller–Rabin test.
    #[test]
    fn progression_matches_filtered_primes() {
        for m in [2u64, 4, 6, 8, 12, 30, 64, 96, 1 << 10, 3 << 9, 1 << 18, 6 << 12] {
            for (lo, hi) in [(0u64, 3_000_000u64), (17, 1 << 22), (1_000_000_000_000, 1_000_000_000_000 + (1 << 26))] {
                let want: Vec<u64> = primes_in(lo, hi).into_iter().filter(|&p| p % m == 1).collect();
                let got = primes_1_mod(m, lo, hi);
                assert_eq!(got.len(), want.len(), "m = {m} [{lo}, {hi})");
                assert_eq!(got, want, "m = {m} [{lo}, {hi})");
            }
        }
        // A modulus whose progression holds small primes that are also base primes (s = k·M + 1 itself).
        assert_eq!(primes_1_mod(4, 0, 100), vec![5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97]);
        // High: every value prime, by an independent test.
        let got = primes_1_mod(1 << 20, 1 << 50, (1 << 50) + (1 << 36));
        assert!(got.len() > 1000);
        assert!(got.iter().all(|&p| crate::kind::base::is_prime_u64(p) && p % (1 << 20) == 1));
        // And no prime of the progression missed there (checked by the same test on every k).
        let all = (((1u64 << 50) - 1) >> 20..((1u64 << 50) + (1 << 36) - 1).div_ceil(1 << 20))
            .map(|k| k * (1 << 20) + 1)
            .filter(|&p| p >= 1 << 50 && crate::kind::base::is_prime_u64(p))
            .count();
        assert_eq!(got.len(), all);
    }

    /// The memory-bounded base primes: with a small cache forced (so the half-gap list holds most of them), the list
    /// they give is the plain sieve's, and both generators built on them give every prime of several ranges (against
    /// the default generator) and the primes of several progressions (against every prime filtered by p mod m = 1).
    #[test]
    fn streamed_base_primes_match() {
        for (limit, cache) in [(100u64, 10u64), (1 << 20, 1 << 8), (3_000_017, 1 << 12), (1 << 22, 1 << 22)] {
            let b = BasePrimes::with_cache(limit, cache);
            let mut got = Vec::new();
            b.for_each(|p| got.push(p as u32));
            assert_eq!(got, odd_base_primes(limit), "{limit} {cache}");
        }
        for (lo, hi) in [(0u64, 3_000_000u64), (1_000_000_000_000, 1_000_000_000_000 + (1 << 24)), (1 << 40, (1 << 40) + (1 << 22))] {
            let base = std::sync::Arc::new(BasePrimes::with_cache(isqrt(hi - 1), 1 << 9));
            let got: Vec<u64> = PrimeChunks::with_base(lo, hi, base).flatten().collect();
            assert_eq!(got, primes_in(lo, hi), "[{lo}, {hi})");
        }
        for m in [2u64, 12, 1 << 10, 3 << 9, 9 << 7, 1 << 18] {
            for (lo, hi) in [(0u64, 3_000_000u64), (1 << 40, (1 << 40) + (1 << 30))] {
                let g = Progression::with_cache(m, hi, 1 << 9);
                let (a, b) = g.k_range(lo, hi);
                let mut got = Vec::new();
                g.for_each(a, b, |p| got.push(p));
                let want: Vec<u64> = primes_in(lo, hi).into_iter().filter(|p| p % m == 1).collect();
                assert_eq!(got, want, "m = {m} [{lo}, {hi})");
                assert_eq!(primes_1_mod(m, lo, hi), want, "m = {m} [{lo}, {hi}), default cache");
            }
        }
    }

    /// Deep ranges with the default cache (the half-gap list in use above 2^52): every prime of short ranges near
    /// 2^56, 2^61 and just below 2^62, and of progressions there, against Miller–Rabin on every odd number (every k).
    #[test]
    fn deep_ranges_match_miller_rabin() {
        use crate::kind::base::is_prime_u64;
        use rayon::prelude::*;
        for lo in [1u64 << 56, 1 << 61, (1 << 62) - (1 << 21)] {
            let hi = lo + (1 << 21);
            let want: Vec<u64> = (0..(1u64 << 20)).into_par_iter().map(|i| lo + 1 + 2 * i).filter(|&p| is_prime_u64(p)).collect();
            assert_eq!(primes_in(lo, hi), want, "[{lo}, {hi})");
            for m in [1u64 << 20, 3 << 16] {
                let hi = lo + (m << 12);
                let want: Vec<u64> =
                    (lo.div_ceil(m)..(hi - 1).div_ceil(m)).into_par_iter().map(|k| k * m + 1).filter(|&p| p >= lo && is_prime_u64(p)).collect();
                assert!(want.len() > 20);
                assert_eq!(primes_1_mod(m, lo, hi), want, "m = {m} [{lo}, {hi})");
            }
        }
    }

    /// The base primes without the byte array: the same list as the plain sieve.
    #[test]
    fn odd_base_primes_match_plain() {
        for limit in [0u64, 2, 3, 100, 65_536, 65_537, 1 << 20, 3_000_017] {
            let want: Vec<u32> = small_primes_plain(limit).into_iter().filter(|&p| p > 2).map(|p| p as u32).collect();
            assert_eq!(odd_base_primes(limit), want, "{limit}");
        }
    }

    #[test]
    fn pi_small() {
        assert_eq!(primes_in(0, 1_000_000).len(), 78_498);
        assert_eq!(primes_in(0, 10_000_000).len(), 664_579);
    }

    #[test]
    #[ignore = "release only: cargo test -p kt-core --release -- --ignored"]
    fn pi_1e9() {
        let n: usize = PrimeChunks::new(0, 1_000_000_000).map(|c| c.len()).sum();
        assert_eq!(n, 50_847_534);
    }

    #[test]
    #[ignore = "release only: cargo test -p kt-core --release -- --ignored --nocapture"]
    fn pi_1e10_timing() {
        let t = std::time::Instant::now();
        let n: usize = PrimeChunks::new(0, 10_000_000_000).map(|c| c.len()).sum();
        println!("pi(10^10) = {} in {:.2} s", n, t.elapsed().as_secs_f64());
        assert_eq!(n, 455_052_511);
    }

    #[test]
    fn window_high() {
        let lo = 1_000_000_000_000u64;
        let hi = lo + 100_000;
        // Plain trial division by every prime up to 10^6 (from a naive list built here).
        let mut divisors = Vec::new();
        for d in 2..=1_000_000u64 {
            if divisors.iter().take_while(|&&q| q * q <= d).all(|&q| d % q != 0) {
                divisors.push(d);
            }
        }
        let expect: Vec<u64> = (lo..hi)
            .filter(|&n| divisors.iter().take_while(|&&d| d * d <= n).all(|&d| n % d != 0))
            .collect();
        assert!(!expect.is_empty());
        assert_eq!(primes_in(lo, hi), expect);
    }

    #[test]
    fn chunks_cover_exactly() {
        let chunks: Vec<Vec<u64>> = PrimeChunks::new(2, 30_000_000).collect();
        assert!(chunks.len() >= 2, "range must cross a chunk boundary");
        for c in &chunks[..chunks.len() - 1] {
            assert!(c.len() >= CHUNK_PRIMES, "non-final chunk too short: {}", c.len());
        }
        assert!(chunks.iter().all(|c| !c.is_empty()));
        let joined: Vec<u64> = chunks.into_iter().flatten().collect();
        assert_eq!(joined.len(), 1_857_859); // pi(3*10^7)
        assert!(joined.windows(2).all(|w| w[0] < w[1]), "duplicate or out-of-order prime");
        assert_eq!(joined[0], 2);
        assert!(*joined.last().unwrap() < 30_000_000);
    }

    #[test]
    fn edge_ranges() {
        assert_eq!(primes_in(0, 2), Vec::<u64>::new());
        assert_eq!(primes_in(2, 3), vec![2]);
        assert_eq!(primes_in(3, 3), Vec::<u64>::new());
        assert_eq!(primes_in(5, 4), Vec::<u64>::new());
        assert_eq!(primes_in(0, 10), vec![2, 3, 5, 7]);
        assert_eq!(primes_in(9, 26), vec![11, 13, 17, 19, 23]);
    }
}
