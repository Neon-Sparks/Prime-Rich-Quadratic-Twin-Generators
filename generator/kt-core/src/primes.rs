//! Segmented prime generators (u64).
//!
//! * [`PrimeChunks`]: every prime of a range. Odd-only segmented sieve of Eratosthenes. The base primes (up to
//!   sqrt(hi)) are computed once per `PrimeChunks` and reused for every segment.
//! * [`Progression`]: only the primes p ≡ 1 (mod M) of a range, for the sieves whose factor law admits no other
//!   prime. It sieves the k of p = k·M + 1: an odd prime s ∤ M divides k·M + 1 exactly when k ≡ −M⁻¹ (mod s), so
//!   each base prime strikes one class of k, from the first k with k·M + 1 >= s² (a composite k·M + 1 has a prime
//!   factor s <= its square root, and that s is prime to M). The slots to sieve fall from (hi − lo)/2 odd numbers
//!   to (hi − lo)/M values of k.
//!
//! **Depth limits.** Both keep the base primes up to sqrt(hi) in memory (4 bytes each): `PrimeChunks` once per
//! worker piece, `Progression` once for all workers, with the class each strikes. Above [`GENERIC_LIMIT`] and
//! [`PROGRESSION_LIMIT`] those lists, and the time each segment spends walking them, grow too large; the sieves
//! refuse such depths (a bucket sieve, which touches only the primes that hit a segment, is not built yet).

/// Odd numbers covered by one sieve segment (one byte each, 1 MiB, fits in L2 cache).
const SEG_ODDS: u64 = 1 << 20;
/// A chunk is closed once it holds at least this many primes.
const CHUNK_PRIMES: usize = 1 << 20;

/// The deepest bound a sieve over every prime takes: 2^52 (each worker piece holds the primes up to 2^26, about
/// 3.9 million, 16 MB).
pub const GENERIC_LIMIT: u64 = 1 << 52;
/// The deepest bound a sieve over the primes of one progression takes: 2^56 (one list of the primes up to 2^28,
/// about 14.6 million, with their classes: 117 MB).
pub const PROGRESSION_LIMIT: u64 = 1 << 56;

/// Largest r with r*r <= n.
fn isqrt(n: u64) -> u64 {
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

/// The odd primes <= limit (< 2^32), used for the base-prime lists: a plain sieve up to 2^16, above that the
/// segmented generator itself (whose own base primes are then below 2^16), so no array of `limit` bytes is built.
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

/// Primes in [lo, hi), any hi <= 2^63.
pub fn primes_in(lo: u64, hi: u64) -> Vec<u64> {
    PrimeChunks::new(lo, hi).flatten().collect()
}

/// Iterator of chunks of primes covering [lo, hi), each about 2^20 primes long (the last may be shorter).
pub struct PrimeChunks {
    /// Next number not yet sieved.
    next_lo: u64,
    hi: u64,
    /// Odd primes p with p*p < hi, cached for all segments.
    base: Vec<u32>,
    seg: Vec<u8>,
}

impl PrimeChunks {
    pub fn new(lo: u64, hi: u64) -> Self {
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        let base = if hi > 2 && lo < hi { odd_base_primes(isqrt(hi - 1)) } else { Vec::new() };
        PrimeChunks { next_lo: lo, hi, base, seg: vec![0; SEG_ODDS as usize] }
    }

    /// Sieve the odd numbers of [first, first + 2*SEG_ODDS) cut at hi (first is odd); append primes to out.
    fn sieve_segment(&mut self, first: u64, out: &mut Vec<u64>) -> u64 {
        let end = first.saturating_add(2 * SEG_ODDS).min(self.hi); // exclusive
        let count = (end - first).div_ceil(2) as usize; // odd numbers first, first+2, ... < end
        let seg = &mut self.seg[..count];
        seg.fill(1);
        for &p in &self.base {
            let p = u64::from(p);
            let p2 = p * p;
            if p2 >= end {
                break;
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

/// The primes p = k·M + 1 below a bound, M even (see the module notes).
pub struct Progression {
    m: u64,
    hi: u64,
    /// (s, t) for each odd prime s ∤ M with s² < hi, increasing: s divides k·M + 1 exactly when k ≡ t (mod s).
    base: Vec<(u32, u32)>,
}

impl Progression {
    /// The generator of the primes ≡ 1 (mod m) below `hi` (m even, m >= 2, hi <= 2^63).
    pub fn new(m: u64, hi: u64) -> Progression {
        assert!(m >= 2 && m.is_multiple_of(2), "the modulus of a progression must be even");
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        let base = if hi > 2 {
            odd_base_primes(isqrt(hi - 1))
                .into_iter()
                .filter(|&s| !m.is_multiple_of(u64::from(s)))
                .map(|s| {
                    let s64 = u64::from(s);
                    let mi = crate::modp::inv(m % s64, s64).expect("s is a prime not dividing m");
                    (s, ((s64 - mi) % s64) as u32)
                })
                .collect()
        } else {
            Vec::new()
        };
        Progression { m, hi, base }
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
        let seg_len = SEG_K.max(self.base.len().next_power_of_two()).min(1 << 24);
        let mut seg = vec![0u8; seg_len];
        let mut k0 = k_lo.max(1);
        while k0 < k_hi {
            let k1 = k0.saturating_add(seg_len as u64).min(k_hi);
            let len = (k1 - k0) as usize;
            let seg = &mut seg[..len];
            seg.fill(1);
            for &(s, t) in &self.base {
                let (s, t) = (u64::from(s), u64::from(t));
                // The first k whose k·M + 1 is at least s².
                let k_sq = (s * s - 1).div_ceil(self.m);
                if k_sq >= k1 {
                    break;
                }
                let start = k0.max(k_sq);
                let mut i = (start - k0 + (t + s - start % s) % s) as usize;
                while i < len {
                    seg[i] = 0;
                    i += s as usize;
                }
            }
            for (i, &b) in seg.iter().enumerate() {
                if b != 0 {
                    f((k0 + i as u64) * self.m + 1);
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
