//! Segmented prime generator (u64).
//!
//! Odd-only segmented sieve of Eratosthenes. The base primes (up to sqrt(hi)) are computed once per
//! `PrimeChunks` and reused for every segment.

/// Odd numbers covered by one sieve segment (one byte each, 1 MiB, fits in L2 cache).
const SEG_ODDS: u64 = 1 << 20;
/// A chunk is closed once it holds at least this many primes.
const CHUNK_PRIMES: usize = 1 << 20;

/// Largest r with r*r <= n.
fn isqrt(n: u64) -> u64 {
    let mut r = (n as f64).sqrt() as u64;
    while r.checked_mul(r).map_or(true, |x| x > n) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).map_or(false, |x| x <= n) {
        r += 1;
    }
    r
}

/// All primes <= limit (plain odd-only sieve), used for the base-prime list.
fn small_primes(limit: u64) -> Vec<u64> {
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
    base: Vec<u64>,
    seg: Vec<u8>,
}

impl PrimeChunks {
    pub fn new(lo: u64, hi: u64) -> Self {
        assert!(hi <= 1u64 << 63, "hi must be at most 2^63");
        let base = if hi > 2 {
            small_primes(isqrt(hi - 1)).into_iter().filter(|&p| p > 2).collect()
        } else {
            Vec::new()
        };
        PrimeChunks { next_lo: lo, hi, base, seg: vec![0; SEG_ODDS as usize] }
    }

    /// Sieve the odd numbers of [first, first + 2*SEG_ODDS) cut at hi (first is odd); append primes to out.
    fn sieve_segment(&mut self, first: u64, out: &mut Vec<u64>) -> u64 {
        let end = first.saturating_add(2 * SEG_ODDS).min(self.hi); // exclusive
        let count = ((end - first + 1) / 2) as usize; // odd numbers first, first+2, ... < end
        let seg = &mut self.seg[..count];
        seg.fill(1);
        for &p in &self.base {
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

#[cfg(test)]
mod tests {
    use super::*;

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
