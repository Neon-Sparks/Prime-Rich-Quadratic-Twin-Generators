//! Sieves for twin candidates (N - 1, N + 1).
//!
//! * `RecordSieve`: N = K·2^m for fixed m and odd K in [k_lo, k_hi). One bit per odd K.
//!   For a prime p, with r = 2^(−m) mod p, p | N − 1 exactly when K ≡ r and p | N + 1 exactly when K ≡ −r.
//!   With other members (the kinds of [`crate::kind`]): each member K·2^(m+j) ± 1 is a linear form in K with the
//!   one root K ≡ ±2^(−(m+j)) mod p, and a K is removed when any member's root takes it. The twin members (N − 1,
//!   N + 1) run the code above, and their file is the twin file as before.
//! * `FamilySieve`: N = k·c²·4^e for fixed k, e and c in [c_lo, c_hi). One bit per c.
//!   For p ∤ 2k, with s = (k·4^e)^(−1) mod p: p | N − 1 ⇔ c² ≡ s, and p | N + 1 ⇔ c² ≡ −s.
//!   For p | k nothing is removed (N ≡ 0, so N ± 1 ≡ ±1). c ≡ 0 is never a root, as s ≢ 0.
//!
//! Sieving primes start at 3: 2 never divides N ± 1 because N is even. A sieve only removes candidates; a
//! set bit means "no prime 3 <= p < depth divides N − 1 or N + 1". Every prime p used is below N − 1 for the
//! smallest candidate N (checked by `sieve_to`), so no number is removed for being equal to p.
//!
//! Threads: the prime range is cut into pieces, each rayon worker generates its own primes for a piece and
//! clears bits in one shared bitset with atomic `fetch_and`. Clearing commutes, so the result is the AND of
//! every worker's marks and does not depend on the number of threads or the order of work.

use crate::family::Result;
use crate::kind::{Member, Sign};
use crate::modp::{inv, jacobi_u64};
use crate::primes::PrimeChunks;
use rayon::prelude::*;
use rug::integer::Order;
use rug::Integer;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// One sieving stage: primes from_p <= p < to_p were applied and `removed` candidates were cleared.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StageStats {
    pub from_p: u64,
    pub to_p: u64,
    pub removed: u64,
    pub seconds: f64,
}

pub trait Sieve: Sized {
    /// Apply every prime depth <= p < b (p >= 3) with `threads` workers (a local rayon pool), then set
    /// depth = b. If b <= depth nothing changes (removed = 0). Errors, leaving the sieve unchanged, when
    /// b >= N_min − 1 (N_min = the smallest candidate's K·2^m), when b > 2^63, or when the pool cannot be built.
    fn sieve_to(&mut self, b: u64, threads: usize) -> Result<StageStats>;
    /// Surviving candidates in increasing order: odd K (record mode) or c (family mode).
    fn survivors(&self) -> Vec<u64>;
    /// Exclusive bound of the primes applied so far (3 for a new sieve).
    fn depth(&self) -> u64;
    /// Write the full state atomically (`<path>.tmp`, then rename, retried while Windows refuses).
    fn save(&self, path: &Path) -> Result<()>;
    /// Read a state written by `save`; refuses a damaged file or one of the other mode.
    fn load(path: &Path) -> Result<Self>;
}

// ---------------------------------------------------------------------------------------------------------
// Montgomery arithmetic for odd p < 2^63 (the sieve's inner loop; u128 `%` is several times slower).

pub(crate) struct Mont {
    p: u64,
    /// −p^(−1) mod 2^64.
    ninv: u64,
    /// R mod p and R² mod p, R = 2^64.
    one: u64,
    r2: u64,
}

impl Mont {
    pub(crate) fn new(p: u64) -> Self {
        debug_assert!(p % 2 == 1 && p < 1 << 63);
        // Newton iteration for p^(−1) mod 2^64: x = p is right to 3 bits, each step doubles the bits.
        let mut x = p;
        for _ in 0..5 {
            x = x.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(x)));
        }
        let one = (u64::MAX % p + 1) % p;
        let r2 = ((one as u128 * one as u128) % p as u128) as u64;
        Mont { p, ninv: x.wrapping_neg(), one, r2 }
    }

    /// t·R^(−1) mod p for t < p·2^64. Since p < 2^63 the sum below fits in u128.
    #[inline(always)]
    pub(crate) fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.ninv);
        let u = ((t + m as u128 * self.p as u128) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub(crate) fn mul(&self, a: u64, b: u64) -> u64 {
        self.redc(a as u128 * b as u128)
    }

    #[inline(always)]
    pub(crate) fn to_m(&self, a: u64) -> u64 {
        self.mul(a % self.p, self.r2)
    }

    #[inline(always)]
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn from_m(&self, a: u64) -> u64 {
        self.redc(a as u128)
    }

    /// a^e with a and the result in Montgomery form.
    #[inline]
    pub(crate) fn pow_m(&self, a: u64, mut e: u64) -> u64 {
        let (mut r, mut b) = (self.one, a);
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.mul(b, b);
            e >>= 1;
        }
        r
    }

    /// 1 in Montgomery form.
    #[inline(always)]
    pub(crate) fn one(&self) -> u64 {
        self.one
    }

    /// a + b mod p (both reduced; either form).
    #[inline(always)]
    pub(crate) fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b; // p < 2^63: no overflow
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    /// a − b mod p (both reduced; either form).
    #[inline(always)]
    pub(crate) fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    /// a·b mod p on plain numbers (a, b < p).
    #[inline(always)]
    pub(crate) fn mul_plain(&self, a: u64, b: u64) -> u64 {
        self.mul(self.mul(a, b), self.r2)
    }

    /// a^e mod p on plain numbers.
    pub(crate) fn pow(&self, a: u64, e: u64) -> u64 {
        self.from_m(self.pow_m(self.to_m(a), e))
    }

    /// A square root of the plain residue a, as a plain number; None when the result is not a root (a not a
    /// residue, or a modulus that is not prime: every loop is bounded, so a composite fed in by a fault gives None,
    /// never a hang).
    pub(crate) fn sqrt_residue(&self, a: u64) -> Option<u64> {
        let p = self.p;
        let a = a % p;
        let x = self.sqrt_unchecked(a)?;
        (self.from_m(self.mul(self.to_m(x), self.to_m(x))) == a).then_some(x)
    }

    fn sqrt_unchecked(&self, a: u64) -> Option<u64> {
        let p = self.p;
        let am = self.to_m(a);
        if p % 4 == 3 {
            return Some(self.from_m(self.pow_m(am, (p + 1) / 4)));
        }
        if p % 8 == 5 {
            // Atkin: v = (2a)^((p−5)/8), i = 2a·v² (a square root of −1), x = a·v·(i − 1).
            let a2 = self.mul(am, self.to_m(2));
            let v = self.pow_m(a2, (p - 5) / 8);
            let i = self.mul(a2, self.mul(v, v));
            let im1 = if i >= self.one { i - self.one } else { i + p - self.one };
            return Some(self.from_m(self.mul(self.mul(am, v), im1)));
        }
        // Tonelli–Shanks with the smallest non-residue z.
        let s = (p - 1).trailing_zeros();
        let q = (p - 1) >> s;
        let z = (2..p.min(1 << 16)).find(|&z| jacobi_u64(z, p) == -1)?;
        let mut c = self.pow_m(self.to_m(z), q);
        let mut t = self.pow_m(am, q);
        let mut r = self.pow_m(am, q.div_ceil(2));
        let mut m = s;
        while t != self.one {
            let mut i = 0;
            let mut tt = t;
            while tt != self.one {
                tt = self.mul(tt, tt);
                i += 1;
                if i >= m {
                    return None; // not a residue, or p not prime
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(self.from_m(r))
    }
}

// ---------------------------------------------------------------------------------------------------------
// Shared machinery.

/// Bitset with `n` candidates, all set; the bits past n stay zero.
pub(crate) fn full_bits(n: u64) -> Vec<u64> {
    let mut bits = vec![u64::MAX; n.div_ceil(64) as usize];
    if !n.is_multiple_of(64) {
        *bits.last_mut().unwrap() = (1u64 << (n % 64)) - 1;
    }
    bits
}

pub(crate) fn count_ones(bits: &[u64]) -> u64 {
    bits.iter().map(|w| w.count_ones() as u64).sum()
}

pub(crate) fn set_indices(bits: &[u64]) -> impl Iterator<Item = u64> + '_ {
    bits.iter().enumerate().flat_map(|(wi, &w)| {
        let mut w = w;
        std::iter::from_fn(move || {
            if w == 0 {
                return None;
            }
            let b = w.trailing_zeros();
            w &= w - 1;
            Some(wi as u64 * 64 + b as u64)
        })
    })
}

/// Clear i0, i0 + p, i0 + 2p, ... below n.
#[inline]
pub(crate) fn clear_progression(bits: &[AtomicU64], n: u64, i0: u64, p: u64) {
    let mut i = i0;
    while i < n {
        bits[(i / 64) as usize].fetch_and(!(1u64 << (i % 64)), Ordering::Relaxed);
        i += p;
    }
}

/// The pieces the primes of [lo, hi) are cut into for `threads` workers: one per 2^18 numbers of the span, at least
/// 1 and at most 16 per worker.
fn pieces_of(lo: u64, hi: u64, threads: usize) -> u64 {
    // Each segment walks the base primes; once those above the cache bound are in use, a piece is at least one
    // large segment (2^24 numbers), so that walk is not repeated for short pieces.
    let shift = if crate::primes::uses_large_base(hi) { 24 } else { 18 };
    (hi.saturating_sub(lo) >> shift).clamp(1, threads.max(1) as u64 * 16)
}

/// How many of `threads` workers a stage over the primes of [lo, hi) keeps busy on average, taking its pieces as
/// equal: pieces / ⌈pieces / threads⌉. A stage of a short span runs on fewer workers than it is given (the first,
/// 3 to 2^16, is one piece), and 15 pieces on 12 workers take two rounds, so 7.5 workers are busy on average.
pub fn stage_workers(lo: u64, hi: u64, threads: usize) -> f64 {
    let pieces = pieces_of(lo, hi, threads);
    pieces as f64 / pieces.div_ceil(threads.max(1) as u64) as f64
}

/// Run `f(p)` for every prime p in [lo, hi) (lo >= 3) on a local pool of `threads` workers, the range cut
/// into pieces that each worker sieves for itself.
pub(crate) fn for_each_prime<F: Fn(u64) + Sync>(lo: u64, hi: u64, threads: usize, f: F) -> Result<()> {
    if lo >= hi {
        return Ok(());
    }
    let threads = threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| format!("thread pool: {e}"))?;
    let span = hi - lo;
    let n_pieces = pieces_of(lo, hi, threads);
    let width = span.div_ceil(n_pieces);
    let pieces: Vec<(u64, u64)> = (0..n_pieces)
        .map(|j| (lo + j * width, (lo + (j + 1) * width).min(hi)))
        .filter(|(a, b)| a < b)
        .collect();
    pool.install(|| {
        pieces.par_iter().for_each(|&(a, b)| {
            for chunk in PrimeChunks::new(a, b) {
                for p in chunk {
                    f(p);
                }
            }
        })
    });
    Ok(())
}

/// Run `f(p)` for every prime p ≡ 1 (mod m) in [lo, hi) (m even) on a local pool of `threads` workers: one
/// [`crate::primes::Progression`] (its base primes computed once), the k of p = k·m + 1 cut into pieces.
pub(crate) fn for_each_prime_1_mod<F: Fn(u64) + Sync>(m: u64, lo: u64, hi: u64, threads: usize, f: F) -> Result<()> {
    if lo >= hi {
        return Ok(());
    }
    let threads = threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| format!("thread pool: {e}"))?;
    let gen = crate::primes::Progression::new(m, hi);
    let (k_lo, k_hi) = gen.k_range(lo, hi);
    if k_lo >= k_hi {
        return Ok(());
    }
    let span = k_hi - k_lo;
    let shift = if crate::primes::uses_large_base(hi) { 23 } else { 16 };
    let n_pieces = (span >> shift).clamp(1, threads as u64 * 16);
    let width = span.div_ceil(n_pieces);
    let pieces: Vec<(u64, u64)> =
        (0..n_pieces).map(|j| (k_lo + j * width, (k_lo + (j + 1) * width).min(k_hi))).filter(|(a, b)| a < b).collect();
    pool.install(|| pieces.par_iter().for_each(|&(a, b)| gen.for_each(a, b, &f)));
    Ok(())
}

/// Refuses a sieve bound above [`crate::primes::SIEVE_LIMIT`] = 2^62: the trial factors' arithmetic (Montgomery
/// form, sums of two residues) needs primes below 2^63 with room. The prime generation itself needs about 150 MB
/// shared plus 8 MB per worker at that depth (see [`crate::primes`]).
pub(crate) fn check_bound(to: u64) -> Result<()> {
    if to > crate::primes::SIEVE_LIMIT {
        return Err(format!(
            "sieve bound {to} above 2^62: the modular arithmetic of the trial factors needs primes below 2^63"
        ));
    }
    Ok(())
}

/// Common stage driver: checks, atomic bitset, statistics.
fn run_stage<F>(
    bits: &mut Vec<u64>,
    depth: &mut u64,
    n_min_minus_1: &Integer,
    b: u64,
    threads: usize,
    per_prime: F,
) -> Result<StageStats>
where
    F: Fn(u64, &[AtomicU64]) + Sync,
{
    let t0 = Instant::now();
    if b <= *depth {
        return Ok(StageStats { from_p: *depth, to_p: *depth, removed: 0, seconds: 0.0 });
    }
    if b > 1u64 << 63 {
        return Err(format!("sieve bound {b} above 2^63"));
    }
    if *n_min_minus_1 <= b {
        return Err(format!(
            "sieve bound {b} is not below N_min − 1 = {n_min_minus_1}: a prime could equal a candidate"
        ));
    }
    let before = count_ones(bits);
    let atoms: Vec<AtomicU64> = bits.iter().map(|&w| AtomicU64::new(w)).collect();
    for_each_prime((*depth).max(3), b, threads, |p| per_prime(p, &atoms))?;
    *bits = atoms.into_iter().map(AtomicU64::into_inner).collect();
    let from_p = *depth;
    *depth = b;
    Ok(StageStats { from_p, to_p: b, removed: before - count_ones(bits), seconds: t0.elapsed().as_secs_f64() })
}

// ---------------------------------------------------------------------------------------------------------
// Record mode.

/// N = K·2^m for odd K in [k_lo, k_hi); bit i stands for K = (k_lo | 1) + 2i.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordSieve {
    m: u32,
    k_lo: u64,
    k_hi: u64,
    /// The numbers sieved: N − 1 and N + 1 ([`TWIN`]) or a kind's members.
    members: Vec<Member>,
    bits: Vec<u64>,
    depth: u64,
}

/// The members of the twin sieve: N − 1, N + 1.
const TWIN: [Member; 2] = [Member::minus(0), Member::plus(0)];

impl RecordSieve {
    /// The twin sieve (N − 1 and N + 1). Errors unless m >= 1, k_lo >= 1, and [k_lo, k_hi) holds at least one odd K.
    pub fn new(m: u32, k_lo: u64, k_hi: u64) -> Result<Self> {
        Self::with_members(m, k_lo, k_hi, &TWIN)
    }

    /// The sieve of these members (at least one, at most 16); see the module notes. Errors as [`RecordSieve::new`].
    pub fn with_members(m: u32, k_lo: u64, k_hi: u64, members: &[Member]) -> Result<Self> {
        if m == 0 || k_lo == 0 {
            return Err("record sieve needs m >= 1 and K >= 1".into());
        }
        if members.is_empty() || members.len() > 16 {
            return Err(format!("record sieve needs 1 to 16 members, not {}", members.len()));
        }
        let first = k_lo | 1;
        if first >= k_hi {
            return Err(format!("no odd K in [{k_lo}, {k_hi})"));
        }
        let n = (k_hi - first).div_ceil(2);
        Ok(RecordSieve { m, k_lo, k_hi, members: members.to_vec(), bits: full_bits(n), depth: 3 })
    }

    pub fn m(&self) -> u32 {
        self.m
    }

    /// The members sieved.
    pub fn members(&self) -> &[Member] {
        &self.members
    }

    fn is_twin(&self) -> bool {
        self.members == TWIN
    }

    pub fn k_range(&self) -> (u64, u64) {
        (self.k_lo, self.k_hi)
    }

    fn first(&self) -> u64 {
        self.k_lo | 1
    }

    fn len(&self) -> u64 {
        (self.k_hi - self.first()).div_ceil(2)
    }
}

impl Sieve for RecordSieve {
    fn sieve_to(&mut self, b: u64, threads: usize) -> Result<StageStats> {
        let (first, n, m) = (self.first(), self.len(), self.m as u64);
        // Every member is at least K·2^m − 1, so a prime below this bound equals none of them.
        let n_min_minus_1 = (Integer::from(first) << self.m) - 1u32;
        if !self.is_twin() {
            let members = self.members.clone();
            return run_stage(&mut self.bits, &mut self.depth, &n_min_minus_1, b, threads, |p, bits| {
                let mt = Mont::new(p);
                let f = first % p;
                // r = 2^(−(m+j)) mod p, once per shift j.
                let mut done: [Option<(u32, u64)>; 16] = [None; 16];
                for (i, mb) in members.iter().enumerate() {
                    let r = match done[..i].iter().flatten().find(|(j, _)| *j == mb.shift) {
                        Some(&(_, r)) => r,
                        None => mt.pow(p.div_ceil(2), m + u64::from(mb.shift)),
                    };
                    done[i] = Some((mb.shift, r));
                    // K·2^(m+j) − 1 ≡ 0 ⇔ K ≡ r; K·2^(m+j) + 1 ≡ 0 ⇔ K ≡ −r.
                    let root = match mb.sign {
                        Sign::Minus => r,
                        Sign::Plus => p - r,
                    };
                    let x = if root >= f { root - f } else { root + p - f };
                    let i0 = if x % 2 == 0 { x / 2 } else { (x + p) / 2 };
                    clear_progression(bits, n, i0, p);
                }
            });
        }
        run_stage(&mut self.bits, &mut self.depth, &n_min_minus_1, b, threads, |p, bits| {
            let mt = Mont::new(p);
            let r = mt.pow(p.div_ceil(2), m); // 2^(−m) mod p
            let f = first % p;
            for root in [r, p - r] {
                // first + 2i ≡ root (mod p)  ⇔  i ≡ (root − first)/2.
                let x = if root >= f { root - f } else { root + p - f };
                let i0 = if x % 2 == 0 { x / 2 } else { (x + p) / 2 };
                clear_progression(bits, n, i0, p);
            }
        })
    }

    fn survivors(&self) -> Vec<u64> {
        let first = self.first();
        set_indices(&self.bits).map(|i| first + 2 * i).collect()
    }

    fn depth(&self) -> u64 {
        self.depth
    }

    fn save(&self, path: &Path) -> Result<()> {
        let mut head = Vec::new();
        head.extend_from_slice(&self.m.to_le_bytes());
        head.extend_from_slice(&self.k_lo.to_le_bytes());
        head.extend_from_slice(&self.k_hi.to_le_bytes());
        if self.is_twin() {
            return write_checkpoint(path, KIND_RECORD, &head, self.depth, &self.bits);
        }
        head.extend_from_slice(&(self.members.len() as u32).to_le_bytes());
        for mb in &self.members {
            head.extend_from_slice(&mb.shift.to_le_bytes());
            head.push(u8::from(mb.sign == Sign::Plus));
        }
        write_checkpoint(path, KIND_MEMBERS, &head, self.depth, &self.bits)
    }

    fn load(path: &Path) -> Result<Self> {
        let (mut rd, kind) = read_checkpoint_of(path, &[KIND_RECORD, KIND_MEMBERS])?;
        let m = rd.u32()?;
        let k_lo = rd.u64()?;
        let k_hi = rd.u64()?;
        let mut members = TWIN.to_vec();
        if kind == KIND_MEMBERS {
            let count = rd.u32()?;
            members.clear();
            for _ in 0..count.min(17) {
                let shift = rd.u32()?;
                let sign = match rd.take(1)?[0] {
                    0 => Sign::Minus,
                    1 => Sign::Plus,
                    _ => return Err("checkpoint: bad member sign".into()),
                };
                members.push(Member { shift, sign });
            }
        }
        let mut s = RecordSieve::with_members(m, k_lo, k_hi, &members)?;
        s.bits = rd.bits(s.len())?;
        s.depth = rd.depth;
        Ok(s)
    }
}

// ---------------------------------------------------------------------------------------------------------
// Family mode.

/// N = k·c²·4^e for c in [c_lo, c_hi); bit i stands for c = c_lo + i.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FamilySieve {
    k: Integer,
    e: u32,
    c_lo: u64,
    c_hi: u64,
    bits: Vec<u64>,
    depth: u64,
}

impl FamilySieve {
    /// Errors unless k >= 1, c_lo >= 1 and c_lo < c_hi.
    pub fn new(k: Integer, e: u32, c_lo: u64, c_hi: u64) -> Result<Self> {
        if k < 1 {
            return Err("family sieve needs k >= 1".into());
        }
        if c_lo == 0 || c_lo >= c_hi {
            return Err(format!("family sieve needs 1 <= c_lo < c_hi, got [{c_lo}, {c_hi})"));
        }
        Ok(FamilySieve { k, e, c_lo, c_hi, bits: full_bits(c_hi - c_lo), depth: 3 })
    }

    pub fn k(&self) -> &Integer {
        &self.k
    }

    pub fn e(&self) -> u32 {
        self.e
    }

    pub fn c_range(&self) -> (u64, u64) {
        (self.c_lo, self.c_hi)
    }
}

/// x mod p for x = Σ limbs[j]·2^(64j) (least significant first).
#[inline]
fn limbs_mod(limbs: &[u64], p: u64) -> u64 {
    let mut r = 0u128;
    for &l in limbs.iter().rev() {
        r = ((r << 64) | l as u128) % p as u128;
    }
    r as u64
}

impl Sieve for FamilySieve {
    fn sieve_to(&mut self, b: u64, threads: usize) -> Result<StageStats> {
        let (c_lo, n, e) = (self.c_lo, self.c_hi - self.c_lo, self.e as u64);
        let n_min_minus_1 = ((Integer::from(&self.k * c_lo) * c_lo) << (2 * self.e)) - 1u32;
        let limbs: Vec<u64> = self.k.to_digits::<u64>(Order::Lsf);
        run_stage(&mut self.bits, &mut self.depth, &n_min_minus_1, b, threads, |p, bits| {
            let km = limbs_mod(&limbs, p);
            if km == 0 {
                return; // p | k: N ≡ 0, nothing removed.
            }
            let mt = Mont::new(p);
            // t = k·4^e mod p (Montgomery form); s = t^(−1).
            let tm = mt.mul(mt.to_m(km), mt.pow_m(mt.to_m(4), e));
            let mut roots = [0u64; 4];
            let mut nr = 0;
            if p % 4 == 3 {
                // x = t^((3p−5)/4) = t^(−(p+1)/4) gives x² = (t/p)·s: a root of c² ≡ s when t is a residue,
                // and of c² ≡ −s otherwise. Exactly one side has roots.
                // (3p − 5)/4 written as p − 1 − (p + 1)/4 so it cannot overflow for p near 2^63.
                let x = mt.from_m(mt.pow_m(tm, p - 1 - (p + 1) / 4));
                roots[0] = x;
                roots[1] = p - x;
                nr = 2;
            } else {
                // (−1/p) = 1: s and −s are both residues or both not.
                let t = mt.from_m(tm);
                if jacobi_u64(t, p) == 1 {
                    let s = inv(t, p).expect("t is a unit");
                    if let (Some(x), Some(y)) = (mt.sqrt_residue(s), mt.sqrt_residue(p - s)) {
                        roots = [x, p - x, y, p - y];
                        nr = 4;
                    }
                }
            }
            let f = c_lo % p;
            for &root in &roots[..nr] {
                let i0 = if root >= f { root - f } else { root + p - f };
                clear_progression(bits, n, i0, p);
            }
        })
    }

    fn survivors(&self) -> Vec<u64> {
        set_indices(&self.bits).map(|i| self.c_lo + i).collect()
    }

    fn depth(&self) -> u64 {
        self.depth
    }

    fn save(&self, path: &Path) -> Result<()> {
        let kdec = self.k.to_string_radix(10);
        let mut head = Vec::new();
        head.extend_from_slice(&(kdec.len() as u32).to_le_bytes());
        head.extend_from_slice(kdec.as_bytes());
        head.extend_from_slice(&self.e.to_le_bytes());
        head.extend_from_slice(&self.c_lo.to_le_bytes());
        head.extend_from_slice(&self.c_hi.to_le_bytes());
        write_checkpoint(path, KIND_FAMILY, &head, self.depth, &self.bits)
    }

    fn load(path: &Path) -> Result<Self> {
        let mut rd = read_checkpoint(path, KIND_FAMILY)?;
        let klen = rd.u32()? as usize;
        let kdec = std::str::from_utf8(rd.take(klen)?).map_err(|_| "checkpoint: k is not text")?;
        let k: Integer = kdec.parse().map_err(|_| "checkpoint: k is not a number")?;
        let e = rd.u32()?;
        let c_lo = rd.u64()?;
        let c_hi = rd.u64()?;
        let mut s = FamilySieve::new(k, e, c_lo, c_hi)?;
        s.bits = rd.bits(c_hi - c_lo)?;
        s.depth = rd.depth;
        Ok(s)
    }
}

// ---------------------------------------------------------------------------------------------------------
// Checkpoint files.
//
// Binary, little-endian:
//   magic "KTSIEVE1" | kind u8 (1 record, 2 family) | header length u32 | header | depth u64 |
//   word count u64 | words (u64 each) | FNV-1a 64 checksum of every byte before it.
// Record header: m u32, k_lo u64, k_hi u64. Family header: k as decimal (u32 length + bytes), e u32,
// c_lo u64, c_hi u64. A record sieve of other members than the twin's (kind 3): the record header, then the member
// count u32 and per member its shift j u32 and sign u8 (0: −1, 1: +1).

const MAGIC: &[u8; 8] = b"KTSIEVE1";
const KIND_RECORD: u8 = 1;
const KIND_FAMILY: u8 = 2;
const KIND_MEMBERS: u8 = 3;

/// FNV-1a 64 (also the checksum of the batch save, `device::PartFile`).
pub(crate) struct Fnv(pub(crate) u64);

impl Fnv {
    pub(crate) fn new() -> Self {
        Fnv(0xcbf29ce484222325)
    }
    pub(crate) fn feed(&mut self, data: &[u8]) {
        for &b in data {
            self.0 ^= b as u64;
            self.0 = self.0.wrapping_mul(0x100000001b3);
        }
    }
}

fn tmp_of(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

fn write_checkpoint(path: &Path, kind: u8, head: &[u8], depth: u64, words: &[u64]) -> Result<()> {
    let tmp = tmp_of(path);
    // A failed write leaves the file at `path` as it was and removes the part written; a full disk gives an error
    // that begins with `progress::DISK_FULL` (the test hook KT_TEST_DISK_FULL makes the write of one file fail so).
    let written = (|| -> std::io::Result<()> {
        if let Some(e) = crate::progress::disk_full_hook(path) {
            return Err(e);
        }
        let file = std::fs::File::create(&tmp)?;
        let mut w = std::io::BufWriter::with_capacity(1 << 20, file);
        let mut h = Fnv::new();
        let mut put = |data: &[u8]| -> std::io::Result<()> {
            h.feed(data);
            w.write_all(data)
        };
        put(MAGIC)?;
        put(&[kind])?;
        put(&(head.len() as u32).to_le_bytes())?;
        put(head)?;
        put(&depth.to_le_bytes())?;
        put(&(words.len() as u64).to_le_bytes())?;
        let mut buf = Vec::with_capacity(8 * 8192);
        for block in words.chunks(8192) {
            buf.clear();
            for x in block {
                buf.extend_from_slice(&x.to_le_bytes());
            }
            put(&buf)?;
        }
        let sum = h.0;
        w.write_all(&sum.to_le_bytes())?;
        let file = w.into_inner().map_err(|e| e.into_error())?;
        file.sync_all()
    })();
    if let Err(e) = written {
        let _ = std::fs::remove_file(&tmp);
        return Err(crate::progress::io_message(&format!("checkpoint {}", tmp.display()), &e));
    }
    // Windows can refuse a rename for a moment (virus scanner, indexer): retry for about 10 s.
    let mut tries = 0;
    loop {
        match std::fs::rename(&tmp, path) {
            Ok(()) => return Ok(()),
            Err(_) if tries < 200 => {
                tries += 1;
                std::thread::sleep(std::time::Duration::from_millis(50));
            }
            Err(e) => return Err(format!("checkpoint rename to {}: {e}", path.display())),
        }
    }
}

/// A checksummed checkpoint body, positioned at the start of the mode's header.
struct Reader {
    data: Vec<u8>,
    pos: usize,
    head_end: usize,
    depth: u64,
}

impl Reader {
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        if self.data.len() - self.pos < n {
            return Err("checkpoint: file too short".into());
        }
        self.pos += n;
        Ok(&self.data[self.pos - n..self.pos])
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    /// Called after the header: the bitset must hold exactly n candidates, with no bits set beyond n and
    /// nothing after it.
    fn bits(&mut self, n: u64) -> Result<Vec<u64>> {
        if self.pos != self.head_end {
            return Err("checkpoint: header length does not match".into());
        }
        self.pos += 8; // depth, already read
        let count = self.u64()?;
        if count != n.div_ceil(64) {
            return Err("checkpoint: bitset length does not match the range".into());
        }
        let len = usize::try_from(count).ok().and_then(|c| c.checked_mul(8)).ok_or("checkpoint: bad length")?;
        let raw = self.take(len)?;
        #[allow(clippy::chunks_exact_to_as_chunks)]
        let bits: Vec<u64> = raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
        if !n.is_multiple_of(64) && bits.last().unwrap() >> (n % 64) != 0 {
            return Err("checkpoint: bits set beyond the range".into());
        }
        if self.pos != self.data.len() {
            return Err("checkpoint: trailing bytes".into());
        }
        Ok(bits)
    }
}

/// Check the checksum, magic and mode; read the depth. Returns a reader at the start of the header.
fn read_checkpoint(path: &Path, kind: u8) -> Result<Reader> {
    read_checkpoint_of(path, &[kind]).map(|(rd, _)| rd)
}

/// [`read_checkpoint`] for a file of any of `kinds`; also returns its kind.
fn read_checkpoint_of(path: &Path, kinds: &[u8]) -> Result<(Reader, u8)> {
    let mut data = std::fs::read(path).map_err(|e| format!("checkpoint {}: {e}", path.display()))?;
    if data.len() < MAGIC.len() + 1 + 4 + 8 + 8 + 8 {
        return Err("checkpoint: file too short".into());
    }
    let body = data.len() - 8;
    let mut h = Fnv::new();
    h.feed(&data[..body]);
    if h.0 != u64::from_le_bytes(data[body..].try_into().unwrap()) {
        return Err("checkpoint: checksum mismatch (damaged or truncated file)".into());
    }
    data.truncate(body);
    if &data[..8] != MAGIC {
        return Err("checkpoint: not a sieve checkpoint".into());
    }
    let kind = data[8];
    if !kinds.contains(&kind) {
        return Err("checkpoint: written by the other sieve mode".into());
    }
    let mut rd = Reader { data, pos: 9, head_end: 0, depth: 0 };
    let hlen = rd.u32()? as usize;
    let head_at = rd.pos;
    rd.take(hlen)?;
    rd.head_end = rd.pos;
    rd.depth = rd.u64()?;
    if rd.depth < 3 {
        return Err("checkpoint: depth below 3".into());
    }
    rd.pos = head_at;
    Ok((rd, kind))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::family::Form;
    use crate::modp::{inv, jacobi_u64, mulmod, sqrt_mod};
    use crate::primes::primes_in;

    const TABLE_K20: &str = "28223278691360029662";

    /// Product of the primes 3 <= p < b.
    fn primorial(b: u64) -> Integer {
        // Built with rug's next_prime, so the reference shares no code with the sieve's prime generator.
        let mut acc = Integer::from(1u32);
        let mut p = Integer::from(3u32);
        while p < b {
            acc *= &p;
            p.next_prime_mut();
        }
        acc
    }

    /// Survivors by trial division: keep x when gcd((N-1)(N+1), primorial) == 1, N = value(x).
    fn reference(cands: &[u64], value: impl Fn(u64) -> Integer + Sync, b: u64) -> Vec<u64> {
        let pr = primorial(b);
        cands
            .par_iter()
            .copied()
            .filter(|&x| {
                let n = value(x);
                let pq = Integer::from(&n - 1u32) * Integer::from(&n + 1u32);
                pq.gcd(&pr) == 1
            })
            .collect()
    }

    fn tmp_path(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join("kt-sieve-tests");
        std::fs::create_dir_all(&dir).unwrap();
        dir.join(format!("{name}-{}.ckpt", std::process::id()))
    }

    #[test]
    fn sieve_matches_trial_division() {
        let b = 100_000u64;
        // Record mode: (m, k_lo, k_hi). First 10^5 odd K; an even and an odd start; a large start near 2^39.
        let big = 1u64 << 39;
        let record = [
            (64u32, 1u64, 200_000u64),
            (200, 1, 200_000),
            (1000, 1, 200_000),
            (200, 1_000_000, 1_200_000),
            (1000, 1_000_001, 1_200_000),
            (64, big, big + 200_000),
            (200, big + 1, big + 200_001),
        ];
        for (m, lo, hi) in record {
            let mut s = RecordSieve::new(m, lo, hi).unwrap();
            let st = s.sieve_to(b, 4).unwrap();
            let cands: Vec<u64> = ((lo | 1)..hi).step_by(2).collect();
            assert!(cands.len() >= 99_999);
            let want = reference(&cands, |k| Integer::from(k) << m, b);
            assert_eq!(st.removed as usize, cands.len() - want.len(), "record m={m} [{lo},{hi}) removed");
            assert_eq!(s.survivors(), want, "record m={m} [{lo},{hi})");
        }
        // Family mode: N = k * c^2 * 4^e, c from 1 and from 50,001.
        let mut family = Vec::new();
        for k in ["3", "78", "9030", TABLE_K20] {
            for e in [40u32, 300] {
                family.push((k, e, 1u64, 100_000u64));
            }
        }
        for k in ["78", TABLE_K20] {
            for e in [40u32, 300] {
                family.push((k, e, 50_001, 150_000));
            }
        }
        for (k, e, lo, hi) in family {
            let k: Integer = k.parse().unwrap();
            let mut s = FamilySieve::new(k.clone(), e, lo, hi).unwrap();
            let st = s.sieve_to(b, 4).unwrap();
            let cands: Vec<u64> = (lo..hi).collect();
            let kk = k.clone();
            let want = reference(&cands, move |c| (Integer::from(&kk * c) * c) << (2 * e), b);
            assert_eq!(st.removed as usize, cands.len() - want.len(), "family k={k} e={e} [{lo},{hi}) removed");
            assert_eq!(s.survivors(), want, "family k={k} e={e} [{lo},{hi})");
        }
    }

    /// A record sieve of other members (kinds): it removes exactly the K for which a member K·2^(m+j) ± 1 has a
    /// prime factor 3 <= p < B (trial division by the primorial); the twin members give the twin sieve; the state
    /// round-trips through its file, and a file of other members is told apart.
    #[test]
    fn member_sieve_matches_trial_division() {
        let b = 30_000u64;
        let sets: [&[Member]; 4] = [
            &[Member::minus(0)],
            &[Member::plus(0)],
            &[Member::minus(0), Member::minus(1)],
            &[Member::minus(0), Member::plus(0), Member::minus(1)],
        ];
        let pr = primorial(b);
        for (m, lo, hi) in [(64u32, 1u64, 60_000u64), (200, 1_000_001, 1_060_000)] {
            let cands: Vec<u64> = ((lo | 1)..hi).step_by(2).collect();
            for members in sets {
                let mut s = RecordSieve::with_members(m, lo, hi, members).unwrap();
                let st = s.sieve_to(b, 4).unwrap();
                let want: Vec<u64> = cands
                    .iter()
                    .copied()
                    .filter(|&k| {
                        let f = Form { k: Integer::from(k), m };
                        members.iter().all(|mb| mb.value(&f).gcd(&pr) == 1)
                    })
                    .collect();
                assert_eq!(s.survivors(), want, "m={m} [{lo},{hi}) {members:?}");
                assert_eq!(st.removed as usize, cands.len() - want.len());
                assert_eq!(s.members(), members);
                let path = tmp_path(&format!("members{}_{m}", members.len()));
                s.save(&path).unwrap();
                let back = RecordSieve::load(&path).unwrap();
                assert_eq!(back, s);
                std::fs::remove_file(&path).unwrap();
            }
            // The twin members are the twin sieve, file and all.
            let mut a = RecordSieve::with_members(m, lo, hi, &[Member::minus(0), Member::plus(0)]).unwrap();
            let mut t = RecordSieve::new(m, lo, hi).unwrap();
            a.sieve_to(b, 2).unwrap();
            t.sieve_to(b, 2).unwrap();
            assert_eq!(a, t);
            let (pa, pt) = (tmp_path("twin_members"), tmp_path("twin_new"));
            a.save(&pa).unwrap();
            t.save(&pt).unwrap();
            assert_eq!(std::fs::read(&pa).unwrap(), std::fs::read(&pt).unwrap());
            assert_eq!(std::fs::read(&pt).unwrap()[8], KIND_RECORD, "a twin sieve file is as before");
            std::fs::remove_file(&pa).unwrap();
            std::fs::remove_file(&pt).unwrap();
        }
        assert!(RecordSieve::with_members(64, 1, 100, &[]).is_err());
    }

    #[test]
    fn threads_do_not_change_survivors() {
        let b = 10_000_000u64;
        let mut runs = Vec::new();
        for t in [1usize, 4, 12] {
            let mut r = RecordSieve::new(1000, 1, 200_001).unwrap();
            let rs = r.sieve_to(b, t).unwrap();
            let mut f = FamilySieve::new(TABLE_K20.parse().unwrap(), 300, 1, 100_000).unwrap();
            let fs = f.sieve_to(b, t).unwrap();
            runs.push((r.survivors(), rs.removed, f.survivors(), fs.removed));
        }
        assert!(!runs[0].0.is_empty() && !runs[0].2.is_empty());
        assert_eq!(runs[0], runs[1]);
        assert_eq!(runs[0], runs[2]);
    }

    #[test]
    fn stages_equal_single_pass() {
        let mut a = RecordSieve::new(200, 101, 300_000).unwrap();
        let s1 = a.sieve_to(10_000, 4).unwrap();
        let s2 = a.sieve_to(1_000_000, 4).unwrap();
        assert_eq!((s1.from_p, s1.to_p, s2.from_p, s2.to_p), (3, 10_000, 10_000, 1_000_000));
        let mut b = RecordSieve::new(200, 101, 300_000).unwrap();
        let s = b.sieve_to(1_000_000, 4).unwrap();
        assert_eq!(a.survivors(), b.survivors());
        assert_eq!(s1.removed + s2.removed, s.removed);
        assert_eq!(a, b);

        let k: Integer = "78".parse().unwrap();
        let mut a = FamilySieve::new(k.clone(), 40, 7, 150_000).unwrap();
        let s1 = a.sieve_to(10_000, 4).unwrap();
        let s2 = a.sieve_to(1_000_000, 4).unwrap();
        let mut b = FamilySieve::new(k, 40, 7, 150_000).unwrap();
        let s = b.sieve_to(1_000_000, 4).unwrap();
        assert_eq!(a.survivors(), b.survivors());
        assert_eq!(s1.removed + s2.removed, s.removed);
        assert_eq!(a, b);
        // Sieving again to a depth already reached removes nothing.
        let s3 = a.sieve_to(500_000, 2).unwrap();
        assert_eq!(s3.removed, 0);
        assert_eq!(a, b);
    }

    #[test]
    fn checkpoint_round_trip() {
        // Record mode.
        let mut a = RecordSieve::new(1000, 5, 100_000).unwrap();
        a.sieve_to(100_000, 2).unwrap();
        let path = tmp_path("record");
        a.save(&path).unwrap();
        let mut b = RecordSieve::load(&path).unwrap();
        assert_eq!(a, b);
        assert_eq!(b.depth(), 100_000);
        a.sieve_to(1_000_000, 2).unwrap();
        b.sieve_to(1_000_000, 2).unwrap();
        assert_eq!(a, b);
        // A record checkpoint is not a family checkpoint.
        assert!(FamilySieve::load(&path).is_err());
        // A damaged or truncated file is refused.
        let mut bytes = std::fs::read(&path).unwrap();
        let mid = bytes.len() / 2;
        bytes[mid] ^= 1;
        std::fs::write(&path, &bytes).unwrap();
        assert!(RecordSieve::load(&path).is_err());
        bytes[mid] ^= 1;
        std::fs::write(&path, &bytes[..bytes.len() - 3]).unwrap();
        assert!(RecordSieve::load(&path).is_err());
        std::fs::remove_file(&path).unwrap();

        // Family mode with a large k; saving over an existing file works.
        let mut a = FamilySieve::new(TABLE_K20.parse().unwrap(), 300, 3, 90_000).unwrap();
        a.sieve_to(50_000, 2).unwrap();
        let path = tmp_path("family");
        a.save(&path).unwrap();
        a.sieve_to(100_000, 2).unwrap();
        a.save(&path).unwrap();
        let mut b = FamilySieve::load(&path).unwrap();
        assert_eq!(a, b);
        a.sieve_to(1_000_000, 2).unwrap();
        b.sieve_to(1_000_000, 2).unwrap();
        assert_eq!(a, b);
        assert!(RecordSieve::load(&path).is_err());
        assert!(!path.with_extension("ckpt.tmp").exists());
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn refuses_p_not_below_n() {
        // Record: K_min = 1, m = 2, N - 1 = 3: any B >= 3 would let p = 3 equal the number.
        let mut s = RecordSieve::new(2, 1, 1001).unwrap();
        assert!(s.sieve_to(100, 1).is_err());
        assert_eq!(s.depth(), 3, "a refused stage changes nothing");
        // K_min = 3 (k_lo even moves to the next odd), m = 4: K_min*2^m - 1 = 47.
        let mut s = RecordSieve::new(4, 2, 1001).unwrap();
        assert!(s.sieve_to(47, 1).is_err());
        assert!(s.sieve_to(46, 1).is_ok());
        // Family: k = 3, c_lo = 1, e = 1: N - 1 = 11.
        let mut f = FamilySieve::new(Integer::from(3u32), 1, 1, 1000).unwrap();
        assert!(f.sieve_to(11, 1).is_err());
        assert!(f.sieve_to(11 - 1, 1).is_ok());
        // Empty or invalid ranges are refused at construction.
        assert!(RecordSieve::new(10, 0, 100).is_err());
        assert!(RecordSieve::new(10, 9, 9).is_err());
        assert!(FamilySieve::new(Integer::from(3u32), 5, 0, 100).is_err());
        assert!(FamilySieve::new(Integer::from(0u32), 5, 1, 100).is_err());
    }

    /// Primes near 2^bits of the form a*2^t + 1 (high 2-adic order of p - 1) and the next prime above 2^bits.
    fn spot_primes() -> Vec<u64> {
        let mut out = Vec::new();
        for (bits, t) in [(33u32, 20u32), (40, 24), (61, 30), (62, 40)] {
            let mut a = (1u64 << bits) >> t;
            loop {
                let p = (a << t) + 1;
                if Integer::from(p).is_probably_prime(40) != rug::integer::IsPrime::No {
                    out.push(p);
                    break;
                }
                a += 1;
            }
            let q = Integer::from(1u64 << bits).next_prime().to_u64().unwrap();
            out.push(q);
        }
        out.push((1u64 << 61) - 1); // Mersenne prime, p = 3 mod 4
        out
    }

    #[test]
    fn large_prime_sqrt_inv() {
        let mut st = 0x2545F4914F6CDD1Du64;
        let mut next = || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        let ps = spot_primes();
        assert!(ps.iter().any(|&p| (p - 1).trailing_zeros() >= 30 && p % 8 == 1));
        for p in ps {
            for _ in 0..200 {
                let x = next() % (p - 1) + 1;
                let a = mulmod(x, x, p);
                let r = sqrt_mod(a, p).expect("a square has a root");
                assert_eq!(mulmod(r, r, p), a, "sqrt {a} mod {p}");
                let i = inv(x, p).unwrap();
                assert_eq!(mulmod(i, x, p), 1, "inv {x} mod {p}");
                let y = next() % (p - 1) + 1;
                if jacobi_u64(y, p) == -1 {
                    assert!(sqrt_mod(y, p).is_none());
                }
            }
            // The Montgomery form used by the sieve agrees with plain arithmetic.
            let mt = Mont::new(p);
            for _ in 0..200 {
                let (a, e) = (next() % p, next() % 100_000);
                assert_eq!(mt.pow(a, e), crate::modp::powmod(a, e, p), "mont pow mod {p}");
                let x = next() % (p - 1) + 1;
                let a = mulmod(x, x, p);
                let r = mt.sqrt_residue(a).unwrap();
                assert_eq!(mulmod(r, r, p), a, "mont sqrt {a} mod {p}");
            }
        }
    }

    #[test]
    fn mont_sqrt_small_primes() {
        for p in primes_in(3, 3000) {
            let mt = Mont::new(p);
            for x in 1..p {
                let a = (x * x) % p;
                let r = mt.sqrt_residue(a).unwrap();
                assert_eq!((r * r) % p, a, "mont sqrt {a} mod {p}");
                assert_eq!(mt.pow(x, p - 2) * x % p, 1);
            }
        }
    }

    /// Record mode at calibration size: every BPSW twin K·2^954 ∓ 1 found by the independent numpy sieve plus
    /// BPSW in results/stage2/checks/twinrate_m954.json (k0 = 592400000001, count = 8,000,000 odd K, 36 twins,
    /// copied here by hand) must survive kt's RecordSieve to 2^26, the depth of cal_rec_300. The full block
    /// (1 MB of bits) is used. `cargo test -p kt-core --release -- --ignored record_sieve_keeps_bpsw_twins_m954`.
    #[test]
    #[ignore]
    fn record_sieve_keeps_bpsw_twins_m954() {
        const M: u32 = 954;
        const K0: u64 = 592_400_000_001;
        const COUNT: u64 = 8_000_000;
        const TWINS: [u64; 36] = [
            592400117103, 592400407347, 592400940297, 592400987643, 592401025773, 592401068175,
            592401813867, 592402263117, 592402870257, 592403184915, 592404079173, 592404396495,
            592406324955, 592407278895, 592407826257, 592408013253, 592408105725, 592408654875,
            592410381117, 592410388455, 592410582855, 592410616473, 592410805695, 592410888615,
            592411639713, 592411895457, 592412723805, 592413062733, 592413506043, 592413789957,
            592414108617, 592414136997, 592414932165, 592414964643, 592415291163, 592415736243,
        ];
        let mut s = RecordSieve::new(M, K0, K0 + 2 * COUNT).unwrap();
        s.sieve_to(1 << 26, 4).unwrap();
        assert_eq!(s.depth(), 1 << 26);
        let surv = s.survivors();
        assert!(surv.len() < COUNT as usize / 10, "the sieve removed little: {} survivors", surv.len());
        let lost: Vec<u64> = TWINS.iter().copied().filter(|k| surv.binary_search(k).is_err()).collect();
        assert!(lost.is_empty(), "twins removed by the sieve: {lost:?}");
    }

    /// Speed per thread near 10^9 and 10^11 (release only):
    /// `cargo test -p kt-core --release -- --ignored sieve_speed --nocapture`.
    #[test]
    #[ignore]
    fn sieve_speed() {
        for lo in [1_000_000_000u64, 100_000_000_000] {
            let width = 200_000_000u64;
            let nprimes = crate::primes::PrimeChunks::new(lo, lo + width).map(|c| c.len()).sum::<usize>();
            let t = std::time::Instant::now();
            let _ = crate::primes::PrimeChunks::new(lo, lo + width).map(|c| c.len()).sum::<usize>();
            let gen = t.elapsed().as_secs_f64();
            let mut r = RecordSieve::new(33_218, 1, 2_000_001).unwrap();
            r.depth = lo;
            let rs = r.sieve_to(lo + width, 1).unwrap();
            let mut f = FamilySieve::new(TABLE_K20.parse().unwrap(), 16_000, 1, 1_000_000).unwrap();
            f.depth = lo;
            let fs = f.sieve_to(lo + width, 1).unwrap();
            println!(
                "p near {lo:e}: {nprimes} primes; generation alone {:.2e}/s; record (m = 33218) {:.2e}/s; family (20-digit k, e = 16000) {:.2e}/s per thread",
                nprimes as f64 / gen,
                nprimes as f64 / rs.seconds,
                nprimes as f64 / fs.seconds
            );
        }
    }
}
