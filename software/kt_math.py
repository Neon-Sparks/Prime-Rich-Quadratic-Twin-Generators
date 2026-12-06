"""Maths for the twin family P(n) = k n^2 - 1, Q(n) = k n^2 + 1 (k >= 2 squarefree). Processor only (no graphics card).

For an odd prime p not dividing k, k n^2 = 1 has 1 + (k/p) solutions n mod p and k n^2 = -1 has 1 + (-k/p); the two
sets never meet, so
    w(p) = 2 + (k/p) + (-k/p)        n mod p for which p divides P(n) * Q(n).
If p | k then P = -1 and Q = 1 mod p, so w = 0 and rho_P = rho_Q = 0 (never 1 + chi).  At p = 2: k even gives two odd
values (w = 0); k odd gives two even values for odd n (w = 1, rho_P = rho_Q = 1).

Constants (Bateman-Horn, normalised so that two random odd numbers of the same size give 1):
    C2(k)  = (1/4) prod_p (1 - w/p) / (1 - 1/p)^2           twin constant (the 1/4 is the factor 1/2 per number at p = 2)
    C(P)   = (1/2) prod_p (1 - rho_P/p) / (1 - 1/p)         single constant of k n^2 - 1,  C(Q) likewise
    R      = C2 / (C(P) C(Q)) = prod_p (1 - w/p) / ((1 - rho_P/p)(1 - rho_Q/p)),
so at p = 2 an odd k contributes 1/2 to each of C(P), C(Q) and 2 to R, an even k contributes 1 to each.
The expected number of n with P and Q both prime is about C2 * 4 * sum 1/(ln P ln Q) (the "4" undoes the 1/4 in C2).
"""
import math

import numpy as np

IMPOSSIBLE = -1.0e6          # log factor meaning "w >= p" (C2 = 0); unused by this family, kept for kernel tables


# ------------------------------------------------------------------ primes ----------
def primes_upto(limit):
    """Primes <= limit as a uint32 array (2 included)."""
    s = np.ones(limit + 1, bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(limit ** 0.5) + 1, 2):
        if s[i]:
            s[i * i::2 * i] = False
    return np.nonzero(s)[0].astype(np.uint32)


def small_primes(limit):
    """Primes below limit, as a list of Python ints."""
    return [int(p) for p in primes_upto(max(limit - 1, 2)) if p < limit]


_ODD = {}


def odd_primes(limit):
    """Odd primes below limit as a uint32 array (a copy of a cached array)."""
    if limit not in _ODD:
        pr = primes_upto(max(limit, 2))
        _ODD[limit] = pr[(pr > 2) & (pr < limit)]
    return _ODD[limit].copy()


# ------------------------------------------------------------------ one prime at a time ----------
def omega(k, p):
    """Number of n mod p with p | (k n^2 - 1)(k n^2 + 1), counted directly (k may be any size)."""
    k = int(k) % p
    return sum(1 for n in range(p) if ((k * n * n - 1) * (k * n * n + 1)) % p == 0)


def _chi_tables(p):
    """((k/p), (-k/p)) over k mod p for odd p, as int64 arrays (0 where p | k)."""
    r = np.arange(p, dtype=np.int64)
    sq = np.zeros(p, bool)
    sq[(r * r) % p] = True
    leg = np.where(r == 0, 0, np.where(sq, 1, -1))
    return leg, leg[(-r) % p]


def rho_tables(p):
    """(rho_P, rho_Q) over k mod p: roots mod p of k n^2 - 1 and of k n^2 + 1. p = 2: ([0, 1], [0, 1])."""
    if p == 2:
        return np.array([0, 1], dtype=np.int64), np.array([0, 1], dtype=np.int64)
    c1, c2 = _chi_tables(p)
    zero = np.arange(p) == 0
    return np.where(zero, 0, 1 + c1), np.where(zero, 0, 1 + c2)


def omega_table(p):
    """w over k mod p. p = 2: [0, 1]. Odd p: 0 at k = 0, else 2 + (k/p) + (-k/p)."""
    if p == 2:
        return np.array([0, 1], dtype=np.int64)
    rp, rq = rho_tables(p)
    return rp + rq


def best_table(p):
    """Boolean over k mod p: k gives the smallest possible w at p (p = 3 mod 4: only 0; p = 1 mod 4: 0 and the
    non-residues; p = 2: 0)."""
    w = omega_table(p)
    return w == w.min()


def log_factor_table(p):
    """log of the normalised twin factor (1 - w/p) / (1 - 1/p)^2 over k mod p, float64 (p = 2: [0.0, log 0.5] -
    the overall 1/4 is folded into p = 2, index = k mod 2)."""
    if p == 2:
        return np.array([0.0, math.log(0.5)])
    w = omega_table(p).astype(np.float64)
    out = np.full(p, IMPOSSIBLE)
    ok = w < p
    out[ok] = np.log1p(-w[ok] / p) - 2 * math.log1p(-1 / p)
    return out


# ------------------------------------------------------------------ whole products ----------
def big_mod(value, primes):
    """value mod p for a Python int of any size and a uint32 array of primes (< 2^31)."""
    p = primes.astype(np.uint64)
    acc = np.zeros(len(p), np.uint64)
    power = np.ones(len(p), np.uint64)
    two32 = np.uint64(2 ** 32) % p
    v = abs(int(value))
    while v:
        acc = (acc + np.uint64(v & 0xFFFFFFFF) % p * power) % p
        power = power * two32 % p
        v >>= 32
    return acc


def legendre_vec(d, p):
    """Legendre symbols for uint64 arrays d (already reduced mod p) and p (odd primes < 2^31)."""
    e = (p - 1) >> np.uint64(1)
    x = d.copy()
    r = np.ones_like(p)
    while np.any(e):
        odd = (e & np.uint64(1)).astype(bool)
        r = np.where(odd, r * x % p, r)
        x = x * x % p
        e = e >> np.uint64(1)
    return np.where(d == 0, 0, np.where(r == 1, 1, -1)).astype(np.int64)


def constants(k, limit=10 ** 7):
    """Products over the primes below limit (p = 2 included): twin C2, single C_P (k n^2 - 1), C_Q (k n^2 + 1), and
    R = C2 / (C_P C_Q), the last built factor by factor. Works for k of any size."""
    k = int(k)
    pr = odd_primes(limit)
    p = pr.astype(np.uint64)
    km = big_mod(k, pr)
    chi_p = legendre_vec(km, p)                          # (k/p), 0 if p | k
    chi_q = legendre_vec((p - km) % p, p)                # (-k/p)
    divides = km == 0
    rp = np.where(divides, 0, 1 + chi_p).astype(np.float64)
    rq = np.where(divides, 0, 1 + chi_q).astype(np.float64)
    w = rp + rq
    pf = pr.astype(np.float64)
    lone = 2 * np.log1p(-1 / pf)
    log_c2 = float(np.sum(np.log1p(-w / pf) - lone)) if np.all(w < pf) else -math.inf
    log_cp = float(np.sum(np.log1p(-rp / pf) - np.log1p(-1 / pf)))
    log_cq = float(np.sum(np.log1p(-rq / pf) - np.log1p(-1 / pf)))
    log_r = float(np.sum(np.log1p(-w / pf) - np.log1p(-rp / pf) - np.log1p(-rq / pf)))
    if limit > 2:                                        # p = 2
        if k % 2:
            log_c2 += math.log(0.5)
            log_cp += math.log(0.5)
            log_cq += math.log(0.5)
            log_r += math.log(2.0)
    return {"C2": math.exp(log_c2), "C_P": math.exp(log_cp), "C_Q": math.exp(log_cq), "R": math.exp(log_r),
            "primes_below": limit}


def is_squarefree_upto(k, bound):
    """True if no p^2 divides k for primes p < bound."""
    k = int(k)
    return all(k % (p * p) for p in small_primes(bound))


# ------------------------------------------------------------------ direct count ----------
def is_prime(n):
    """BPSW primality test via gmpy2 (no known counterexample; exact below 2^64)."""
    import gmpy2
    n = gmpy2.mpz(n)
    return n >= 2 and bool(gmpy2.is_strong_bpsw_prp(n)) if n > 37 else int(n) in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def count_twins(k, n_max=100_000, n_min=1):
    """(pairs found, expected sum) for n_min <= n < n_max: n with k n^2 - 1 and k n^2 + 1 both prime, and
    sum 1/(ln P ln Q) (terms with P < 2, i.e. k = 2, n = 1, are left out of the sum). Expected count = 4 C2 * sum."""
    k = int(k)
    found, s = 0, 0.0
    for n in range(n_min, n_max):
        m = k * n * n
        if m - 1 >= 2:
            s += 1.0 / (math.log(m - 1) * math.log(m + 1))
            if is_prime(m - 1) and is_prime(m + 1):
                found += 1
    return found, s


def count_job(job):
    k, n_max = job
    c, s = count_twins(k, n_max)
    return k, c, s
