"""A proven range for log L(1, chi_D), valid under the Riemann hypothesis for L(s, chi_D), on the graphics card.
kt_verify.py turns it into ranges for the single constants C(P) of k n^2 - 1 (D = 4k) and C(Q) of k n^2 + 1 (D = -4k).

Source: H. te Riele and H. C. Williams, "New computations concerning the Cohen-Lenstra heuristics",
Experimental Math. 12 (2003) 99-113, section 3 ("A modification of Bach's result"), formula (3-2):

    | log L(1, chi) - sum_{i<T} a_i log B(T + i, chi) |  <  A(T, m) = c(m) G(T) + H(T)        (under RH for L(s, chi))

for a non-principal character chi modulo m, where B(x, chi) = prod_{q < x} q / (q - chi(q)),
a_i = (T + i) log(T + i) / S(T), S(T) = sum_{i<T} (T + i) log(T + i), c(m) = (2/3)(log m + 5/3),
and G, H are the expressions on p. 105 of that paper (functions G and H below).

log_L_interval(D, ...) applies it to the Kronecker character chi_D with m = |D|. kt_verify.py calls it with the
fundamental discriminant D0 (a primitive character, conductor |D0|) and adds the Euler factor at 2 exactly.

  python software/bach_bound.py     self-check: the bound reproduces the paper's table; the ranges contain the known
                                    exact values (four constants of n^2 + n + A, and L(1, chi_D) for D = +-4k from
                                    PARI's analytic lfun). The odd primes below 10^9 are sieved once and kept in
                                    results/primes_to_1000000000.npy (about 200 MB, not in git).
"""
import math
import os

import numpy as np

import _paths
import cupy as cp

OUT = str(_paths.RESULTS)
CONST_C = 1.25506
LAM = 2 * (2 ** 1.5 - 1) / 3
T_DEFAULT = 5 * 10 ** 8

KERNEL = r'''
typedef unsigned int u32;
typedef unsigned long long u64;
// chi(p) = Legendre symbol of D modulo the odd prime p, where |D| is given as 32-bit limbs, top limb first
extern "C" __global__ void chi(const u32* ps, int count, const u32* limbs, int nl, int negative, signed char* out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    u64 p = ps[i], r = 0;
    for (int k = 0; k < nl; k++) r = ((r << 32) | limbs[k]) % p;
    if (negative && r) r = p - r;
    if (r == 0) { out[i] = 0; return; }
    u64 e = (p - 1) >> 1, x = r, acc = 1;
    while (e) { if (e & 1ULL) acc = acc * x % p; x = x * x % p; e >>= 1; }
    out[i] = (acc == 1ULL) ? 1 : -1;
}
'''
_k = None

_primes = {}


def primes_upto(limit):
    """Odd primes up to limit as uint32, from a segmented sieve; cached in results/."""
    limit = int(limit)
    if limit in _primes:
        return _primes[limit]
    path = os.path.join(OUT, f"primes_to_{limit}.npy")
    if os.path.exists(path):
        _primes[limit] = np.load(path)
        return _primes[limit]
    root = math.isqrt(limit)
    small = np.ones(root + 1, bool)
    small[:2] = False
    for p in range(2, math.isqrt(root) + 1):
        if small[p]:
            small[p * p::p] = False
    base = np.nonzero(small)[0][1:]
    out = [base.astype(np.uint32)]
    seg = 1 << 25
    lo = root + 1 if (root + 1) % 2 else root + 2
    while lo <= limit:
        size = min(seg, (limit - lo) // 2 + 1)
        mark = np.ones(size, bool)
        for p in base.tolist():
            start = max(p * p, (lo + p - 1) // p * p)
            if start % 2 == 0:
                start += p
            mark[(start - lo) // 2::p] = False
        out.append((lo + 2 * np.nonzero(mark)[0]).astype(np.uint32))
        lo += 2 * size
    res = np.concatenate(out)
    os.makedirs(OUT, exist_ok=True)
    np.save(path, res)
    _primes[limit] = res
    return res


def U(x):
    return 0.5 * ((2 * x - 1) ** 2 * (math.log(2 * x - 1) - 0.5) - x * x * (math.log(x) - 0.5))


def G(x):
    L = math.log(x)
    return (x ** 1.5 / U(x) * (1 + 2 ** 1.5 + 5 * LAM + 7 * LAM / L + 4 * LAM / L ** 2)
            + 12 / (x * L) + 8 / (x * L ** 2) + 4 / (x * L ** 3) + 12 / (x * x * L) + 15 / (2 * x * x * L ** 2) + 3 / (x * x * L ** 3))


def H(x):
    L = math.log(x)
    return (4 * CONST_C * LAM * x ** 1.5 / U(x) + 3 * CONST_C / (math.log(2) * x ** (2 / 3)) + 6 / x + (10 + 2 * math.log(2)) / (x * L)
            + 6 / (x * L ** 2) + 2 / (x * L ** 3) + 4 / (x * x * L) + 5 / (2 * x * x * L ** 2) + 1 / (x * x * L ** 3))


def bound(T, m):
    return (2 / 3) * (math.log(m) + 5 / 3) * G(T) + H(T)


def kronecker2(D):
    """Kronecker symbol (D/2) for a discriminant D (D = 0 or 1 mod 4)."""
    return 0 if D % 2 == 0 else (1 if D % 8 in (1, 7) else -1)


def chi_values(primes_gpu, D):
    """(D/p) for every odd prime p in primes_gpu, as an int8 numpy array (0 where p | D)."""
    global _k
    if _k is None:
        _k = cp.RawKernel(KERNEL, "chi")
    m = abs(int(D))
    limbs = []
    while m:
        limbs.append(m & 0xFFFFFFFF)
        m >>= 32
    limbs = cp.asarray(np.array(limbs[::-1], np.uint32))
    out = cp.empty(len(primes_gpu), cp.int8)
    n = len(primes_gpu)
    _k(((n + 255) // 256,), (256,), (primes_gpu, np.int32(n), limbs, np.int32(len(limbs)), np.int32(D < 0), out))
    return cp.asnumpy(out)


class Weights:
    """For a prime q with T <= q < 2T, the weight of its term is 1 - F(q - T)/S, F(j) = sum_{i<=j} (T+i) log(T+i)."""

    def __init__(self, T, primes):
        self.T = T
        self.split = int(np.searchsorted(primes, T))                # primes[:split] < T
        upper = primes[self.split:].astype(np.int64) - T            # indices j = q - T, increasing
        F = np.empty(len(upper))
        running, step, pos = 0.0, 10 ** 7, 0
        for c0 in range(0, T, step):
            i = np.arange(c0, min(c0 + step, T), dtype=np.float64) + T
            cs = np.cumsum(i * np.log(i)) + running
            end = int(np.searchsorted(upper, c0 + len(i)))
            F[pos:end] = cs[upper[pos:end] - c0]
            pos, running = end, float(cs[-1])
        self.S = running
        self.w_upper = 1.0 - F / self.S


def setup(T=T_DEFAULT):
    """(T, odd primes below 2T, the same on the card, weights)."""
    primes = primes_upto(10 ** 9)
    primes = primes[primes < 2 * T]
    return T, primes, cp.asarray(primes), Weights(T, primes)


def log_L_interval(D, T, primes, primes_gpu, weights, chi=None):
    """(estimate, bound): |log L(1, chi_D) - estimate| < bound under RH for L(s, chi_D), with m = |D|.
    primes: odd primes below 2T (numpy uint32), primes_gpu the same on the card. chi: (D/p) on those primes if known."""
    D = int(D)
    if chi is None:
        chi = chi_values(primes_gpu, D)
    chi = chi.astype(np.float64)
    q = primes.astype(np.float64)
    term = np.log(q / (q - chi))                                    # log of one Euler factor of L(1, chi)
    c2 = kronecker2(D)
    est = (math.log(2 / (2 - c2)) + float(term[:weights.split].sum())
           + float((term[weights.split:] * weights.w_upper).sum()))
    return est, bound(T, abs(D))


def _corr(chi, primes):
    """sum over the odd primes of log((1 - chi/(p-1)) / (1 - chi/p)); converges like sum 1/p^2."""
    c = chi.astype(np.float64)
    q = primes.astype(np.float64)
    return float(np.log((1 - c / (q - 1)) / (1 - c / q)).sum())


def main():
    table = [((100, 9999999937), 3.5820), ((1000, 9999999937), 0.6450), ((5000, 9999999937), 0.2224), ((1000, 199999999949), 0.7136)]
    ok = True
    for (T, p), want in table:
        got = bound(T, p)
        ok &= abs(got - want) < 5e-5
        print(f"A({T}, {p}) = {got:.4f}   (te Riele and Williams: {want:.4f})", flush=True)
    T, primes, primes_gpu, weights = setup()
    # constants C = (2/3) / L(1, chi_D) * prod_{p odd} (1 - chi/(p-1)) / (1 - chi/p) of n^2 + n + A, D = 1 - 4A
    known = [(41, 3.3197732), (132874279528931, 5.0870883), (3399714628553118047, 5.3670819), (7973353767905339111, 5.4415815)]
    for A, exact in known:
        D = 1 - 4 * A
        chi = chi_values(primes_gpu, D)
        est, a = log_L_interval(D, T, primes, primes_gpu, weights, chi)
        log_c = math.log(2 / 3) + _corr(chi, primes) - est
        lo, hi = math.exp(log_c - a), math.exp(log_c + a)
        inside = lo <= exact <= hi
        ok &= inside
        print(f"n^2+n+{A}: [{lo:.6f}, {hi:.6f}], exact C {exact} -> {'inside' if inside else 'OUTSIDE'}", flush=True)
    # L(1, chi_D) for D = +-4k (D fundamental or 4 D0), exact values from PARI's analytic lfun (not class numbers)
    known_L = [(4 * 1234567, 1.3861392139462772902), (-4 * 1234567, 0.7012037362206522802),
               (4 * 223092870, 0.9738211227223640622), (-4 * 223092870, 1.0769039958078870952),
               (4 * 1000000021, 1.5305514612029279467), (-4 * 1000000021, 0.7465843003354418954),
               (28, 1.0464548847561669767), (-12, 0.9068996821171089253)]
    for D, exact in known_L:
        est, a = log_L_interval(D, T, primes, primes_gpu, weights)
        lo, hi = math.exp(est - a), math.exp(est + a)
        inside = lo <= exact <= hi
        ok &= inside
        print(f"L(1, chi_{D}): [{lo:.8f}, {hi:.8f}], exact {exact:.8f} -> {'inside' if inside else 'OUTSIDE'}",
              flush=True)
    print("SELF-CHECK", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
