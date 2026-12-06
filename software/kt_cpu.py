"""Processor-only scorer for `kt_digits.py run ... --cpu`: every squarefree k of one size scored with NumPy.

score(k) = sum over the primes p < score_to of log((1 - w/p) / (1 - 1/p)^2) (p = 2 included: log 1/2 for odd k), the
same first-pass score as the graphics card's `brute` kernel. Squarefree is exact: every p^2 with p^2 < 10^D is sieved
out. Practical to about 8 digits (a few minutes).
"""
import numpy as np

import _paths  # noqa: F401
import kt_math as tm

CHUNK = 10 ** 7


def score_all(D, score_to=3000, keep=20000):
    """The `keep` best squarefree k >= 2 with D digits, as [(k, score)] sorted by score (then k), best first."""
    lo, hi = max(2, 10 ** (D - 1)), 10 ** D
    sq_primes = [int(p) for p in tm.primes_upto(int(hi ** 0.5) + 1)]
    ps = tm.small_primes(score_to)
    tabs = {p: tm.log_factor_table(p).astype(np.float64) for p in ps}
    best_k, best_s = np.zeros(0, np.int64), np.zeros(0, np.float64)
    for start in range(lo, hi, CHUNK):
        n = min(CHUNK, hi - start)
        ok = np.ones(n, bool)
        for p in sq_primes:
            q = p * p
            if q >= hi:
                break
            first = (-start) % q
            ok[first::q] = False
        acc = np.zeros(n, np.float64)
        for p in ps:
            t = tabs[p]
            acc += np.resize(np.roll(t, -(start % p)), n)      # k = start + i  ->  t[(start + i) mod p]
        ks = np.arange(start, start + n, dtype=np.int64)[ok]
        sc = acc[ok]
        best_k, best_s = np.concatenate([best_k, ks]), np.concatenate([best_s, sc])
        order = np.lexsort((best_k, -best_s))[:keep]
        best_k, best_s = best_k[order], best_s[order]
    return [(int(k), float(s)) for k, s in zip(best_k, best_s)]
