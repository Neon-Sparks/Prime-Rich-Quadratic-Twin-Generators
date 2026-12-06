"""Independent small search for kn^2 - 1, kn^2 + 1 (processor only, uses kt_math only).

For every squarefree k of D digits (D = 1..7): sum of the log twin factors over the primes below 10^4, top 300
extended to the primes below 10^5, best named; then compared with the best k in results/kt_digits.json.

    python software/check_small.py 7 [--tag run1] [--results DIR]

The squarefree test is its own code (trial division by squares of primes), not kt_math.is_squarefree_upto.
"""
import argparse
import json
import math
import os
import sys

import numpy as np

import kt_math as tm

STAGE1 = 10 ** 4
STAGE2 = 10 ** 5
KEEP = 300
TIE = 1e-9
CHUNK = 2_000_000


def squarefree_mask(lo, hi):
    """Boolean array for k = lo..hi-1: True when no q^2 divides k (trial division by every q up to sqrt(hi))."""
    k = np.arange(lo, hi, dtype=np.int64)
    ok = np.ones(len(k), bool)
    q = 2
    while q * q < hi:
        if all(q % r for r in range(2, int(math.isqrt(q)) + 1)):   # q prime by trial division
            ok &= (k % (q * q)) != 0
        q += 1
    return ok


def score(k, plo, phi, tables):
    """Sum over primes plo <= p < phi of log_factor_table(p)[k mod p] for an int64 array k."""
    s = np.zeros(len(k))
    for p in tm.small_primes(phi):
        if p < plo:
            continue
        if p not in tables:
            tables[p] = tm.log_factor_table(p)
        s += tables[p][k % p]
    return s


def best_for_size(D):
    """Returns (best k, its log C2 to 10^5, second best k, its score, number of squarefree k)."""
    lo, hi = (1 if D == 1 else 10 ** (D - 1)), 10 ** D
    tables = {}
    top_k = np.zeros(0, np.int64)
    top_s = np.zeros(0)
    count = 0
    for a in range(lo, hi, CHUNK):
        b = min(a + CHUNK, hi)
        k = np.arange(a, b, dtype=np.int64)[squarefree_mask(a, b)]
        count += len(k)
        s = score(k, 0, STAGE1, tables)
        if len(k) > KEEP:
            idx = np.argpartition(-s, KEEP)[:KEEP]
            k, s = k[idx], s[idx]
        top_k = np.concatenate([top_k, k])
        top_s = np.concatenate([top_s, s])
        if len(top_k) > KEEP:
            idx = np.argpartition(-top_s, KEEP)[:KEEP]
            top_k, top_s = top_k[idx], top_s[idx]
    top_s = top_s + score(top_k, STAGE1, STAGE2, tables)
    order = np.argsort(-top_s, kind="stable")
    top_k, top_s = top_k[order], top_s[order]
    second = (int(top_k[1]), float(top_s[1])) if len(top_k) > 1 else (None, None)
    return int(top_k[0]), float(top_s[0]), second[0], second[1], count


def gpu_best(path, tag, D):
    with open(os.path.join(path, "kt_digits.json")) as f:
        data = json.load(f)
    rec = data["runs"][tag][str(D)]
    return int(rec["best"][0]["k"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("sizes", type=int, help="check sizes 1..N digits")
    ap.add_argument("--tag", default="run1")
    ap.add_argument("--results", default=None)
    a = ap.parse_args(argv)
    if a.results is None:
        a.results = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    bad = []
    for D in range(1, a.sizes + 1):
        k, s, k2, s2, n = best_for_size(D)
        g = gpu_best(a.results, a.tag, D)
        c2 = math.exp(s)
        if g == k:
            verdict = "agree"
        elif k2 is not None and abs(s - s2) < TIE and g in (k, k2):
            verdict = f"tie (k = {k} and {k2} equal within {TIE:g}; card chose {g}), counted as agree"
        else:
            verdict = f"DISAGREE (card k = {g})"
            bad.append((D, k, g))
        print(f"{D} digits: best k = {k}  C2(to 1e5) = {c2:.6f}  ({n} squarefree k)  card k = {g}  {verdict}", flush=True)
    if bad:
        print("DISAGREEMENTS: " + "; ".join(f"{D} digits: check {k}, card {g}" for D, k, g in bad))
        return 1
    print(f"ALL {a.sizes} AGREE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
