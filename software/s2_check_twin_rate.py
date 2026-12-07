"""Independent check of the twin rate and of `kt test` on every -1 prime (Task 6).

For a block of odd K at a given m: sieve both sides K*2^m -/+ 1 to B0 with numpy,
test the -1 side of every survivor with gmpy2 BPSW, test the +1 side of every
-1 prime with BPSW, then run `kt test` on every -1 prime and compare both
verdicts. Also reports twins found against twins expected,
(-1 primes) * e^gamma ln B0 / ln N.

Usage: python software/s2_check_twin_rate.py --m 3280 --k0 549755813889 --count 9000000 --out ...
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
from multiprocessing import Pool

import gmpy2
import numpy as np

KT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "generator", "target",
                                  "release", "kt.exe"))
GAMMA = 0.5772156649015329


def primes_below(n):
    s = np.ones(n, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = False
    return np.nonzero(s)[0]


def bpsw(args):
    k, m, sign = args
    return k, bool(gmpy2.is_bpsw_prp((gmpy2.mpz(k) << m) + sign))


def kt_test(k, m):
    out = subprocess.run([KT, "test", "--k", str(k), "--m", str(m)],
                         capture_output=True, text=True, check=True).stdout
    minus = re.search(r"K\*2\^m-1: (prime|composite)", out).group(1) == "prime"
    plus = re.search(r"K\*2\^m\+1: (prime|composite)", out).group(1) == "prime"
    return minus, plus


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--k0", type=int, required=True)
    ap.add_argument("--count", type=int, required=True)
    ap.add_argument("--b0", type=int, default=1_000_000)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    m, k0, n = a.m, a.k0 | 1, a.count

    # K = k0 + 2i, i in [0, n). Remove i with p | K*2^m - 1 or p | K*2^m + 1, odd p < b0.
    alive = np.ones(n, dtype=bool)
    for p in primes_below(a.b0)[1:]:
        p = int(p)
        r = pow(pow(2, m, p), -1, p)          # K = +-2^-m mod p
        inv2 = (p + 1) // 2
        for res in (r, p - r):
            i0 = ((res - k0) * inv2) % p
            alive[i0::p] = False
    ks = [k0 + 2 * int(i) for i in np.nonzero(alive)[0]]
    print(f"m={m}: {n} odd K from {k0}, {len(ks)} survive the sieve to {a.b0}", flush=True)

    with Pool(12) as pool:
        mres = pool.map(bpsw, [(k, m, -1) for k in ks], chunksize=16)
        mprimes = [k for k, ok in mres if ok]
        pres = dict(pool.map(bpsw, [(k, m, 1) for k in mprimes], chunksize=4))
    twins = [k for k in mprimes if pres[k]]
    ln_n = math.log(k0) + m * math.log(2)
    p1 = math.exp(GAMMA) * math.log(a.b0) / ln_n
    print(f"BPSW: {len(ks)} -1 tests, {len(mprimes)} -1 primes (expected "
          f"{len(ks) * p1:.1f}), {len(twins)} twins (expected {len(mprimes) * p1:.2f} "
          f"from the -1 primes)", flush=True)

    bad = 0
    for k in mprimes:
        km, kp = kt_test(k, m)
        if not km or kp != pres[k]:
            bad += 1
            print(f"DISAGREE K={k}: BPSW 1{int(pres[k])} kt {int(km)}{int(kp)}", flush=True)
    print(f"kt test on all {len(mprimes)} -1 primes: {bad} disagreements")
    if a.out:
        with open(a.out, "w") as f:
            json.dump({"m": m, "k0": k0, "count": n, "b0": a.b0, "survivors": len(ks),
                       "minus_primes": len(mprimes), "expected_minus_primes": len(ks) * p1,
                       "twins": [str(k) for k in twins],
                       "expected_twins": len(mprimes) * p1,
                       "kt_disagreements": bad}, f, indent=1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
