"""Independent check of `kt test` at real size (Task 6, T13 follow-up).

Takes a block of odd K near a given start, removes K with a small factor on
either side (trial division by primes < 10^5), tests both sides of every
survivor with gmpy2's BPSW probable-prime test (12 processes), then runs
`kt test` on every K where either side is a BPSW probable prime plus a sample
of composite K, and compares the verdicts side by side.

Usage: python software/s2_check_proofs.py --m 9924 --k0 592400000001 --count 20000
"""
import argparse
import json
import random
import re
import subprocess
import sys
from multiprocessing import Pool

import gmpy2

import os

KT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "generator", "target", "release", "kt.exe"))


def small_primes(n):
    s = bytearray([1]) * n
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(3, n) if s[i]]


def bpsw_pair(args):
    k, m = args
    n = gmpy2.mpz(k) << m
    return k, bool(gmpy2.is_bpsw_prp(n - 1)), bool(gmpy2.is_bpsw_prp(n + 1))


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
    ap.add_argument("--count", type=int, default=20000)
    ap.add_argument("--composites", type=int, default=20)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    ps = small_primes(100000)
    m = a.m
    # Keep K if EITHER side has no factor below 10^5 (each side sieved on its own).
    tp = [(p, pow(2, m, p)) for p in ps]
    ks = []
    k = a.k0 | 1
    for _ in range(a.count):
        minus_ok = plus_ok = True
        for p, t in tp:
            r = (k * t) % p
            if r == 1:
                minus_ok = False
            elif r == p - 1:
                plus_ok = False
            if not (minus_ok or plus_ok):
                break
        if minus_ok or plus_ok:
            ks.append(k)
        k += 2
    print(f"m={m}: {a.count} odd K from {a.k0|1}, {len(ks)} have a side "
          f"free of factors below 1e5", flush=True)

    with Pool(12) as pool:
        res = pool.map(bpsw_pair, [(k, m) for k in ks], chunksize=4)
    prime_any = [r for r in res if r[1] or r[2]]
    comps = [r for r in res if not (r[1] or r[2])]
    random.seed(13)
    sample = prime_any + random.sample(comps, min(a.composites, len(comps)))
    print(f"BPSW: {sum(r[1] for r in res)} primes on -1 side, "
          f"{sum(r[2] for r in res)} on +1 side, "
          f"{sum(r[1] and r[2] for r in res)} twins", flush=True)

    rows, bad = [], 0
    for k, bm, bp in sample:
        km, kp = kt_test(k, m)
        agree = (km == bm) and (kp == bp)
        bad += not agree
        rows.append({"k": str(k), "bpsw_minus": bm, "bpsw_plus": bp,
                     "kt_minus": km, "kt_plus": kp, "agree": agree})
        print(f"K={k}: BPSW {int(bm)}{int(bp)}  kt {int(km)}{int(kp)}  "
              f"{'OK' if agree else 'DISAGREE'}", flush=True)
    print(f"checked {len(rows)} K, disagreements: {bad}")
    if a.out:
        with open(a.out, "w") as f:
            json.dump({"m": m, "k0": a.k0, "count": a.count,
                       "survivors": len(ks), "rows": rows,
                       "disagreements": bad}, f, indent=1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
