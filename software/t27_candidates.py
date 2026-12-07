"""T27: candidate lists for the yardstick runs.

For each size, the first 20 odd K >= max(10^12, the smallest K for which K*2^m has exactly the stated number of
digits) for which neither K*2^m - 1 nor K*2^m + 1 has a prime factor below 10^6, written as "K m" lines to results/stage2/t27/cands_<digits>.txt, and the three T22 twins to
results/stage2/t27/twins_5000.txt. The lists are checked again with gmpy2 (exact digit count, no small factor).

    python software/t27_candidates.py
    python software/t27_candidates.py --count 24 --out results/stage2/t27b     # T27b: three full groups of 8
"""
import argparse
import os

import gmpy2
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "results", "stage2", "t27")
SIZES = {5000: 16568, 10000: 33176, 20000: 66396}  # digits: m (kt's record sizing for 40-bit K)
K_FLOOR = 10 ** 12
WINDOW = 40_000  # odd K looked at
BOUND = 10 ** 6
COUNT = 20
TWINS = [1037982114183, 1039605699423, 1038364958103]  # T22, m = 16568


def primes_below(n):
    s = np.ones(n, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def first_k(digits, m):
    """The first odd K tried: at least 10^12 and large enough for K*2^m to have `digits` digits."""
    k = max(K_FLOOR, int(gmpy2.c_div(gmpy2.mpz(10) ** (digits - 1), gmpy2.mpz(1) << m)))
    return k | 1


def survivors(m, primes, K0):
    """Odd K = K0 + 2 i, i < WINDOW, with no prime p < BOUND dividing K*2^m - 1 or K*2^m + 1."""
    alive = np.ones(WINDOW, dtype=bool)
    for p in primes[1:]:  # p = 2 never divides
        p = int(p)
        inv = pow(pow(2, m, p), -1, p)  # K = inv kills the -1 side, K = -inv the +1 side
        half = (p + 1) // 2  # 1/2 mod p
        for r in (inv, p - inv):
            i0 = (r - K0) * half % p  # K0 + 2 i = r (mod p)
            alive[i0::p] = False
    return [K0 + 2 * int(i) for i in np.nonzero(alive)[0]]


def check(k, m, digits, primorial):
    for c in (-1, 1):
        n = (gmpy2.mpz(k) << m) + c
        assert len(gmpy2.digits(n)) == digits, (k, m, c)
        assert gmpy2.gcd(n, primorial) == 1, (k, m, c)


def main():
    global OUT, COUNT
    ap = argparse.ArgumentParser()
    ap.add_argument("--count", type=int, default=COUNT, help="candidates per size")
    ap.add_argument("--out", default=OUT, help="folder for the lists")
    a = ap.parse_args()
    OUT, COUNT = os.path.abspath(a.out), a.count
    os.makedirs(OUT, exist_ok=True)
    primes = primes_below(BOUND)
    primorial = gmpy2.primorial(BOUND)
    for digits, m in SIZES.items():
        ks = survivors(m, primes, first_k(digits, m))
        assert len(ks) >= COUNT, (digits, len(ks))
        ks = ks[:COUNT]
        for k in ks:
            check(k, m, digits, primorial)
        path = os.path.join(OUT, f"cands_{digits}.txt")
        with open(path, "w", newline="\n") as f:
            f.write(f"# first {COUNT} odd K >= {first_k(digits, m)} with no factor below 10^6 on either side, "
                    f"m = {m}\n")
            f.writelines(f"{k} {m}\n" for k in ks)
        print(f"{digits} digits, m = {m}: K from {ks[0]} to {ks[-1]} ({len(ks)} written)")
    m = SIZES[5000]
    for k in TWINS:
        for c in (-1, 1):
            assert len(gmpy2.digits((gmpy2.mpz(k) << m) + c)) == 5000
    with open(os.path.join(OUT, "twins_5000.txt"), "w", newline="\n") as f:
        f.write("# T27: the three twins of T22\n")
        f.writelines(f"{k} {m}\n" for k in TWINS)
    print("twins_5000.txt written")


if __name__ == "__main__":
    main()
