"""T7, square multipliers (TESTS.md): for pairs (m, k = a^2 m), count twin values below X = m * (2 * 10^6)^2.

m is counted over n < 2 * 10^6 and k over n < 2 * 10^6 / a, so both count values with P < X. Since k n^2 = m (a n)^2,
k's twin values are exactly m's twin values with a | n. Also reported: w_m(p) for each prime p | a, and
C2(k) / C2(m) from kt_math.constants (primes below 10^7).

    python software/t7_square.py [--results DIR]      writes results/t7_square.json and prints a table
"""
import json
import math
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kt_math as km  # noqa: E402

N_M = 2 * 10 ** 6
# a in {2, 3, 5, 6, 7}, m = run 1 best k of 1 to 5 digits, in order
PAIRS = [(2, 3), (3, 78), (5, 462), (6, 9030), (7, 85470)]


def prime_factors(a):
    out, p = [], 2
    while p * p <= a:
        if a % p == 0:
            out.append(p)
            while a % p == 0:
                a //= p
        p += 1
    if a > 1:
        out.append(a)
    return out


def w_of(m, p):
    if m % p == 0:
        return 0
    if p == 2:
        return 1
    leg = lambda x: pow(x % p, (p - 1) // 2, p)  # noqa: E731
    chi = lambda x: 1 if leg(x) == 1 else -1      # noqa: E731
    return 2 + chi(m) + chi(-m)


def job(args):
    k, n_max = args
    return k, km.count_twins(k, n_max)[0]


def main(argv):
    results = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    if "--results" in argv:
        results = argv[argv.index("--results") + 1]
    jobs = []
    for a, m in PAIRS:
        jobs += [(m, N_M), (a * a * m, math.ceil(N_M / a))]
    with Pool(4) as pool:
        counts = dict(pool.map(job, jobs))
    rows = []
    for a, m in PAIRS:
        k = a * a * m
        ws = {p: w_of(m, p) for p in prime_factors(a)}
        forced = all(ws[p] == p - 1 for p in ws)
        ratio = km.constants(k)["C2"] / km.constants(m)["C2"]
        rows.append({"a": a, "m": m, "k": k, "X": m * N_M ** 2, "count_m": counts[m], "count_k": counts[k],
                     "w_m": {str(p): w for p, w in ws.items()}, "all_forced": forced, "C2_ratio": ratio,
                     "count_k_le_m": counts[k] <= counts[m], "ratio_le_a": ratio <= a + 1e-9})
    print(f"{'a':>2} {'m':>6} {'k':>8} {'count m':>8} {'count k':>8} {'k/m':>6}  w_m(p|a)        C2(k)/C2(m)")
    for r in rows:
        print(f"{r['a']:>2} {r['m']:>6} {r['k']:>8} {r['count_m']:>8} {r['count_k']:>8} "
              f"{r['count_k'] / r['count_m']:>6.3f}  {str(r['w_m']):<15} {r['C2_ratio']:.4f}")
    with open(os.path.join(results, "t7_square.json.tmp"), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)
    os.replace(os.path.join(results, "t7_square.json.tmp"), os.path.join(results, "t7_square.json"))


if __name__ == "__main__":
    main(sys.argv[1:])
