"""T56 part E (TESTS.md): the finds of a riesel hunt that crossed windows of K, against a count made here.

    py -3.11 logs/t56_windows.py RECORD.json

Every window but the last was tested to its end; in each of them the hunt's finds must be exactly the odd K of
the window with K*2^m - 1 prime, counted here with gmpy2.is_prime over every odd K of the window (no sieve). In
the last window, which the test cap ended part way, every find must be prime and in the window. Exit 1 if not.
"""
import json
import sys

import gmpy2
from gmpy2 import mpz


def main(path):
    rec = json.load(open(path))
    s = rec["settings"]
    m = s["m"]
    wins = [(0, s["range_lo"], s["range_hi"])] + [(w["window"], w["range_lo"], w["range_hi"]) for w in rec.get("windows", [])]
    finds = sorted(int(f["k"]) for f in rec["twins"])
    bad = 0
    for n, (w, lo, hi) in enumerate(wins):
        mine = [k for k in finds if lo <= k < hi]
        last = n == len(wins) - 1
        if last:
            ok = all(gmpy2.is_prime((mpz(k) << m) - 1, 25) for k in mine)
            print(f"window {w} [{lo}, {hi}) part tested: {len(mine)} finds, all prime: {ok}")
        else:
            first = lo | 1
            primes = [k for k in range(first, hi, 2) if gmpy2.is_prime((mpz(k) << m) - 1, 25)]
            ok = primes == mine
            print(f"window {w} [{lo}, {hi}) whole: hunt {len(mine)} finds, counted here {len(primes)}, same K: {ok}")
        bad += not ok
    spans = sorted((lo, hi) for _, lo, hi in wins)
    apart = all(a[1] <= b[0] for a, b in zip(spans, spans[1:]))
    print(f"{len(wins)} windows, m = {m}, no overlap: {apart}; finds in no window: "
          f"{sum(1 for k in finds if not any(lo <= k < hi for _, lo, hi in wins))}")
    return 1 if bad or not apart else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
