"""T39: candidate lists for the size ladder (kt against PFGW from 20,000 to 388,342 digits).

Each list is 8 pairs "K m" at one m. Where the size is that of a known twin of the form K*2^m -/+ 1 (the Prime
Pages' list of the twenty largest known twins, read 8 Dec 2026), the known K is the first pair and the other 7 are
the next odd K above it for which neither K*2^m - 1 nor K*2^m + 1 has a prime factor below 10^6. At 20,000 and
50,000 digits there is no known twin on that list: all 8 are such K, from 10^12 up as in T27.

    python software/t39_candidates.py          # writes results/stage2/t39/cands_<digits>.txt

The lists are checked with gmpy2: the digit count of both sides, and no small factor for the 7 (or 8) sieved K.
"""
import math
import os

import gmpy2

from t27_candidates import BOUND, ROOT, first_k, primes_below, survivors

OUT = os.path.join(ROOT, "results", "stage2", "t39")
COUNT = 8
# digits: (m, known K or None). The known twins, as listed by the Prime Pages (rank, date found):
#   15898321815*2^333645 -/+ 1 (7, Jun 2025), 152748736824915*2^480480 -/+ 1 (3, Jan 2026),
#   3756801695685*2^666669 -/+ 1 (2, Dec 2011), 2996863034895*2^1290000 -/+ 1 (1, Sep 2016).
SIZES = {
    20000: (66396, None),
    50000: (None, None),  # m worked out below, as kt sizes a record hunt: 40-bit K, exactly 50,000 digits
    100448: (333645, 15898321815),
    144654: (480480, 152748736824915),
    200700: (666669, 3756801695685),
    388342: (1290000, 2996863034895),
}


def m_for(digits):
    """The largest m for which every odd K of 40 bits gives exactly `digits` digits on both sides, if there is one."""
    m = int((digits - 1) / math.log10(2)) - 39
    while len(gmpy2.digits((gmpy2.mpz(1) << (m + 39)) + 1)) < digits:
        m += 1
    assert len(gmpy2.digits((gmpy2.mpz(1) << (m + 40)) - 1)) == digits, (digits, m)
    return m


def main():
    os.makedirs(OUT, exist_ok=True)
    primes = primes_below(BOUND)
    primorial = gmpy2.primorial(BOUND)
    for digits, (m, known) in SIZES.items():
        if m is None:
            m = m_for(digits)
        start = (known + 2) if known else first_k(digits, m)
        ks = survivors(m, primes, start)[:COUNT - (1 if known else 0)]
        assert len(ks) == COUNT - (1 if known else 0), (digits, len(ks))
        for k in ks:
            for c in (-1, 1):
                n = (gmpy2.mpz(k) << m) + c
                assert gmpy2.gcd(n, primorial) == 1, (k, m, c)
        allk = ([known] if known else []) + ks
        for k in allk:
            for c in (-1, 1):
                assert len(gmpy2.digits((gmpy2.mpz(k) << m) + c)) == digits, (k, m, c, digits)
        with open(os.path.join(OUT, f"cands_{digits}.txt"), "w", newline="\n") as f:
            head = f"known twin K = {known} first, then " if known else ""
            f.write(f"# {head}the next odd K >= {start} with no factor below 10^6 on either side, m = {m}\n")
            f.writelines(f"{k} {m}\n" for k in allk)
        print(f"{digits} digits, m = {m}: {len(allk)} pairs, K from {allk[0]} to {allk[-1]}")


if __name__ == "__main__":
    main()
