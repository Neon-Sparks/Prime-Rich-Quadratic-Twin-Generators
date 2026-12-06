"""CPU tests for the kn^2 -/+ 1 family. Plain asserts; run as a script:  python tests/test_cpu.py
Section 1: family maths (software/kt_math.py)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "software"))

import gmpy2  # noqa: E402

from kt_math import (best_table, constants, count_job, count_twins, is_squarefree_upto, log_factor_table,  # noqa: E402
                     odd_primes, omega, omega_table, rho_tables, small_primes)


def close(a, b, rel=1e-12):
    return abs(a - b) <= rel * max(abs(a), abs(b))


def direct_constants(k, limit):
    """Products over p < limit built only from the direct counts omega(k, p) and rho counted by hand."""
    c2 = cp = cq = r = 1.0
    for p in small_primes(limit):
        w = omega(k, p)
        rp = sum(1 for n in range(p) if (k * n * n - 1) % p == 0)
        rq = sum(1 for n in range(p) if (k * n * n + 1) % p == 0)
        c2 *= (1 - w / p) / (1 - 1 / p) ** 2
        cp *= (1 - rp / p) / (1 - 1 / p)
        cq *= (1 - rq / p) / (1 - 1 / p)
    return c2 / 4, cp / 2, cq / 2, (c2 / 4) / ((cp / 2) * (cq / 2))


def test_primes():
    assert small_primes(30) == [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    op = odd_primes(30)
    assert op.dtype == np.uint32 and list(op) == [3, 5, 7, 11, 13, 17, 19, 23, 29]
    op[0] = 99                                   # a copy: the cache must not change
    assert odd_primes(30)[0] == 3


def test_omega_formula():          # every k mod p, every prime p < 200, against omega(k, p)
    for p in small_primes(200):
        t = omega_table(p)
        assert len(t) == p
        for k in range(p):
            assert t[k] == omega(k, p), (p, k)


def test_p_divides_k():            # w = 0 and rho = 0 at p | k
    for p in small_primes(200)[1:]:
        assert omega_table(p)[0] == 0 and rho_tables(p)[0][0] == 0 and rho_tables(p)[1][0] == 0


def test_rho_tables():             # rho_P, rho_Q by direct count; at odd p the two root sets are disjoint
    for p in small_primes(100):
        rp, rq = rho_tables(p)
        for k in range(p):
            assert rp[k] == sum(1 for n in range(p) if (k * n * n - 1) % p == 0), (p, k)
            assert rq[k] == sum(1 for n in range(p) if (k * n * n + 1) % p == 0), (p, k)
            if p > 2:
                assert rp[k] + rq[k] == omega_table(p)[k]
    assert list(rho_tables(2)[0]) == [0, 1] and list(rho_tables(2)[1]) == [0, 1]


def test_three_mod_four():         # p = 3 mod 4, p not dividing k: w = 2 always
    for p in [3, 7, 11, 19, 23, 31, 43]:
        assert all(omega_table(p)[1:] == 2)


def test_best_classes():
    assert list(np.nonzero(best_table(7))[0]) == [0]
    assert list(np.nonzero(best_table(5))[0]) == [0, 2, 3]       # 0 and the non-residues mod 5
    assert list(np.nonzero(best_table(2))[0]) == [0]
    for p in small_primes(100)[1:]:
        t = best_table(p)
        assert t.dtype == bool and t[0]
        if p % 4 == 3:
            assert t.sum() == 1
        else:
            assert t.sum() == 1 + (p - 1) // 2


def test_log_factor_table():
    assert list(log_factor_table(2)) == [0.0, math.log(0.5)]
    for p in [3, 5, 7, 13, 101]:
        t = log_factor_table(p)
        w = omega_table(p)
        for k in range(p):
            assert close(t[k], math.log((1 - w[k] / p) / (1 - 1 / p) ** 2), 1e-12) or abs(t[k]) < 1e-15


def test_identity_even_k():        # C2 = C_P * C_Q * R to 1e-12 (relative), k = 6, 42, 2*3*7*11*19*13
    for k in (6, 42, 2 * 3 * 7 * 11 * 19 * 13):
        c = constants(k, 10 ** 6)
        assert close(c["C2"], c["C_P"] * c["C_Q"] * c["R"]), k
        assert c["primes_below"] == 10 ** 6
        assert 0 < c["R"] < 5 and c["C2"] > 0


def test_identity_odd_k():         # same for k = 3, 21, 105; and R includes the factor 2 at p = 2
    for k in (3, 21, 105):
        c = constants(k, 10 ** 6)
        assert close(c["C2"], c["C_P"] * c["C_Q"] * c["R"]), k
        # odd k: 1/2 in each single constant, and R's factor at p = 2 is (1 - 1/2) / (1/2)^2 = 2
        c_odd = constants(k, 3)                      # only p = 2 in the product
        assert close(c_odd["C_P"], 0.5) and close(c_odd["C_Q"], 0.5) and close(c_odd["R"], 2.0)
        assert close(c_odd["C2"], 0.5)
    c_even = constants(6, 3)
    assert close(c_even["C_P"], 1.0) and close(c_even["C_Q"], 1.0) and close(c_even["R"], 1.0) and close(c_even["C2"], 1.0)


def test_against_direct_counts():  # constants truncated at a small limit equal the product from direct counts
    for k in (2, 3, 6, 10, 21, 42, 105, 7 * 11 * 13 * 17, 3 * 10 ** 74 + 1, 2 * 10 ** 74 + 1):
        d = constants(k, 1500)
        e = direct_constants(k, 1500)
        for got, want in zip((d["C2"], d["C_P"], d["C_Q"], d["R"]), e):
            assert close(got, want, 1e-11), (k, got, want)


def test_shanks_constant():        # k = 1: C_Q (n^2 + 1) = 1.3728134628 / 2 = 0.6864067314, within 1e-3 at limit 1e7
    assert abs(constants(1)["C_Q"] - 0.6864067314) < 1e-3


def test_count_small():            # count_twins(6, 1000) equals a direct gmpy2 loop over n < 1000
    found = sum(1 for n in range(1, 1000) if gmpy2.is_prime(6 * n * n - 1) and gmpy2.is_prime(6 * n * n + 1))
    s = sum(1 / (math.log(6 * n * n - 1) * math.log(6 * n * n + 1)) for n in range(1, 1000))
    c, si = count_twins(6, 1000)
    assert c == found and found > 0 and close(si, s, 1e-12)
    assert count_twins(6, 1000, n_min=500)[0] == sum(
        1 for n in range(500, 1000) if gmpy2.is_prime(6 * n * n - 1) and gmpy2.is_prime(6 * n * n + 1))
    assert count_job((6, 1000)) == (6, c, si)
    count_twins(2, 50)                              # k = 2, n = 1 gives P = 1: must not divide by log 1


def test_squarefree():
    assert is_squarefree_upto(2 * 3 * 7 * 11, 1000) and not is_squarefree_upto(2 * 9 * 7, 1000)
    assert not is_squarefree_upto(4, 1000) and is_squarefree_upto(1009 ** 2, 1000)


SECTION1_TESTS = (test_primes, test_omega_formula, test_p_divides_k, test_rho_tables, test_three_mod_four,
                  test_best_classes, test_log_factor_table, test_identity_even_k, test_identity_odd_k,
                  test_against_direct_counts, test_shanks_constant, test_count_small, test_squarefree)


def section1():
    for fn in SECTION1_TESTS:
        fn()
    print("SECTION 1 PASS")


if __name__ == "__main__":
    for s in ("section1", "section2", "section3"):
        if s in globals():
            globals()[s]()
