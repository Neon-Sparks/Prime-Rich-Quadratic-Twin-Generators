"""CPU tests for the kn^2 -/+ 1 family. Plain asserts; run as a script:  python tests/test_cpu.py
Section 1: family maths (software/kt_math.py).
Section 2: layouts of the GPU engine (software/kt_gpu.py, processor parts only; the card is not touched).
Section 3: the size driver (software/kt_digits.py: configurations, combination order, a small --cpu run, atomic save;
           processor only, in a scratch results folder)."""
import math
import os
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


# ------------------------------------------------------------------ section 2: layouts (kt_gpu, processor only) ----------
def small_layouts():
    """Three small layouts: a sweep (nothing forced); 2, 3, 7 forced as p^2 classes; 2, 3 forced with an outer group."""
    import kt_gpu as kg
    return [kg.Layout([5, 13, 17], [29], [37, 41], label="sweep"),
            kg.Layout([5, 13], [17], [29, 37], forced=[kg.forced_zero(2), kg.forced_zero(3), kg.forced_zero(7)],
                      seed=1, label="forced"),
            kg.Layout([5], [17], [29, 37], forced=[kg.forced_zero(2), kg.forced_zero(3)], g1_outer=[13],
                      choice={2: 2, 3: 6}, label="forced + outer")]


def test_layouts_emulate_equals_brute():
    for lay in small_layouts():
        b = lay.brute()
        assert len(b) > 0 and lay.emulate() == b, lay.label
        assert len(b) == len(set(b))


def test_square_guard():
    import kt_gpu as kg
    sweep, forced, outer = small_layouts()
    assert all(k % 9 for k in forced.brute()) and all(k % 9 for k in outer.brute())
    assert all(k % 4 for k in forced.brute()) and all(k % 4 for k in outer.brute())
    assert all(k % 49 for k in forced.brute())
    assert all(k % 7 == 0 and k % 3 == 0 and k % 2 == 0 for k in forced.brute())
    assert 2 in sweep.guard and 3 in sweep.guard and 5 in sweep.guard and 251 in sweep.guard and 257 not in sweep.guard
    assert 2 not in forced.guard and 3 not in forced.guard and 7 not in forced.guard and 5 in forced.guard
    squareful = [k for k in sweep.brute() if k % 4 == 0 or k % 9 == 0 or k % 25 == 0]
    assert squareful
    for k in squareful:
        assert sweep.score_py(k) == kg.IMPOSSIBLE
    squarefree25 = [k for k in sweep.brute() if k % 5 == 0 and k % 25 and k % 4 and k % 9]
    assert squarefree25 and all(sweep.score_py(k) > kg.IMPOSSIBLE / 2 for k in squarefree25[:20])
    try:                                                      # a choice outside the allowed residues is refused
        kg.Layout([5], [17], [29], forced=[kg.forced_zero(3)], choice={3: 0})
        raise RuntimeError("choice 0 mod 9 accepted")
    except AssertionError:
        pass


def test_score_py_matches_constants():
    import kt_gpu as kg
    rng = np.random.default_rng(5)
    n = 0
    for lay in small_layouts():
        everything = [f[0] for f in lay.forced] + lay.g1 + lay.g1_outer + lay.g2 + lay.qs + lay.sp
        assert len(set(everything)) == len(everything)
        assert set(everything) == set(small_primes(max(everything) + 1)), "every prime below the top is used once"
        vals = lay.brute()
        for k in rng.choice(vals, size=7, replace=False):
            k = int(k)
            if any(k % (p * p) == 0 for p in small_primes(252) if p in lay.guard):
                want = kg.IMPOSSIBLE
            else:
                want = sum(float(log_factor_table(p)[k % p]) for p in everything)
            assert close(lay.score_py(k), want, 1e-12) or abs(lay.score_py(k) - want) < 1e-12, (lay.label, k)
            n += 1
    assert n >= 20


SECTION2_TESTS = (test_layouts_emulate_equals_brute, test_square_guard, test_score_py_matches_constants)


def section2():
    for fn in SECTION2_TESTS:
        fn()
    print("SECTION 2 PASS")


# ------------------------------------------------------------------ section 3: the size driver (processor only) ----------
def _scratch_driver():
    """kt_digits with its results folder moved to a fresh scratch folder (the real results are not touched)."""
    import tempfile
    import kt_digits as kd
    kd.set_results_dir(tempfile.mkdtemp(prefix="kt_test_"))
    return kd


def test_plan_covers_sizes():      # for D in 1..75 every config has L*M >= 10**D / 10 and only 1-mod-4 primes in groups/filters
    import kt_digits as kd
    for D in range(1, 76):
        cfgs = kd.config(D, 2.0)
        assert cfgs, D
        for c in cfgs:
            assert c["L"] * c["M"] >= 10 ** D // 10, (D, c["kind"])
            assert all(q % 4 == 1 for q in c["groups"] + c["filters"]), (D, c)
            if c["kind"] == "every k":
                continue
            assert all(p % 4 == 3 for p in c["forced3"]) and all(q % 4 == 1 for q in c["forced1"]), (D, c)
            used = [2] + c["forced3"] + c["forced1"] + c["groups"] + c["filters"]
            assert len(used) == len(set(used)), (D, c)
            assert sorted(c["groups"]) == sorted(c["g1"] + c["outer"] + c["g2"])
            assert math.prod(c["g1"] + c["outer"]) < 2 ** 62 and math.prod(c["g2"]) < 2 ** 40
            assert c["L"] == 4 * math.prod(p * p for p in c["forced3"]) * math.prod(c["forced1"])
            assert c["M"] == math.prod(c["groups"])
            assert 1 <= len(c["filters"]) <= 22 and max(c["filters"]) < 65536
            assert c["progressions"] >= 1
            if D >= 12:
                assert c["L"] * c["M"] >= 10 ** D, (D, c["label"])     # the whole size is reachable
        if D > kd.EVERY_K_MAX:                             # the budget is planned in full (or nothing is left to add)
            cfgs, steps = kd.schedule(D, 2.0)
            planned = sum(s["n"] * s["t"] for s in steps)
            assert 0.9 * 120 <= planned <= 120.0 + 1e-6, (D, planned)
            for s in steps:
                c = cfgs[s["ci"]]
                g1, outer = s["split"]
                assert sorted(g1 + outer) == sorted(c["g1"] + c["outer"]) and g1
                n2 = math.prod((q + 1) // 2 for q in c["g2"])
                batch = math.prod((q + 1) // 2 for q in g1) * n2
                assert batch * s["est_surv"] / c["pairings"] <= kd.RUN_CAP / 2 * 1.0001, (D, s)
                assert set(s["filters"]) <= set(c["after"]) and s["filters"]
            assert kd.describe_step(D, cfgs[steps[0]["ci"]], steps[0])


def test_combinations():           # per-size combination order: no repeats, deterministic for a given seed
    import kt_digits as kd
    for D in (14, 21, 40, 75):
        for c in kd.config(D, 2.0):
            n = min(c["combos"], 3000)
            seq = [kd.combo_choice(D, c, j, seed=0)[0] for j in range(n)]
            keys = [tuple(sorted(ch.items())) for ch in seq]
            assert len(set(keys)) == n, (D, c["label"])
            assert seq == [kd.combo_choice(D, c, j, seed=0)[0] for j in range(n)]
            if c["combos"] > 20:                     # a different seed gives another order
                other = [kd.combo_choice(D, c, j, seed=1)[0] for j in range(min(n, 50))]
                assert other != seq[:len(other)], (D, c["label"])
            ch, total = kd.combo_choice(D, c, 0, seed=0)
            assert total == c["combos"]
            for p, m, rs in kd.forced_list(c):        # every chosen residue is an allowed one
                assert ch[p] in rs
    c = next(c for c in kd.config(14, 2.0) if c["combos"] <= 5000)   # a small size: all combinations, then None
    allc = {tuple(sorted(kd.combo_choice(14, c, j, 3)[0].items())) for j in range(c["combos"])}
    assert len(allc) == c["combos"] and kd.combo_choice(14, c, c["combos"], 3)[0] is None


def _factor(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def test_results_squarefree():     # every k in a small CPU run (kt_cpu, D = 1..5) is squarefree (full factorisation)
    kd = _scratch_driver()
    kd.run(1, 5, 0.1, seed=0, tag="test_sq", refine_to=10 ** 6, cpu=True)
    store = kd.load()["runs"]["test_sq"]
    for D in range(1, 6):
        rec = store[str(D)]
        ks = [int(b["k"]) for b in rec["best"]]
        assert len(ks) == 5 and len(set(ks)) == 5, (D, ks)
        for b, k in zip(rec["best"], ks):
            f = _factor(k)
            assert len(f) == len(set(f)), (D, k, f)          # squarefree
            assert len(str(k)) == D == b["digits"] and k >= 2
            assert b["C2_1e6"] > 0
        assert [b["C2_1e6"] for b in rec["best"]] == sorted((b["C2_1e6"] for b in rec["best"]), reverse=True)
        assert rec["method"] == "every k" and rec["coverage"].startswith("every squarefree k")
    assert sorted(int(b["k"]) for b in store["1"]["best"]) == [2, 3, 5, 6, 7]
    want = sorted([2, 3, 5, 6, 7], key=lambda k: -constants(k, 10 ** 6)["C2"])   # 1 digit: the order by the product
    assert [int(b["k"]) for b in store["1"]["best"]] == want


def test_atomic_save():            # save() while another thread reads 200 times: every read parses
    import json
    import threading
    import time
    kd = _scratch_driver()
    d = {"runs": {"test_atomic": {str(i): {"best": [{"k": str(10 ** 40 + i), "x": list(range(300))}]}
                                  for i in range(60)}}, "run_settings": {}}
    kd.save(d)
    bad, done = [], threading.Event()

    def reader():
        for _ in range(200):
            for _try in range(200):                  # Windows may refuse the open for a moment during a swap
                try:
                    with open(kd.OUT, encoding="utf-8") as f:
                        text = f.read()
                    break
                except PermissionError:
                    time.sleep(0.005)
            try:
                json.loads(text)
            except ValueError as e:
                bad.append(str(e))
        done.set()

    t = threading.Thread(target=reader)
    t.start()
    i = 0
    while not done.is_set():
        d["runs"]["test_atomic"]["0"]["n"] = i
        kd.save(d)
        i += 1
    t.join()
    assert not bad and i > 0, (bad[:3], i)


def test_lock_and_writers():         # RUNNING: atomic, refuses a live other process, takes over a dead one
    import subprocess
    kd = _scratch_driver()
    live = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        with open(kd.LOCK_FILE, "w") as f:
            f.write(str(live.pid))
        for fn in (lambda: kd.run(1, 1, 0.1, tag="test_lock", cpu=True), lambda: kd.count(10)):
            try:
                fn()
                raise AssertionError("ran while another process held the lock")
            except RuntimeError as e:
                assert "holds the card" in str(e)
        assert open(kd.LOCK_FILE).read() == str(live.pid)            # the other process's lock is untouched
    finally:
        live.kill()
        live.wait()
    dead = subprocess.Popen([sys.executable, "-c", "pass"])
    dead.wait()
    with open(kd.LOCK_FILE, "w") as f:
        f.write(str(dead.pid))
    kd.run(1, 1, 0.1, tag="test_lock", cpu=True, refine_to=10 ** 5)  # takes over the stale lock, then releases it
    assert not os.path.exists(kd.LOCK_FILE)
    d = kd.load()                                     # a writer changes only its own keys: another tag survives
    d["runs"]["test_other"] = {"1": {"best": []}}
    kd.save(d)
    kd.run(2, 2, 0.1, tag="test_lock", cpu=True, refine_to=10 ** 5)
    d = kd.load()
    assert "test_other" in d["runs"] and set(d["runs"]["test_lock"]) == {"1", "2"}
    assert not os.path.exists(kd.checkpoint_path("test_lock"))


SECTION3_TESTS = (test_plan_covers_sizes, test_combinations, test_results_squarefree, test_atomic_save,
                  test_lock_and_writers)


def section3():
    for fn in SECTION3_TESTS:
        fn()
    print("SECTION 3 PASS")


if __name__ == "__main__":
    for s in ("section1", "section2", "section3"):
        if s in globals():
            globals()[s]()
