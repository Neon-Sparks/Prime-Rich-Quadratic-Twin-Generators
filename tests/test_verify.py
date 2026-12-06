"""T5: exact values, proven ranges and factorisation. Plain asserts; run as a script:  python tests/test_verify.py
(i)   exact C2 from two class numbers (software/certify.py, PARI, processor) within 0.02% of the product to 10^8 for 50 k;
      certify.L1 against PARI's analytic lfun for small discriminants.
(ii)  the self-check of software/bach_bound.py (graphics card).
(iii) the proven range (software/kt_verify.py, graphics card) contains the exact value for 10 k.
Then the three commands of kt_verify.py on a copy of a small test run (scratch folder; set T5_RESULTS to the folder
holding its kt_digits.json, tag test_t5)."""
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOFT = ROOT / "software"
sys.path.insert(0, str(SOFT))

from cypari import pari  # noqa: E402

pari.allocatemem(10 ** 9)

import certify  # noqa: E402
import kt_math  # noqa: E402
import kt_verify  # noqa: E402

TOL = 2e-4


def sample_ks():
    """50 squarefree k of 1-30 digits: odd and even, some with 3 | k, some with 7 | k (fixed seed)."""
    ks = [2, 3, 5, 6, 7, 21, 42, 30, 78, 462]
    rng = random.Random(6)
    i = 0
    while len(ks) < 50:
        d = 3 + (i % 28)
        need = [2] if i % 2 == 0 else []
        if i % 3 == 0:
            need.append(3)
        if i % 4 == 1:
            need.append(7)
        base = math.prod(need)
        lo, hi = 10 ** (d - 1), 10 ** d - 1
        k = rng.randrange(-(-lo // base), hi // base + 1) * base
        i += 1
        if (k % 2 == 0) != (2 in need) or len(str(k)) != d or k in ks:
            continue
        if int(pari.issquarefree(k)):
            ks.append(k)
    return ks


def test_L1_against_lfun():
    for D in [5, 8, 12, 13, 24, 28, 120, 5444, 4 * 7919, 4 * 30030, -3, -8, -12, -20, -24, -120, -4 * 7919,
              -4 * 30030, -4 * 1234567, 4 * 1234567]:
        r = certify.L1(D)
        d0 = int(pari.coredisc(D))
        f = 1.0
        for p in range(2, 50):                          # D / D0 = f^2 with f in {1, 2} here
            if int(pari.isprime(p)) and (D // d0) % (p * p) == 0:
                f *= 1 - int(pari.kronecker(d0, p)) / p
        want = float(pari.lfun(d0, 1)) * f
        assert abs(r["L1"] / want - 1) < 1e-9, (D, r, want)
    print("L1 against lfun: 20 discriminants agree to 1e-9", flush=True)


def test_exact_matches_product(ks):
    worst, rows = 0.0, []
    t0 = time.time()
    for k in ks:
        prod = kt_math.constants(k, 10 ** 8)
        e = certify.exact(k, R=prod["R"])                 # R to 10^8 is shared; the test compares C(P) C(Q)
        rel = e["C2"] / prod["C2"] - 1
        rows.append((k, e, prod, rel))
        worst = max(worst, abs(rel))
        assert abs(rel) < TOL, (k, e["C2"], prod["C2"])
    odd = sum(k % 2 for k in ks)
    print(f"(i) 50 k ({min(len(str(k)) for k in ks)}-{max(len(str(k)) for k in ks)} digits, {odd} odd, "
          f"{sum(k % 3 == 0 for k in ks)} with 3 | k, {sum(k % 7 == 0 for k in ks)} with 7 | k): largest relative "
          f"difference exact/product {worst:.2e} ({time.time() - t0:.0f} s)", flush=True)
    for k, e, prod, rel in rows[::7]:
        print(f"    k = {k}: exact C2 {e['C2']:.7f}, product {prod['C2']:.7f}, h_P {e['h_P']}, h_Q {e['h_Q']}, "
              f"diff {rel:+.2e}", flush=True)
    print("T5 (i) PASS", flush=True)
    return {k: e for k, e, _, _ in rows}


def test_bach_self_check():
    out = subprocess.run([sys.executable, str(SOFT / "bach_bound.py")], capture_output=True, text=True, cwd=str(SOFT))
    print(out.stdout, end="", flush=True)
    assert out.returncode == 0 and "SELF-CHECK PASS" in out.stdout, out.stderr[-2000:]
    print("T5 (ii) PASS", flush=True)


def test_interval_contains_exact(exact):
    ks = sorted(exact, key=lambda k: len(str(k)))
    pick = [ks[0], ks[1]] + ks[2::6][:8]
    pick = pick[:10]
    assert len(set(pick)) == 10
    t0 = time.time()
    got = kt_verify.intervals(pick)
    for k in pick:
        r, e = got[str(k)], exact[k]
        assert r["C_P_low"] <= e["C_P"] <= r["C_P_high"], (k, r, e)
        assert r["C_Q_low"] <= e["C_Q"] <= r["C_Q_high"], (k, r, e)
        assert r["C2_low"] <= e["C2"] <= r["C2_high"], (k, r, e)
        print(f"    k = {k} ({len(str(k))} digits): {r['C2_low']:.6f} < C2 < {r['C2_high']:.6f}, exact "
              f"{e['C2']:.6f}, half-width {r['half_width_percent']:.4f}%", flush=True)
    print(f"(iii) 10 ranges contain the exact C2, C(P) and C(Q) ({time.time() - t0:.0f} s)", flush=True)
    print("T5 (iii) PASS", flush=True)


def test_commands():
    src = os.environ.get("T5_RESULTS")
    if not src or not os.path.exists(os.path.join(src, "kt_digits.json")):
        print("commands: skipped (set T5_RESULTS to a folder with a test_t5 kt_digits.json)")
        return
    tmp = tempfile.mkdtemp(prefix="kt_verify_")
    shutil.copy(os.path.join(src, "kt_digits.json"), tmp)
    run = [sys.executable, str(SOFT / "kt_verify.py")]
    for args in (["finalists", "7"], ["interval"], ["factor"]):
        out = subprocess.run(run + args + ["--tag", "test_t5", "--results", tmp], capture_output=True, text=True)
        assert out.returncode == 0, out.stderr[-2000:]
    best = {D: rec["best"] for D, rec in json.load(open(os.path.join(tmp, "kt_digits.json")))["runs"]["test_t5"].items()}
    fin = json.load(open(os.path.join(tmp, "kt_finalists_test_t5.json")))
    ver = json.load(open(os.path.join(tmp, "kt_verified.json")))
    fac = json.load(open(os.path.join(tmp, "kt_factors.json")))
    for D, b in best.items():
        k = str(b[0]["k"])
        assert len(fin[D]["finalists"]) == len({str(e["k"]) for e in b}) and "winner_same" in fin[D]
        assert ver[k]["estimate_inside"] and ver[k]["C2_low"] <= ver[k]["C2_estimate_1e8"] <= ver[k]["C2_high"]
        assert "conditional" in ver[k]["status"] and "conditional" in fin[D]["status"]
        assert fac[k]["squarefree"] == "proven" and math.prod(int(p) ** e for p, e in fac[k]["factors"]) == int(k)
    shutil.rmtree(tmp, ignore_errors=True)
    print("COMMANDS PASS (finalists, interval, factor on a copy of test_t5)", flush=True)


if __name__ == "__main__":
    test_L1_against_lfun()
    ex = test_exact_matches_product(sample_ks())
    test_bach_self_check()
    test_interval_contains_exact(ex)
    test_commands()
    print("ALL T5 TESTS PASS")
