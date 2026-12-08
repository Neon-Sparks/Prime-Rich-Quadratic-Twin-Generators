"""T43: where kt's whole-PC rate falls off (see TESTS.md, T43).

Times `kt bench` on the -1 side with several copies started together, at 50,000 and 100,448 digits, for the own
transform with 8 lanes and with 4 lanes (KT_SIMD=avx2) and for the older `fft` chain (one number per thread).
The candidate lists are T39's. Uses the run function of the yardstick script; no outside program is needed.

    python software/t43_cliff.py --work SCRATCH_FOLDER
"""
import argparse
import json
import os
import shutil
import time

import t27_yardstick as y

CANDS = os.path.join(y.ROOT, "results", "stage2", "t39")
RECORD = os.path.join(y.ROOT, "results", "stage2", "t43_cliff.json")
# digits, reduction, KT_SIMD (None: the default, AVX-512 here), pairs per copy, copies
PLAN = [
    (50000, "vfft", None, 8, 2),
    (50000, "vfft", None, 8, 3),
    (50000, "vfft", None, 8, 4),
    (50000, "vfft", None, 8, 6),
    (50000, "vfft", "avx2", 8, 1),
    (50000, "vfft", "avx2", 8, 12),
    (50000, "fft", None, 4, 1),
    (50000, "fft", None, 4, 12),
    (100448, "fft", None, 2, 1),
    (100448, "fft", None, 2, 12),
]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True, help="scratch folder for working files (emptied and removed)")
    a = ap.parse_args()
    work = os.path.abspath(a.work)
    os.makedirs(work, exist_ok=True)
    rec = {"test": "T43", "started": time.strftime("%Y-%m-%d %H:%M:%S"), "runs": []}
    for digits, reduce, simd, n, copies in PLAN:
        pairs = y.read_pairs(os.path.join(CANDS, f"cands_{digits}.txt"))[:n]
        y.KT_REDUCE = reduce
        if simd:
            os.environ["KT_SIMD"] = simd
        else:
            os.environ.pop("KT_SIMD", None)
        r = y.run("kt", "minus", pairs, copies, work)
        r.update(digits=digits, kt_reduce=reduce, kt_simd=simd or "default")
        rec["runs"].append(r)
        y.say(f"{digits:7} {reduce:5} simd {simd or 'default':7} copies {copies:2}: {n} pairs per copy, "
              f"wall {r['wall']:10.2f} s, {r['s_per_test']:.4f} s/test per copy, {r['rate']:.5f} tests/s, "
              f"fallbacks {r.get('kt_fallbacks')}, failed Gerbicz {r.get('kt_gerbicz_failed')}")
        with open(RECORD, "w") as f:
            json.dump(rec, f, indent=1)
    os.environ.pop("KT_SIMD", None)
    rec["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(RECORD, "w") as f:
        json.dump(rec, f, indent=1)
    shutil.rmtree(work, ignore_errors=True)
