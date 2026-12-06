"""Graphics-card checks of the size driver (T3 b):  python tests/test_resume.py
1. The card's point refinement (kt_digits.point_logs, used for every best k) against kt_math.constants.
2. test_resume_same_result: 20-21 digits, 0.3 min a size, seed 5, run once without a break (tag test_full) and once
   stopped by the STOP file after the first progression of 21 digits and then run again with the same command
   (tag test_resume). The records must be the same (best k, C2 values, pairings, progressions).
Writes only to a scratch results folder (kt_digits.set_results_dir)."""
import math
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "software"))

import kt_digits as kd  # noqa: E402
import kt_math as tm  # noqa: E402


def test_point_refinement():
    ks = [600_000_000_006, 2 * 3 * 7 * 11 * 19 * 10 ** 24 + 7, 3 * 10 ** 74 + 12345]
    worst = 0.0
    for k, lim in [(k, 10 ** 6) for k in ks] + [(ks[2], 10 ** 7)]:
        lt, l1, l2 = kd.point_logs(k, 3, lim)
        if k % 2:
            lt, l1, l2 = lt + math.log(0.5), l1 + math.log(0.5), l2 + math.log(0.5)
        c = tm.constants(k, lim)
        for got, want in ((math.exp(lt), c["C2"]), (math.exp(l1), c["C_P"]), (math.exp(l2), c["C_Q"])):
            worst = max(worst, abs(got - want) / want)
    print(f"point refinement vs kt_math.constants: worst relative difference {worst:.1e}")
    assert worst < 1e-9


def _strip(rec):
    """The record without its measured times (seconds of the size and of each step)."""
    out = {k: v for k, v in rec.items() if k != "seconds"}
    out["steps"] = [{k: v for k, v in s.items() if k != "seconds"} for s in rec["steps"]]
    return out


def test_resume_same_result():
    kd.set_results_dir(tempfile.mkdtemp(prefix="kt_resume_"))
    t0 = time.perf_counter()
    assert kd.run(20, 21, 0.3, seed=5, tag="test_full") is True
    t_full = time.perf_counter() - t0
    stops = []

    def hook(D, ci, j):
        if D == 21 and not stops:
            stops.append((D, ci, j))
            Path(kd.STOP_FILE).touch()

    kd.after_progression = hook
    t0 = time.perf_counter()
    assert kd.run(20, 21, 0.3, seed=5, tag="test_resume") is False
    ck = kd._read_json(kd.checkpoint_path("test_resume"))
    assert ck["tag"] == "test_resume" and ck["D"] == 21 and ck["state"]["progressions"] == 1, ck["state"]["progressions"]
    assert "21" not in kd.load()["runs"]["test_resume"]
    kd.after_progression = None
    assert kd.run(20, 21, 0.3, seed=5, tag="test_resume") is True
    t_res = time.perf_counter() - t0
    runs = kd.load()["runs"]
    for D in ("20", "21"):
        a, b = runs["test_full"][D], runs["test_resume"][D]
        assert _strip(a) == _strip(b), (D, a["best"][:1], b["best"][:1])
        print(f"{D} digits: best k {a['best'][0]['k']}  C2 {a['best'][0]['C2_1e8']:.5f}  {a['progressions']} "
              f"progressions, {a['candidates']:.3e} pairings; resumed run identical")
    print(f"uninterrupted {t_full:.0f} s; stopped + resumed {t_res:.0f} s; stop after {stops}")


if __name__ == "__main__":
    test_point_refinement()
    test_resume_same_result()
    print("RESUME PASS")
