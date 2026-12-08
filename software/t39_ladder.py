"""T39: size ladder, kt against PFGW on the -1 side from 20,000 to 388,342 digits (see TESTS.md, T39).

Uses the run and verdict code of the yardstick script (t27_yardstick.py). At each size the candidates are the
pairs of results/stage2/t39/cands_<digits>.txt (t39_candidates.py); where the size is that of a known twin its K is
the first pair, so both programs must call it prime (kt) or a probable prime (PFGW), and the rest composite.

kt runs as a hunt runs it: `kt bench --side fermat --reduce vfft` (the checked Fermat test, 8 numbers per thread).
Where the own transform's table has no row for the size, kt runs `--side minus --reduce fft` (the LLR test with the
older chain), one number per thread. PFGW is found through KT_PFGW and runs in a scratch folder (--work).

    python software/t39_ladder.py --work SCRATCH_FOLDER     # all sizes, writes results/stage2/t39_ladder.json
    python software/t39_ladder.py --summary

Seconds per test and whole-PC rates as in T27: a copy's wall time / its tests; copies x tests / wall time.
"""
import argparse
import json
import os
import shutil
import sys
import time

import t27_yardstick as y

CANDS = os.path.join(y.ROOT, "results", "stage2", "t39")
RECORD = os.path.join(y.ROOT, "results", "stage2", "t39_ladder.json")
COPIES = 12
# digits: (kt reduction, pairs for kt, pairs for PFGW with one copy, pairs for PFGW per copy on the whole PC,
#          whole-PC runs or not). A vfft group is 8 numbers whatever the list holds, so kt gets all 8 there.
PLAN = {
    20000: ("vfft", 8, 8, 8, True),
    50000: ("vfft", 8, 4, 4, True),
    100448: ("vfft", 8, 2, 2, True),
    144654: ("vfft", 8, 2, 2, True),
    200700: ("vfft", 8, 2, 2, True),
    388342: ("fft", 1, 1, 1, False),  # outside the own transform's table: one copy of each program, the known K
}


def one(rec, digits, prog, pairs, copies, reduce):
    done = [r for r in rec["runs"] if (r["digits"], r["prog"], r["copies"]) == (digits, prog, copies)]
    if done:  # a resumed ladder keeps what it has
        return done[0]
    y.KT_REDUCE = reduce
    r = y.run(prog, "minus", pairs, copies, WORK)
    r.update(digits=digits, kt_reduce=reduce if prog == "kt" else None)
    rec["runs"].append(r)
    y.say(f"{digits:7} {prog:5} copies {copies:2}: {len(pairs)} pairs per copy, wall {r['wall']:10.2f} s, "
          f"{r['s_per_test']:.4f} s/test per copy, {r['rate']:.5f} tests/s, verdicts {r['verdicts']}"
          + (f", fallbacks {r.get('kt_fallbacks')}, failed Gerbicz {r.get('kt_gerbicz_failed')}" if prog == "kt" else ""))
    with open(RECORD, "w") as f:
        json.dump(rec, f, indent=1)
    return r


def agree(a, b, n):
    """Verdicts of the first n pairs agree: composite against composite, anything else against anything else."""
    return [v == "composite" for v in a["verdicts"][:n]] == [v == "composite" for v in b["verdicts"][:n]]


def measure(sizes, resume=False, kt_whole_max=10**9):
    if not os.path.isfile(os.environ.get("KT_PFGW", "")):
        sys.exit("set KT_PFGW to the program file")
    os.makedirs(WORK, exist_ok=True)
    rec = {"test": "T39", "started": time.strftime("%Y-%m-%d %H:%M:%S"), "runs": [], "agree": {}}
    if resume and os.path.isfile(RECORD):
        with open(RECORD) as f:
            rec = json.load(f)
        rec.setdefault("resumed", []).append(time.strftime("%Y-%m-%d %H:%M:%S"))
        rec["kt_whole_max"] = kt_whole_max
    for digits in sizes:
        reduce, n_kt, n_pf1, n_pfall, whole = PLAN[digits]
        pairs = y.read_pairs(os.path.join(CANDS, f"cands_{digits}.txt"))
        kt1 = one(rec, digits, "kt", pairs[:n_kt], 1, reduce)
        pf1 = one(rec, digits, "pfgw", pairs[:n_pf1], 1, reduce)
        ok = agree(kt1, pf1, min(n_kt, n_pf1))
        if whole:
            if digits <= kt_whole_max:
                one(rec, digits, "kt", pairs[:n_kt], COPIES, reduce)
            one(rec, digits, "pfgw", pairs[:n_pfall], COPIES, reduce)
        rec["agree"][str(digits)] = ok
        y.say(f"{digits:7} verdicts of kt and PFGW agree on the pairs both tested: {ok}")
    rec["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(RECORD, "w") as f:
        json.dump(rec, f, indent=1)
    shutil.rmtree(WORK, ignore_errors=True)
    summary()


def summary():
    with open(RECORD) as f:
        rec = json.load(f)

    def get(digits, prog, copies, key):
        v = [r[key] for r in rec["runs"] if (r["digits"], r["prog"], r["copies"]) == (digits, prog, copies)]
        return v[0] if v else None

    y.say(f"\n{rec['test']} summary ({rec['started']} to {rec.get('finished', 'not finished')}), -1 side\n")
    y.say("| digits | kt path | kt s/test, 1 thread | PFGW s/test, 1 thread | kt / PFGW speed, 1 thread | "
          "kt tests/s, whole PC | PFGW tests/s, whole PC | kt / PFGW, whole PC | verdicts agree |")
    y.say("|---|---|---|---|---|---|---|---|---|")
    for digits in sorted({r["digits"] for r in rec["runs"]}):
        k1, p1 = get(digits, "kt", 1, "s_per_test"), get(digits, "pfgw", 1, "s_per_test")
        ka, pa = get(digits, "kt", COPIES, "rate"), get(digits, "pfgw", COPIES, "rate")
        path = next(r["kt_reduce"] for r in rec["runs"] if r["digits"] == digits and r["prog"] == "kt")
        cells = [f"{digits:,}", path, f"{k1:.3f}", f"{p1:.3f}" if p1 else "", f"{p1 / k1:.2f}" if p1 else "",
                 f"{ka:.4f}" if ka else "not run", f"{pa:.4f}" if pa else "not run", f"{ka / pa:.2f}" if ka and pa else "",
                 str(rec["agree"].get(str(digits), ""))]
        y.say("| " + " | ".join(cells) + " |")
    bad = [(r["digits"], r["copies"]) for r in rec["runs"] if r["prog"] == "kt"
           and (r.get("kt_fallbacks") or r.get("kt_gerbicz_failed"))]
    y.say(f"\nkt runs with a fallback or a failed Gerbicz check: {bad if bad else 'none'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", help="scratch folder for the programs' working files (emptied and removed)")
    ap.add_argument("--sizes", default=",".join(map(str, PLAN)))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--resume", action="store_true", help="go on from the record; runs already in it are kept")
    ap.add_argument("--kt-whole-max", type=int, default=10**9,
                    help="whole-PC runs of kt only up to this many digits (PFGW's are made at every size)")
    a = ap.parse_args()
    if a.summary:
        summary()
    else:
        if not a.work:
            sys.exit("--work SCRATCH_FOLDER is needed")
        WORK = os.path.abspath(a.work)
        measure([int(s) for s in a.sizes.split(",")], a.resume, a.kt_whole_max)
