"""T27: time kt against PRST and PFGW on the same candidates (see TESTS.md, T27).

A run is one process per copy working through the candidates of one size and side, one thread per process.
Seconds per test = wall time of the process / number of candidates. Whole-PC rate = copies x candidates / wall time
until the last copy ends. The outside programs are found through the environment variables KT_PRST and KT_PFGW and
run with a scratch folder as their working folder (--work); nothing is written where they are installed.

    python software/t27_yardstick.py --work SCRATCH_FOLDER      # all runs, writes results/stage2/t27_yardstick.json
    python software/t27_yardstick.py --summary                  # tables from the record

T27b (the same runs after the own transform, see TESTS.md): kt runs with `--reduce vfft`, on the -1 side the checked
Fermat test (`--side fermat`, what a hunt gives every candidate), with one extra one-copy row for its LLR test:

    python software/t27_yardstick.py --work SCRATCH_FOLDER --name T27b --kt-reduce vfft \
        --cands results/stage2/t27b --record results/stage2/t27b_yardstick.json
"""
import argparse
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import threading
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
KT = os.path.join(ROOT, "generator", "target", "release", "kt.exe")
CANDS = os.path.join(ROOT, "results", "stage2", "t27")
RECORD = os.path.join(ROOT, "results", "stage2", "t27_yardstick.json")
SIZES = (5000, 10000, 20000)
PLAN = ((1, 3), (6, 2), (12, 2))  # (copies, rounds)
PROGRAMS = ("kt", "prst", "pfgw")
NAME = "T27"
KT_REDUCE = "fft"  # T27b: "vfft"


def read_pairs(path):
    pairs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                k, m = line.split()
                pairs.append((int(k), int(m)))
    return pairs


def expr(k, m, side):
    return f"{k}*2^{m}{'-1' if side == 'minus' else '+1'}"


def command(prog, side, pairs, folder, proofs):
    """Write the input file of one copy into `folder` and return the command line."""
    if prog in ("kt", "kt_llr"):
        path = os.path.join(folder, "in.txt")
        with open(path, "w", newline="\n") as f:
            f.writelines(f"{k} {m}\n" for k, m in pairs)
        # With vfft the -1 test of "kt" is the checked Fermat test; proofs and "kt_llr" run the LLR test.
        fermat = KT_REDUCE == "vfft" and side == "minus" and prog == "kt" and not proofs
        return [KT, "bench", "--file", path, "--side", "fermat" if fermat else side, "--reduce", KT_REDUCE]
    path = os.path.join(folder, "in.txt")
    with open(path, "w", newline="\n") as f:
        f.writelines(expr(k, m, side) + "\n" for k, m in pairs)
    if prog in ("prst", "prst_fermat"):
        return [os.environ["KT_PRST"], "-batch", "in.txt"] + (["-fermat"] if prog == "prst_fermat" else [])
    if prog == "pfgw":
        proof = (["-tp"] if side == "minus" else ["-t"]) if proofs else []
        return [os.environ["KT_PFGW"], "-f0"] + proof + ["in.txt"]
    raise ValueError(prog)


def verdicts(prog, side, pairs, folder, out):
    """(verdict per candidate, extra facts) from the output of one copy. Verdicts: prime, prp or composite."""
    want = [expr(k, m, side) for k, m in pairs]
    found, extra = {}, {}
    if prog in ("kt", "kt_llr"):
        for line in out.splitlines():
            p = line.split()
            # "K m -1 composite 0.2" or, for the checked Fermat test, "K m -1 Fermat composite 0.2"
            if len(p) in (5, 6) and p[2] in ("-1", "+1") and p[-2] in ("prime", "composite"):
                found[f"{p[0]}*2^{p[1]}{p[2]}"] = p[-2]
            elif line.startswith("bench:"):
                extra["kt_inner_s_per_test"] = float(line.split(",")[-1].split()[0])
            elif line.startswith(("fft:", "vfft:")) and "fallbacks" in line:
                extra["kt_fallbacks"] = int(re.search(r"(\d+) fallbacks", line).group(1))
                extra["kt_max_error"] = float(line.split()[-1])
            elif line.startswith("checked:"):
                extra["kt_gerbicz_checks"] = int(re.search(r"(\d+) Gerbicz checks", line).group(1))
                extra["kt_gerbicz_failed"] = int(re.search(r"(\d+) failed", line).group(1))
    elif prog in ("prst", "prst_fermat"):
        with open(os.path.join(folder, "result.txt")) as f:
            for line in f:
                e = line.split(" ", 1)[0]
                if " is prime!" in line:
                    found[e] = "prime"
                elif " is a probable prime" in line:
                    found[e] = "prp"
                elif " is not " in line:
                    found[e] = "composite"
        extra["tests_named"] = sorted(set(re.findall(r"\d+ of \d+: \S+, (.+?)\.\s", out + "\n")))
    else:
        for line in re.split(r"[\r\n]+", out):
            line = line.strip()
            e = line.split(" ", 1)[0]
            if " is prime!" in line:
                found[e] = "prime"
            elif "-PRP!" in line:
                found[e] = "prp"
            elif " is composite" in line:
                found[e] = "composite"
    missing = [e for e in want if e not in found]
    if missing:
        raise RuntimeError(f"{prog} {side}: no verdict for {missing[:3]} ...\n{out[-2000:]}")
    return [found[e] for e in want], extra


def run(prog, side, pairs, copies, work, proofs=False):
    """Start `copies` processes together; returns the facts of the run."""
    folders, cmds = [], []
    for i in range(copies):
        folder = os.path.join(work, f"{prog}_{i}")
        shutil.rmtree(folder, ignore_errors=True)
        os.makedirs(folder)
        folders.append(folder)
        cmds.append(command(prog, side, pairs, folder, proofs))
    outs, secs = [None] * copies, [0.0] * copies
    gate = threading.Barrier(copies + 1)

    def one(i):
        gate.wait()
        t = time.perf_counter()
        p = subprocess.run(cmds[i], cwd=folders[i], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, errors="replace")
        secs[i] = time.perf_counter() - t
        outs[i] = p.stdout
        if p.returncode != 0:
            outs[i] += f"\n[exit code {p.returncode}]"

    threads = [threading.Thread(target=one, args=(i,)) for i in range(copies)]
    for t in threads:
        t.start()
    gate.wait()
    t0 = time.perf_counter()
    for t in threads:
        t.join()
    wall = time.perf_counter() - t0
    v0, extra = verdicts(prog, side, pairs, folders[0], outs[0])
    fallbacks = failed = 0
    for i in range(copies):
        vi, ei = verdicts(prog, side, pairs, folders[i], outs[i])
        if vi != v0:
            raise RuntimeError(f"{prog} {side}: copy {i} disagrees with copy 0")
        fallbacks += ei.get("kt_fallbacks", 0)
        failed += ei.get("kt_gerbicz_failed", 0)
    if prog in ("kt", "kt_llr"):
        extra["kt_fallbacks"] = fallbacks
        if "kt_gerbicz_failed" in extra:
            extra["kt_gerbicz_failed"] = failed
    return dict(prog=prog, side=side, copies=copies, tests=len(pairs), wall=round(wall, 4),
                copy_secs=[round(s, 4) for s in secs], s_per_test=round(statistics.mean(secs) / len(pairs), 6),
                rate=round(copies * len(pairs) / wall, 4), verdicts=v0, **extra)


def say(msg):
    print(msg, flush=True)


# The summary prints a minus sign and other non-ASCII characters; a redirected Windows console defaults to cp1252.
sys.stdout.reconfigure(encoding="utf-8")


def measure(work, sizes):
    for var in ("KT_PRST", "KT_PFGW"):
        if not os.path.isfile(os.environ.get(var, "")):
            sys.exit(f"set {var} to the program file")
    os.makedirs(work, exist_ok=True)
    rec = {"test": NAME, "kt_reduce": KT_REDUCE, "started": time.strftime("%Y-%m-%d %H:%M:%S"), "runs": [],
           "twins": []}
    for digits in sizes:
        pairs = read_pairs(os.path.join(CANDS, f"cands_{digits}.txt"))
        for copies, rounds in PLAN:
            for rnd in range(1, rounds + 1):
                for prog in PROGRAMS:
                    for side in ("minus", "plus"):
                        r = run(prog, side, pairs, copies, work)
                        r.update(digits=digits, round=rnd)
                        rec["runs"].append(r)
                        say(f"{digits:6} {prog:5} {side:5} copies {copies:2} round {rnd}: wall {r['wall']:9.3f} s, "
                            f"{r['s_per_test']:.5f} s/test per copy, {r['rate']:8.3f} tests/s, "
                            f"{sum(v != 'composite' for v in r['verdicts'])} not composite"
                            + (f", fallbacks {r['kt_fallbacks']}" if prog == "kt" else ""))
        for rnd in (1, 2, 3):  # the extra row: PRST's Fermat test on the -1 side, one copy
            r = run("prst_fermat", "minus", pairs, 1, work)
            r.update(digits=digits, round=rnd)
            rec["runs"].append(r)
            say(f"{digits:6} prst_fermat minus copies  1 round {rnd}: {r['s_per_test']:.5f} s/test")
            if KT_REDUCE == "vfft":  # the extra row of T27b: kt's LLR test in the lanes, one copy
                r = run("kt_llr", "minus", pairs, 1, work)
                r.update(digits=digits, round=rnd)
                rec["runs"].append(r)
                say(f"{digits:6} kt_llr      minus copies  1 round {rnd}: {r['s_per_test']:.5f} s/test")
        with open(RECORD, "w") as f:
            json.dump(rec, f, indent=1)
    pairs = read_pairs(os.path.join(CANDS, "twins_5000.txt"))
    for prog in PROGRAMS:
        for side in ("minus", "plus"):
            r = run(prog, side, pairs, 1, work, proofs=True)
            r.update(digits=5000)
            rec["twins"].append(r)
            say(f"twins {prog:5} {side:5}: {r['verdicts']}, {r['s_per_test']:.5f} s/test"
                + (f", tests named {r['tests_named']}" if "tests_named" in r else ""))
    rec["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(RECORD, "w") as f:
        json.dump(rec, f, indent=1)
    shutil.rmtree(work, ignore_errors=True)
    summary()


def summary():
    with open(RECORD) as f:
        rec = json.load(f)
    runs = rec["runs"]

    def med(digits, prog, side, copies, key):
        v = [r[key] for r in runs if (r["digits"], r["prog"], r["side"], r["copies"]) == (digits, prog, side, copies)]
        return statistics.median(v) if v else None

    sizes = sorted({r["digits"] for r in runs})
    say("\nOne copy, seconds per test (median of the rounds); in brackets kt's time divided by the program's")
    extra_rows = ("prst_fermat", "kt_llr") if rec.get("kt_reduce") == "vfft" else ("prst_fermat",)
    say("| digits | side | kt | PRST | PFGW | PRST -fermat |" + (" kt LLR |" if len(extra_rows) == 2 else ""))
    say("|---|---|---|---|---|---|" + ("---|" if len(extra_rows) == 2 else ""))
    for d in sizes:
        for side in ("minus", "plus"):
            kt = med(d, "kt", side, 1, "s_per_test")
            cells = [f"{kt:.4f}"]
            for prog in ("prst", "pfgw") + extra_rows:
                v = med(d, prog, side, 1, "s_per_test")
                cells.append(f"{v:.4f} ({kt / v:.2f}×)" if v else "")
            say(f"| {d:,} | {'−1' if side == 'minus' else '+1'} | " + " | ".join(cells) + " |")
    say("\nWhole PC, tests per second (median of the rounds); in brackets the program's rate divided by kt's")
    say("| digits | side | copies | kt | PRST | PFGW |")
    say("|---|---|---|---|---|---|")
    for d in sizes:
        for side in ("minus", "plus"):
            for copies in (6, 12):
                kt = med(d, "kt", side, copies, "rate")
                cells = [f"{kt:.2f}"] + [f"{med(d, p, side, copies, 'rate'):.2f} "
                                         f"({med(d, p, side, copies, 'rate') / kt:.2f}×)" for p in ("prst", "pfgw")]
                say(f"| {d:,} | {'−1' if side == 'minus' else '+1'} | {copies} | " + " | ".join(cells) + " |")
    say("\nVerdicts")
    bad = 0
    for d in sizes:
        for side in ("minus", "plus"):
            sets = {}
            for r in runs:
                if (r["digits"], r["side"]) == (d, side):
                    v = tuple("composite" if x == "composite" else "prime" for x in r["verdicts"])
                    sets.setdefault(v, set()).add(r["prog"])
            bad += len(sets) != 1
            primes = sum(x == "prime" for x in next(iter(sets)))
            say(f"{d:,} {side}: {'all runs agree' if len(sets) == 1 else 'DISAGREEMENT ' + str(sets)}, "
                f"{primes} prime of {len(next(iter(sets)))}")
    for r in rec.get("twins", []):
        ok = all(v in ("prime", "prp") for v in r["verdicts"])
        bad += not ok
        say(f"twins {r['prog']} {r['side']}: {r['verdicts']}")
    fb = sum(r.get("kt_fallbacks", 0) for r in runs + rec.get("twins", []))
    say(f"kt FFT fallbacks in all runs: {fb}")
    if rec.get("kt_reduce") == "vfft":
        failed = sum(r.get("kt_gerbicz_failed", 0) for r in runs)
        say(f"kt failed Gerbicz checks in all runs: {failed}")
        fb += failed
    best = {p: max(med(10000, p, "minus", c, "rate") or 0 for c in (6, 12)) for p in PROGRAMS}
    if best["kt"]:
        top = max(best["prst"], best["pfgw"])
        rule = f" ({'above' if top / best['kt'] > 1.5 else 'not above'} 1.5)" if rec.get("test", "T27") == "T27" else ""
        say(f"\n{'Decision rule: best' if rule else 'Best'} -1 whole-PC rate at 10,000 digits: kt {best['kt']:.2f}, "
            f"PRST {best['prst']:.2f}, PFGW {best['pfgw']:.2f} tests/s; best gwnum / kt = {top / best['kt']:.2f}{rule}")
    say(f"Pass mark: {'PASS' if bad == 0 and fb == 0 else 'FAIL'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", help="scratch folder for the programs' working files (emptied and removed)")
    ap.add_argument("--sizes", default=",".join(map(str, SIZES)))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--name", default=NAME, help="name of the test in the record")
    ap.add_argument("--kt-reduce", default=KT_REDUCE, choices=("fft", "vfft"))
    ap.add_argument("--cands", default=CANDS, help="folder with cands_<digits>.txt and twins_5000.txt")
    ap.add_argument("--record", default=RECORD, help="the record file (JSON)")
    a = ap.parse_args()
    NAME, KT_REDUCE, CANDS, RECORD = a.name, a.kt_reduce, os.path.abspath(a.cands), os.path.abspath(a.record)
    if a.summary:
        summary()
    elif a.work:
        measure(os.path.abspath(a.work), [int(s) for s in a.sizes.split(",")])
    else:
        ap.error("give --work FOLDER or --summary")
