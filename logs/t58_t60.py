"""T58, T59 and T60 (TESTS.md): the registered runs, one results folder per run, and their summaries.

Run from the repository root with nothing else running on the processor or the card:

    py -3.11 -I logs/t58_t60.py t58|t59|t60 WORK

WORK is a folder outside the repository that takes one results folder per run. The new build is
generator/target/release/kt.exe. The old build (the published kt 0.7.0, T58 and T60) is named by the environment
variable KT_OLD, which is never written here. The lines of every run go to logs/tNN.log with paths cut out; the
figures go to results/stage2/tNN_summary.json. A run already in WORK (its `run.json`) is not made again, so a
stopped test goes on where it was.
"""
import json
import os
import re
import statistics
import subprocess
import sys
import time

NEW = os.path.join("generator", "target", "release", "kt.exe")
PATH_RE = re.compile(r"[A-Za-z]:[/\\][^ ;,)]*")


def clean(line):
    return PATH_RE.sub("<path>", line.rstrip("\r\n"))


class Log:
    def __init__(self, name):
        self.f = open(os.path.join("logs", name), "a", encoding="utf-8")

    def say(self, text):
        line = "== %s %s" % (time.strftime("%H:%M:%S", time.gmtime()), text)
        print(line, flush=True)
        self.f.write(line + "\n")
        self.f.flush()

    def lines(self, lines):
        for _, text in lines:
            if re.match(r"\[[^\]]*\] (sieve [0-9]|tests [0-9])", text) and "stopped" not in text:
                continue
            self.f.write(text + "\n")
        self.f.flush()


def run(exe, args):
    """The command's exit code, wall seconds and lines, each with its seconds from the start."""
    t0 = time.perf_counter()
    p = subprocess.Popen([exe] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         encoding="utf-8", errors="replace")
    lines = []
    for line in p.stdout:
        lines.append((time.perf_counter() - t0, clean(line)))
    code = p.wait()
    return code, time.perf_counter() - t0, lines


def record_facts(folder, tag):
    path = os.path.join(folder, tag + ".json")
    if not os.path.exists(path):
        return None
    r = json.load(open(path, encoding="utf-8"))
    stages = list(r.get("sieve_stages", []))
    for w in r.get("windows", []):
        stages += w.get("sieve_stages", [])
    last = r["sessions"][-1] if r.get("sessions") else {}
    return {
        "depth": r.get("depth"),
        "survivors": r.get("survivors"),
        "sieve_seconds": round(sum(s.get("seconds", 0.0) for s in stages), 4),
        "tests_first": max(r.get("tests_minus", 0), r.get("tests_plus", 0)),
        "tests_minus": r.get("tests_minus"),
        "tests_plus": r.get("tests_plus"),
        "test_seconds": r.get("test_seconds"),
        "total_seconds": r.get("total_seconds"),
        "t_test": r.get("t_test"),
        "status": r.get("status"),
        "session_device": last.get("device"),
        "card_tests": last.get("card_tests"),
        "card_to_processor": last.get("card_to_processor"),
        "device_arith": (r.get("device") or {}).get("arith"),
        "device_choice": r.get("device_choice"),
        "gerbicz_checks": r.get("gerbicz_checks"),
        "gerbicz_failures": r.get("gerbicz_failures"),
        "finds": [{"k": t["k"], "m": t["m"], "c": t.get("c"), "digits": t["digits"], "status": t["status"],
                   "cert": t["cert"]} for t in r.get("twins", [])],
        "rejected": len(r.get("rejected", [])),
    }


def hunt(log, work, name, exe, args):
    """One hunt in its own results folder WORK/name; its facts (kept in run.json there)."""
    folder = os.path.join(work, name)
    kept = os.path.join(folder, "run.json")
    if os.path.exists(kept):
        return json.load(open(kept, encoding="utf-8"))
    os.makedirs(folder, exist_ok=True)
    log.say("%s: kt hunt record %s" % (name, " ".join(args)))
    code, wall, lines = run(exe, ["hunt", "record", "--results", folder, "--tag", "t"] + args)
    log.lines(lines)
    start = next((t for t, text in lines if "t_test = " in text), None)
    facts = {"name": name, "args": args, "exit": code, "wall_seconds": round(wall, 3),
             "startup_seconds": None if start is None else round(start, 3),
             "error": next((text for _, text in lines if text.startswith("kt: error")), None)}
    facts.update(record_facts(folder, "t") or {"record": None})
    # Every find: its certificate re-checked by the new build.
    for f in facts.get("finds", []):
        c, _, out = run(NEW, ["recheck", os.path.join(folder, f["cert"])])
        f["recheck_ok"] = c == 0 and any(text.startswith("OK ") for _, text in out)
    log.say("%s: exit %d, wall %.2f s, start-up %s s, tests %s, finds %d" % (
        name, code, wall, facts["startup_seconds"], facts.get("tests_first"), len(facts.get("finds", []))))
    json.dump(facts, open(kept, "w", encoding="utf-8"), indent=1)
    return facts


def med(xs):
    xs = [x for x in xs if x is not None]
    return None if not xs else round(statistics.median(xs), 4)


def find_set(f):
    return sorted((x["k"], x["m"], x["c"]) for x in f.get("finds", []))


def old_build():
    old = os.environ.get("KT_OLD")
    if not old or not os.path.exists(old):
        sys.exit("set KT_OLD to the kt 0.7.0 program")
    return old


def version(exe):
    return subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()


# ---------------------------------------------------------------------------------------------------------------
# T58

ROOF = ["--kind", "roof", "--m", "2490", "--k-lo", "2379852357570600000", "--k-hi", "2379852357570618000"]
T58 = [
    ("c1", ["--kind", "cyclo-minus", "--n", "11", "--b-lo", "20000", "--b-hi", "20400", "--device", "gpu",
            "--finds", "none", "--max-tests", "40"]),
    ("c2", ["--kind", "cyclo", "--n", "11", "--b-lo", "20000", "--b-hi", "21000", "--device", "gpu",
            "--max-tests", "40", "--depth", "4000000"]),
    ("c3", ["--kind", "cyclo-minus", "--n", "11", "--b-lo", "20000", "--b-hi", "20400", "--device", "cpu",
            "--finds", "none", "--max-tests", "40"]),
    ("c4_gfermat", ["--kind", "gfermat", "--n", "8", "--b-lo", "64700000", "--b-hi", "64704000", "--device", "cpu",
                    "--finds", "none"]),
    ("c4_roof", ROOF + ["--device", "cpu", "--finds", "none"]),
    ("c4_gmult", ["--kind", "gmult", "--l", "64", "--b", "63435988", "--j", "1", "--a-lo", "7340000",
                  "--a-hi", "7343000", "--device", "cpu", "--finds", "none"]),
    ("c5", ["--digits", "5000", "--device", "gpu", "--finds", "none", "--max-tests", "300"]),
    ("c6", ["--kind", "cyclo-minus", "--n", "11", "--b-lo", "20000", "--b-hi", "20100", "--device", "gpu",
            "--finds", "none"]),
]


def prove_args(args, find):
    """`kt prove` for a find of a T58 command (the kinds of a base b, roof and gmult)."""
    kind = args[args.index("--kind") + 1] if "--kind" in args else "twin"
    if kind in ("gfermat", "cyclo-plus", "cyclo-minus", "cyclo"):
        return ["--kind", kind, "--b", find["k"], "--n", str(find["m"])]
    if kind == "roof":
        return ["--kind", kind, "--k", find["k"], "--m", str(find["m"])]
    if kind == "gmult":
        return ["--kind", kind, "--a", find["k"], "--b", str(find["c"]), "--l", str(find["m"]), "--j", "1"]
    return ["--kind", kind, "--k", find["k"], "--m", str(find["m"])]


def t58(work):
    log = Log("t58.log")
    builds = {"old": old_build(), "new": NEW}
    log.say("T58 start; old: %s; new: %s (branch build)" % (version(builds["old"]), version(NEW)))
    for b in ("old", "new"):
        hunt(log, work, "warm_%s" % b, builds[b], T58[1][1] + ["--seed", "1"])
    runs = {}
    for cmd, args in T58:
        for seed in (1, 2, 3):
            for b in ("old", "new"):
                name = "%s_%s_s%d" % (cmd, b, seed)
                f = hunt(log, work, name, builds[b], args + ["--seed", str(seed)])
                # The seconds of the proofs of the run's finds: `kt prove` of each on the same build.
                if "proof_seconds" not in f:
                    secs = 0.0
                    for i, find in enumerate(f.get("finds", [])):
                        folder = os.path.join(work, name, "prove%d" % i)
                        os.makedirs(folder, exist_ok=True)
                        c, w, _ = run(builds[b], ["prove", "--results", folder] + prove_args(args, find))
                        find["prove_exit"], find["prove_seconds"] = c, round(w, 3)
                        secs += w
                    f["proof_seconds"] = round(secs, 3)
                    f["wall_less_proofs"] = round(f["wall_seconds"] - secs, 3)
                    json.dump(f, open(os.path.join(work, name, "run.json"), "w", encoding="utf-8"), indent=1)
                    log.say("%s: proofs of finds %.2f s, wall less proofs %.2f s" % (name, secs, f["wall_less_proofs"]))
                runs[name] = f
    out = {"test": "T58", "old": version(builds["old"]), "new": version(NEW) + " (branch build)", "commands": {}}
    for cmd, args in T58:
        c = {"args": args}
        for b in ("old", "new"):
            rs = [runs["%s_%s_s%d" % (cmd, b, s)] for s in (1, 2, 3)]
            c[b] = {
                "exit": [r["exit"] for r in rs],
                "depth": [r.get("depth") for r in rs],
                "survivors": [r.get("survivors") for r in rs],
                "sieve_seconds": [r.get("sieve_seconds") for r in rs],
                "startup_seconds": [r.get("startup_seconds") for r in rs],
                "tests_first": [r.get("tests_first") for r in rs],
                "test_seconds": [r.get("test_seconds") for r in rs],
                "wall_seconds": [r["wall_seconds"] for r in rs],
                "proof_seconds": [r.get("proof_seconds") for r in rs],
                "wall_less_proofs": [r.get("wall_less_proofs") for r in rs],
                "median_wall": med([r["wall_seconds"] for r in rs]),
                "median_wall_less_proofs": med([r.get("wall_less_proofs") for r in rs]),
                "median_sieve": med([r.get("sieve_seconds") for r in rs]),
                "median_startup": med([r.get("startup_seconds") for r in rs]),
                "median_test_seconds": med([r.get("test_seconds") for r in rs]),
                "finds": [find_set(r) for r in rs],
                "finds_proven_and_rechecked": all(x["status"] == "proven" and x.get("recheck_ok")
                                                  for r in rs for x in r.get("finds", [])),
            }
        c["same_finds_per_seed"] = [c["old"]["finds"][i] == c["new"]["finds"][i] for i in range(3)]
        if c["old"]["median_wall"] and c["new"]["median_wall"]:
            c["new_over_old_wall"] = round(c["new"]["median_wall"] / c["old"]["median_wall"], 4)
        if c["old"]["median_wall_less_proofs"] and c["new"]["median_wall_less_proofs"]:
            c["new_over_old_wall_less_proofs"] = round(
                c["new"]["median_wall_less_proofs"] / c["old"]["median_wall_less_proofs"], 4)
        out["commands"][cmd] = c
    json.dump(out, open(os.path.join("results", "stage2", "t58_summary.json"), "w", encoding="utf-8"), indent=1)
    log.say("T58 done")


# ---------------------------------------------------------------------------------------------------------------
# T59

def t59_rungs():
    rungs = [("gfermat_r1", ["--kind", "gfermat", "--n", "11", "--b-lo", "2000", "--b-hi", "6000"], 480),
             ("gfermat_r2", ["--kind", "gfermat", "--n", "11", "--b-lo", "70000", "--b-hi", "74000"], 120)]
    for kind in ("roof", "gspiral"):
        for digits, tests in ((300, 2400), (1000, 2400), (2000, 2400), (5000, 480), (10000, 120)):
            rungs.append(("%s_%d" % (kind, digits), ["--kind", kind, "--digits", str(digits)], tests))
    return rungs


def t59(work):
    log = Log("t59.log")
    log.say("T59 start; %s (branch build)" % version(NEW))
    fixed = ["--depth", "1048576", "--finds", "none"]
    for name, args in (("warm_gfermat", ["--kind", "gfermat", "--n", "11", "--b-lo", "2000", "--b-hi", "6000"]),
                       ("warm_roof", ["--kind", "roof", "--digits", "1000"]),
                       ("warm_gspiral", ["--kind", "gspiral", "--digits", "1000"])):
        hunt(log, work, name, NEW, args + fixed + ["--device", "gpu", "--max-tests", "64", "--seed", "1"])
    out = {"test": "T59", "build": version(NEW) + " (branch build)", "rungs": {}}
    for rung, args, tests in t59_rungs():
        halved = False
        while True:
            runs, again = {}, False
            for seed in (1, 2, 3):
                for dev in ("cpu", "gpu", "auto"):
                    name = "%s_n%d_%s_s%d" % (rung, tests, dev, seed)
                    runs[(dev, seed)] = hunt(log, work, name, NEW, args + fixed + [
                        "--device", dev, "--max-tests", str(tests), "--seed", str(seed)])
                    if seed == 1 and dev != "auto" and runs[(dev, seed)]["wall_seconds"] > 1500 and not halved:
                        again = True
                        break
                if again:
                    break
            if not again:
                break
            tests, halved = tests // 2, True
            log.say("%s: a first run passed 25 minutes; all its runs made again with %d tests" % (rung, tests))
        r = {"args": args, "max_tests": tests, "halved": halved}
        for dev in ("cpu", "gpu", "auto"):
            rs = [runs[(dev, s)] for s in (1, 2, 3)]
            rates = [None if not x.get("test_seconds") else round(x["tests_first"] / x["test_seconds"], 4) for x in rs]
            r[dev] = {
                "exit": [x["exit"] for x in rs],
                "errors": [x.get("error") for x in rs],
                "tests_first": [x.get("tests_first") for x in rs],
                "test_seconds": [x.get("test_seconds") for x in rs],
                "tests_per_second": rates,
                "median_tests_per_second": med(rates),
                "wall_seconds": [x["wall_seconds"] for x in rs],
                "median_wall": med([x["wall_seconds"] for x in rs]),
                "session_device": [x.get("session_device") for x in rs],
                "device_arith": [x.get("device_arith") for x in rs],
                "card_tests": [x.get("card_tests") for x in rs],
                "card_to_processor": [x.get("card_to_processor") for x in rs],
                "gerbicz_failures": [x.get("gerbicz_failures") for x in rs],
                "finds": [find_set(x) for x in rs],
                "finds_proven_and_rechecked": all(f["status"] == "proven" and f.get("recheck_ok")
                                                  for x in rs for f in x.get("finds", [])),
            }
        r["auto"]["device_choice"] = [runs[("auto", s)].get("device_choice") for s in (1, 2, 3)]
        r["same_finds_per_seed"] = [r["cpu"]["finds"][i] == r["gpu"]["finds"][i] == r["auto"]["finds"][i]
                                    for i in range(3)]
        c, g = r["cpu"]["median_tests_per_second"], r["gpu"]["median_tests_per_second"]
        if c and g:
            r["card_over_processor"] = round(g / c, 4)
            r["faster"] = "card" if g >= c else "processor"
            r["expected_auto"] = "card" if g >= 0.9 * c else "processor"
            r["auto_took"] = ["processor" if d == "cpu" else "card" for d in r["auto"]["session_device"]]
        out["rungs"][rung] = r
        json.dump(out, open(os.path.join("results", "stage2", "t59_summary.json"), "w", encoding="utf-8"), indent=1)
    log.say("T59 done")


# ---------------------------------------------------------------------------------------------------------------
# T60

def t60(work):
    log = Log("t60.log")
    builds = {"old": old_build(), "new": NEW}
    log.say("T60 start; old: %s; new: %s (branch build)" % (version(builds["old"]), version(NEW)))
    py = os.environ.get("PY", "py -3.11").split()
    out = {"test": "T60", "old": version(builds["old"]), "new": version(NEW) + " (branch build)", "numbers": {}}
    for b_val, digits in (("20165", 8816), ("61932", 9814)):
        n = {"digits": digits, "old": [], "new": []}
        for rep in (1, 2, 3):
            for b in ("old", "new"):
                name = "prove_%s_%s_r%d" % (b_val, b, rep)
                folder = os.path.join(work, name)
                kept = os.path.join(folder, "run.json")
                if os.path.exists(kept):
                    n[b].append(json.load(open(kept, encoding="utf-8")))
                    continue
                os.makedirs(folder, exist_ok=True)
                cert = os.path.join(folder, "p.cert")
                log.say("%s: kt prove --kind cyclo-minus --b %s --n 11" % (name, b_val))
                code, wall, lines = run(builds[b], ["prove", "--kind", "cyclo-minus", "--b", b_val, "--n", "11",
                                                    "--cert", cert, "--results", folder])
                log.lines(lines)
                f = {"name": name, "exit": code, "wall_seconds": round(wall, 3),
                     "verdict": lines[-1][1] if lines else None}
                c1, w1, o1 = run(NEW, ["recheck", cert])
                f["recheck_ok"], f["recheck_seconds_new_build"] = c1 == 0 and any(t.startswith("OK ") for _, t in o1), round(w1, 3)
                c2, w2, o2 = run(py[0], py[1:] + ["-I", os.path.join("software", "recheck_cert.py"), cert])
                f["separate_checker_ok"], f["separate_checker_seconds"] = c2 == 0, round(w2, 3)
                f["separate_checker_last_line"] = o2[-1][1] if o2 else None
                log.say("%s: exit %d, wall %.2f s; kt recheck %s (%.2f s); separate checker %s (%.2f s)" % (
                    name, code, wall, f["recheck_ok"], w1, f["separate_checker_ok"], w2))
                json.dump(f, open(kept, "w", encoding="utf-8"), indent=1)
                n[b].append(f)
        for b in ("old", "new"):
            n["median_wall_" + b] = med([x["wall_seconds"] for x in n[b]])
        n["new_over_old"] = round(n["median_wall_new"] / n["median_wall_old"], 4)
        n["median_recheck_new_build"] = med([x["recheck_seconds_new_build"] for x in n["new"]])
        out["numbers"][b_val] = n
    json.dump(out, open(os.path.join("results", "stage2", "t60_summary.json"), "w", encoding="utf-8"), indent=1)
    log.say("T60 done")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("t58", "t59", "t60"):
        sys.exit(__doc__)
    os.makedirs(sys.argv[2], exist_ok=True)
    {"t58": t58, "t59": t59, "t60": t60}[sys.argv[1]](sys.argv[2])
