"""The record: the best squarefree k found at each number of digits, over every run, as a table.

  python software/kt_record.py [--results DIR]     rebuild DIR/kt_record.json and DIR/kt_record.md from
                                                   DIR/kt_digits.json (and, where present, kt_finalists_<tag>.json,
                                                   kt_verified.json, kt_factors.json); when DIR is the project's
                                                   results folder, also the table in README.md.
  Figures: python software/kt_figures.py [--results DIR] [--figures DIR]

P = k n^2 - 1 and Q = k n^2 + 1; C2 is the twin constant (two random odd numbers = 1), C(P), C(Q) the single
constants (normalised the same way, with 1/2 for the factor at p = 2), products over primes below 10^8. Tags starting with "test" are test runs and are ignored.
Exact and interval values are conditional (GRH / RH); the table says so.
"""
import glob
import json
import os
import sys
import time
from pathlib import Path

import _paths

README = Path(_paths.ROOT) / "README.md"
START, END = "<!-- table:start -->", "<!-- table:end -->"
COLUMNS = ["digits", "best k", "C2", "C(P)", "C(Q)", "factorisation of k", "squarefree status", "method",
           "seconds", "candidates", "seed", "run", "verification"]


def _read(path, default):
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    return default


def _atomic_write(path, text):
    """Write path.tmp, then swap it in (retrying while Windows refuses the swap). Line endings kept as given."""
    path = str(path)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="") as f:
        f.write(text)
    for _try in range(240):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.05)
    os.replace(tmp, path)


def is_test(tag):
    return str(tag).startswith("test")


def _note(msg):
    print("note: " + msg, file=sys.stderr, flush=True)


def run_bests(results, fac=None):
    """{tag: {digits: record}} for the non-test runs, in the order the runs were first stored in kt_digits.json
    (run_settings carries no date, so file order is the run order): the first-listed best of each size.
    An entry without C2_1e8 (a run refined to less than 10^8) is skipped with a note, and so is a k that the factor
    record in fac says is NOT squarefree (the next entry of that size is taken, if there is one)."""
    d = _read(os.path.join(results, "kt_digits.json"), None)
    if d is None:
        raise SystemExit(f"no kt_digits.json in {results}")
    out = {}
    for tag, store in d.get("runs", {}).items():
        if is_test(tag):
            continue
        for D, rec in store.items():
            if not rec.get("best"):
                continue
            excluded = []
            for b in rec["best"]:
                if "C2_1e8" not in b:
                    _note(f"run {tag}, {D} digits: k = {b['k']} has no C2_1e8 (refined below 10^8); skipped")
                    continue
                if (fac or {}).get(str(b["k"]), {}).get("squarefree") == "NOT squarefree":
                    _note(f"run {tag}, {D} digits: k = {b['k']} is NOT squarefree; excluded")
                    excluded.append(str(b["k"]))
                    continue
                out.setdefault(tag, {})[int(D)] = dict(
                    b, run=tag, method=rec.get("method", ""), coverage=rec.get("coverage", ""),
                    seconds=rec.get("seconds"), candidates=rec.get("candidates"),
                    seed=b.get("seed", rec.get("seed")), k=str(b["k"]), excluded_not_squarefree=excluded)
                break
    return out


def factor_text(f):
    if not f:
        return ""
    t = " * ".join(p if e == 1 else f"{p}^{e}" for p, e in f["factors"])
    return t if f.get("complete", True) else t + " (large factor not proven prime)"


def build(results):
    fac = _read(os.path.join(results, "kt_factors.json"), {})
    runs = run_bests(results, fac)
    best = {}
    for tag, sizes in runs.items():
        for D, b in sizes.items():
            cur = best.get(D)
            if cur is None or b["C2_1e8"] > cur["C2_1e8"] + 1e-12:
                best[D] = b
    ver = _read(os.path.join(results, "kt_verified.json"), {})
    exact = {}
    for path in sorted(glob.glob(os.path.join(results, "kt_finalists_*.json"))):
        tag = os.path.basename(path)[len("kt_finalists_"):-len(".json")]
        if is_test(tag):
            continue
        for ent in _read(path, {}).values():
            for e in ent.get("finalists", []):
                exact[str(e["k"])] = e["C2_exact"]
    for D, b in best.items():
        k = b["k"]
        v = ver.get(k, {})
        b["exact"] = exact.get(k, v.get("C2_exact"))
        b["interval"] = [v["C2_low"], v["C2_high"]] if "C2_low" in v else None
        b["count_z"] = b.get("count_z") if "twins_found" in b else None
        f = fac.get(k)
        b["factors"] = f["factors"] if f else None
        b["factor_text"] = factor_text(f)
        b["squarefree"] = f["squarefree"] if f else "not checked"
        b["verification"] = verification(b)
    return dict(sorted(best.items())), runs


def verification(b):
    parts = []
    if b.get("exact") is not None:
        parts.append(f"exact {b['exact']:.7f} (conditional, GRH)")
    if b.get("interval"):
        parts.append(f"interval {b['interval'][0]:.5f} to {b['interval'][1]:.5f} (conditional, RH)")
    if b.get("count_z") is not None:
        parts.append(f"count z={b['count_z']:+.2f}")
    text = ", ".join(parts) if parts else "none yet"
    if b.get("excluded_not_squarefree"):
        text += "; excluded as NOT squarefree: k = " + ", ".join(b["excluded_not_squarefree"])
    return text


def cells(D, b):
    return [str(D), b["k"], f"{b['C2_1e8']:.5f}", f"{b['C_P_1e8']:.4f}", f"{b['C_Q_1e8']:.4f}", b["factor_text"],
            b["squarefree"], b["method"], "" if b.get("seconds") is None else f"{b['seconds']:.0f}",
            "" if b.get("candidates") is None else f"{b['candidates']:,}", str(b.get("seed", "")), b["run"],
            b["verification"]]


def table(best, columns=None):
    idx = [COLUMNS.index(c) for c in (columns or COLUMNS)]
    head = [COLUMNS[i] for i in idx]
    rows = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for D, b in best.items():
        c = cells(D, b)
        rows.append("| " + " | ".join(c[i] for i in idx) + " |")
    return rows


def write(best, runs, results):
    os.makedirs(results, exist_ok=True)
    _atomic_write(os.path.join(results, "kt_record.json"),
                  json.dumps({"columns": COLUMNS, "runs": list(runs), "sizes": {str(D): b for D, b in best.items()}},
                             indent=1))
    lines = ["# Best squarefree k at each number of digits, for P = k n^2 - 1 and Q = k n^2 + 1", "",
             "C2 = (1/4) x product over all primes p below 10^8 (p = 2 included) of (1 - w/p)/(1 - 1/p)^2, w = number "
             "of n mod p with p | P(n) Q(n) (normalised so that two random odd numbers = 1). C(P), C(Q): the single constants. Best over all runs "
             f"({', '.join(runs) or 'none'}); test runs are left out.", "",
             "Method: 'every k' = every k of that size was scored (complete); 'sweep' and 'forced' = the best found "
             "by search in the time given. Seconds and candidates are those of the run named.", "",
             "Verification: exact = C2 from class numbers (PARI), conditional on GRH; interval = proven range "
             "conditional on RH (both labelled 'conditional' in the table); count = counted twin values against the prediction, z = (counted - predicted) / "
             "sqrt(predicted).", ""] + table(best)
    _atomic_write(os.path.join(results, "kt_record.md"), "\n".join(lines) + "\n")


def readme(best):
    rows = table(best, ["digits", "best k", "C2", "C(P)", "C(Q)", "squarefree status", "method", "run",
                        "verification"])
    text = ""
    if README.exists():
        with open(README, encoding="utf-8", newline="") as f:      # keep the file's own line endings
            text = f.read()
    nl = "\r\n" if "\r\n" in text else "\n"
    if START not in text or END not in text:
        text = text.rstrip("\r\n") + (f"{nl}{nl}## Results{nl}{nl}Best squarefree k at each size (full table: "
                                        f"`results/kt_record.md`).{nl}{nl}{START}{nl}{END}{nl}")
    legend = ("Exact and interval values are conditional: exact on GRH, interval on RH. 'every k' = complete search "
              "of that size; 'sweep' / 'forced' = best found in the time given.")
    a, z = text.index(START), text.index(END)
    text = text[:a] + START + nl + legend + nl + nl + nl.join(rows) + nl + text[z:]
    _atomic_write(README, text)


def parse(argv):
    results, figures = Path(_paths.RESULTS), Path(_paths.ROOT) / "report" / "figures"
    it = iter(argv)
    for a in it:
        if a == "--results":
            results = Path(next(it))
        elif a == "--figures":
            figures = Path(next(it))
        else:
            raise SystemExit(__doc__)
    return results, figures


def main(argv):
    results, _ = parse(argv)
    best, runs = build(str(results))
    write(best, runs, str(results))
    if results.resolve() == Path(_paths.RESULTS).resolve() and best:
        readme(best)
    print(f"{len(best)} sizes from {len(runs)} run(s); record in {results / 'kt_record.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
