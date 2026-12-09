"""T48: the rule's run against the forced run of the same setting at 100,448 digits, three times each (see
TESTS.md, T48; runs made by logs/t48.sh).

Reads results/stage2/t48_100448_<setting>_<round>.json, prints one line per run, then the mean and the spread
(fastest over slowest) of the forced runs and of the rule's runs and the ratio of the two means, and writes
results/stage2/t48_summary.json.

The rate of a run is its -1 tests divided by its test seconds; for a run with the rule the seconds of its load
trial are added, so the cost of the trial counts against it.

    python software/t48_summary.py
"""
import glob
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STAGE2 = os.path.join(ROOT, "results", "stage2")


def main():
    runs = []
    for path in sorted(glob.glob(os.path.join(STAGE2, "t48_100448_*_r*.json"))):
        name = os.path.basename(path)[:-5]
        setting, rnd = name.split("_")[2:4]
        with open(path) as f:
            rec = json.load(f)
        trial = rec.get("trial")
        trial_secs = trial["seconds"] if trial else 0.0
        session = rec["sessions"][-1]
        taken = None
        if trial:
            row = trial["rows"][trial["chosen"]]
            taken = f'{row["lanes"]}x{row["threads"]}'
        runs.append(
            {
                "tag": name,
                "setting": setting,
                "round": rnd,
                "started_utc": session["started_utc"],
                "tests": rec["tests_minus"],
                "test_seconds": rec["test_seconds"],
                "trial_seconds": trial_secs,
                "rate": rec["tests_minus"] / (rec["test_seconds"] + trial_secs),
                "simd": session["simd"],
                "threads": session["threads"],
                "taken": taken,
                "trial_rates": [round(r["rate"]) for r in trial["rows"]] if trial else None,
                "clean": rec["status"] == "test cap"
                and rec.get("fft_fallbacks", 0) == 0
                and rec.get("gerbicz_failures", 0) == 0
                and rec.get("gerbicz_checks", 0) == rec["tests_minus"],
            }
        )
    if not runs:
        print("no records results/stage2/t48_100448_*.json")
        return
    for r in sorted(runs, key=lambda r: r["started_utc"]):
        print(
            f'{r["tag"]:22} {r["started_utc"]} {r["simd"]:6} {r["threads"]:2d} thr  {r["test_seconds"]:8.2f} s  '
            f'{r["rate"]:.4f} tests/s  clean {r["clean"]}'
            + (f'  took {r["taken"]}, trial {r["trial_rates"]}' if r["taken"] else "")
        )
    summary = {"runs": runs}
    for s in ("4x6", "rule"):
        rates = [r["rate"] for r in runs if r["setting"] == s]
        if rates:
            summary[s] = {"mean": sum(rates) / len(rates), "spread": max(rates) / min(rates), "runs": len(rates)}
            print(f'{s:5} mean {summary[s]["mean"]:.4f} tests/s, fastest over slowest {summary[s]["spread"]:.3f}, {len(rates)} runs')
    if "4x6" in summary and "rule" in summary:
        summary["rule_over_forced"] = summary["rule"]["mean"] / summary["4x6"]["mean"]
        print(f'rule mean / forced mean: {summary["rule_over_forced"]:.4f}')
    summary["all_clean"] = all(r["clean"] for r in runs)
    print(f'every run at its test cap, no fallback, no failed check: {summary["all_clean"]}')
    with open(os.path.join(STAGE2, "t48_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote results/stage2/t48_summary.json")


if __name__ == "__main__":
    main()
