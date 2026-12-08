"""T47: summary of the hunts with the load-trial rule and with the settings forced by hand (see TESTS.md, T47;
runs made by logs/t47.sh).

Reads results/stage2/t47_<digits>_<setting>_<round>.json (the hunt records), prints one line per run and one
block per size, and writes results/stage2/t47_summary.json.

The rate of a run is its -1 tests divided by its test seconds. For a run with the rule the seconds of its load
trial are added to the test seconds, so the cost of the trial counts against it.

    python software/t47_summary.py
"""
import glob
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STAGE2 = os.path.join(ROOT, "results", "stage2")
T39_8X12_100448 = 0.0126  # tests/s of 8 lanes on 12 threads at 100,448 digits, from T39 (kt bench, another harness)


def load():
    runs = []
    for path in sorted(glob.glob(os.path.join(STAGE2, "t47_*_*_r*.json"))):
        name = os.path.basename(path)[:-5]
        _, digits, setting, rnd = name.split("_")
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
                "digits": int(digits),
                "setting": setting,
                "round": rnd,
                "tests": rec["tests_minus"],
                "test_seconds": rec["test_seconds"],
                "trial_seconds": trial_secs,
                "rate": rec["tests_minus"] / (rec["test_seconds"] + trial_secs),
                "minus_primes": rec["minus_primes"],
                "status": rec["status"],
                "reduce": rec["settings"]["reduce_resolved"],
                "simd": session["simd"],
                "threads": session["threads"],
                "fallbacks": rec.get("fft_fallbacks", 0),
                "gerbicz_checks": rec.get("gerbicz_checks", 0),
                "gerbicz_failures": rec.get("gerbicz_failures", 0),
                "spot_disagreements": rec.get("spot_disagreements", 0),
                "taken": taken,
                "trial_rows": trial["rows"] if trial else None,
            }
        )
    return runs


def main():
    runs = load()
    if not runs:
        print("no records results/stage2/t47_*.json")
        return
    print(f'{"run":28} {"simd":7} {"thr":>3} {"tests":>6} {"test s":>9} {"trial s":>7} {"tests/s":>9} {"-1 pr":>5}  status / taken')
    for r in runs:
        print(
            f'{r["tag"]:28} {r["simd"]:7} {r["threads"]:3d} {r["tests"]:6d} {r["test_seconds"]:9.2f} '
            f'{r["trial_seconds"]:7.2f} {r["rate"]:9.4f} {r["minus_primes"]:5d}  {r["status"]}'
            + (f' / rule took {r["taken"]}' if r["taken"] else "")
        )
    summary = {"runs": runs, "sizes": {}}
    for digits in sorted({r["digits"] for r in runs}):
        here = [r for r in runs if r["digits"] == digits]
        by = {}
        for r in here:
            by.setdefault(r["setting"], []).append(r["rate"])
        mean = {s: sum(v) / len(v) for s, v in by.items()}
        if digits == 100448 and "8x12" not in mean:
            mean["8x12"] = T39_8X12_100448
        forced = {s: v for s, v in mean.items() if s in ("8x12", "4x12", "8x6", "4x6")}
        best = max(forced, key=forced.get) if forced else None
        print(f"\n{digits} digits (mean tests/s per setting):")
        for s in ("8x12", "4x12", "8x6", "4x6", "fft", "rule"):
            if s in mean:
                note = "  (T39, kt bench)" if digits == 100448 and s == "8x12" and "8x12" not in by else ""
                print(f"  {s:5} {mean[s]:9.4f}{note}")
        block = {"mean": mean, "best_forced": best}
        if "rule" in mean and best:
            block["rule_over_best_forced"] = mean["rule"] / forced[best]
            print(f'  rule / best forced vfft setting ({best}): {block["rule_over_best_forced"]:.4f}')
            if "8x12" in mean:
                block["rule_over_8x12"] = mean["rule"] / mean["8x12"]
                print(f'  rule / 8 lanes on 12 threads: {block["rule_over_8x12"]:.4f}')
            if "fft" in mean:
                block["fft_over_rule"] = mean["fft"] / mean["rule"]
                print(f'  fft on 12 threads / rule: {block["fft_over_rule"]:.4f}')
        taken = sorted({r["taken"] for r in here if r["taken"]})
        block["rule_took"] = taken
        print(f"  the rule took: {', '.join(taken) if taken else '-'}")
        vfft = [r for r in here if r["reduce"] == "vfft"]
        primes = sorted({(r["tests"], r["minus_primes"]) for r in vfft})
        block["vfft_tests_and_minus_primes"] = primes
        print(f"  vfft runs, (tests, -1 primes): {primes}")
        clean = all(
            r["status"] == "test cap" and r["fallbacks"] == 0 and r["gerbicz_failures"] == 0 and r["spot_disagreements"] == 0
            for r in here
        )
        block["all_clean"] = clean
        print(f"  every run at its test cap, no fallback, no failed check: {clean}")
        summary["sizes"][str(digits)] = block
    with open(os.path.join(STAGE2, "t47_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("\nwrote results/stage2/t47_summary.json")


if __name__ == "__main__":
    main()
