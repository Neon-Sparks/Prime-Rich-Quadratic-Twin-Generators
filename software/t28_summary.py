"""T28: summary of the clock, power and thread-count runs (see TESTS.md, T28; runs made by logs/t28.ps1).

Reads logs/t28_<setting>.csv (one sample a second) and results/stage2/t28_<setting>.json (the hunt records), prints
tables and writes results/stage2/t28_summary.json.

    python software/t28_summary.py
"""
import csv
import json
import os
import statistics

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SETTINGS = ("t12", "t6mask", "t6free")
FULL_CLOCK_GHZ = 2.592  # the counter is in % of the processor's nominal 2.592 GHz


def samples(name):
    rows, failed = [], 0
    with open(os.path.join(ROOT, "logs", f"t28_{name}.csv")) as f:
        for r in csv.DictReader(f):
            if not r["performance"]:
                failed += 1
                continue
            rows.append({k: float(v) for k, v in r.items()})
    return rows, failed


def mean(rows, key):
    return statistics.mean(r[key] for r in rows) if rows else float("nan")


def windows(rows, start, end):
    """(label, rows) for the first 30 s, 30-60 s and each later minute of [start, end)."""
    out = [("0-30 s", start, start + 30), ("30-60 s", start + 30, start + 60)]
    t, i = start + 60, 2
    while t < end - 30:
        out.append((f"minute {i}", t, min(t + 60, end)))
        t, i = t + 60, i + 1
    return [(label, [r for r in rows if a <= r["seconds"] < b]) for label, a, b in out]


def main():
    out = {"test": "T28", "settings": {}}
    idle, _ = samples("idle")
    out["idle"] = {"performance": round(mean(idle, "performance"), 1), "watts": round(mean(idle, "package_watts"), 1),
                   "utility": round(mean(idle, "utility"), 1)}
    print(f"idle (60 s): counter {out['idle']['performance']}, package {out['idle']['watts']} W, "
          f"utility {out['idle']['utility']}%")
    for name in SETTINGS:
        rec_path = os.path.join(ROOT, "results", "stage2", f"t28_{name}.json")
        if not os.path.exists(rec_path):
            continue
        with open(rec_path) as f:
            rec = json.load(f)
        rows, failed = samples(name)
        start = rec["total_seconds"] - rec["test_seconds"]  # the test phase follows the timing and the sieve
        end = rec["total_seconds"]
        test_rows = [r for r in rows if start <= r["seconds"] < end]
        rate = rec["tests_minus"] / rec["test_seconds"]
        watts = mean(test_rows, "package_watts")
        s = {
            "threads": rec["threads"], "tests_minus": rec["tests_minus"], "test_seconds": round(rec["test_seconds"], 1),
            "sieve_seconds": round(rec["sieve_seconds"], 1), "tests_per_s": round(rate, 3),
            "performance": round(mean(test_rows, "performance"), 1),
            "ghz": round(mean(test_rows, "performance") / 100 * FULL_CLOCK_GHZ, 2),
            "watts": round(watts, 1), "joules_per_test": round(watts / rate, 2),
            "limit_min": min(r["limit"] for r in test_rows), "limit_flags_max": max(r["limit_flags"] for r in test_rows),
            "zone_kelvin_max": max(r["zone_kelvin_max"] for r in test_rows),
            "failed_samples": failed, "status": rec["status"], "fft_fallbacks": rec["fft_fallbacks"],
            "spot_checks": rec["spot_checks"], "spot_disagreements": rec["spot_disagreements"],
            "plus_checks": rec["plus_checks"], "plus_disagreements": rec["plus_disagreements"],
            "sieve": {"performance": round(mean([r for r in rows if r["seconds"] < start], "performance"), 1),
                      "watts": round(mean([r for r in rows if r["seconds"] < start], "package_watts"), 1)},
            "windows": [{"window": label, "performance": round(mean(w, "performance"), 1),
                         "watts": round(mean(w, "package_watts"), 1)} for label, w in windows(rows, start, end)],
        }
        out["settings"][name] = s
    print("\n| setting | threads | −1 tests/s | counter (GHz) | package W | J per test | fallbacks | disagreements |")
    print("|---|---|---|---|---|---|---|---|")
    for name, s in out["settings"].items():
        print(f"| {name} | {s['threads']} | {s['tests_per_s']:.2f} | {s['performance']:.0f} ({s['ghz']:.2f}) | "
              f"{s['watts']:.1f} | {s['joules_per_test']:.1f} | {s['fft_fallbacks']} | "
              f"{s['spot_disagreements'] + s['plus_disagreements']} |")
    print("\nCounter / package watts over the test phase")
    labels = [w["window"] for w in max((s["windows"] for s in out["settings"].values()), key=len)]
    print("| setting | sieve | " + " | ".join(labels) + " |")
    print("|---|---|" + "---|" * len(labels))
    for name, s in out["settings"].items():
        cells = [f"{w['performance']:.0f} / {w['watts']:.0f}" for w in s["windows"]]
        print(f"| {name} | {s['sieve']['performance']:.0f} / {s['sieve']['watts']:.0f} | " + " | ".join(cells) + " |")
    for name, s in out["settings"].items():
        print(f"{name}: status {s['status']}, {s['tests_minus']} tests in {s['test_seconds']} s, lowest "
              f"'% Performance Limit' {s['limit_min']:.0f}, limit flags max {s['limit_flags_max']:.0f}, zone max "
              f"{s['zone_kelvin_max'] - 273.15:.1f} °C, {s['failed_samples']} failed samples")
    with open(os.path.join(ROOT, "results", "stage2", "t28_summary.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
