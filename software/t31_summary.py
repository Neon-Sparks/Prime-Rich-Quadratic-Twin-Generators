"""T31: summary of the 12-thread vfft hunts with the checked and the plain order (see TESTS.md, T31; runs made by
logs/t31.ps1).

Reads logs/t31_<name>.csv (one sample a second) and results/stage2/t31_<name>.json (the hunt records), prints
tables and writes results/stage2/t31_summary.json. The method is that of software/t33_summary.py.

    python software/t31_summary.py
"""
import csv
import json
import os
import statistics

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RUNS = ("10000", "10000_plain", "5000", "5000_plain")
FULL_CLOCK_GHZ = 2.592  # the counter is in % of the processor's nominal 2.592 GHz


def samples(name):
    rows, failed = [], 0
    with open(os.path.join(ROOT, "logs", f"t31_{name}.csv")) as f:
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
    out = {"test": "T31", "runs": {}}
    idle, _ = samples("idle")
    out["idle"] = {"performance": round(mean(idle, "performance"), 1), "watts": round(mean(idle, "package_watts"), 1),
                   "utility": round(mean(idle, "utility"), 1)}
    print(f"idle (60 s): counter {out['idle']['performance']}, package {out['idle']['watts']} W, "
          f"utility {out['idle']['utility']}%")
    for name in RUNS:
        rec_path = os.path.join(ROOT, "results", "stage2", f"t31_{name}.json")
        if not os.path.exists(rec_path):
            continue
        with open(rec_path) as f:
            rec = json.load(f)
        rows, failed = samples(name)
        start = rec["total_seconds"] - rec["test_seconds"]  # the test phase follows the timing and the sieve
        end = rec["total_seconds"]
        test_rows = [r for r in rows if start <= r["seconds"] < end]
        # After the first minute the package is at its long-term power limit (T28): the steady rate of a long hunt.
        steady = [r for r in rows if start + 60 <= r["seconds"] < end]
        rate = rec["tests_minus"] / rec["test_seconds"]
        watts = mean(test_rows, "package_watts")
        s = {
            "reduce": rec["settings"]["reduce_resolved"], "chain": rec["settings"]["chain"],
            "digits": rec["pair_digits"],
            "threads": rec["threads"], "batch": rec["sessions"][0]["batch"], "simd": rec["sessions"][0]["simd"],
            "t_test": round(rec["t_test"], 4), "survivors": rec["survivors"],
            "tests_minus": rec["tests_minus"], "minus_primes": rec["minus_primes"], "twins": len(rec["twins"]),
            "test_seconds": round(rec["test_seconds"], 1), "sieve_seconds": round(rec["sieve_seconds"], 1),
            "tests_per_s": round(rate, 3),
            "performance": round(mean(test_rows, "performance"), 1),
            "ghz": round(mean(test_rows, "performance") / 100 * FULL_CLOCK_GHZ, 2),
            "watts": round(watts, 1), "joules_per_test": round(watts / rate, 2),
            "steady_watts": round(mean(steady, "package_watts"), 1),
            "limit_min": min(r["limit"] for r in test_rows), "limit_flags_max": max(r["limit_flags"] for r in test_rows),
            "failed_samples": failed, "status": rec["status"], "fft_fallbacks": rec["fft_fallbacks"],
            "max_fft_error": round(rec["max_fft_error"], 4),
            "spot_checks": rec["spot_checks"], "spot_disagreements": rec["spot_disagreements"],
            "plus_checks": rec["plus_checks"], "plus_disagreements": rec["plus_disagreements"],
            "gerbicz_checks": rec["gerbicz_checks"], "gerbicz_failures": rec["gerbicz_failures"],
            "fermat_prp": rec["fermat_prp"], "fermat_pseudoprimes": rec["fermat_pseudoprimes"],
            "sieve": {"performance": round(mean([r for r in rows if r["seconds"] < start], "performance"), 1),
                      "watts": round(mean([r for r in rows if r["seconds"] < start], "package_watts"), 1)},
            "windows": [{"window": label, "performance": round(mean(w, "performance"), 1),
                         "watts": round(mean(w, "package_watts"), 1)} for label, w in windows(rows, start, end)],
        }
        out["runs"][name] = s
    print("\n| run | chain | digits | −1 tests/s | counter (GHz) | package W | J per test | fallbacks | largest error "
          "| Gerbicz checks | failed | probable primes | pseudoprimes | spot checks | disagreements |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name, s in out["runs"].items():
        print(f"| {name} | {s['chain']} | {s['digits'][0]}-{s['digits'][1]} | {s['tests_per_s']:.2f} | "
              f"{s['performance']:.0f} ({s['ghz']:.2f}) | {s['watts']:.1f} | {s['joules_per_test']:.2f} | "
              f"{s['fft_fallbacks']} | {s['max_fft_error']:.4f} | {s['gerbicz_checks']} | {s['gerbicz_failures']} | "
              f"{s['fermat_prp']} | {s['fermat_pseudoprimes']} | {s['spot_checks']} | "
              f"{s['spot_disagreements'] + s['plus_disagreements']} |")
    out["ratios"] = {}
    for size in ("10000", "5000"):
        if size in out["runs"] and f"{size}_plain" in out["runs"]:
            c, p = out["runs"][size], out["runs"][f"{size}_plain"]
            out["ratios"][size] = round(c["tests_per_s"] / p["tests_per_s"], 4)
            print(f"\n{size} digits: checked / plain = {c['tests_per_s']:.3f} / {p['tests_per_s']:.3f} = "
                  f"{out['ratios'][size]:.4f} (adoption rule: at least 0.97)")
    print("\nCounter / package watts over the test phase")
    for name, s in out["runs"].items():
        cells = [f"{w['window']}: {w['performance']:.0f} / {w['watts']:.0f}" for w in s["windows"]]
        print(f"{name}: sieve {s['sieve']['performance']:.0f} / {s['sieve']['watts']:.0f}; " + "; ".join(cells))
    for name, s in out["runs"].items():
        print(f"{name}: status {s['status']}, {s['tests_minus']} tests in {s['test_seconds']} s ({s['minus_primes']} "
              f"-1 primes, {s['twins']} twins), batch {s['batch']}, t_test {s['t_test']} s, {s['plus_checks']} +1 "
              f"checks, lowest '% Performance Limit' {s['limit_min']:.0f}, limit flags max "
              f"{s['limit_flags_max']:.0f}, {s['failed_samples']} failed samples")
    with open(os.path.join(ROOT, "results", "stage2", "t31_summary.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
