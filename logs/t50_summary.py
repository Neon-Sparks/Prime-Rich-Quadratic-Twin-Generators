"""T50: gathers the card runs, the processor's verdicts and the residue checks into results/stage2/t50_summary.json.

Run from the repository root: py -3.11 logs/t50_summary.py
"""
import json
import os

R = "results/stage2"
SIZES = ["10k", "50k", "100k"]
DIGITS = {"10k": 10000, "50k": 50000, "100k": 100448}
# Squaring-only rates for comparison: this session's `time` runs (2,000 squarings, three rounds), read from the log.
CPU_REF = {"10k": 18.5, "50k": 0.33, "100k": 0.058}  # processor tests/s, whole PC, from T50's registration
CPU_W = 65.0


def load(name):
    p = os.path.join(R, name)
    return json.load(open(p)) if os.path.exists(p) else None


def squaring_only():
    out = {}
    p = os.path.join(R, "t50_squaring_only.json")
    if os.path.exists(p):
        out = json.load(open(p))
    return out


def main():
    sq = squaring_only()
    summary = {"test": "T50", "runs": {}, "predictions": {}}
    disagreements_total = 0
    for size in SIZES:
        cpu = load(f"t50_cpu_{size}.json")
        cpu_v = {r[0]: r[1] for r in cpu["results"]} if cpu else {}
        for var in ["two", "three"]:
            run = load(f"t50_card_{var}_{size}.json")
            if not run:
                continue
            dis = [k for k, v, _ in run["results"] if k in cpu_v and cpu_v[k] != v]
            missing = [k for k, _, _ in run["results"] if k not in cpu_v]
            disagreements_total += len(dis)
            prps = run["probable_primes"]
            summary["runs"][f"{var}_{size}"] = {
                "variant": var,
                "size": size,
                "digits": DIGITS[size],
                "m": run["m"],
                "candidates": run["candidates"],
                "tests_run": run["tests_run"],
                "batch": run["batch"],
                "wall_s": round(run["wall_s"], 3),
                "tests_per_s_whole_test": round(run["tests_per_s"], 4),
                "candidates_per_s": round(run["candidates_per_s"], 4),
                "tests_per_s_squaring_only": sq.get(f"{var}_{size}"),
                "failed_checks": len(run["failed_checks"]),
                "failed_check_k": run["failed_checks"],
                "probable_primes": [{"k": k, "m": run["m"]} for k in prps],
                "verdict_disagreements": dis,
                "without_processor_verdict": missing,
                "mean_card_w": round(run["mean_w"], 1),
                "tests_per_j": round(run["tests_per_j"], 5),
                "power_samples": len(run["power_samples_w"]),
                "repeat_mismatches": run["repeat_mismatches"],
            }
        if cpu:
            summary["runs"][f"cpu_{size}"] = {
                "candidates": cpu["candidates"],
                "wall_s": round(cpu["wall_s"], 1),
                "tests_per_s": round(cpu["tests_per_s"], 4),
                "threads": cpu["threads"],
                "lanes": cpu["lanes"],
                "probable_primes": [{"k": k, "m": cpu["m"]} for k in cpu["probable_primes"]],
                "gerbicz_failures": cpu["gerbicz_failures"],
                "fallbacks": cpu["fallbacks"],
            }
        g = load(f"t50_gmpres_{size}.json")
        if g:
            summary["runs"][f"residues_{size}"] = {"compared": len(g["rows"]), "all_same_as_gmp": g["all_same"]}
    extra = load("t50_card_three_100k_extra.json")
    if extra:
        ecpu = load("t50_cpu_100k_extra_prps.json")
        ev = {r[0]: r[1] for r in ecpu["results"]} if ecpu else {}
        summary["runs"]["three_100k_extra"] = {
            "candidates": extra["candidates"],
            "batches": extra["batches"],
            "wall_s": round(extra["wall_s"], 3),
            "tests_per_s_whole_test": round(extra["tests_per_s"], 4),
            "failed_checks": len(extra["failed_checks"]),
            "failed_check_k": extra["failed_checks"],
            "probable_primes": [{"k": k, "m": extra["m"]} for k in extra["probable_primes"]],
            "probable_primes_confirmed_by_processor": {str(k): ev.get(k) for k in extra["probable_primes"]},
            "mean_card_w": round(extra["mean_w"], 1),
            "tests_per_j": round(extra["tests_per_j"], 5),
        }
    runs = summary["runs"]
    # Prediction 1: verdicts and residues.
    res_ok = all(runs.get(f"residues_{s}", {}).get("all_same_as_gmp") for s in SIZES)
    summary["predictions"]["1_verdicts_and_residues"] = {
        "verdict_disagreements": disagreements_total,
        "residues_all_same": res_ok,
        "met": disagreements_total == 0 and res_ok,
    }
    # Prediction 2: no failed check.
    fails = sum(r.get("failed_checks", 0) for k, r in runs.items() if not k.startswith(("cpu", "residues")))
    summary["predictions"]["2_no_failed_check"] = {"failed_checks": fails, "met": fails == 0}
    # Prediction 3.
    t100 = runs.get("three_100k", {}).get("tests_per_s_whole_test")
    w100 = runs.get("two_100k", {}).get("tests_per_s_whole_test")
    ratios = {}
    for s in ["50k", "100k"]:
        a = runs.get(f"three_{s}", {}).get("tests_per_s_whole_test")
        b = runs.get(f"two_{s}", {}).get("tests_per_s_whole_test")
        if a and b:
            ratios[s] = round(a / b, 3)
    summary["predictions"]["3_whole_test_rates"] = {
        "three_100k": t100,
        "two_100k": w100,
        "three_over_two": ratios,
        "met_three_ge_1.2": bool(t100 and t100 >= 1.2),
        "met_two_ge_0.9": bool(w100 and w100 >= 0.9),
        "met_sharp_ratio_ge_1.2": bool(ratios) and all(v >= 1.2 for v in ratios.values()),
    }
    # Prediction 4: power and tests per joule against the processor at 100,448 digits.
    ws = [r["mean_card_w"] for k, r in runs.items() if "mean_card_w" in r]
    cpu_tpj = CPU_REF["100k"] / CPU_W
    tpj = {v: runs.get(f"{v}_100k", {}).get("tests_per_j") for v in ["two", "three"]}
    summary["predictions"]["4_power"] = {
        "max_mean_card_w": max(ws) if ws else None,
        "processor_tests_per_j_100k": round(cpu_tpj, 6),
        "card_over_processor_tests_per_j_100k": {v: (round(x / cpu_tpj, 2) if x else None) for v, x in tpj.items()},
        "met_under_200w": bool(ws) and max(ws) < 200,
        "met_5x_processor": all(x and x / cpu_tpj >= 5 for x in tpj.values()),
    }
    # Every probable prime found, and twins (both sides) are not tested here: the +1 side is not part of T50.
    allp = set()
    for k, r in runs.items():
        for p in r.get("probable_primes", []):
            allp.add((p["k"], p["m"]))
    summary["probable_primes_minus_side"] = [{"k": k, "m": m} for k, m in sorted(allp)]
    pl = load("t50_plus_side.json")
    if pl:
        summary["plus_side_of_probable_primes"] = pl
    json.dump(summary, open(os.path.join(R, "t50_summary.json"), "w"), indent=2)
    print(json.dumps(summary["predictions"], indent=2))


if __name__ == "__main__":
    main()
