"""T51: logs/t51.log -> results/stage2/t51_summary.json. Run from the repository root."""
import json
import re

runs = {}
cur = None
for line in open("logs/t51.log", encoding="utf-8"):
    m = re.match(r"=== T51 (\S+) (\S+): (.*)", line)
    if m:
        size, cfg, args = m.groups()
        cur = runs.setdefault(size, {}).setdefault(cfg, {"args": args.strip()})
        continue
    if cur is None:
        continue
    if line.startswith("check, m ="):
        cur["check_squarings_agree"] = "all agree with GMP bit for bit" in line
    elif line.startswith("check, one product"):
        cur["check_product_agrees"] = "agrees with GMP" in line and "FAILED" not in line
    elif line.startswith("time "):
        r = re.search(r"rounds \[([^\]]*)\] s; median ([0-9.]+) us", line)
        cur["rounds_s"] = [float(x) for x in r.group(1).split(",")]
        cur["us_per_squaring_per_number"] = float(r.group(2))
        cur["timed_run_agrees_after_6200"] = "check after 6200 squarings: agrees with GMP" in line

T49 = {"10k": 0.2748, "50k": 1.4493, "100k": 3.0087}
summary = {
    "test": "T51",
    "method": "two primes with the local-memory transform, T49 settings; median of 3 rounds of 2,000 "
              "squarings after 200 warm-up; check mode (1,000 squarings and one product) and the timed "
              "run's 6,200 squarings compared with GMP bit for bit",
    "t49_baseline_us": T49,
    "sizes": {},
}
for size, cfgs in runs.items():
    base = cfgs["base"]["us_per_squaring_per_number"]
    out = {}
    for cfg, r in cfgs.items():
        if "us_per_squaring_per_number" in r:
            r["ratio_to_session_base"] = round(r["us_per_squaring_per_number"] / base, 4)
            r["saving_percent"] = round(100 * (1 - r["us_per_squaring_per_number"] / base), 2)
        out[cfg] = r
    summary["sizes"][size] = out
all_ok = all(
    r.get("check_squarings_agree") and r.get("check_product_agrees") and r.get("timed_run_agrees_after_6200")
    for cfgs in runs.values() for r in cfgs.values()
)
summary["every_run_agrees_with_gmp"] = all_ok


def us(size, cfg):
    return summary["sizes"][size][cfg]["us_per_squaring_per_number"]


def saving(size, cfg, ref="base"):
    return round(100 * (1 - us(size, cfg) / us(size, ref)), 2)


summary["configurations"] = {
    "base": "T49's two-prime local variant as it is; it already squares the transformed values inside "
            "the local kernel (join (a) was part of T49's variant)",
    "split": "join (a) undone: the square in its own trip (local forward, pointwise square, local inverse), "
             "to measure what (a) is worth",
    "b1": "rebuild and two rounds of carries joined to the last inverse pass (writes one word per coefficient); "
          "at 10,000 digits one work-group per number holds both primes",
    "b2": "the fold joined to the next squaring's first forward pass; at 10,000 digits the next local kernel "
          "reads the residues, folds, then transforms",
    "b1b2": "both; at 10,000 digits the whole squaring is one kernel per number",
    "base_again": "the baseline read once more at the end of the size",
}
summary["not_possible"] = (
    "The fold cannot join the last inverse pass: digit j needs coefficients j and Q0+j, which lie in "
    "different columns of that pass (Q0 is not a multiple of the column count), and each output of a column "
    "needs all its 16 inputs, so it would need every column done twice or a barrier across the whole card. "
    "The carries alone could join it (b1), with two columns below each block done again."
)
p2 = saving("100k", "base", "split")
p3 = {s: saving(s, "b1b2") for s in ("50k", "100k")}
summary["predictions"] = {
    "1_every_run_agrees_with_gmp": {"met": all_ok},
    "2_square_inside_local_kernel_saves_5pct_at_100k": {
        "saving_percent_base_against_split": p2, "met": p2 >= 5,
        "note": "already in the baseline, so measured in reverse: the time of the split variant against the joined one",
    },
    "3_all_joined_save_10pct_at_50k_and_100k": {"saving_percent": p3, "met": all(v >= 10 for v in p3.values())},
}
rule = {}
for cfg in ("b1", "b2", "b1b2"):
    s10, s50, s100 = (saving(s, cfg) for s in ("10k", "50k", "100k"))
    rule[cfg] = {"saving_percent_10k_50k_100k": [s10, s50, s100],
                 "kept": s50 >= 3 and s100 >= 3 and s10 >= 0}
summary["decision_rule"] = rule
json.dump(summary, open("results/stage2/t51_summary.json", "w", encoding="utf-8"), indent=2)
print(json.dumps(summary, indent=2))
