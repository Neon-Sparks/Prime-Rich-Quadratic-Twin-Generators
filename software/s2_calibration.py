"""Stage 2A calibration: tables and figures from the T13/T14 records (Task 6).

  python software/s2_calibration.py
Reads results/stage2/{cal_rec_*,cal_thr*,t14_*}.json, logs/cal_time.log and the
check files in results/stage2/checks/. Writes results/stage2/calibration.md and
report/figures/s2_tests_per_twin.png, s2_test_time.png, s2_threads.png,
s2_table_k.png. Only measured values are drawn as data; predictions are drawn
as predictions and labelled so.
"""
import json
import math
import re
from pathlib import Path

import _paths

ROOT = _paths.ROOT
S2 = ROOT / "results" / "stage2"
FIG = ROOT / "report" / "figures"
GAMMA = 0.5772156649015329
BLUE, ORANGE, GREY = "#1f4e79", "#c0763b", "#7a8a99"


def load(tag):
    return json.loads((S2 / f"{tag}.json").read_text())


def gamma_cdf_int(t, y):
    """P(Gamma(t, 1) <= y) for integer t: the chance that t exponential waits sum to at most y."""
    term, s = 1.0, 1.0
    for j in range(1, t):
        term *= y / j
        s += term
    return 1.0 - math.exp(-y) * s


def gamma_quantile(t, q):
    lo, hi = 0.0, 10.0 * t + 50
    for _ in range(200):
        mid = (lo + hi) / 2
        if gamma_cdf_int(t, mid) < q:
            lo = mid
        else:
            hi = mid
    return lo


def p_single(depth, ln_n):
    return math.exp(GAMMA) * math.log(depth) / ln_n


# ---------- T13 ----------
T13 = [("cal_rec_300", 300, 10), ("cal_rec_1000", 1000, 3), ("cal_rec_2000", 2000, 1),
       ("cal_rec_3000", 3000, 1), ("cal_rec_1000_generic", 1000, 3)]


def t13_rows():
    rows = []
    for tag, d, t in T13:
        r = load(tag)
        m = r["settings"]["m"]
        ln_n = math.log(r["settings"]["range_lo"]) + m * math.log(2)
        e = r["expected_tests_per_twin"]
        p1 = p_single(r["depth"], ln_n)
        twins = len(r["twins"])
        rows.append(dict(
            tag=tag, digits=d, target=t, m=m, depth=r["depth"], reduce=r["settings"]["reduce"],
            sieve_s=r["sieve_seconds"], t_test=r["t_test"], tests=r["tests_minus"],
            minus_primes=r["minus_primes"], exp_minus_primes=r["tests_minus"] * p1,
            twins=twins, exp_twins_from_primes=r["minus_primes"] * p1,
            e=e, ratio=r["tests_minus"] / (twins * e),
            pct=100 * gamma_cdf_int(twins, r["tests_minus"] / e),
            q05=gamma_quantile(twins, 0.05) * e, q95=gamma_quantile(twins, 0.95) * e,
            total_s=r["total_seconds"], test_s=r["test_seconds"],
            rate=r["tests_minus"] / r["test_seconds"]))
    return rows


def thr_rows():
    out = []
    for t in (1, 2, 4, 6, 8, 12):
        r = load(f"cal_thr{t}")
        out.append(dict(threads=t, tests=r["tests_minus"], plus=r["tests_plus"],
                        seconds=r["test_seconds"], rate=r["tests_minus"] / r["test_seconds"],
                        t_test=r["t_test"]))
    return out


def time_rows():
    txt = (ROOT / "logs" / "cal_time.log").read_text()
    rows = {}
    for blk in re.split(r"^== ", txt, flags=re.M)[1:]:
        head = blk.split("\n", 1)[0].split()
        d, red = int(head[0]), head[1]
        m = int(re.search(r"m = (\d+)", blk).group(1))
        llr = float(re.search(r"LLR\s+median ([\d.]+)", blk).group(1))
        pr = float(re.search(r"Proth median ([\d.]+)", blk).group(1))
        rows.setdefault(d, {"digits": d, "m": m})[red] = (llr, pr)
    return [rows[d] for d in sorted(rows)]


def sieve_rate():
    """Primes per second (whole machine) of the record sieve, from the deepest 3,000-digit stage."""
    r = load("cal_rec_3000")
    s = r["sieve_stages"][-1]
    lo, hi = s["from_p"], s["to_p"]
    n_primes = hi / math.log(hi) - lo / math.log(lo)
    return n_primes / s["seconds"]


def pi_approx(b):
    return b / math.log(b)


# Deepest sieve `kt hunt --depth auto` reaches: AUTO_CAP = 2^40 in generator/kt-core/src/search.rs.
AUTO_CAP_BITS = 40


def predict(digits, t_test, eff_threads, rate, twins):
    """Best depth (power of 2, at most 2^40 = AUTO_CAP) and wall seconds per twin when hunting `twins` twins."""
    m_ln = (digits - 1) * math.log(10)          # ln N at the pair size
    best = None
    for k in range(24, AUTO_CAP_BITS + 1):
        b = 2.0 ** k
        e = (m_ln / (math.exp(GAMMA) * math.log(b))) ** 2
        tests = twins * (e + math.sqrt(e))      # -1 tests, plus +1 tests on -1 primes
        wall = pi_approx(b) / rate + tests * t_test / eff_threads
        if best is None or wall / twins < best[2]:
            best = (k, e, wall / twins)
    return best


# ---------- T14 ----------
def t14_rows():
    ks = json.loads((S2 / "t14_ks.json").read_text())
    const = {c["k"]: c["odd_prime_product"] for c in ks["constants"]}
    order = [ks["table_k"]] + [x["k"] for x in ks["random_k"]]
    rows = []
    for i, k in enumerate(order):
        sets = {}
        for dep in ("10", "1e4", "auto"):
            p = S2 / f"t14_k{i}_{dep}.json"
            if not p.exists():
                continue
            r = json.loads(p.read_text())
            e = r["settings"]["e"]
            lnk = math.log(int(k))
            lo, hi = r["settings"]["range_lo"], r["settings"]["range_hi"]
            # sum over c of 1/(ln P ln Q), P, Q ~ k c^2 4^e (step through c in blocks)
            s, step = 0.0, 1000
            for c0 in range(lo, hi, step):
                c1 = min(hi, c0 + step)
                cm = (c0 + c1 - 1) / 2
                ln_v = lnk + 2 * math.log(cm) + 2 * e * math.log(2)
                s += (c1 - c0) / ln_v ** 2
            pred = 4 * const[k] * s
            tw = r["twins"]
            sets[dep] = {(w["k"], w["m"]) for w in tw}
            rows.append(dict(i=i, k=k, table=(i == 0), const=const[k], depth=dep,
                             depth_value=r["depth"], candidates=r["candidates"],
                             survivors=r["survivors"], tests=r["tests_minus"],
                             minus_primes=r["minus_primes"], twins=len(tw), pred=pred,
                             z=(len(tw) - pred) / math.sqrt(pred),
                             sieve_s=r["sieve_seconds"], test_s=r["test_seconds"],
                             status=r["status"]))
        same = len({frozenset(v) for v in sets.values()}) <= 1
        for row in rows:
            if row["i"] == i:
                row["same_twins_all_depths"] = same
    return rows


def fmt_s(x):
    if x < 1:
        return f"{x:.2f} s"
    if x < 120:
        return f"{x:.1f} s"
    if x < 7200:
        return f"{x / 60:.1f} min"
    return f"{x / 3600:.1f} h"


def write_md(t13, thr, tim, preds, t14, checks):
    L = ["# Stage 2A calibration (T13, T14)", "",
         "Written by `software/s2_calibration.py` from the run records in `results/stage2/`.", "",
         "## T13: record mode, K·2^m ± 1, K of 40 bits, 12 threads", "",
         "| run | digits | depth | sieve | t per test | −1 tests | −1 primes (expected) | twins (expected from −1 primes) | tests per twin | E(B) | percentile of test count | 5-95% range | wall |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in t13:
        L.append(f"| {r['tag']} | {r['digits']:,} | 2^{int(round(math.log2(r['depth'])))} | {fmt_s(r['sieve_s'])} "
                 f"| {r['t_test']:.4f} s | {r['tests']:,} | {r['minus_primes']} ({r['exp_minus_primes']:.0f}) "
                 f"| {r['twins']} ({r['exp_twins_from_primes']:.1f}) | {r['tests'] / r['twins']:,.0f} | {r['e']:,.0f} "
                 f"| {r['pct']:.1f}% | {r['q05']:,.0f}-{r['q95']:,.0f} | {fmt_s(r['total_s'])} |")
    tw = sum(r["twins"] for r in t13)
    etw = sum(r["exp_twins_from_primes"] for r in t13)
    mp = sum(r["minus_primes"] for r in t13)
    emp = sum(r["exp_minus_primes"] for r in t13)
    L += ["", f"All five runs together: {mp:,} −1 primes against {emp:,.0f} expected; "
          f"{tw} twins against {etw:.1f} expected from those −1 primes.", ""]
    L += ["## Throughput at 3,000 digits (depth 2^26, 250 −1 tests per thread)", "",
          "| threads | −1 tests | seconds | tests per second | per thread |", "|---|---|---|---|---|"]
    for r in thr:
        L.append(f"| {r['threads']} | {r['tests']:,} | {r['seconds']:.1f} | {r['rate']:.1f} | {r['rate'] / r['threads']:.1f} |")
    L += ["", "## Time per test (one thread, median of 3, K = 2^40 − 1 and the next two odd K)", "",
          "| digits | m | LLR special | Proth special | LLR generic | Proth generic | gain (LLR) |", "|---|---|---|---|---|---|---|"]
    for r in tim:
        s, g = r["special"], r["generic"]
        L.append(f"| {r['digits']:,} | {r['m']:,} | {s[0]:.4f} | {s[1]:.4f} | {g[0]:.4f} | {g[1]:.4f} | {g[0] / s[0]:.1f}× |")
    L += ["", "## Predicted time per twin (whole machine, special reduction)", "",
          "Sieve rate and the effective thread count are the measured 3,000-digit values; the depth is the power of 2 "
          f"that gives the least wall time per twin, searched up to 2^{AUTO_CAP_BITS}, the deepest sieve "
          "`--depth auto` reaches (AUTO_CAP in search.rs).", "",
          "| digits | twins wanted | best depth | tests per twin | time per twin |", "|---|---|---|---|---|"]
    for d, tw_, k, e, w in preds:
        L.append(f"| {d:,} | {tw_} | 2^{k} | {e:,.0f} | {fmt_s(w)} |")
    if t14:
        L += ["", "## T14: table k against random k (family mode, 300 digits, c in [1, 1,000,001))", "",
              "| k | constant (odd primes) | depth | survivors | −1 tests | −1 primes | twins | predicted | z | tests per twin | sieve | tests | time per twin | same twins at every depth |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in t14:
            name = ("table " if r["table"] else "") + r["k"]
            tpt = f"{r['tests'] / r['twins']:,.0f}" if r["twins"] else "-"
            wpt = fmt_s((r["sieve_s"] + r["test_s"]) / r["twins"]) if r["twins"] else "-"
            L.append(f"| {name} | {r['const']:.3f} | {r['depth']} ({r['depth_value']:,}) | {r['survivors']:,} | {r['tests']:,} "
                     f"| {r['minus_primes']:,} | {r['twins']} | {r['pred']:.1f} | {r['z']:+.2f} | {tpt} "
                     f"| {fmt_s(r['sieve_s'])} | {fmt_s(r['test_s'])} | {wpt} | {'yes' if r['same_twins_all_depths'] else 'NO'} |")
    if checks:
        L += ["", "## Independent checks of `kt test` (gmpy2 BPSW)", ""]
        L += checks
    (S2 / "calibration.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    global NullFormatter
    from matplotlib.ticker import NullFormatter
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#dddddd", "grid.linewidth": 0.6})
    return plt


def figures(t13, thr, tim, t14):
    plt = _plt()
    FIG.mkdir(parents=True, exist_ok=True)

    # 1. tests per twin: measured with its 5-95% range against E(B)
    rec = [r for r in t13 if r["reduce"] == "special"]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    xs = [r["digits"] for r in rec]
    ax.plot(xs, [r["e"] for r in rec], "o-", color=GREY, lw=2, ms=7, label="predicted E(B) at the depth used")
    for r in rec:
        lo, hi = r["q05"] / r["twins"], r["q95"] / r["twins"]
        ax.plot([r["digits"]] * 2, [lo, hi], color=GREY, lw=6, alpha=0.35, solid_capstyle="butt")
    ax.plot(xs, [r["tests"] / r["twins"] for r in rec], "D", color=ORANGE, ms=8,
            label="measured (−1 tests / twins found)")
    for r in rec:
        ax.annotate(f"{r['twins']} twin{'s' if r['twins'] > 1 else ''}", (r["digits"], r["tests"] / r["twins"]),
                    textcoords="offset points", xytext=(8, -3), fontsize=8.5, color="#333333")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{x:,}" for x in xs])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("digits of each prime")
    ax.set_ylabel("−1 tests per twin")
    ax.set_title("Tests per twin: measured against predicted (shaded: 5-95% range)", fontsize=10.5)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "s2_tests_per_twin.png", dpi=130)
    plt.close(fig)

    # 2. time per test: special vs generic reduction
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ds = [r["digits"] for r in tim]
    ax.plot(ds, [r["generic"][0] for r in tim], "s-", color=GREY, lw=2, label="LLR, generic GMP reduction")
    ax.plot(ds, [r["special"][0] for r in tim], "o-", color=BLUE, lw=2, label="LLR, special-form reduction")
    ax.plot(ds, [r["special"][1] for r in tim], "^--", color=ORANGE, lw=1.5, label="Proth, special-form reduction")
    for r in tim:
        if r["digits"] >= 1000:
            ax.annotate(f"{r['generic'][0] / r['special'][0]:.1f}×", (r["digits"], r["special"][0]),
                        textcoords="offset points", xytext=(6, -12), fontsize=8.5, color=BLUE)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(ds)
    ax.set_xticklabels([f"{d:,}" for d in ds])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("digits")
    ax.set_ylabel("seconds per test (one thread)")
    ax.set_title("One primality test: special-form reduction against generic GMP", fontsize=10.5)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "s2_test_time.png", dpi=130)
    plt.close(fig)

    # 3. threads
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ts = [r["threads"] for r in thr]
    one = thr[0]["rate"]
    ax.plot(ts, [one * min(t, 6) for t in ts], "--", color=GREY, lw=1.5, label="one test per real core (6 cores)")
    ax.plot(ts, [r["rate"] for r in thr], "o-", color=BLUE, lw=2, ms=7, label="measured")
    ax.set_xticks(ts)
    ax.set_xlabel("threads")
    ax.set_ylabel("−1 tests per second")
    ax.set_title("Throughput at 3,000 digits (i5-11400F: 6 cores, 12 threads)", fontsize=10.5)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "s2_threads.png", dpi=130)
    plt.close(fig)

    # 4. T14: twins found against predicted per k (twins are the same at every depth: one value per k)
    if t14:
        ks = sorted({r["i"] for r in t14})
        auto = {r["i"]: r for r in t14 if r["depth"] == "auto"}
        base = {r["i"]: r for r in t14 if r["depth"] == "10"}
        use = auto if len(auto) == len(ks) else base
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2))
        xs = range(len(ks))
        labels = [("table k\n" if use[i]["table"] else f"random k{i}\n") + f"C = {use[i]['const']:.2f}" for i in ks]
        a1.bar([x - 0.2 for x in xs], [use[i]["pred"] for i in ks], width=0.4, color=GREY, label="predicted")
        a1.bar([x + 0.2 for x in xs], [use[i]["twins"] for i in ks], width=0.4, color=BLUE, label="found")
        a1.set_xticks(list(xs))
        a1.set_xticklabels(labels, fontsize=8)
        a1.set_ylabel("twins in c = 1 … 1,000,000")
        a1.set_title("Same range for every k: twins found", fontsize=10.5)
        a1.legend(frameon=False)
        # right: -1 tests per twin at each depth, for k with twins
        deps = [("10", "B = 10 (primes 3, 5, 7 only)", GREY), ("1e4", "B = 10^4", ORANGE), ("auto", "automatic depth", BLUE)]
        w = 0.27
        for j, (dep, lab, col) in enumerate(deps):
            vals = []
            for i in ks:
                r = next((x for x in t14 if x["i"] == i and x["depth"] == dep), None)
                vals.append(r["tests"] / r["twins"] if r and r["twins"] else float("nan"))
            a2.bar([x + (j - 1) * w for x in xs], vals, width=w, color=col, label=lab)
        a2.set_yscale("log")
        a2.set_xticks(list(xs))
        a2.set_xticklabels(labels, fontsize=8)
        a2.set_ylabel("−1 tests per twin (log)")
        a2.set_title("Work per twin at each sieve depth", fontsize=10.5)
        a2.legend(frameon=False, fontsize=8.5)
        fig.tight_layout()
        fig.savefig(FIG / "s2_table_k.png", dpi=130)
        plt.close(fig)


def check_lines():
    out = []
    p = S2 / "checks" / "proofs_m9924.json"
    if p.exists():
        c = json.loads(p.read_text())
        rows = c["rows"]
        out.append(f"- 3,000 digits (m = 9,924), {c['count']:,} odd K: {sum(r['bpsw_minus'] for r in rows)} −1 primes, "
                   f"{sum(r['bpsw_plus'] for r in rows)} +1 primes and {len(rows) - sum(r['bpsw_minus'] or r['bpsw_plus'] for r in rows)} "
                   f"composite K re-tested with `kt test`: {c['disagreements']} disagreements.")
    for f in sorted((S2 / "checks").glob("twinrate_*.json")):
        c = json.loads(f.read_text())
        out.append(f"- m = {c['m']:,}, {c['count']:,} odd K sieved to {c['b0']:,}: {c['survivors']:,} −1 tests, "
                   f"{c['minus_primes']} −1 primes (expected {c['expected_minus_primes']:.0f}), {len(c['twins'])} twins "
                   f"(expected {c['expected_twins']:.1f}); `kt test` on every −1 prime: {c['kt_disagreements']} disagreements.")
    return out


def main():
    t13, thr, tim, t14 = t13_rows(), thr_rows(), time_rows(), t14_rows()
    rate = sieve_rate()
    eff = thr[-1]["rate"] / thr[0]["rate"]
    tt = {r["digits"]: r["special"][0] for r in tim}
    preds = []
    for d in (3000, 5000, 10000):
        for want in (1, 20):
            k, e, w = predict(d, tt[d], eff, rate, want)
            preds.append((d, want, k, e, w))
    write_md(t13, thr, tim, preds, t14, check_lines())
    figures(t13, thr, tim, t14)
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    print((S2 / "calibration.md").read_text(encoding="utf-8"))
    print(f"sieve rate {rate:,.0f} primes/s, effective threads {eff:.2f}")


if __name__ == "__main__":
    main()
