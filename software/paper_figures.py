"""Figures made for the first-release paper (paper/paper.md) that no earlier script draws.

  python software/paper_figures.py
Reads results/stage2/c2_simd_*.json (T20), results/stage2/c2_lvl_*.json (T21), logs/c2_t20.log (performance
counter and one-thread `kt time`), logs/cal_time.log (T12b/T13 GMP timings), logs/s2c_time_rustfft.log (T16),
logs/s2c_time_step.log (T17), logs/c2_t18.log (T18) and results/stage2/{cal_thr12,c2_thr12,cal_rec_3000}.json.
Also results/stage2/final_5000.json (T22). Writes report/figures/paper_simd_levels.png,
report/figures/paper_speed_ladder.png and report/figures/paper_final_5000.png.
Measured values are drawn as data; model outputs are drawn and labelled as predictions.
"""
import re
import statistics
import sys

import s2_calibration as c
import s2c_calibration as c2

ROOT, S2, FIG = c.ROOT, c.S2, c.FIG
BLUE, ORANGE, GREY = c.BLUE, c.ORANGE, c.GREY
LEVELS = ("avx512", "avx2", "scalar")
NAMES = {"avx512": "AVX-512", "avx2": "AVX2", "scalar": "plain (scalar)"}


def rate(tag):
    """12-thread −1 tests per second of test time, from a hunt record."""
    r = c.load(tag)
    return r["tests_minus"] / r["test_seconds"]


def t20_log():
    """Performance-counter means of the T20 hunts and one-thread `kt time` LLR medians, from logs/c2_t20.log."""
    txt = (ROOT / "logs" / "c2_t20.log").read_text(encoding="utf-8")
    perf, one = {}, {}
    for blk in re.split(r"^=== hunt ", txt, flags=re.M)[1:]:
        lvl, size, _, rnd = blk.split()[:4]
        m = re.search(r"perf counter: n=\d+ mean=([\d.]+)", blk)
        if m:
            perf[(lvl, size, int(rnd))] = float(m.group(1))
    for blk in re.split(r"^== time ", txt, flags=re.M)[1:]:
        lvl, digits, _, rnd = blk.split()[:4]
        m = re.search(r"LLR\s+median ([\d.]+)", blk)
        one[(lvl, {"3000": "3k", "10000": "10k"}[digits], int(rnd))] = float(m.group(1))
    return perf, one


def fig_simd(plt):
    perf, one = t20_log()
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(14, 4.6), dpi=130)

    # Panel 1: T20, rate of each level relative to AVX-512 (same round), 12 threads and one thread.
    sizes = ("3k", "10k")
    width = 0.36
    for i, size in enumerate(sizes):
        for j, lvl in enumerate(("avx2", "scalar")):
            x = i + (j - 0.5) * width
            rel12 = [rate(f"c2_simd_{lvl}_{size}_{r}") / rate(f"c2_simd_avx512_{size}_{r}") for r in (1, 2)]
            rel1 = [one[("avx512", size, r)] / one[(lvl, size, r)] for r in (1, 2)]
            a1.bar(x, statistics.mean(rel12), width * 0.9, color=(GREY if lvl == "scalar" else ORANGE),
                   label=(f"{NAMES[lvl]}, 12 threads (mean of 2 rounds)" if i == 0 else None))
            a1.plot([x - 0.06, x + 0.06], rel12, "o", color="black", ms=3.5,
                    label=("12 threads, each round" if (i == 0 and j == 0) else None))
            a1.plot([x, x], rel1, "D", color=BLUE, ms=5, mfc="white",
                    label=("one thread (kt time), each round" if (i == 0 and j == 0) else None))
    a1.axhline(1, color=BLUE, lw=1.4)
    a1.text(1.55, 1.01, "AVX-512 = 1", color=BLUE, fontsize=8, ha="right", va="bottom")
    a1.set_xticks(range(len(sizes)))
    a1.set_xticklabels(["3,000 digits", "10,000 digits"])
    a1.set_ylim(0.5, 1.22)
    a1.set_ylabel("tests per second relative to AVX-512")
    a1.set_title("T20: vector level of the FFT passes", fontsize=11)
    a1.legend(frameon=False, fontsize=7.5, loc="upper left")

    # Panel 2: performance counter mean during each T20 hunt (sign of the all-core clock).
    width = 0.26
    for i, size in enumerate(sizes):
        for j, lvl in enumerate(LEVELS):
            x = i + (j - 1) * width
            vals = [perf[(lvl, size, r)] for r in (1, 2)]
            a2.bar(x, statistics.mean(vals), width * 0.9, color=(BLUE, ORANGE, GREY)[j],
                   label=(NAMES[lvl] if i == 0 else None))
            a2.plot([x - 0.04, x + 0.04], vals, "o", color="black", ms=3.5)
    a2.set_xticks(range(len(sizes)))
    a2.set_xticklabels(["3,000 digits", "10,000 digits"])
    a2.set_ylim(120, 162)
    a2.set_ylabel("% Processor Performance, mean over the hunt")
    a2.set_title("T20: all-core clock sign (12 threads)", fontsize=11)
    a2.legend(frameon=False, fontsize=8, loc="upper left", ncol=3)

    # Panel 3: AVX2 gain over AVX-512 on 12 threads, T20 (short runs) and T21 (larger samples).
    t20 = {3000: "3k", 10000: "10k"}
    for d, size in t20.items():
        g = [100 * (rate(f"c2_simd_avx2_{size}_{r}") / rate(f"c2_simd_avx512_{size}_{r}") - 1) for r in (1, 2)]
        a3.plot([d, d], g, "s", color=GREY, ms=6, mfc="white",
                label=("T20 (240-3,000 tests a run), rounds 1 and 2" if d == 3000 else None))
    ds = (5000, 10000, 20000)
    g1 = [100 * (rate(f"c2_lvl_avx2_{d}_1") / rate(f"c2_lvl_avx512_{d}_1") - 1) for d in ds]
    a3.plot(ds, g1, "o-", color=BLUE, lw=2, label="T21 round 1 (300-1,200 tests a run)")
    for d in (5000, 10000):
        g2 = 100 * (rate(f"c2_lvl_avx2_{d}_2") / rate(f"c2_lvl_avx512_{d}_1") - 1)
        a3.plot(d, g2, "o", color=ORANGE, ms=6, mfc="white",
                label=("T21 round 2 AVX2 against round 1 AVX-512" if d == 5000 else None))
    a3.axhline(2, color=ORANGE, ls="--", lw=1)
    a3.text(2700, 2.15, "T21 rule: AVX2 must gain 2% in both rounds", color=ORANGE, fontsize=7.5)
    a3.axhline(0, color="black", lw=0.8)
    a3.set_xscale("log")
    a3.set_xticks([3000, 5000, 10000, 20000])
    a3.set_xticklabels(["3,000", "5,000", "10,000", "20,000"])
    a3.minorticks_off()
    a3.set_ylim(-4, 6.2)
    a3.set_xlabel("digits")
    a3.set_ylabel("AVX2 rate over AVX-512 rate, 12 threads (%)")
    a3.set_title("AVX2 against AVX-512 on the whole PC", fontsize=11)
    a3.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "paper_simd_levels.png")


def fig_ladder(plt):
    """One LLR test at 10,000 digits for each arithmetic stage (measured), and the predicted time per twin."""
    gmp = {r["digits"]: r for r in c.time_rows()}[10000]
    rust = c2.time_log("s2c_time_rustfft.log")[10000]["fft"]
    step = c2.time_log("s2c_time_step.log")[10000]["fft"]
    big = c2.t18_log_times()[10000]
    stages = [("GMP, generic\nreduction", gmp["generic"][0], "special"),
              ("GMP, special-form\nreduction (T12b)", big["special"], "special"),
              ("own FFT squaring,\nrustfft (T16)", rust, "fft"),
              ("fast step pipeline,\nSIMD passes (T17)", step, "fft"),
              ("Montgomery\nreduction (T19, T18)", big["fft"], "fft")]
    eff = {"special": rate("cal_thr12") * c.load("cal_thr12")["t_test"],
           "fft": rate("c2_thr12") * c.load("c2_thr12")["t_test"]}
    srate = c.sieve_rate()
    preds = [c.predict(10000, t, eff[kind], srate, 20)[2] / 3600 for _, t, kind in stages]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.9), dpi=130)
    xs = range(len(stages))
    cols = [GREY, GREY, ORANGE, ORANGE, BLUE]
    a1.bar(xs, [s[1] for s in stages], 0.6, color=cols)
    for i, s in enumerate(stages):
        a1.text(i, s[1] * 1.04, f"{s[1]:.2f} s", ha="center", va="bottom", fontsize=8.5)
    a1.set_xticks(list(xs))
    a1.set_xticklabels([s[0] for s in stages], fontsize=8)
    a1.set_ylabel("seconds per LLR test (one thread, measured)")
    a1.set_ylim(0, max(s[1] for s in stages) * 1.15)
    a1.set_title("One test at 10,000 digits, each stage (kt time, measured)", fontsize=11)
    a2.bar(xs, preds, 0.6, color=cols, alpha=0.85, hatch="//", edgecolor="white")
    for i, p in enumerate(preds):
        a2.text(i, p * 1.03, f"{p:.1f} h", ha="center", va="bottom", fontsize=8.5)
    a2.set_xticks(list(xs))
    a2.set_xticklabels([s[0] for s in stages], fontsize=8)
    a2.set_ylabel("hours per twin, whole PC (prediction)")
    a2.set_ylim(0, max(preds) * 1.15)
    a2.set_title("Predicted time per twin at 10,000 digits (model)", fontsize=11)
    fig.text(0.5, 0.005,
             f"Right: prediction from the T13 model with each stage's measured test time, sieve capped at 2^40, "
             f"20 twins;\neffective threads {eff['special']:.2f} for GMP and {eff['fft']:.2f} for the FFT chain "
             f"(both measured with the final builds; the middle two FFT stages assume {eff['fft']:.2f}).",
             ha="center", fontsize=7.5, color="#444444")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(FIG / "paper_speed_ladder.png")
    return stages, preds, eff


def fig_final(plt):
    """T22: twins found against −1 tests in the final 5,000-digit hunt, with the model's expectation."""
    import math
    r = c.load("final_5000")
    e = r["expected_tests_per_twin"]
    n = r["tests_minus"]
    idx = sorted(t["index"] for t in r["twins"])
    fig, ax = plt.subplots(figsize=(8, 4.4), dpi=130)
    xs = [0] + [i for i in idx for _ in (0, 1)] + [n]
    ys = [0] + [v for k in range(len(idx)) for v in (k, k + 1)] + [len(idx)]
    grid = [n * j / 200 for j in range(201)]
    ax.plot(grid, [x / e for x in grid], "--", color=GREY, lw=1.5, label=f"expected (model): one twin per {e:,.0f} tests")
    lo = [max(0.0, x / e - 1.645 * math.sqrt(x / e)) for x in grid]
    hi = [x / e + 1.645 * math.sqrt(x / e) for x in grid]
    ax.fill_between(grid, lo, hi, color=GREY, alpha=0.15, lw=0, label="about 90% range (model)")
    ax.plot(xs, ys, color=BLUE, lw=2.2, label="twins found (measured)")
    for k, i in enumerate(idx):
        ax.plot([i], [k + 1], "o", color=ORANGE, ms=7, zorder=3)
        ax.annotate(f"twin {k + 1}: test {i:,}", (i, k + 1), textcoords="offset points", xytext=(-8, 8), ha="right",
                    fontsize=8, color=ORANGE)
    ax.set_xlabel("−1 tests done")
    ax.set_ylabel("proven twins found")
    ax.set_title("Final 5,000-digit hunt (T22): 3 proven twins in 71 minutes, 12 threads", fontsize=11)
    ax.set_xlim(0, n * 1.02)
    ax.set_ylim(0, 4.6)
    ax.set_yticks(range(5))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "paper_final_5000.png")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    plt = c._plt()
    fig_simd(plt)
    fig_final(plt)
    stages, preds, eff = fig_ladder(plt)
    for (name, t, _), p in zip(stages, preds):
        print(f"{name.replace(chr(10), ' '):45s} {t:.3f} s  {p:.1f} h")
    print("effective threads", eff)


if __name__ == "__main__":
    main()
