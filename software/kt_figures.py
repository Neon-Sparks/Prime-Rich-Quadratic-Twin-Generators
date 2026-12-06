"""Figures for the best-k search (matplotlib, PNG).

  python software/kt_figures.py [--results DIR] [--figures DIR]
    kt_best_c2.png   best C2 (to 10^8) by digits; filled = every k method, open = best found by search
    kt_singles.png   C(P), C(Q) and their geometric mean by digits
    kt_runs.png      each run's best by digits and the gain of the best over the first stored run (more than one run only)
    kt_count.png     counted twin values against the prediction, with the z panel (sizes that have counts only)
Only real results are drawn: no fitted or predicted curves. Test runs (tags starting "test") are ignored.
"""
import math
import os
import sys
import time
from pathlib import Path

from matplotlib.ticker import MaxNLocator

import _paths
import kt_record as kr

BLUE, ORANGE, GREY = "#1f4e79", "#c0763b", "#7a8a99"
EXTRA = ["#4f7f5f", "#8a5a7a", "#8c7a3a", "#3d7a8a"]


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _finish(fig, ax, out, handles_ax=None, ncol=2, bottom=0.09):
    """Legend below the axes (never over data), save, close."""
    h, lab = (handles_ax or ax).get_legend_handles_labels()
    for a in fig.axes:
        a.xaxis.set_major_locator(MaxNLocator(integer=True))
    fig.legend(h, lab, loc="lower center", ncol=ncol, fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, bottom, 1, 1))
    os.makedirs(os.path.dirname(str(out)), exist_ok=True)
    save_png(fig, out)
    plt = _plt()
    plt.close(fig)
    return out


def save_png(fig, out):
    """Atomic: save to name.tmp.png, then swap it in (retrying while Windows refuses the swap), so the panel never
    shows a half-written image."""
    out = str(out)
    tmp = out[:-len(".png")] + ".tmp.png"
    fig.savefig(tmp)
    for _try in range(240):
        try:
            os.replace(tmp, out)
            return
        except PermissionError:
            time.sleep(0.05)
    os.replace(tmp, out)


def best_c2(best, figdir):
    plt = _plt()
    ds = list(best)
    c2 = [best[D]["C2_1e8"] for D in ds]
    full = [best[D]["method"].startswith("every") for D in ds]
    fig, ax = plt.subplots(figsize=(10, 6), dpi=130)
    ax.plot(ds, c2, color=BLUE, lw=1.2, alpha=0.6, zorder=2)
    ax.scatter([d for d, f in zip(ds, full) if f], [c for c, f in zip(c2, full) if f], s=34, color=BLUE, zorder=4,
               label="every k scored (complete search of that size)")
    ax.scatter([d for d, f in zip(ds, full) if not f], [c for c, f in zip(c2, full) if not f], s=34,
               facecolor="white", edgecolor=BLUE, lw=1.4, zorder=4, label="best found by search in the time given")
    ax.axhline(1, color="#999999", lw=0.8, ls=":")
    k = max(range(len(ds)), key=lambda i: c2[i])
    ax.annotate(f"{c2[k]:.3f} at {ds[k]} digits", (ds[k], c2[k]), xytext=(0, 10), textcoords="offset points",
                ha="center", fontsize=9, color=BLUE)
    ax.set_ylim(0, max(c2) * 1.15)
    ax.set_xlim(min(ds) - 0.7, max(ds) + 0.7)
    ax.set_xlabel("number of digits of k")
    ax.set_ylabel("twin constant C2 (two random odd numbers = 1)")
    ax.set_title("Best twin constant C2 for kn² − 1, kn² + 1, by size of k")
    ax.grid(alpha=0.25)
    return _finish(fig, ax, figdir / "kt_best_c2.png")


def singles(best, figdir):
    plt = _plt()
    ds = list(best)
    cp = [best[D]["C_P_1e8"] for D in ds]
    cq = [best[D]["C_Q_1e8"] for D in ds]
    gm = [math.sqrt(a * b) for a, b in zip(cp, cq)]
    fig, ax = plt.subplots(figsize=(10, 6), dpi=130)
    ax.plot(ds, gm, color=BLUE, lw=1.4, zorder=3, label="geometric mean √(C(P) · C(Q))")
    ax.scatter(ds, cp, s=24, color=ORANGE, zorder=4, label="C(P), P = kn² − 1")
    ax.scatter(ds, cq, s=24, color=GREY, zorder=4, label="C(Q), Q = kn² + 1")
    ax.axhline(1, color="#999999", lw=0.8, ls=":")
    ax.set_ylim(0, max(cp + cq) * 1.1)
    ax.set_xlim(min(ds) - 0.7, max(ds) + 0.7)
    ax.set_xlabel("number of digits of k")
    ax.set_ylabel("single constant (a random odd number = 1)")
    ax.set_title("The two single constants of the best k at each size")
    ax.grid(alpha=0.25)
    return _finish(fig, ax, figdir / "kt_singles.png", ncol=3)


def runs_fig(best, runs, figdir):
    plt = _plt()
    tags = list(runs)                       # run order = order stored in kt_digits.json (no dates exist)
    cols = [BLUE, ORANGE, GREY] + EXTRA
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 7), dpi=130, sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    for i, t in enumerate(tags):
        x = sorted(runs[t])
        a1.scatter(x, [runs[t][D]["C2_1e8"] for D in x], s=26, color=cols[i % len(cols)], zorder=3 + i,
                   alpha=0.85, label=f"run {t}")
    a1.set_ylabel("best C2 of the run")
    a1.set_title("Each run's best C2 by size, and what later runs added")
    a1.grid(alpha=0.25)
    first = runs[tags[0]]
    ds = sorted(D for D in best if D in first)
    gain = [best[D]["C2_1e8"] - first[D]["C2_1e8"] for D in ds]
    a2.bar(ds, gain, width=0.7, color=BLUE)
    a2.axhline(0, color="#666666", lw=0.8)
    a2.set_ylabel(f"best of all runs − run {tags[0]}")
    a2.set_xlabel("number of digits of k")
    a2.grid(alpha=0.25)
    return _finish(fig, a1, figdir / "kt_runs.png", ncol=min(4, len(tags)), bottom=0.08)


def count_fig(best, figdir):
    have = [D for D in best if "twins_found" in best[D] and best[D].get("count_z") is not None]
    if not have:
        print("no sizes with counted twin values: kt_count.png skipped (run kt_digits.py count first)")
        return None
    plt = _plt()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 6.6), dpi=130, sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    a1.plot(have, [best[D]["twins_expected"] for D in have], color=BLUE, lw=1.4, marker="o", ms=4,
            label="predicted from C2")
    a1.scatter(have, [best[D]["twins_found"] for D in have], s=26, color=ORANGE, zorder=3,
               label="counted: n with kn² − 1 and kn² + 1 both prime")
    a1.set_ylabel("twin values counted")
    a1.set_title("Counted twin values against the prediction, best k of each counted size")
    a1.grid(alpha=0.25)
    z = [best[D]["count_z"] for D in have]
    a2.bar(have, z, color=[ORANGE if abs(v) > 3 else GREY for v in z], width=0.7)
    for v in (-3, 3):
        a2.axhline(v, color="#999999", lw=0.8, ls=":")
    a2.axhline(0, color="#666666", lw=0.8)
    a2.set_ylabel("z (counted − predicted) / √predicted", fontsize=8)
    a2.set_xlabel("number of digits of k")
    a2.grid(alpha=0.25)
    return _finish(fig, a1, figdir / "kt_count.png", bottom=0.08)


def main(argv):
    results, figures = kr.parse(argv)
    best, runs = kr.build(str(results))
    if not best:
        print("no results to draw")
        return 1
    out = [best_c2(best, figures), singles(best, figures)]
    if len(runs) > 1:
        out.append(runs_fig(best, runs, figures))
    out.append(count_fig(best, figures))
    for o in out:
        if o:
            print(o)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
