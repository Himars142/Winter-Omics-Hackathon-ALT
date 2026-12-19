#!/usr/bin/env python3
"""
phase 4 - presentation figures (static png, light background).

  fig1_reproducibility.png  site noise in blood vs tumour
  fig2_risk_curve.png       noise by run length x base as read - the main rule
  fig3_models.png           held-out strand prediction and grouped confidence intervals

usage:
  python figures.py --work ~/Desktop/ml-private/ml_work --outdir ~/Desktop/ml-private/ml_work/figures
"""
import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

# validated reference categorical slots 1-4 (light mode), text and grid inks
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
BASE_COLOR = {"A": SERIES[0], "C": SERIES[1], "G": SERIES[2], "T": SERIES[3]}

plt.rcParams.update({
    "font.size": 11, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlesize": 13, "axes.titlelocation": "left",
})
PCT = FuncFormatter(lambda v, _: f"{v:g}%")


def fig_reproducibility(ds, out):
    b, t = ds["rate_blood"] * 100, ds["rate_tumor"] * 100
    rho = spearmanr(b, t).correlation
    fig, ax = plt.subplots(figsize=(6.2, 5))
    ax.scatter(b, t, s=36, color=SERIES[0], alpha=0.75, edgecolor="white", linewidth=1)
    lim = [min(b.min(), t.min()) * 0.8, max(b.max(), t.max()) * 1.2]
    ax.plot(lim, lim, color=TEXT2, lw=1, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_formatter(PCT)
    ax.grid(color=GRID, lw=0.8, which="major")
    ax.set_xlabel("noise in blood samples (29 people)")
    ax.set_ylabel("noise in tumour samples (38 people)")
    ax.set_title("Site noise correlates across groups")
    ax.text(0.03, 0.95, f"Spearman ρ = {rho:.2f}   n = {len(ds)} runs", transform=ax.transAxes,
            color=TEXT, va="top")
    ax.text(0.97, 0.04, "dashed line: equal noise", transform=ax.transAxes, color=TEXT2,
            ha="right", fontsize=9)
    fig.tight_layout(); fig.savefig(out, dpi=200); plt.close(fig)


def fig_risk_curve(rules, out):
    order = ["4", "5", "6", "7+"]
    fig, ax = plt.subplots(figsize=(9.4, 5))
    for i, b in enumerate("ACGT"):
        r = rules[rules["base_as_read"] == b].set_index("run_len").reindex(order)
        x = np.arange(len(order)) + (i - 1.5) * 0.07
        y = r["noise_pct_median"].values
        err = [y - r["ci95_low"].values, r["ci95_high"].values - y]
        ax.errorbar(x, y, yerr=err, marker="o", ms=8, lw=2, capsize=3, color=BASE_COLOR[b],
                    markeredgecolor="white", markeredgewidth=2, label=f"run read as {b}")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(PCT)
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_xlim(-0.4, len(order) - 0.6)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_xlabel("homopolymer length, bases")
    ax.set_ylabel("reads with a wrong run length")
    ax.set_title("Noise by run length and base in read orientation", fontsize=12)
    # direct label at length 4, where the split between bases is widest
    r4 = rules[rules["run_len"] == "4"].set_index("base_as_read")
    ax.annotate(f"C: {r4.loc['C','noise_pct_median']:.1f}%  vs  G: {r4.loc['G','noise_pct_median']:.1f}%",
                xy=(0, r4.loc["C", "noise_pct_median"]), xytext=(-0.33, 7.6), color=TEXT,
                arrowprops=dict(arrowstyle="-", color=TEXT2, lw=1))
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(0.01, 0.015, "Medians across runs, averaged over available groups. Bars show 95% bootstrap intervals.",
             color=TEXT2, fontsize=9)
    fig.savefig(out, dpi=200); plt.close(fig)


def fig_models(cv, out):
    st = cv["strand"]["amplicon_id"]
    rows = [
        ("Length + base as read", st["len_only"]),
        ("Strand LightGBM", st["lgbm"]),
        ("Strand ridge regression", st["ridge"]),
        ("One LightGBM value per site", cv["strand"]["site_model_on_strand_target"]),
    ]
    fig, ax = plt.subplots(figsize=(9.2, 4.3))
    fig.subplots_adjust(left=.29, right=.94, top=.78, bottom=.29)
    fig.text(.04, .90, "Predicting strand noise on held-out amplicons",
             fontsize=15, weight="bold", color=TEXT)
    fig.text(.04, .82, f"Five grouped folds   /   {cv['n_amplicons']} amplicons   /   "
             f"{cv['n_strand_rows']} strand observations",
             fontsize=10, color=TEXT2)
    for i, (_, m) in enumerate(rows):
        lo, hi = m["spearman_ci95"]
        color = SERIES[i] if i < 2 else "#64748b"
        ax.plot([lo, hi], [i, i], color=color, lw=2.5)
        ax.scatter(m["spearman"], i, color=color, s=85, zorder=3)
        ax.text(hi+.009, i, f"{m['spearman']:.3f}", va="center", color=TEXT, weight="bold")
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.set_ylim(len(rows)-.5, -.5)
    ax.set_xlim(.45, .77)
    ax.grid(axis="x", color=GRID)
    ax.set_axisbelow(True)
    ax.set_xlabel("Spearman rank correlation")
    ci = st["lgbm"]["delta_vs_baseline_ci95"]
    fig.text(.04, .075, "Lines show 95% intervals from resampling whole amplicons.", fontsize=10)
    fig.text(.04, .025, f"Strand LightGBM minus length + base, paired 95% interval [{ci[0]:+.3f}, {ci[1]:+.3f}].",
             fontsize=10, color=TEXT2)
    fig.savefig(out, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ds = pd.read_csv(f"{a.work}/dataset.tsv", sep="\t").dropna(subset=["rate_blood", "rate_tumor"])
    rules = pd.read_csv(f"{a.work}/phase3/rules_len_base.tsv", sep="\t", dtype={"run_len": str})
    cv = json.load(open(f"{a.work}/phase2/cv_report.json"))
    fig_reproducibility(ds, f"{a.outdir}/fig1_reproducibility.png")
    fig_risk_curve(rules, f"{a.outdir}/fig2_risk_curve.png")
    fig_models(cv, f"{a.outdir}/fig3_models.png")
    print("figures ->", a.outdir)


if __name__ == "__main__":
    main()
