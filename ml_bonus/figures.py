#!/usr/bin/env python3
"""
phase 4 - presentation figures (static png, light background).

  fig1_reproducibility.png  site noise in blood vs tumour - noise is a property of the site
  fig2_risk_curve.png       noise by run length x base as read - the main rule
  fig3_models.png           cv spearman of each model vs baseline, with the reproducibility ceiling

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
    ax.set_title("the same homopolymers are noisy in both groups")
    ax.text(0.03, 0.95, f"Spearman ρ = {rho:.2f}   n = {len(ds)} runs", transform=ax.transAxes,
            color=TEXT, va="top")
    ax.text(0.97, 0.04, "dashed line: equal noise", transform=ax.transAxes, color=TEXT2,
            ha="right", fontsize=9)
    fig.tight_layout(); fig.savefig(out, dpi=200); plt.close(fig)


def fig_risk_curve(rules, out):
    order = ["4", "5", "6", "7+"]
    fig, ax = plt.subplots(figsize=(8.2, 5))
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
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_xlim(-0.4, len(order) - 0.6)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_xlabel("homopolymer length, bases")
    ax.set_ylabel("reads with a wrong run length")
    ax.set_title("noise grows with length and depends on the base the read sees", fontsize=12)
    # direct label at length 4, where the split between bases is widest
    r4 = rules[rules["run_len"] == "4"].set_index("base_as_read")
    ax.annotate(f"C: {r4.loc['C','noise_pct_median']:.1f}%  vs  G: {r4.loc['G','noise_pct_median']:.1f}%",
                xy=(0, r4.loc["C", "noise_pct_median"]), xytext=(-0.33, 7.6), color=TEXT,
                arrowprops=dict(arrowstyle="-", color=TEXT2, lw=1))
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(0.01, 0.015, "median over runs, blood and tumour averaged; bars = bootstrap 95% CI",
             color=TEXT2, fontsize=9)
    fig.savefig(out, dpi=200); plt.close(fig)


def fig_models(cv, ds, out):
    s, st = cv["site"]["amplicon_id"], cv["strand"]["amplicon_id"]
    rows = [
        ("per strand · length + base as read (baseline)", st["len_only"]),
        ("per strand · LightGBM, full context", st["lgbm"]),
        ("per strand · one value for both strands", cv["strand"]["site_model_on_strand_target"]),
        ("per run · length + base (baseline)", s["len_only"]),
        ("per run · LightGBM, full context", s["lgbm"]),
    ]
    ceiling = spearmanr(ds["rate_blood"], ds["rate_tumor"]).correlation
    fig, ax = plt.subplots(figsize=(10, 4.4))
    y = np.arange(len(rows))[::-1]
    for yi, (name, m) in zip(y, rows):
        lo, hi = m["spearman_ci95"]
        color = SERIES[1] if "LightGBM" in name else (TEXT2 if "one value" in name else SERIES[0])
        ax.barh(yi, m["spearman"], height=0.55, color=color)
        ax.plot([lo, hi], [yi, yi], color=TEXT, lw=1.2)
        ax.text(hi + 0.01, yi, f"{m['spearman']:.2f}", va="center", color=TEXT, fontsize=10)
    ax.axvline(ceiling, color=TEXT2, ls="--", lw=1)
    ax.text(ceiling + 0.01, len(rows) - 0.45, f"reproducibility\nceiling {ceiling:.2f}\n(blood vs tumour)",
            color=TEXT2, fontsize=9, va="top", ha="left")
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("Spearman ρ on held-out amplicons (5-fold, grouped)")

    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    shuffled = cv["strand"]["shuffled_control"]["len4_spearman_mean"]
    fig.tight_layout(rect=(0, 0.06, 1, 0.92))
    fig.text(0.01, 0.95, "strand-aware prediction beats a single value per run",
             fontsize=13, fontweight="bold", color=TEXT)
    fig.text(0.01, 0.015, f"shuffled-label control within length 4: ρ = {shuffled:.2f}; "
             "lines = group-bootstrap 95% CI", color=TEXT2, fontsize=9)
    fig.savefig(out, dpi=200); plt.close(fig)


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
    fig_models(cv, ds, f"{a.outdir}/fig3_models.png")
    print("figures ->", a.outdir)


if __name__ == "__main__":
    main()
