"""Optional: the evidence behind the calls, as one table and two figures.

Run after step `call`. Reads the private tables in WORK and writes cohort-level output:

  results/variants/calling_funnel.tsv           how many observations pass each filter
  results/report/fig4_calls_vs_background.png   every call against its own group
  results/report/fig5_barcode_similarity.png    shared errors by barcode number

The last rows of the funnel repeat the test with a plain binomial at the same mean. They
show what the over-dispersion of the beta-binomial model changes.
Samples with calls are named by pseudonymous id, other samples only as a range or a point.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from hplib import (
    BINS,
    HET_BAND,
    MIN_AF,
    MIN_ALT,
    MIN_DEPTH,
    Q_MAX,
    bh_adjust,
    bin_of,
    env_path,
    load_counts,
    load_runs,
    mark_carriers,
)
from library_check import MIN_SHARED, deviations
from s08_report import AXIS, BLUE, GRID, INK, MUTED, ORANGE, plt
from scipy.stats import binom

COLORS = {"blood": BLUE, "tumor": ORANGE}


def funnel(observed, tested, n_sites):
    """Number of sample x run x allele observations left after each filter."""
    o = observed
    candidate, real = o["candidate"].astype(bool), o["real"].astype(bool)
    rows = [
        ("sample x run pairs", n_sites),
        (f"tests: depth >= {MIN_DEPTH}, four alleles each", int(tested.sum())),
        ("at least one alternate read", len(o)),
        (f"adjusted p <= {Q_MAX:g}", int((o["q"] <= Q_MAX).sum())),
        (f"and >= {MIN_ALT} alternate reads, fraction >= {MIN_AF:.0%}", int(candidate.sum())),
        (
            "rejected: too few reads on one strand",
            int((o["noise_reason"] == "strand_support").sum()),
        ),
        (
            "rejected: one strand within the peer range",
            int((o["noise_reason"] == "strand_background").sum()),
        ),
        ("rejected: stutter of a neighbouring allele", int(o["stutter"].astype(bool).sum())),
        ("passing calls", int(real.sum())),
    ]
    rows += [
        (f"passing calls labelled {k}", int(v))
        for k, v in o.loc[real, "label"].value_counts().items()
    ]
    significant = passing = 0
    for group, part in o.groupby("group"):
        p = binom.sf(part["alt"] - 1, part["depth"], part["adjusted_mu"])
        # alleles without alternate reads have p = 1 but still count as tests
        q = bh_adjust(np.r_[p, np.ones(tested[group] - len(part))])[: len(part)]
        significant += int((q <= Q_MAX).sum())
        passing += int(((q <= Q_MAX) & (part["alt"] >= MIN_ALT) & (part["af"] >= MIN_AF)).sum())
    rows += [
        (f"plain binomial instead: adjusted p <= {Q_MAX:g}", significant),
        ("plain binomial instead: and read and fraction limits", passing),
    ]
    return pd.DataFrame(rows, columns=["stage", "observations"])


def fig_calls(observed, counts, runs, path):
    calls = observed[observed["class"].isin(["germline_heterozygous", "somatic"])].sort_values("af")
    gene = {r["hp_id"]: f"{r['gene']} {r['base']}{r['length']}" for r in runs}
    clean = counts[(counts["depth"] >= MIN_DEPTH) & ~counts["carrier"]]
    fig, ax = plt.subplots(figsize=(7.5, 0.42 * len(calls) + 1.5))
    ax.axvspan(*(100 * v for v in HET_BAND), color=GRID, alpha=0.5, lw=0, zorder=0)
    for y, r in enumerate(calls.itertuples()):
        peers = clean[
            (clean["hp_id"] == r.hp_id)
            & (clean["group"] == r.group)
            & (clean["sample"] != r.sample)
        ]
        rate = 100 * peers[f"n_{BINS[bin_of(r.delta)]}"] / peers["depth"]
        low, mid, high = rate.quantile([0.05, 0.5, 0.95])
        ax.hlines(
            y,
            low,
            high,
            color=AXIS,
            lw=7,
            zorder=1,
            label="5th to 95th percentile of the other samples in the group" if y == 0 else None,
        )
        ax.plot(
            [mid, mid],
            [y - 0.16, y + 0.16],
            color=INK,
            lw=1.5,
            zorder=2,
            label="their median" if y == 0 else None,
        )
        ax.scatter(100 * r.af, y, s=60, color=COLORS[r.group], edgecolor="white", lw=1.2, zorder=3)
        ax.annotate(
            f"{100 * r.af:.1f}%",
            (100 * r.af, y),
            xytext=(8, 0),
            textcoords="offset points",
            va="center",
            color=INK,
            fontsize=9,
        )
    for group, name in (("blood", "blood sample with the call"), ("tumor", "tumour with the call")):
        ax.scatter([], [], s=60, color=COLORS[group], label=name)
    ax.text(
        100 * sum(HET_BAND) / 2,
        -0.55,
        "heterozygous band, 30-70%",
        ha="center",
        va="center",
        color=MUTED,
        fontsize=9,
    )
    ax.set_yticks(
        range(len(calls)), [f"{r.sample}  {gene[r.hp_id]} {r.delta:+d}" for r in calls.itertuples()]
    )
    ax.set_xlim(0, 75)
    ax.set_ylim(-0.9, len(calls) - 0.4)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_xlabel("reads with the changed length (%)")
    ax.set_title("Germline and somatic calls against the background of their own group")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.42, -0.17), ncol=2, fontsize=9)
    fig.savefig(path)
    plt.close(fig)


def fig_barcode(counts, path):
    m = deviations(counts[(counts["depth"] >= MIN_DEPTH) & ~counts["carrier"]])
    blood, tumor = [s for s in m if s.startswith("B")], [s for s in m if s.startswith("T")]
    c = m.corr(min_periods=MIN_SHARED).loc[blood, tumor].stack()
    same = np.array([b[1:] == t[1:] for b, t in c.index])
    rng = np.random.default_rng(1)
    fig, ax = plt.subplots(figsize=(7.5, 2.6))
    for y, (mask, color, size, alpha) in enumerate(
        ((~same, MUTED, 10, 0.3), (same, BLUE, 30, 0.85))
    ):
        v = c[mask]
        ax.scatter(v, y + rng.uniform(-0.2, 0.2, len(v)), s=size, color=color, alpha=alpha, lw=0)
        ax.plot([v.median()] * 2, [y - 0.32, y + 0.32], color=INK, lw=2)
        ax.annotate(
            f"median {v.median():.3f}", (v.median(), y + 0.36), ha="center", va="bottom", fontsize=9
        )
        if y == 1:
            b, t = v.idxmax()
            ax.annotate(f"{b} and {t}", (v.max(), y + 0.3), ha="center", va="bottom", fontsize=9)
    ax.axvline(0, color=AXIS, lw=1, zorder=0)
    ax.set_yticks(
        [0, 1], [f"different number\nn={int((~same).sum())}", f"same number\nn={int(same.sum())}"]
    )
    ax.set_ylim(-0.5, 1.75)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_xlabel("correlation of site-specific errors, one blood and one tumour library")
    ax.set_title("Libraries with the same barcode number share errors")
    fig.savefig(path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    runs = load_runs(args.results / "homopolymers/main.tsv")
    counts = load_counts(args.work, runs)
    counts["carrier"] = mark_carriers(counts)
    observed = pd.read_csv(args.work / "calls/observed_alleles.tsv", sep="\t", low_memory=False)
    tested = (
        pd.read_csv(args.work / "calls/sample_summary.tsv", sep="\t")
        .groupby("group")["tested"]
        .sum()
    )

    table = funnel(observed, tested, len(counts))
    table.to_csv(
        args.results / "variants/calling_funnel.tsv", sep="\t", index=False, lineterminator="\n"
    )
    print(table.to_string(index=False))
    (args.results / "report").mkdir(parents=True, exist_ok=True)
    fig_calls(observed, counts, runs, args.results / "report/fig4_calls_vs_background.png")
    fig_barcode(counts, args.results / "report/fig5_barcode_similarity.png")


if __name__ == "__main__":
    main()
