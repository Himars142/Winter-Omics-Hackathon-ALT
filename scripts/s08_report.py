"""Step 08: figures and an auto-filled results summary for the written report.

Reads only cohort-level tables of results/ (no per-patient input). Produces
results/report/auto_summary.md and three PNG figures. The text states numbers
only; the biological interpretation is written by hand in docs/REPORT.md.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from call_qc import CLASSES
from hplib import env_path

INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE = "#257de0", "#f47230"  # fixed: blood = blue, tumour = orange

plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.edgecolor": AXIS,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.titlelocation": "left",
        "axes.titlesize": 12,
        "figure.dpi": 150,
        "savefig.bbox": "tight",
    }
)


def markdown(df, floats="{:.3g}"):
    def cell(v):
        if pd.isna(v):
            return ""
        return floats.format(v) if isinstance(v, (float, np.floating)) else str(v)

    lines = ["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def flank_gc(row):
    flank = row["left_flank"] + row["right_flank"]
    return (flank.count("G") + flank.count("C")) / len(flank)


def fig_top(stats, path, n=20):
    top = stats.nsmallest(n, "instability_rank").iloc[::-1]
    y = np.arange(len(top))
    fig, ax = plt.subplots(figsize=(7, 0.3 * len(top) + 1.2))
    ax.hlines(
        y,
        100 * top[["noise_blood_mean", "noise_tumor_mean"]].min(axis=1),
        100 * top[["noise_blood_mean", "noise_tumor_mean"]].max(axis=1),
        color=AXIS,
        lw=2,
        zorder=1,
    )
    # small vertical shift: equal values must not hide each other
    for group, color, shift in (("blood", BLUE, 0.16), ("tumor", ORANGE, -0.16)):
        ax.scatter(
            100 * top[f"noise_{group}_mean"],
            y + shift,
            s=36,
            color=color,
            label=group,
            edgecolor="white",
            linewidth=0.8,
            zorder=2,
        )
    ax.set_yticks(
        y,
        [
            f"{g} {b}{length}  {c}:{s}"
            for g, b, length, c, s in zip(
                top["gene"], top["base"], top["length"], top["chrom"], top["start"]
            )
        ],
    )
    ax.set_xlim(left=0)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_xlabel("mean discordant reads, carrier-free samples (%)")
    ax.set_title(f"{len(top)} least stable homopolymers")
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(path)
    plt.close(fig)


def fig_length(stats, path):
    lengths = sorted(stats["length"].unique())
    values = [100 * stats.loc[stats["length"] == v, "noise_mean"].dropna() for v in lengths]
    rng = np.random.default_rng(1)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for i, v in enumerate(values):
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=14, color=BLUE, alpha=0.35, lw=0)
        if len(v):
            ax.hlines(v.median(), i - 0.32, i + 0.32, color=INK, lw=2)
    ax.set_xticks(range(len(lengths)), [f"{v}\nn={len(x)}" for v, x in zip(lengths, values)])
    ax.set_yscale("symlog", linthresh=1)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.set_ylim(0, 1.5 * max((v.max() for v in values if len(v)), default=1))
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_xlabel("homopolymer length (nt)")
    ax.set_ylabel("mean discordant reads (%)")
    ax.set_title("Noise by homopolymer length (line = median of sites)")
    fig.savefig(path)
    plt.close(fig)


def fig_base(stats, path):
    """Noise by base at fixed length, so base is not confounded with length."""
    part = stats[stats["length"].isin([4, 5, 6])]
    table = 100 * part.pivot_table(
        index="length", columns="base", values="noise_mean", aggfunc="median"
    )
    if table.empty:
        return
    count = part.pivot_table(index="length", columns="base", values="noise_mean", aggfunc="count")
    fig, axes = plt.subplots(1, len(table), figsize=(7.5, 2.8), sharey=True, squeeze=False)
    for ax, (length, row) in zip(axes[0], table.iterrows()):
        bases = [b for b in "ACGT" if b in row.index and pd.notna(row[b])]
        bars = ax.bar(bases, [row[b] for b in bases], width=0.55, color=BLUE)
        ax.bar_label(bars, [f"{row[b]:.2g}" for b in bases], color=INK, padding=2, fontsize=9)
        ax.set_xticks(range(len(bases)), [f"{b}\nn={int(count.loc[length, b])}" for b in bases])
        ax.set_title(f"{length} nt", fontsize=10)
        ax.margins(y=0.15)
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[0][0].set_ylabel("median site noise (%)")
    fig.suptitle("Noise by base at equal length", x=0.07, ha="left", y=1.04)
    fig.savefig(path)
    plt.close(fig)


def drivers(stats):
    """Log-linear model: what multiplies the noise? (ordinary least squares)"""
    d = stats.dropna(subset=["noise_mean"]).copy()
    d = d[d["noise_mean"] > 0]
    if len(d) < 30:
        return None, len(d), np.nan
    d["gc"] = d.apply(flank_gc, axis=1)
    x = np.column_stack(
        [
            np.ones(len(d)),
            d["length"].clip(upper=8) - 4,
            d["base"].isin(["G", "C"]),
            (d["gc"] - 0.5) * 10,
            d["edge_distance"].clip(upper=30) / 10,
        ]
    ).astype(float)
    y = np.log(d["noise_mean"].to_numpy())
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    resid = y - x @ coef
    cov = np.linalg.pinv(x.T @ x) * (resid @ resid) / (len(y) - x.shape[1])
    se = np.sqrt(np.diag(cov))
    names = [
        "+1 nt of run length (capped at 8)",
        "G/C run instead of A/T",
        "+10% GC in the 20 flanking nt",
        "+10 nt from the amplicon edge (capped at 30)",
    ]
    table = pd.DataFrame(
        {
            "factor": names,
            "noise multiplied by": np.exp(coef[1:]),
            "95% CI low": np.exp(coef[1:] - 1.96 * se[1:]),
            "95% CI high": np.exp(coef[1:] + 1.96 * se[1:]),
        }
    )
    return table, len(d), 1 - (resid @ resid) / ((y - y.mean()) ** 2).sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()
    out = args.results / "report"
    out.mkdir(parents=True, exist_ok=True)

    stats = pd.read_csv(args.results / "cohort/region_stats.tsv", sep="\t")
    runs = pd.read_csv(args.results / "homopolymers/main.tsv", sep="\t")
    stats = stats.merge(runs[["hp_id", "edge_distance"]], on="hp_id")
    edge = pd.read_csv(args.results / "homopolymers/edge_exceptions.tsv", sep="\t")
    variants = pd.read_csv(args.results / "variants/variant_summary.tsv", sep="\t")

    for figure in ("fig1_top_unstable.png", "fig2_noise_by_length.png", "fig3_noise_by_base.png"):
        (out / figure).unlink(missing_ok=True)
    if stats["instability_rank"].notna().any():
        fig_top(stats, out / "fig1_top_unstable.png")
        fig_length(stats, out / "fig2_noise_by_length.png")
        if stats["length"].isin([4, 5, 6]).any():
            fig_base(stats, out / "fig3_noise_by_base.png")

    pct = stats.copy()
    for c in (
        "noise_mean",
        "noise_median",
        "noise_sd",
        "noise_fwd",
        "noise_rev",
        "raw_mean",
        "share_m1",
        "share_p1",
    ):
        pct[c] *= 100
    md = [
        "# Auto-generated results summary",
        "",
        "Generated by `scripts/s08_report.py`. Percentages are of informative reads.",
        "",
        "## QC",
        "",
    ]
    for name in ("naming_check.txt", "primer_check.txt"):
        path = args.results / "qc" / name
        if path.exists():
            md += [f"`{name}`", "", "```", path.read_text().strip(), "```", ""]
    md += [
        "## Homopolymers",
        "",
        f"- main analysis: {len(runs)}",
        "- edge exceptions: "
        + (", ".join(f"{k} {v}" for k, v in edge["reason"].value_counts().items()) or "0"),
        f"- sites with no sample at sufficient depth: {int((stats['n_samples'] == 0).sum())}",
        "",
        "## Least stable regions (carrier-free samples)",
        "",
        markdown(
            pct.nsmallest(20, "instability_rank")[
                [
                    "instability_rank",
                    "gene",
                    "chrom",
                    "start",
                    "base",
                    "length",
                    "n_samples",
                    "n_carrier_like",
                    "n_noise",
                    "noise_mean",
                    "noise_median",
                    "noise_sd",
                    "raw_mean",
                    "share_m1",
                    "share_p1",
                    "noise_fwd",
                    "noise_rev",
                ]
            ]
        ),
        "",
        "![](fig1_top_unstable.png)",
        "",
        "## What drives the noise",
        "",
    ]
    by_len = (
        pct.groupby("length")
        .agg(
            sites=("hp_id", "size"),
            median_noise=("noise_mean", "median"),
            max_noise=("noise_mean", "max"),
            del1=("share_m1", "median"),
            ins1=("share_p1", "median"),
        )
        .reset_index()
    )
    md += [
        markdown(by_len),
        "",
        "![](fig2_noise_by_length.png)",
        "",
        "![](fig3_noise_by_base.png)",
        "",
    ]
    table, n, r2 = drivers(stats)
    if table is not None:
        md += [
            (
                f"Log-linear model over {n} sites (R2 = {r2:.2f}); sites are treated as "
                "independent, so read the intervals as a guide:"
            ),
            "",
            markdown(table),
            "",
        ]
    cohort = pd.read_csv(args.results / "deliverables/cohort_stats.tsv", sep="\t")
    totals = pd.DataFrame(
        [
            {"group": group, **{name: cohort[f"n_{group}_{name}"].sum() for name in CLASSES}}
            for group in ("blood", "tumor")
        ]
    )
    md += [
        "## Classification of observed alleles",
        "",
        (
            "Counts are sample–allele observations at depth ≥100 with alternate reads. "
            "Unclassified rows are withheld from the three predicted classes. "
            "Somatic calls are candidates in unmatched samples."
        ),
        "",
        markdown(totals),
        "",
    ]
    noise = pd.read_csv(args.results / "variants/noise_summary.tsv", sep="\t")
    md += ["### Noise by evidence", "", markdown(noise), ""]
    md += ["## Variants (cohort level, no sample ids)", ""]
    for label, part in variants.groupby("label"):
        md += [
            f"### {label}",
            "",
            markdown(
                part[
                    [
                        "gene",
                        "hp_id",
                        "delta",
                        "group",
                        "n_samples",
                        "n_tested",
                        "af_min",
                        "af_median",
                        "af_max",
                        "alt_reads_min",
                        "alt_fwd_share",
                        "adjusted_mu_median",
                        "q_max",
                        "quality_gap_median",
                        "confidence",
                        "n_sample_review",
                        "blood_offband",
                        "blood_tested",
                        "blood_germline_carriers",
                        "gnomad_status",
                        "gnomad_af_pass",
                        "chpv2_same_allele",
                    ]
                ]
            ),
            "",
        ]
    if not len(variants):
        md += ["No variant passed the calling criteria.", ""]
    md = [line for line in md if not line.startswith("![](") or (out / line[4:-1]).exists()]
    (out / "auto_summary.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"wrote {out / 'auto_summary.md'}")


if __name__ == "__main__":
    main()
