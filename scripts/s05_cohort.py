"""Rank runs by mean discordance and fit allele-specific noise models.

The raw statistics use all callable samples. Noise statistics exclude
carrier-like observations. Site means weight samples equally, while strand
and length-bin fractions pool reads. The model uses the most specific
background with enough samples, falling back to a fixed prior.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from hplib import (
    BINS,
    DELTAS,
    MIN_DEPTH,
    MIN_FIT_SAMPLES,
    bin_of,
    env_path,
    load_counts,
    load_runs,
    mark_carriers,
    robust_fit,
)


def describe(values, prefix):
    v = np.asarray(values, float)
    if len(v) == 0:
        return {f"{prefix}_mean": np.nan, f"{prefix}_median": np.nan, f"{prefix}_sd": np.nan}
    return {
        f"{prefix}_mean": v.mean(),
        f"{prefix}_median": np.median(v),
        f"{prefix}_sd": v.std(ddof=1) if len(v) > 1 else np.nan,
    }


def region_stats(runs, df):
    by_hp = dict(tuple(df.groupby("hp_id", sort=False)))
    rows = []
    for run in runs:
        part = by_hp[run["hp_id"]]
        deep = part[part["depth"] >= MIN_DEPTH]
        row = {
            k: run[k]
            for k in (
                "hp_id",
                "chrom",
                "start",
                "end",
                "base",
                "length",
                "gene",
                "amplicon_id",
                "left_flank",
                "right_flank",
            )
        }
        row["n_samples"] = len(deep)
        row["n_low_depth"] = len(part) - len(deep)
        row["median_depth"] = deep["depth"].median()
        row["median_depth_all"] = part["depth"].median()
        row["median_fwd_frac"] = deep["fwd_frac"].median()
        row["n_carrier_like"] = int(deep["carrier"].sum())
        clean = deep[~deep["carrier"]]
        row["n_noise"] = len(clean)
        row.update(describe(deep["discordant"], "raw"))
        row.update(describe(clean["discordant"], "noise"))
        for group in ("blood", "tumor"):
            g = clean[clean["group"] == group]
            row[f"n_{group}"] = len(g)
            row.update(describe(g["discordant"], f"noise_{group}"))
        # direction and strand of the noise, pooled over carrier-free samples
        total = clean["depth"].sum()
        for b in BINS:
            row[f"share_{b}"] = clean[f"n_{b}"].sum() / total if total else np.nan
        for s in ("fwd", "rev"):
            n = clean[[f"{s}_{b}" for b in BINS]].to_numpy().sum()
            row[f"noise_{s}"] = 1 - clean[f"{s}_ref"].sum() / n if n else np.nan
        rows.append(row)
    out = pd.DataFrame(rows)
    out["instability_rank"] = out["noise_mean"].rank(ascending=False, method="min").astype("Int64")
    out["n_noise"] = out.pop("n_noise")
    return out.sort_values(["instability_rank", "chrom", "start"], na_position="last")


def select_background(candidates):
    """Use the most specific background with enough carrier-free samples."""
    for source, key, samples in candidates:
        if samples is not None and len(samples) >= MIN_FIT_SAMPLES:
            return source, key, samples
    return "prior", None, None


def noise_model(runs, df):
    """Robust beta-binomial per homopolymer x allele x group, with fall-backs."""
    clean = df[(df["depth"] >= MIN_DEPTH) & ~df["carrier"]].copy()
    info = {r["hp_id"]: (r["base"], r["length"]) for r in runs}
    clean["cls"] = clean["hp_id"].map(info)
    per_hp_group = dict(tuple(clean.groupby(["hp_id", "group"], sort=False)))
    per_hp = dict(tuple(clean.groupby("hp_id", sort=False)))
    per_class = dict(tuple(clean.groupby("cls", sort=False)))
    cache, rows = {}, []
    for run in runs:
        hp, cls = run["hp_id"], (run["base"], run["length"])
        for group in ("blood", "tumor"):
            source, key, part = select_background(
                (
                    ("site_group", (hp, group), per_hp_group.get((hp, group))),
                    ("site_all", hp, per_hp.get(hp)),
                    ("class", cls, per_class.get(cls)),
                )
            )
            for delta in DELTAS:
                if part is None:
                    fit = (0.02, 20.0, 0)  # vague and deliberately noisy
                else:
                    if (key, delta) not in cache:
                        col = f"n_{BINS[bin_of(delta)]}"
                        cache[key, delta] = robust_fit(
                            part[col].to_numpy(), part["depth"].to_numpy()
                        )
                    fit = cache[key, delta]
                rows.append(
                    {
                        "hp_id": hp,
                        "group": group,
                        "delta": delta,
                        "mu": fit[0],
                        "kappa": fit[1],
                        "n_fit": fit[2],
                        "source": source,
                    }
                )
    return pd.DataFrame(rows)


def split_groups(amplicons):
    """Keep amplicons connected by a shared run in the same evaluation group."""
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for ids in amplicons:
        first, *others = ids.split(";")
        for other in others:
            a, b = root(first), root(other)
            parent[max(a, b)] = min(a, b)
    return [root(ids.split(";")[0]) for ids in amplicons]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    runs = load_runs(args.results / "homopolymers/main.tsv")
    df = load_counts(args.work, runs)
    df["carrier"] = mark_carriers(df)
    out = args.results / "cohort"
    out.mkdir(parents=True, exist_ok=True)

    stats = region_stats(runs, df)
    stats.to_csv(
        out / "region_stats.tsv", sep="\t", index=False, float_format="%.5g", lineterminator="\n"
    )
    # Keep sequence-only predictors and measured outcomes separate. hp_id
    # is the join key. Group related amplicons together during evaluation.
    features = pd.DataFrame(runs)[
        [
            "hp_id",
            "base",
            "length",
            "left_flank",
            "right_flank",
            "edge_distance",
            "gene",
            "amplicon_id",
        ]
    ].copy()
    features["split_group"] = split_groups(features.amplicon_id)
    features.to_csv(out / "site_context.tsv", sep="\t", index=False, lineterminator="\n")
    stats.loc[
        stats.n_noise > 0,
        [
            "hp_id",
            "noise_mean",
            "n_noise",
            "noise_blood_mean",
            "n_blood",
            "noise_tumor_mean",
            "n_tumor",
        ],
    ].to_csv(
        out / "site_targets.tsv", sep="\t", index=False, float_format="%.5g", lineterminator="\n"
    )
    model = noise_model(runs, df)
    model.to_csv(
        out / "noise_model.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n"
    )

    # sample-level QC is per patient -> WORK; only the cohort summary is shareable
    qc = (
        df.groupby(["group", "sample"])
        .agg(
            median_depth=("depth", "median"),
            frac_sites_callable=("depth", lambda d: (d >= MIN_DEPTH).mean()),
            fwd_frac=("fwd_frac", "median"),
            discordant=("discordant", "median"),
        )
        .reset_index()
    )
    qc.to_csv(
        args.work / "sample_qc.tsv", sep="\t", index=False, float_format="%.4g", lineterminator="\n"
    )
    (args.results / "qc").mkdir(parents=True, exist_ok=True)
    qc.drop(columns="sample").groupby("group").describe(percentiles=[0.5]).stack(
        level=0, future_stack=True
    ).to_csv(
        args.results / "qc/sample_qc_summary.tsv",
        sep="\t",
        float_format="%.4g",
        lineterminator="\n",
    )

    print("noise model sources:", model["source"].value_counts().to_dict())
    print(
        stats[
            [
                "instability_rank",
                "hp_id",
                "gene",
                "n_samples",
                "noise_mean",
                "noise_median",
                "noise_sd",
            ]
        ]
        .head(10)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
