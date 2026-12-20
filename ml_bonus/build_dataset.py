"""Build one training row per labelled homopolymer.

Features use the panel BED and reference flanks only. Targets use private read
counts after removing carrier-like observations and called variants. The inner
join keeps 406 of the 407 eligible sites in the published cohort."""

import argparse
import os

import numpy as np
import pandas as pd

BINS = ["m2", "m1", "ref", "p1", "p2", "gt2"]
ALT_BINS = ["m2", "m1", "p1", "p2", "gt2"]
MIN_DEPTH = 100
ISOLATED_RUN_DISTANCE = 200  # Training value for an amplicon with no other eligible run.
CARRIER_AF = 0.30
CARRIER_MARGIN = 0.20  # Excess above the group’s 20th percentile at this site.
MASK_LABELS = {"germline_het", "germline_hom", "germline_offband", "likely_somatic"}
BASES = "ACGT"


def read_panel(path):
    """Read insert coordinates and the optional pool from a bedDetail panel."""
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(("track", "#")) or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            pool = (
                next((x.split("=")[1] for x in f[5].split(";") if x.startswith("Pool=")), "NA")
                if len(f) > 5
                else "NA"
            )
            rows.append(
                {
                    "amplicon_id": f[3],
                    "amp_chrom": f[0],
                    "amp_start": int(f[1]),
                    "amp_end": int(f[2]),
                    "pool": pool,
                }
            )
    return pd.DataFrame(rows)


def read_hotspots(path):
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(("track", "#")) or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            rows.append(
                {
                    "chrom": f[0],
                    "start": int(f[1]),
                    "end": int(f[2]),
                    "cosmic": f[3],
                    "allele": f[4] if len(f) > 4 else "",
                    "region": f[5] if len(f) > 5 else "",
                }
            )
    return pd.DataFrame(rows)


def overlapping_hotspots(hotspots, run):
    """Include adjacent positions because indels may be anchored beside the run."""
    return hotspots[
        (hotspots["chrom"] == run.chrom)
        & (hotspots["end"] > run.start - 1)
        & (hotspots["start"] < run.end + 1)
    ]


def expit(x):
    return 1 / (1 + np.exp(-x))


def gc(s):
    return (s.count("G") + s.count("C")) / max(1, len(s))


def shannon(s):
    p = np.array([s.count(b) for b in BASES], dtype=float)
    p = p[p > 0] / max(1, len(s))
    return float(-(p * np.log2(p)).sum())


def longest_run(s):
    best, cur = 0, 0
    for i, c in enumerate(s):
        cur = cur + 1 if i and c == s[i - 1] else 1
        best = max(best, cur)
    return best


def n_runs(s, min_len=3):
    n, cur = 0, 0
    for i, c in enumerate(s):
        cur = cur + 1 if i and c == s[i - 1] else 1
        if cur == min_len:
            n += 1
    return n


def has_dinuc_repeat(s, units=3):
    for k in range(len(s) - 2 * units + 1):
        u = s[k : k + 2]
        if u[0] != u[1] and s[k : k + 2 * units] == u * units:
            return 1
    return 0


def reference_features(hp, panel):
    """Build predictors using only the reference sequence and panel design."""
    df = hp.merge(panel, on="amplicon_id", how="left")
    if df["amp_start"].isna().any():
        raise SystemExit("some homopolymers have no amplicon in the bed - check amplicon_id")
    out = []
    for r in df.itertuples():
        b, L = r.base, int(r.length)
        up, dn = r.left_flank.upper(), r.right_flank.upper()  # 10 bp each side
        amp_len = r.amp_end - r.amp_start
        d5 = r.start - r.amp_start  # bases before the run on the + strand
        d3 = r.amp_end - r.end  # bases after the run on the + strand
        flanks = up + dn
        out.append(
            {
                "hp_id": r.hp_id,
                "run_len": L,
                "base": b,
                "is_AT": int(b in "AT"),
                # The site baseline groups complementary bases together.
                "base_pair": "AT" if b in "AT" else "GC",
                "up1": up[-1],
                "dn1": dn[0],
                "up2": up[-2:],
                "dn2": dn[:2],
                # A single interruption can separate two stretches of the same base.
                "up_interrupted": int(up[-2] == b),
                "dn_interrupted": int(dn[1] == b),
                "up_same_class": int((up[-1] in "AT") == (b in "AT")),
                "dn_same_class": int((dn[0] in "AT") == (b in "AT")),
                "gc_flank10": gc(flanks),
                "gc_up10": gc(up),
                "gc_dn10": gc(dn),
                "entropy_flank": shannon(flanks),
                "max_other_run": max(longest_run(up), longest_run(dn)),
                "n_runs3_flank": n_runs(up) + n_runs(dn),
                "dinuc_repeat": has_dinuc_repeat(up + b * L + dn),
                # The amplicon ends approximate the two possible read starts.
                "dist_amp_start": d5,
                "dist_amp_end": d3,
                "min_dist_edge": min(d5, d3),
                "rel_pos": (d5 + L / 2) / amp_len,
                "amp_len": amp_len,
                "pool": r.pool,
                # Retain identifiers for grouping and reporting only.
                "chrom": r.chrom,
                "gene": r.gene,
                "amplicon_id": r.amplicon_id,
            }
        )
    f = pd.DataFrame(out)
    hp_sorted = df.sort_values(["amplicon_id", "start"])
    nearest = {}
    for _, g in hp_sorted.groupby("amplicon_id"):
        s, e = g["start"].values, g["end"].values
        for i, hid in enumerate(g["hp_id"].values):
            gaps = [max(s[j] - e[i], s[i] - e[j]) for j in range(len(g)) if j != i]
            nearest[hid] = min(gaps) if gaps else ISOLATED_RUN_DISTANCE
    f["dist_nearest_hp4"] = f["hp_id"].map(nearest)
    f["n_hp4_in_amp"] = f["amplicon_id"].map(df.groupby("amplicon_id").size())
    return f


def site_labels(counts, calls):
    c = counts.copy()
    for b in BINS:
        c[b] = c[f"fwd_{b}"] + c[f"rev_{b}"]
    c["depth"] = c[BINS].sum(axis=1)
    c["depth_fwd"] = c[[f"fwd_{b}" for b in BINS]].sum(axis=1)
    c["depth_rev"] = c[[f"rev_{b}" for b in BINS]].sum(axis=1)
    c = c[c["depth"] >= MIN_DEPTH].copy()
    for b in ALT_BINS:
        c[f"af_{b}"] = c[b] / c["depth"]

    # Estimate the background within the same site and sample group.
    afc = [f"af_{b}" for b in ALT_BINS]
    base20 = c.groupby(["hp_id", "group"])[afc].transform(lambda x: x.quantile(0.2))
    carrier = (
        (c[afc].values >= CARRIER_AF) & (c[afc].values - base20.values >= CARRIER_MARGIN)
    ).any(axis=1)
    c["carrier_like"] = carrier
    # Exclude a sample at the entire site when any allele has a masked label.
    real = calls[calls["label"].isin(MASK_LABELS)][["sample", "hp_id"]].drop_duplicates()
    keys = set(zip(real["sample"], real["hp_id"]))
    c["called"] = [k in keys for k in zip(c["sample"], c["hp_id"])]
    clean = c[~c["carrier_like"] & ~c["called"]].copy()

    alt = clean[ALT_BINS].sum(axis=1)
    clean["n_alt"] = alt
    clean["n_del"] = clean["m1"] + clean["m2"]
    clean["n_ins"] = clean["p1"] + clean["p2"]
    clean["alt_fwd"] = clean[[f"fwd_{b}" for b in ALT_BINS]].sum(axis=1)
    clean["alt_rev"] = clean[[f"rev_{b}" for b in ALT_BINS]].sum(axis=1)
    clean["rate"] = alt / clean["depth"]

    rows = []
    for (hid, grp), g in clean.groupby(["hp_id", "group"]):
        d = g["depth"].sum()
        rows.append(
            {
                "hp_id": hid,
                "group": grp,
                "n_samples": len(g),
                "depth_sum": d,
                # A half-read pseudocount keeps the logit finite at either extreme.
                "rate": (g["n_alt"].sum() + 0.5) / (d + 1),
                "rate_median": g["rate"].median(),
                "rate_del": (g["n_del"].sum() + 0.5) / (d + 1),
                "rate_ins": (g["n_ins"].sum() + 0.5) / (d + 1),
                "rate_fwd": (g["alt_fwd"].sum() + 0.5) / (g["depth_fwd"].sum() + 1),
                "rate_rev": (g["alt_rev"].sum() + 0.5) / (g["depth_rev"].sum() + 1),
            }
        )
    lab = pd.DataFrame(rows)
    wide = lab.pivot(index="hp_id", columns="group")
    wide.columns = [f"{v}_{g}" for v, g in wide.columns]
    masked = c.groupby("hp_id").agg(n_masked=("carrier_like", "sum"), n_called=("called", "sum"))
    return wide.join(masked).reset_index()


def logit(p):
    return np.log(p / (1 - p))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--private", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    hp = pd.read_csv(f"{a.private}/results/homopolymers/main.tsv", sep="\t")
    counts = pd.read_csv(f"{a.private}/private/counts.tsv", sep="\t")
    calls = pd.read_csv(f"{a.private}/private/calls/calls_per_sample.tsv", sep="\t")
    region = pd.read_csv(f"{a.private}/results/cohort/region_stats.tsv", sep="\t")

    feats = reference_features(hp, read_panel(a.bed))
    labels = site_labels(counts, calls)
    ds = feats.merge(labels, on="hp_id", how="inner")

    # Use full-cohort centres for descriptive summaries. Validation recomputes them per fold.
    for g in ["blood", "tumor"]:
        y = logit(ds[f"rate_{g}"])
        ds[f"y_{g}"] = y - y.median()
    ds["y"] = ds[["y_blood", "y_tumor"]].mean(axis=1)
    ds["weight"] = np.log1p(ds[["depth_sum_blood", "depth_sum_tumor"]].sum(axis=1))

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    ds.to_csv(a.out, sep="\t", index=False)

    print(f"sites with features: {len(feats)}, with labels: {len(ds)}")
    print(
        f"masked sample-sites: carrier-like {int(labels['n_masked'].sum())}, "
        f"called {int(labels['n_called'].sum())}"
    )
    chk = ds.merge(region[["hp_id", "noise_blood_mean", "noise_tumor_mean"]], on="hp_id")
    for g in ["blood", "tumor"]:
        rho = chk[f"rate_{g}"].corr(chk[f"noise_{g}_mean"], method="spearman")
        print(f"agreement with cohort noise_{g}_mean (spearman): {rho:.3f}")
    rho_bt = ds["y_blood"].corr(ds["y_tumor"], method="spearman")
    print(f"blood vs tumour site noise (spearman): {rho_bt:.3f}")
    rho_fr = logit(ds["rate_fwd_blood"]).corr(logit(ds["rate_rev_blood"]), method="spearman")
    print(f"blood fwd vs rev strand noise (spearman): {rho_fr:.3f}")
    print("\nnoise rate by run length (pooled, both groups, median %):")
    t = (
        ds.assign(r=(ds["rate_blood"] + ds["rate_tumor"]) / 2 * 100)
        .groupby(["run_len", "base_pair"])["r"]
        .agg(["count", "median"])
        .round(3)
    )
    print(t.to_string())
    print(
        "\nrank correlation of target with run length:",
        round(ds["y"].corr(ds["run_len"], method="spearman"), 3),
    )
    print("within length 4 only, spread of y (sd):", round(ds.loc[ds.run_len == 4, "y"].std(), 3))


if __name__ == "__main__":
    main()
