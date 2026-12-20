"""Test length changes against the sample-adjusted background and write Deliverable B.

A candidate meets the adjusted p-value, read count and allele fraction cutoffs.
The internal "real" flag means the candidate also passed strand and stutter
checks. It does not establish biological origin. Detailed labels and confidence
use blood, population, library and read-quality evidence.

Per-sample tables stay in WORK/calls. The public cohort table follows the BED
allele order. Variant and noise summaries contain no sample identifiers.
"""

import argparse
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
from call_qc import (
    CLASSES,
    QUALITY_GAP,
    assign_classes,
    check_strands,
    read_quality,
    sample_review,
    sample_scales,
)
from hplib import (
    BINS,
    DEFAULT_MAPQ,
    DELTAS,
    HIGH_NOISE,
    MIN_AF,
    MIN_ALT,
    MIN_DEPTH,
    MIN_STRAND_ALT,
    Q_MAX,
    STRAND_FRAC,
    af_band,
    allele_strings,
    bb_sf,
    bh_adjust,
    bin_of,
    chrom_key,
    env_path,
    homopolymer_delta,
    label_call,
    load_counts,
    load_runs,
    mark_carriers,
    read_bed,
)

STUTTER = 0.20  # allele < 20% of a called neighbour = its stutter
NOISY_BLOOD = (2, 0.05)  # noisy: >= 2 and >= 5% of blood samples off-band


def chpv2_by_allele(runs, path):
    """COSMIC ids of CHPv2 rows: same length change, and merely overlapping."""
    rows = defaultdict(list)
    for fields in read_bed(path):
        chrom, start, end, name, details = fields[:5]
        allele = dict(x.split("=", 1) for x in details.split(";") if "=" in x)
        rows[chrom].append(
            (int(start), int(end), name, allele.get("REF", ""), allele.get("OBS", ""))
        )
    exact, overlap = defaultdict(set), defaultdict(set)
    for run in runs:
        for start, end, name, ref, obs in rows[run["chrom"]]:
            if start <= run["end"] and end >= run["start"]:
                delta = homopolymer_delta(
                    start + 1, ref, obs, run["start"], run["end"], run["base"]
                )
                if delta is not None:
                    exact[run["hp_id"], delta].add(name)
                if start < run["end"] and end > run["start"]:
                    overlap[run["hp_id"]].add(name)
    return exact, overlap


def allele_table(df):
    """Long table: one row per sample x homopolymer x allele."""
    df = df.assign(sample_scale=sample_scales(df))
    frames = []
    for delta in DELTAS:
        b = BINS[bin_of(delta)]
        part = df[
            ["sample", "group", "hp_id", "depth", "fwd_frac", "carrier", "sample_scale"]
        ].copy()
        part["delta"] = delta
        part["alt"], part["alt_fwd"], part["alt_rev"] = df[f"n_{b}"], df[f"fwd_{b}"], df[f"rev_{b}"]
        part["depth_fwd"] = (df.depth * df.fwd_frac).round()
        part["depth_rev"] = df.depth - part.depth_fwd
        frames.append(part)
    t = pd.concat(frames, ignore_index=True)
    t = t[t["depth"] >= MIN_DEPTH].copy()
    t["af"] = t["alt"] / t["depth"]
    return t


def call(t, model):
    t = t.merge(model, on=["hp_id", "group", "delta"], how="left", validate="m:1")
    if (
        not np.isfinite(t[["mu", "kappa", "sample_scale"]]).all().all()
        or not t.mu.between(0, 1, inclusive="neither").all()
        or (t.kappa <= 0).any()
        or (t.sample_scale < 1).any()
    ):
        raise ValueError("Missing or invalid noise model parameters. Rerun cohort.")
    t["adjusted_mu"] = (t.mu * t.sample_scale).clip(upper=1 - 1e-5)
    t["p"] = bb_sf(
        t["alt"].to_numpy(),
        t["depth"].to_numpy(),
        t["adjusted_mu"].to_numpy(),
        t["kappa"].to_numpy(),
    ).clip(0, 1)
    # scipy computes the survival function by subtraction. Sum the upper
    # tail directly for extreme observations to avoid cancellation near 1.
    from scipy.stats import betabinom

    for r in t[t.p < 1e-8].itertuples():
        t.at[r.Index, "p"] = betabinom.pmf(
            np.arange(r.alt, r.depth + 1),
            r.depth,
            r.adjusted_mu * r.kappa,
            (1 - r.adjusted_mu) * r.kappa,
        ).sum()
    t["q"] = 1.0
    for idx in t.groupby("group").groups.values():
        t.loc[idx, "q"] = bh_adjust(t.loc[idx, "p"].to_numpy())
    share = t["alt_fwd"] / t["alt"].where(t["alt"] > 0)
    t["strand_ok"] = (
        (t["alt_fwd"] >= MIN_STRAND_ALT)
        & (t["alt_rev"] >= MIN_STRAND_ALT)
        & share.between(*STRAND_FRAC)
    )
    t["enough"] = (t["alt"] >= MIN_ALT) & (t["af"] >= MIN_AF)
    t["candidate"] = (t["q"] <= Q_MAX) & t["enough"]
    check_strands(t, t.candidate & t.strand_ok)
    t["real"] = t.candidate & t.strand_ok & t.strand_excess.fillna(False)
    # A strong -1 allele can produce a smaller -2 signal through slippage.
    af_real = t[t["real"]].set_index(["sample", "hp_id", "delta"])["af"].to_dict()
    t["stutter"] = False
    for i, row in t[t["real"]].iterrows():
        for other in (row["delta"] - 1, row["delta"] + 1):
            if row["af"] < STUTTER * af_real.get((row["sample"], row["hp_id"], other), 0):
                t.loc[i, ["real", "stutter"]] = [False, True]
    return t


class BloodEvidence(NamedTuple):
    germline: pd.Series
    offband: pd.Series
    tested: pd.Series
    noisy: set


def blood_evidence(t):
    """Count callable blood samples and passing calls inside and outside germline bands."""
    blood = t[t["group"] == "blood"]
    germ = (
        blood[blood["real"] & blood["band"].isin(["het", "hom"])].groupby(["hp_id", "delta"]).size()
    )
    off = blood[blood["real"] & (blood["band"] == "offband")].groupby(["hp_id", "delta"]).size()
    tested = blood.groupby(["hp_id", "delta"]).size()
    noisy = {k for k, n in off.items() if n >= max(NOISY_BLOOD[0], NOISY_BLOOD[1] * tested[k])}
    return BloodEvidence(germ, off, tested, noisy)


def label_candidates(t, work, by_id, min_mapq, gnomad, evidence, high, exact):
    """Assign detailed labels and lower confidence where library or read quality warrants review."""
    calls = t[t["real"]].copy()
    calls["quality_gap"] = [
        read_quality(work, r.sample, by_id[r.hp_id], r.delta, r.alt, min_mapq)
        for r in calls.itertuples()
    ]
    labels = []
    for r in calls.itertuples():
        key = (r.hp_id, r.delta)
        g = gnomad[key]
        carriers = int(evidence.germline.get(key, 0))
        if r.group == "blood" and r.band in ("het", "hom"):
            carriers -= 1  # Exclude the sample being labelled.
        label, conf, why = label_call(
            r.group,
            r.band,
            r.af,
            carriers,
            None if pd.isna(g.gnomad_af_pass) else g.gnomad_af_pass,
            key in evidence.noisy or r.hp_id in high,
            key in exact,
            g.gnomad_status,
            blood_tested=int(evidence.tested.get(key, 0)),
        )
        if r.hp_id in high:
            conf, why = "low", why + "; site noise >= 20%"
        if r.sample_review:
            conf, why = "low", why + "; sample flagged for technical review"
        if r.quality_gap >= QUALITY_GAP:
            conf, why = "low", why + "; lower alternate read quality"
        elif pd.isna(r.quality_gap) and r.band != "hom":
            conf, why = "low", why + "; insufficient quality comparison"
        if label == "likely_somatic" and evidence.offband.get(key, 0):
            conf, why = "low", why + "; off-band blood signal"
        labels.append((label, conf, why))
    calls[["label", "confidence", "evidence"]] = pd.DataFrame(
        labels, index=calls.index, columns=["label", "confidence", "evidence"]
    )
    return calls


def write_private_tables(work, df, t, calls, summary, observed):
    """Keep sample identifiers in the private directory when writing review tables."""
    private = work / "calls"
    private.mkdir(parents=True, exist_ok=True)
    calls.sort_values(["group", "label", "hp_id"]).to_csv(
        private / "calls_per_sample.tsv",
        sep="\t",
        index=False,
        float_format="%.5g",
        lineterminator="\n",
    )
    observed["quality_gap"] = calls["quality_gap"]
    observed.to_csv(
        private / "observed_alleles.tsv",
        sep="\t",
        index=False,
        float_format="%.5g",
        lineterminator="\n",
    )
    classified = observed.dropna(subset=["class"])
    classified[
        [
            "sample",
            "group",
            "hp_id",
            "delta",
            "depth",
            "alt",
            "af",
            "class",
            "confidence",
            "sample_review",
            "noise_reason",
            "evidence",
        ]
    ].to_csv(
        private / "classification.tsv",
        sep="\t",
        index=False,
        float_format="%.5g",
        lineterminator="\n",
    )
    # Include even libraries with zero callable alleles.
    all_samples = pd.MultiIndex.from_frame(df[["group", "sample"]].drop_duplicates())
    summary = summary.reindex(all_samples)
    summary[["high_burden", "review"]] = summary[["high_burden", "review"]].fillna(False)
    categories = observed["class"].fillna("unclassified")
    totals = observed.groupby(["group", "sample", categories]).size().unstack()
    summary = summary.join(totals.reindex(columns=CLASSES))
    for col in ("tested", "candidates", "shared_barcode_hits", *CLASSES):
        summary[col] = summary[col].fillna(0).astype(int)
    summary.to_csv(
        private / "sample_summary.tsv", sep="\t", float_format="%.5g", lineterminator="\n"
    )
    observed[observed.candidate & ~observed.real].to_csv(
        private / "rejected_candidates.tsv",
        sep="\t",
        index=False,
        float_format="%.5g",
        lineterminator="\n",
    )


def write_variant_summaries(results, t, calls, observed, by_id, gnomad, evidence, exact, overlap):
    """Aggregate passing calls and reasons for noise assignments without sample identifiers."""
    rows = []
    for (hp, delta, group, label), c in calls.groupby(["hp_id", "delta", "group", "label"]):
        run, g = by_id[hp], gnomad[hp, delta]
        rows.append(
            {
                "hp_id": hp,
                "gene": run["gene"],
                "delta": delta,
                "group": group,
                "label": label,
                "n_samples": len(c),
                "n_tested": int(
                    ((t["hp_id"] == hp) & (t["delta"] == delta) & (t["group"] == group)).sum()
                ),
                "af_min": c["af"].min(),
                "af_median": c["af"].median(),
                "af_max": c["af"].max(),
                "depth_median": c["depth"].median(),
                "alt_reads_min": c["alt"].min(),
                "alt_fwd_share": c["alt_fwd"].sum() / c["alt"].sum(),
                "q_max": c["q"].max(),
                "n_sample_review": int(c.sample_review.sum()),
                "class": c["class"].iloc[0],
                "adjusted_mu_median": c["adjusted_mu"].median(),
                "quality_gap_median": c["quality_gap"].median(),
                "noise_mu": c["mu"].iloc[0],
                "noise_source": c["source"].iloc[0],
                "confidence": "/".join(sorted(set(c["confidence"]))),
                "blood_tested": int(evidence.tested.get((hp, delta), 0)),
                "blood_germline_carriers": int(evidence.germline.get((hp, delta), 0)),
                "blood_offband": int(evidence.offband.get((hp, delta), 0)),
                "gnomad_status": g.gnomad_status,
                "gnomad_af_pass": g.gnomad_af_pass,
                "gnomad_af_raw": g.gnomad_af_raw,
                "chpv2_same_allele": ",".join(sorted(exact.get((hp, delta), []))) or ".",
                "chpv2_overlapping": ",".join(sorted(overlap.get(hp, []))) or ".",
            }
        )
    columns = ["hp_id", "gene", "delta", "group", "label", "n_samples"]
    summary = (
        pd.DataFrame(rows)
        if rows
        else pd.DataFrame(
            columns=columns
            + [
                "n_tested",
                "af_min",
                "af_median",
                "af_max",
                "depth_median",
                "alt_reads_min",
                "alt_fwd_share",
                "q_max",
                "n_sample_review",
                "class",
                "adjusted_mu_median",
                "quality_gap_median",
                "noise_mu",
                "noise_source",
                "confidence",
                "blood_tested",
                "blood_germline_carriers",
                "blood_offband",
                "gnomad_status",
                "gnomad_af_pass",
                "gnomad_af_raw",
                "chpv2_same_allele",
                "chpv2_overlapping",
            ]
        )
    )
    (results / "variants").mkdir(parents=True, exist_ok=True)
    summary.sort_values(["label", "n_samples"], ascending=[True, False]).to_csv(
        results / "variants/variant_summary.tsv",
        sep="\t",
        index=False,
        float_format="%.4g",
        lineterminator="\n",
    )

    noise_counts = (
        observed.dropna(subset=["noise_reason"])
        .groupby(["group", "noise_reason"])
        .size()
        .rename("observations")
        .reset_index()
    )
    noise_counts.to_csv(
        results / "variants/noise_summary.tsv", sep="\t", index=False, lineterminator="\n"
    )


def write_cohort_stats(results, runs, regions, model, t, calls, observed, gnomad, exact):
    """Write all four alleles in BED order, including those without observations."""
    categories = observed["class"].fillna("unclassified")
    params = model.set_index(["hp_id", "group", "delta"])
    n_label = calls.groupby(["hp_id", "delta", "group", "label"]).size().to_dict()
    counts = observed.groupby(["hp_id", "delta", "group", categories]).size()
    class_counts = counts.to_dict()
    per_allele = {k: v for k, v in t.groupby(["hp_id", "delta"])}
    out = []
    for run in sorted(runs, key=lambda r: (chrom_key(r["chrom"]), r["start"])):
        hp, region = run["hp_id"], regions.loc[run["hp_id"]]
        for delta in DELTAS:
            ref, obs = allele_strings(run["base"], run["length"], delta)
            part = per_allele.get((hp, delta), t.iloc[:0])
            clean = part[~part["carrier"]]["af"]
            g = gnomad[hp, delta]
            row = {
                "chrom": run["chrom"],
                "start": run["start"],
                "end": run["end"],
                "id": hp,
                "REF": ref,
                "OBS": obs,
                "ANCHOR": run["left_flank"][-1],
                "delta": delta,
                "base": run["base"],
                "length": run["length"],
                "gene": run["gene"],
                "amplicon_id": run["amplicon_id"],
                "n_samples": len(part),
                "median_depth": region["median_depth"],
                "median_depth_all": region["median_depth_all"],
                "n_noise": len(clean),
                "allele_frac_mean": part["af"].mean(),
                "allele_frac_median": part["af"].median(),
                "allele_frac_sd": part["af"].std(),
                "allele_noise_mean": clean.mean(),
                "allele_noise_median": clean.median(),
                "allele_noise_sd": clean.std(),
            }
            for col in (
                "raw_mean",
                "raw_median",
                "raw_sd",
                "noise_mean",
                "noise_median",
                "noise_sd",
                "instability_rank",
            ):
                name = col if col == "instability_rank" else "region_discordant_" + col
                row[name] = region[col]
            for group in ("blood", "tumor"):
                p = params.loc[(hp, group, delta)]
                row[f"model_mu_{group}"], row[f"model_kappa_{group}"] = p["mu"], p["kappa"]
                row[f"model_source_{group}"] = p["source"]
            for group, label in (
                ("blood", "germline_het"),
                ("blood", "germline_hom"),
                ("tumor", "germline_het"),
                ("tumor", "germline_hom"),
                ("tumor", "likely_somatic"),
                ("tumor", "insufficient_blood_coverage"),
            ):
                row[f"n_{group}_{label}"] = n_label.get((hp, delta, group, label), 0)
            for group in ("blood", "tumor"):
                for name in CLASSES:
                    row[f"n_{group}_{name}"] = class_counts.get((hp, delta, group, name), 0)
            row["gnomad_status"], row["gnomad_af_pass"] = g.gnomad_status, g.gnomad_af_pass
            row["chpv2_same_allele"] = ",".join(sorted(exact.get((hp, delta), []))) or "."
            out.append(row)
    table = pd.DataFrame(out)
    table["instability_rank"] = table["instability_rank"].astype("Int64")
    table.to_csv(
        results / "deliverables/cohort_stats.tsv",
        sep="\t",
        index=False,
        float_format="%.5g",
        lineterminator="\n",
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    mapq_file = args.work / "counts/min_mapq.txt"
    min_mapq = int(mapq_file.read_text()) if mapq_file.exists() else DEFAULT_MAPQ
    runs = load_runs(args.results / "homopolymers/main.tsv")
    by_id = {r["hp_id"]: r for r in runs}
    regions = pd.read_csv(args.results / "cohort/region_stats.tsv", sep="\t").set_index("hp_id")
    model = pd.read_csv(args.results / "cohort/noise_model.tsv", sep="\t")
    gnomad = {
        (r.hp_id, r.delta): r
        for r in pd.read_csv(args.results / "cohort/gnomad.tsv", sep="\t").itertuples()
    }
    exact, overlap = chpv2_by_allele(runs, args.work / "ref/hotspots.bed")

    df = load_counts(args.work, runs)
    df["carrier"] = mark_carriers(df)
    t = call(allele_table(df), model)
    haploid = t["hp_id"].map(lambda h: by_id[h]["chrom"].removeprefix("chr") in "XY") & (
        t["group"] == "tumor"
    )  # tumour donors are male
    t["band"] = [af_band(a, h) for a, h in zip(t["af"], haploid)]

    summary = sample_review(t)
    t["sample_review"] = t["sample"].map(summary.review.droplevel("group"))
    evidence = blood_evidence(t)
    high = set(regions.index[regions["noise_median"] >= HIGH_NOISE])

    calls = label_candidates(t, args.work, by_id, min_mapq, gnomad, evidence, high, exact)

    observed = assign_classes(t, calls)
    calls["class"] = observed["class"].reindex(calls.index)
    write_private_tables(args.work, df, t, calls, summary, observed)

    write_variant_summaries(
        args.results, t, calls, observed, by_id, gnomad, evidence, exact, overlap
    )

    write_cohort_stats(args.results, runs, regions, model, t, calls, observed, gnomad, exact)

    print("calls by group/label:")
    print(calls.groupby(["group", "label"]).size().to_string() if len(calls) else "  none")
    print(
        f"rejected although significant: {int(((t['q'] <= Q_MAX) & t['enough'] & ~t['real']).sum())}"
        f" (stutter {int(t['stutter'].sum())}); noisy alleles {len(evidence.noisy)}; "
        f"high-noise sites {len(high)}"
    )


if __name__ == "__main__":
    main()
