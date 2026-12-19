#!/usr/bin/env python3
"""Step 07: call real length variants, label them, write Deliverable B.

For every sample x homopolymer x allele (-2,-1,+1,+2) with >= MIN_DEPTH reads:
  1. p = P(X >= alt) under the site's beta-binomial noise model; BH per group;
  2. real  = q <= Q_MAX, >= MIN_ALT alt reads, AF >= MIN_AF, alt on both strands,
             and not just the stutter of a stronger neighbouring variant allele;
  3. blood calls at atypical AF mark an allele as "noisy site": blood should
     hold germline variants only, so such signal is technical;
  4. hplib.label_call applies the germline/somatic decision table.

Outputs: WORK/calls/*.tsv (per patient, never committed);
results/variants/variant_summary.tsv (cohort level, no sample ids);
results/deliverables/cohort_stats.tsv = Deliverable B, same rows and order as
the BED of Deliverable A (keys: chrom, start, end, id, REF, OBS, ANCHOR).
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from hplib import (BINS, DELTAS, HIGH_NOISE, MIN_AF, MIN_ALT, MIN_DEPTH, MIN_STRAND_ALT,
                   Q_MAX, STRAND_FRAC, af_band, allele_strings, bb_sf, bh_adjust, bin_of,
                   chrom_key, env_path, homopolymer_delta, label_call, load_counts,
                   load_runs, mark_carriers)

STUTTER = 0.20            # allele < 20% of a called neighbour = its stutter
NOISY_BLOOD = (2, 0.05)   # noisy: >= 2 and >= 5% of blood samples off-band


def chpv2_by_allele(runs, path):
    """COSMIC ids of CHPv2 rows: same length change, and merely overlapping."""
    rows = defaultdict(list)
    for line in open(path):
        if line.strip() and not line.startswith(("track", "#", "browser")):
            f = line.rstrip("\n").split("\t")
            allele = dict(x.split("=", 1) for x in f[4].split(";") if "=" in x)
            rows[f[0]].append((int(f[1]), int(f[2]), f[3],
                               allele.get("REF", ""), allele.get("OBS", "")))
    exact, overlap = defaultdict(set), defaultdict(set)
    for run in runs:
        for start, end, name, ref, obs in rows[run["chrom"]]:
            if start <= run["end"] and end >= run["start"]:
                delta = homopolymer_delta(start + 1, ref, obs, run["start"], run["end"],
                                          run["base"])
                if delta is not None:
                    exact[run["hp_id"], delta].add(name)
                if start < run["end"] and end > run["start"]:
                    overlap[run["hp_id"]].add(name)
    return exact, overlap


def allele_table(df):
    """Long table: one row per sample x homopolymer x allele."""
    frames = []
    for delta in DELTAS:
        b = BINS[bin_of(delta)]
        part = df[["sample", "group", "hp_id", "depth", "fwd_frac", "carrier"]].copy()
        part["delta"] = delta
        part["alt"], part["alt_fwd"], part["alt_rev"] = df[f"n_{b}"], df[f"fwd_{b}"], df[f"rev_{b}"]
        frames.append(part)
    t = pd.concat(frames, ignore_index=True)
    t = t[t["depth"] >= MIN_DEPTH].copy()
    t["af"] = t["alt"] / t["depth"]
    return t


def call(t, model):
    t = t.merge(model, on=["hp_id", "group", "delta"], how="left", validate="m:1")
    t["p"] = bb_sf(t["alt"].to_numpy(), t["depth"].to_numpy(),
                   t["mu"].to_numpy(), t["kappa"].to_numpy())
    t["q"] = 1.0
    for _, idx in t.groupby("group").groups.items():
        t.loc[idx, "q"] = bh_adjust(t.loc[idx, "p"].to_numpy())
    share = t["alt_fwd"] / t["alt"].where(t["alt"] > 0)
    t["strand_ok"] = ((t["alt_fwd"] >= MIN_STRAND_ALT) & (t["alt_rev"] >= MIN_STRAND_ALT)
                      & share.between(*STRAND_FRAC))
    t["enough"] = (t["alt"] >= MIN_ALT) & (t["af"] >= MIN_AF)
    t["real"] = (t["q"] <= Q_MAX) & t["enough"] & t["strand_ok"]
    # stutter of a real variant allele (reads of a het -1 also slip to -2)
    af_real = t[t["real"]].set_index(["sample", "hp_id", "delta"])["af"].to_dict()
    t["stutter"] = False
    for i, row in t[t["real"]].iterrows():
        for other in (row["delta"] - 1, row["delta"] + 1):
            if row["af"] < STUTTER * af_real.get((row["sample"], row["hp_id"], other), 0):
                t.loc[i, ["real", "stutter"]] = [False, True]
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    runs = load_runs(args.results / "homopolymers/main.tsv")
    by_id = {r["hp_id"]: r for r in runs}
    regions = pd.read_csv(args.results / "cohort/region_stats.tsv", sep="\t").set_index("hp_id")
    model = pd.read_csv(args.results / "cohort/noise_model.tsv", sep="\t")
    gnomad = {(r.hp_id, r.delta): r for r in pd.read_csv(
        args.results / "cohort/gnomad.tsv", sep="\t").itertuples()}
    exact, overlap = chpv2_by_allele(runs, args.work / "ref/hotspots.bed")

    df = load_counts(args.work)
    df["carrier"] = mark_carriers(df)
    t = call(allele_table(df), model)
    haploid = t["hp_id"].map(lambda h: by_id[h]["chrom"].removeprefix("chr") in "XY") & (
        t["group"] == "tumor")               # tumour donors are male
    t["band"] = [af_band(a, h) for a, h in zip(t["af"], haploid)]

    # evidence from blood, per allele
    blood = t[t["group"] == "blood"]
    germ = blood[blood["real"] & blood["band"].isin(["het", "hom"])].groupby(["hp_id", "delta"]).size()
    off = blood[blood["real"] & (blood["band"] == "offband")].groupby(["hp_id", "delta"]).size()
    tested = blood.groupby(["hp_id", "delta"]).size()
    noisy = {k for k, n in off.items() if n >= max(NOISY_BLOOD[0], NOISY_BLOOD[1] * tested[k])}
    high = set(regions.index[regions["noise_median"] >= HIGH_NOISE])

    calls = t[t["real"]].copy()
    labels = []
    for r in calls.itertuples():
        key = (r.hp_id, r.delta)
        g = gnomad[key]
        carriers = int(germ.get(key, 0))
        if r.group == "blood" and r.band in ("het", "hom"):
            carriers -= 1                    # count OTHER blood samples only
        label, conf, why = label_call(
            r.group, r.band, r.af, carriers,
            None if pd.isna(g.gnomad_af_pass) else g.gnomad_af_pass,
            key in noisy or r.hp_id in high, key in exact, g.gnomad_status,
            blood_tested=int(tested.get(key, 0)))
        if r.hp_id in high:
            conf, why = "low", why + "; site noise >= 20%"
        labels.append((label, conf, why))
    calls[["label", "confidence", "evidence"]] = pd.DataFrame(
        labels, index=calls.index, columns=["label", "confidence", "evidence"])

    private = args.work / "calls"
    private.mkdir(parents=True, exist_ok=True)
    calls.sort_values(["group", "label", "hp_id"]).to_csv(
        private / "calls_per_sample.tsv", sep="\t", index=False, float_format="%.5g",
        lineterminator="\n")
    # significant but rejected: lets a reader check what the filters removed
    t[(t["q"] <= Q_MAX) & t["enough"] & ~t["real"]].to_csv(
        private / "rejected_candidates.tsv", sep="\t", index=False, float_format="%.5g",
        lineterminator="\n")

    # ---------------------------------------------------- cohort-level variants
    rows = []
    for (hp, delta, group, label), c in calls.groupby(["hp_id", "delta", "group", "label"]):
        run, g = by_id[hp], gnomad[hp, delta]
        rows.append({
            "hp_id": hp, "gene": run["gene"], "delta": delta, "group": group, "label": label,
            "n_samples": len(c), "n_tested": int(((t["hp_id"] == hp) & (t["delta"] == delta)
                                                  & (t["group"] == group)).sum()),
            "af_min": c["af"].min(), "af_median": c["af"].median(), "af_max": c["af"].max(),
            "depth_median": c["depth"].median(), "alt_reads_min": c["alt"].min(),
            "alt_fwd_share": c["alt_fwd"].sum() / c["alt"].sum(), "q_max": c["q"].max(),
            "noise_mu": c["mu"].iloc[0], "noise_source": c["source"].iloc[0],
            "confidence": "/".join(sorted(set(c["confidence"]))),
            "blood_tested": int(tested.get((hp, delta), 0)),
            "blood_germline_carriers": int(germ.get((hp, delta), 0)),
            "blood_offband": int(off.get((hp, delta), 0)),
            "gnomad_status": g.gnomad_status, "gnomad_af_pass": g.gnomad_af_pass,
            "gnomad_af_raw": g.gnomad_af_raw,
            "chpv2_same_allele": ",".join(sorted(exact.get((hp, delta), []))) or ".",
            "chpv2_overlapping": ",".join(sorted(overlap.get(hp, []))) or "."})
    columns = ["hp_id", "gene", "delta", "group", "label", "n_samples"]
    summary = pd.DataFrame(rows) if rows else pd.DataFrame(columns=columns)
    (args.results / "variants").mkdir(parents=True, exist_ok=True)
    summary.sort_values(["label", "n_samples"], ascending=[True, False]).to_csv(
        args.results / "variants/variant_summary.tsv", sep="\t", index=False,
        float_format="%.4g", lineterminator="\n")

    # ------------------------------------------------------------ Deliverable B
    params = model.set_index(["hp_id", "group", "delta"])
    n_label = calls.groupby(["hp_id", "delta", "group", "label"]).size().to_dict()
    per_allele = {k: v for k, v in t.groupby(["hp_id", "delta"])}
    out = []
    for run in sorted(runs, key=lambda r: (chrom_key(r["chrom"]), r["start"])):
        hp, region = run["hp_id"], regions.loc[run["hp_id"]]
        for delta in DELTAS:
            ref, obs = allele_strings(run["base"], run["length"], delta)
            part = per_allele.get((hp, delta), t.iloc[:0])
            clean = part[~part["carrier"]]["af"]
            g = gnomad[hp, delta]
            row = {"chrom": run["chrom"], "start": run["start"], "end": run["end"], "id": hp,
                   "REF": ref, "OBS": obs, "ANCHOR": run["left_flank"][-1],
                   "delta": delta, "base": run["base"], "length": run["length"],
                   "gene": run["gene"], "amplicon_id": run["amplicon_id"],
                   "n_samples": len(part), "median_depth": region["median_depth"],
                   "allele_frac_mean": part["af"].mean(), "allele_frac_median": part["af"].median(),
                   "allele_frac_sd": part["af"].std(),
                   "allele_noise_mean": clean.mean(), "allele_noise_median": clean.median(),
                   "allele_noise_sd": clean.std()}
            for col in ("raw_mean", "raw_median", "raw_sd", "noise_mean", "noise_median",
                        "noise_sd", "instability_rank"):
                name = col if col == "instability_rank" else "region_discordant_" + col
                row[name] = region[col]
            for group in ("blood", "tumor"):
                p = params.loc[(hp, group, delta)]
                row[f"model_mu_{group}"], row[f"model_kappa_{group}"] = p["mu"], p["kappa"]
                row[f"model_source_{group}"] = p["source"]
            for group, label in (("blood", "germline_het"), ("blood", "germline_hom"),
                                 ("tumor", "germline_het"), ("tumor", "germline_hom"),
                                 ("tumor", "likely_somatic"), ("tumor", "insufficient_blood_coverage")):
                row[f"n_{group}_{label}"] = n_label.get((hp, delta, group, label), 0)
            row["gnomad_status"], row["gnomad_af_pass"] = g.gnomad_status, g.gnomad_af_pass
            row["chpv2_same_allele"] = ",".join(sorted(exact.get((hp, delta), []))) or "."
            out.append(row)
    table = pd.DataFrame(out)
    table["instability_rank"] = table["instability_rank"].astype("Int64")
    table.to_csv(args.results / "deliverables/cohort_stats.tsv", sep="\t", index=False,
                 float_format="%.5g", lineterminator="\n")

    print("calls by group/label:")
    print(calls.groupby(["group", "label"]).size().to_string() if len(calls) else "  none")
    print(f"rejected although significant: {int(((t['q'] <= Q_MAX) & t['enough'] & ~t['real']).sum())}"
          f" (stutter {int(t['stutter'].sum())}); noisy alleles {len(noisy)}; "
          f"high-noise sites {len(high)}")


if __name__ == "__main__":
    main()
