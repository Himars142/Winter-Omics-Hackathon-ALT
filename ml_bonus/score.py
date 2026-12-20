"""Predict strand-specific discordance from a reference FASTA and an insert BED.

The first four BED fields are chromosome, start, end and unique amplicon ID.
Column six may include Pool=N. Each output row describes a run with two or
more flanking bases on both sides inside an amplicon."""

import argparse
import json
import re

import build_dataset as B
import numpy as np
import pandas as pd
import train as T
from build_dataset import expit, overlapping_hotspots

MIN_FLANK_IN_AMP = 2
FLANK = 10


def find_runs(fasta, panel):
    """Find runs of at least four bases with both anchors inside an amplicon."""
    rows = []
    for a in panel.itertuples():
        chrom_len = len(fasta[a.amp_chrom])
        ws, we = max(0, a.amp_start - 30), min(chrom_len, a.amp_end + 30)
        seq = str(fasta[a.amp_chrom][ws:we]).upper()
        for m in re.finditer(r"A{4,}|C{4,}|G{4,}|T{4,}", seq):
            s, e = ws + m.start(), ws + m.end()
            if s - a.amp_start < MIN_FLANK_IN_AMP or a.amp_end - e < MIN_FLANK_IN_AMP:
                continue  # cut by or too close to the amplicon edge - length not observable
            rows.append(
                {
                    "hp_id": f"HP_{a.amp_chrom}_{s}_{m.group()[0]}{e - s}",
                    "chrom": a.amp_chrom,
                    "start": s,
                    "end": e,
                    "base": m.group()[0],
                    "length": e - s,
                    "amplicon_id": a.amplicon_id,
                    "left_flank": str(fasta[a.amp_chrom][s - FLANK : s]).upper(),
                    "right_flank": str(fasta[a.amp_chrom][e : e + FLANK]).upper(),
                }
            )
    hp = pd.DataFrame(rows)
    # For overlapping amplicons, prefer the one with the largest margin on both sides.
    hp = hp.merge(panel[["amplicon_id", "amp_start", "amp_end"]], on="amplicon_id")
    hp["edge"] = np.minimum(hp["start"] - hp["amp_start"], hp["amp_end"] - hp["end"])
    hp = hp.sort_values("edge", ascending=False).drop_duplicates("hp_id")
    return hp.drop(columns=["amp_start", "amp_end", "edge"]).reset_index(drop=True)


def gene_names(panel, hot):
    """Use the most frequent CHPv2 gene name or fall back to the amplicon ID."""
    names = {}
    for a in panel.itertuples():
        if hot is not None:
            h = hot[
                (hot["chrom"] == a.amp_chrom)
                & (hot["end"] > a.amp_start)
                & (hot["start"] < a.amp_end)
            ]
            g = h["region"].str.extract(r"CHP2_(.+)_\d+$")[0].dropna()
            if len(g):
                names[a.amplicon_id] = g.mode().iat[0]
                continue
        names[a.amplicon_id] = a.amplicon_id
    return names


def predict(st, modeldir):
    import lightgbm as lgb

    with open(f"{modeldir}/model_meta.json") as stream:
        meta = json.load(stream)
    X = pd.get_dummies(st[meta["num"] + meta["cat"]], columns=meta["cat"], dtype=float)
    X = X.reindex(columns=meta["cols"], fill_value=0.0)
    X = (X - pd.Series(meta["mu"])) / pd.Series(meta["sd"])
    booster = lgb.Booster(model_file=f"{modeldir}/model.txt")
    pred = booster.predict(X)
    contrib = booster.predict(X, pred_contrib=True)[:, :-1]
    # Sum one-hot contributions before ranking the original features.
    src = [next((c for c in meta["cat"] if col.startswith(c + "_")), col) for col in meta["cols"]]
    reasons = []
    for row in contrib:
        agg = pd.Series(row).groupby(src).sum().sort_values(ascending=False)
        reasons.append(", ".join(agg.index[:3]))
    return pred, reasons, meta


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--modeldir", required=True)
    ap.add_argument("--hotspots")
    ap.add_argument(
        "--library",
        choices=["blood", "tumor"],
        default="tumor",
        help="which library type to calibrate percentages to",
    )
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    from pyfaidx import Fasta

    panel = B.read_panel(a.bed)
    hot = None
    if a.hotspots:
        hot = B.read_hotspots(a.hotspots)

    with Fasta(a.fasta, sequence_always_upper=True) as fasta:
        hp = find_runs(fasta, panel)
    hp["gene"] = hp["amplicon_id"].map(gene_names(panel, hot))
    feats = B.reference_features(hp, panel)

    st = T.strand_table(feats, hp[["hp_id", "left_flank", "right_flank"]])
    pred, reasons, meta = predict(st, a.modeldir)

    med = meta["group_median_logit"]
    shift = np.where(st["strand"] == "fwd", med[f"fwd_{a.library}"], med[f"rev_{a.library}"])
    st["expected_pct"] = expit(pred + shift) * 100
    st["pred_logit"] = pred
    st["reasons"] = reasons

    wide = st.pivot(
        index="hp_id",
        columns="strand",
        values=["expected_pct", "base_read", "reasons", "pred_logit"],
    )
    out = hp[["hp_id", "chrom", "start", "end", "base", "length", "gene", "amplicon_id"]].set_index(
        "hp_id"
    )
    # np.where uses position, so align the pivot to the output index first.
    wide = wide.reindex(out.index)
    out["noise_fwd_pct"] = wide[("expected_pct", "fwd")].astype(float).round(2)
    out["noise_rev_pct"] = wide[("expected_pct", "rev")].astype(float).round(2)
    out["read_as_fwd"] = wide[("base_read", "fwd")] + out["length"].astype(str)
    out["read_as_rev"] = wide[("base_read", "rev")] + out["length"].astype(str)
    worse_rev = out["noise_rev_pct"] > out["noise_fwd_pct"]
    out["worse_strand"] = np.where(worse_rev, "rev", "fwd")
    out["noise_site_pct"] = out[["noise_fwd_pct", "noise_rev_pct"]].mean(axis=1).round(2)
    top = np.maximum(
        wide[("pred_logit", "fwd")].astype(float), wide[("pred_logit", "rev")].astype(float)
    )
    t = meta["tiers"]
    out["risk_tier"] = np.where(
        top >= t["high"], "high", np.where(top >= t["medium"], "medium", "low")
    )
    out["top_reasons"] = np.where(worse_rev, wide[("reasons", "rev")], wide[("reasons", "fwd")])
    if hot is not None:
        ids = []
        for r in out.itertuples():
            h = overlapping_hotspots(hot, r)
            ids.append(",".join(sorted(h["cosmic"].unique())))
        out["hotspots"] = ids
    out = out.sort_values("noise_site_pct", ascending=False).reset_index()
    out.to_csv(a.out, sep="\t", index=False)
    print(f"{len(out)} homopolymers in {panel.shape[0]} amplicons -> {a.out}")
    print(out["risk_tier"].value_counts().to_string())
    print(out.head(12).drop(columns=["top_reasons"]).to_string(index=False))


if __name__ == "__main__":
    main()
