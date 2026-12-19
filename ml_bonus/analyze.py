#!/usr/bin/env python3
"""
phase 3 - final strand-aware model, explanations and design-facing outputs.

writes to --outdir:
  model.txt / model_meta.json   final lightgbm (site x strand) + preprocessing, used by score.py
  shap_summary.png              which features drive the prediction
  shap_dist_read_start.png      does distance from the read start matter
  risk_curve.png                observed noise by run length x base as read (main slide)
  rules_len_base.tsv            the same as a lookup table with bootstrap ci
  strand_background.tsv         expected noise per run and strand - background for variant filters
  cosmic_overlap.tsv            runs that carry a chpv2 / cosmic hotspot, ranked by predicted noise
  read_position.json            residual test for the read-position effect

usage:
  python analyze.py --private ~/Desktop/ml-private \
      --hotspots ~/Desktop/ksehack/BioHackathon_ALT_2026/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed \
      --outdir ~/Desktop/ml-private/ml_work/phase3
"""
import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import train as T

warnings.filterwarnings("ignore")


def expit(x):
    return 1 / (1 + np.exp(-x))


def load_strand(private):
    ds = pd.read_csv(f"{private}/ml_work/dataset.tsv", sep="\t")
    ds = ds[ds["y"].notna()].reset_index(drop=True)
    flanks = pd.read_csv(f"{private}/results/homopolymers/main.tsv", sep="\t")
    ds = T.add_strand_targets(ds)
    st = T.strand_table(ds, flanks[["hp_id", "left_flank", "right_flank"]])
    st = st[st["y"].notna()].reset_index(drop=True)
    # raw per-strand rate in percent, averaged over groups - for human-readable tables
    raw = {}
    for s in ("fwd", "rev"):
        raw[s] = ds.set_index("hp_id")[[f"rate_{s}_blood", f"rate_{s}_tumor"]].mean(axis=1) * 100
    st["obs_pct"] = [raw[s][h] for h, s in zip(st["hp_id"], st["strand"])]
    # group medians on the logit scale, to turn centred predictions back into rates
    med = {f"{s}_{g}": float(T.logit(ds[f"rate_{s}_{g}"]).median())
           for s in ("fwd", "rev") for g in ("blood", "tumor")}
    return ds, st, flanks, med


def fit_final(st, outdir):
    """fit on all rows, save booster + the exact preprocessing for scoring new panels"""
    Xall, _, cols = T.design(st, st.iloc[:1], T.STRAND_NUM, T.STRAND_CAT)
    # design() z-scores with train stats - recompute them to store alongside the model
    raw = pd.get_dummies(st[T.STRAND_NUM + T.STRAND_CAT], columns=T.STRAND_CAT, dtype=float)[cols]
    mu, sd = raw.mean(), raw.std()
    model = T.make_lgbm(cols).fit(Xall, st["y"], sample_weight=st["weight"])
    model.booster_.save_model(f"{outdir}/model.txt")
    pred = model.predict(Xall)
    meta = {"cols": cols, "mu": mu.to_dict(), "sd": sd.to_dict(),
            "num": T.STRAND_NUM, "cat": T.STRAND_CAT,
            "tiers": {"medium": float(np.quantile(pred, 0.5)), "high": float(np.quantile(pred, 0.8))}}
    return model, Xall, pred, meta


def shap_plots(model, X, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import shap
    sv = shap.TreeExplainer(model).shap_values(X)
    shap.summary_plot(sv, X, show=False, max_display=12)
    plt.tight_layout(); plt.savefig(f"{outdir}/shap_summary.png", dpi=160); plt.close()
    shap.dependence_plot("dist_read_start", sv, X, interaction_index="run_len", show=False)
    plt.tight_layout(); plt.savefig(f"{outdir}/shap_dist_read_start.png", dpi=160); plt.close()
    imp = pd.Series(np.abs(sv).mean(0), index=X.columns).sort_values(ascending=False)
    return imp


def rules_table(st, n_boot=1000, seed=T.SEED):
    """observed noise per run length x base as read, with bootstrap ci over runs"""
    rng = np.random.default_rng(seed)
    st = st.assign(len_bin=st["run_len"].clip(upper=7))   # 7 = 7+
    rows = []
    for (L, b), g in st.groupby(["len_bin", "base_read"]):
        v = g["obs_pct"].values
        boots = [np.median(rng.choice(v, len(v))) for _ in range(n_boot)]
        rows.append({"run_len": f"{L}+" if L == 7 else str(L), "base_as_read": b, "n": len(v),
                     "noise_pct_median": round(float(np.median(v)), 2),
                     "ci95_low": round(float(np.percentile(boots, 2.5)), 2),
                     "ci95_high": round(float(np.percentile(boots, 97.5)), 2)})
    return pd.DataFrame(rows)


def risk_curve(rules, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = {"A": "#2a9d8f", "T": "#8ab17d", "C": "#e76f51", "G": "#f4a261"}
    fig, ax = plt.subplots(figsize=(7, 4.2))
    order = ["4", "5", "6", "7+"]
    for i, b in enumerate("ACGT"):
        r = rules[rules["base_as_read"] == b].set_index("run_len").reindex(order)
        x = np.arange(len(order)) + (i - 1.5) * 0.08
        ax.errorbar(x, r["noise_pct_median"],
                    yerr=[r["noise_pct_median"] - r["ci95_low"], r["ci95_high"] - r["noise_pct_median"]],
                    marker="o", capsize=3, color=colors[b], label=f"{b} as read")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_yscale("log"); ax.set_xlabel("homopolymer length"); ax.set_ylabel("discordant reads, % (log)")
    ax.set_title("homopolymer noise by length and base as read (median, 95% ci)")
    ax.legend(frameon=False); ax.grid(alpha=0.3, which="both")
    fig.tight_layout(); fig.savefig(f"{outdir}/risk_curve.png", dpi=160); plt.close(fig)


def read_position_test(st):
    """does distance from the read start explain what length + base as read leave over"""
    base = st.groupby(["run_len", "base_read"])["y"].transform("median")
    resid = st["y"] - base
    out = {}
    for name, m in {"all": st["run_len"] > 0, "len4": st["run_len"] == 4}.items():
        r = spearmanr(st.loc[m, "dist_read_start"], resid[m])
        out[name] = {"spearman": round(float(r.correlation), 3), "p": float(r.pvalue), "n": int(m.sum())}
    q = pd.qcut(st["dist_read_start"], 4, duplicates="drop")
    out["residual_by_quartile"] = {str(k): round(float(v), 3) for k, v in resid.groupby(q).median().items()}
    return out


def read_hotspots(path):
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(("track", "#")) or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            rows.append({"chrom": f[0], "start": int(f[1]), "end": int(f[2]), "cosmic": f[3],
                         "allele": f[4] if len(f) > 4 else "", "region": f[5] if len(f) > 5 else ""})
    return pd.DataFrame(rows)


def cosmic_overlap(ds, flanks, hot, site_pred):
    """hotspots inside a run or touching it (indels are often anchored one base before)"""
    hp = flanks[["hp_id", "chrom", "start", "end", "base", "length", "gene"]]
    out = []
    for r in hp.itertuples():
        h = hot[(hot["chrom"] == r.chrom) & (hot["end"] > r.start - 1) & (hot["start"] < r.end + 1)]
        if h.empty:
            continue
        is_indel = h["allele"].str.contains("OBS=;|REF=;", regex=True) | \
            (h["allele"].str.extract(r"REF=([ACGT]*)")[0].str.len()
             != h["allele"].str.extract(r"OBS=([ACGT]*)")[0].str.len())
        out.append({"hp_id": r.hp_id, "gene": r.gene, "run": f"{r.base}{r.length}",
                    "n_hotspots": h["cosmic"].nunique(), "n_indel_hotspots": int(h.loc[is_indel, "cosmic"].nunique()),
                    "cosmic_ids": ",".join(sorted(h["cosmic"].unique())[:6]),
                    "pred_site_noise_pct": site_pred.get(r.hp_id, np.nan)})
    df = pd.DataFrame(out)
    obs = ds.set_index("hp_id")[["rate_blood", "rate_tumor"]].mean(axis=1) * 100
    df["obs_site_noise_pct"] = df["hp_id"].map(obs).round(2)
    return df.sort_values("pred_site_noise_pct", ascending=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--private", required=True)
    ap.add_argument("--hotspots", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    ds, st, flanks, med = load_strand(a.private)
    model, X, pred, meta = fit_final(st, a.outdir)
    meta["group_median_logit"] = med
    json.dump(meta, open(f"{a.outdir}/model_meta.json", "w"), indent=1)

    imp = shap_plots(model, X, a.outdir)
    rules = rules_table(st)
    rules.to_csv(f"{a.outdir}/rules_len_base.tsv", sep="\t", index=False)
    risk_curve(rules, a.outdir)
    rp = read_position_test(st)
    json.dump(rp, open(f"{a.outdir}/read_position.json", "w"), indent=1)

    # expected noise per run and strand, calibrated to each library type
    bg = st[["hp_id", "gene", "strand", "run_len", "base_read", "obs_pct"]].copy()
    for g in ("blood", "tumor"):
        shift = np.where(bg["strand"] == "fwd", med[f"fwd_{g}"], med[f"rev_{g}"])
        bg[f"expected_pct_{g}"] = (expit(pred + shift) * 100).round(3)
    bg["risk_tier"] = np.where(pred >= meta["tiers"]["high"], "high",
                               np.where(pred >= meta["tiers"]["medium"], "medium", "low"))
    bg.sort_values("expected_pct_tumor", ascending=False).to_csv(
        f"{a.outdir}/strand_background.tsv", sep="\t", index=False)

    site_pred = bg.groupby("hp_id")[["expected_pct_blood", "expected_pct_tumor"]].mean().mean(axis=1).round(2).to_dict()
    hot = read_hotspots(a.hotspots)
    cos = cosmic_overlap(ds, flanks, hot, site_pred)
    cos.to_csv(f"{a.outdir}/cosmic_overlap.tsv", sep="\t", index=False)

    # ---- console summary
    print("top shap features:\n", imp.head(10).round(3).to_string())
    print("\nrules (length x base as read, noise %):")
    print(rules.pivot(index="run_len", columns="base_as_read", values="noise_pct_median").to_string())
    print("\nread-position test:", json.dumps(rp))
    print(f"\nruns with chpv2 hotspots: {len(cos)}, of them with indel hotspots: {(cos.n_indel_hotspots > 0).sum()}")
    print(cos.head(10).to_string(index=False))
    print("\nhigh-risk strand rows:", int((bg.risk_tier == "high").sum()), "of", len(bg))


if __name__ == "__main__":
    main()
