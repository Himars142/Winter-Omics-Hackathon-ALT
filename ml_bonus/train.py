#!/usr/bin/env python3
"""
phase 2 - models and validation for the homopolymer noise bonus.

model a (site): one row per homopolymer, target = site noise (logit, centred per group,
                averaged over blood and tumour).
model b (strand): one row per homopolymer x read strand. ion torrent reads are single-end,
                so each strand reads the run in its own direction - features are re-oriented
                to the read: base as read, context before/after the run in read order,
                distance from the read start.

each model is compared with a length and base baseline under grouped cv (by amplicon and by gene),
with group-bootstrap 95% ci and a shuffled-label negative control.

usage:
  python train.py --dataset ~/Desktop/ml-private/ml_work/dataset.tsv --outdir ~/Desktop/ml-private/ml_work/phase2
"""
import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import GroupKFold

warnings.filterwarnings("ignore", category=UserWarning)

SEED = 42
COMP = str.maketrans("ACGT", "TGCA")
BASES = "ACGT"


def revcomp(s):
    return s.translate(COMP)[::-1]


def logit(p):
    return np.log(p / (1 - p))


# ---------------------------------------------------------------- feature sets

SITE_NUM = ["run_len", "is_AT", "up_interrupted", "dn_interrupted", "up_same_class",
            "dn_same_class", "gc_flank10", "gc_up10", "gc_dn10", "entropy_flank",
            "max_other_run", "n_runs3_flank", "dinuc_repeat", "dist_amp_start", "dist_amp_end",
            "min_dist_edge", "rel_pos", "amp_len", "dist_nearest_hp4", "n_hp4_in_amp"]
SITE_CAT = ["base", "up1", "dn1", "pool"]

STRAND_NUM = ["run_len", "is_AT", "pre_interrupted", "post_interrupted", "pre_same_class",
              "post_same_class", "gc_pre10", "gc_post10", "entropy_flank", "max_other_run",
              "n_runs3_flank", "dinuc_repeat", "dist_read_start", "dist_read_end", "rel_pos_read",
              "amp_len", "dist_nearest_hp4", "n_hp4_in_amp", "is_reverse"]
STRAND_CAT = ["base_read", "pre1", "post1", "pre2", "post2", "pool"]


def gc(s):
    return (s.count("G") + s.count("C")) / max(1, len(s))


def strand_table(ds, flanks):
    """site x strand rows with features in read orientation"""
    rows = []
    for r in ds.merge(flanks, on="hp_id").itertuples():
        up, dn, b = r.left_flank.upper(), r.right_flank.upper(), r.base
        for strand in ("fwd", "rev"):
            if strand == "fwd":
                pre, post, base, d_start, d_end = up, dn, b, r.dist_amp_start, r.dist_amp_end
            else:
                # reverse reads see the complement, and the right flank comes first
                pre, post = revcomp(dn), revcomp(up)
                base, d_start, d_end = b.translate(COMP), r.dist_amp_end, r.dist_amp_start
            y = np.nanmean([getattr(r, f"ys_{strand}_blood"), getattr(r, f"ys_{strand}_tumor")])
            rows.append({
                "hp_id": r.hp_id, "amplicon_id": r.amplicon_id, "gene": r.gene,
                "strand": strand, "is_reverse": int(strand == "rev"),
                "run_len": r.run_len, "is_AT": r.is_AT, "base_read": base,
                "pre1": pre[-1], "post1": post[0], "pre2": pre[-2:], "post2": post[:2],
                "pre_interrupted": int(pre[-2] == base), "post_interrupted": int(post[1] == base),
                "pre_same_class": int((pre[-1] in "AT") == (base in "AT")),
                "post_same_class": int((post[0] in "AT") == (base in "AT")),
                "gc_pre10": gc(pre), "gc_post10": gc(post),
                "entropy_flank": r.entropy_flank, "max_other_run": r.max_other_run,
                "n_runs3_flank": r.n_runs3_flank, "dinuc_repeat": r.dinuc_repeat,
                "dist_read_start": d_start, "dist_read_end": d_end,
                "rel_pos_read": (d_start + r.run_len / 2) / r.amp_len,
                "amp_len": r.amp_len, "dist_nearest_hp4": r.dist_nearest_hp4,
                "n_hp4_in_amp": r.n_hp4_in_amp, "pool": r.pool,
                "rate_blood": getattr(r, f"rate_{strand}_blood", np.nan),
                "rate_tumor": getattr(r, f"rate_{strand}_tumor", np.nan),
                "y": y, "weight": r.weight / 2,
            })
    return pd.DataFrame(rows)


def add_strand_targets(ds):
    """per-strand logit rates centred per group and strand"""
    for g in ("blood", "tumor"):
        for s in ("fwd", "rev"):
            y = logit(ds[f"rate_{s}_{g}"])
            ds[f"ys_{s}_{g}"] = y - y.median()
    return ds


# ---------------------------------------------------------------- models

def design(train, test, num, cat):
    """one-hot categories fitted on train only, z-scored numerics"""
    both = pd.concat([train[num + cat], test[num + cat]], keys=["tr", "te"])
    both = pd.get_dummies(both, columns=cat, dtype=float)
    tr, te = both.loc["tr"], both.loc["te"]
    keep = tr.columns[tr.std() > 0]
    tr, te = tr[keep], te[keep]
    mu, sd = tr.mean(), tr.std()
    return (tr - mu) / sd, (te - mu) / sd, list(keep)


def fit_ridge(tr, te, num, cat, alpha=10.0):
    Xtr, Xte, _ = design(tr, te, num, cat)
    m = Ridge(alpha=alpha).fit(Xtr, tr["y"], sample_weight=tr["weight"])
    return m.predict(Xte)


def make_lgbm(cols):
    import lightgbm as lgb
    mono = [1 if c == "run_len" else 0 for c in cols]  # a longer run is never less noisy
    return lgb.LGBMRegressor(
        n_estimators=300, learning_rate=0.03, num_leaves=6, max_depth=3,
        min_child_samples=15, subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
        reg_lambda=5.0, monotone_constraints=mono, random_state=SEED, verbose=-1, n_jobs=1)


def fit_lgbm(tr, te, num, cat):
    Xtr, Xte, cols = design(tr, te, num, cat)
    m = make_lgbm(cols).fit(Xtr, tr["y"], sample_weight=tr["weight"])
    return m.predict(Xte)


def fit_len_only(tr, te, key):
    """median target per (run_len, key) - the bar every model must clear"""
    tab = tr.groupby(["run_len", key])["y"].median()
    by_len = tr.groupby("run_len")["y"].median()
    out = []
    for r in te.itertuples():
        k = (r.run_len, getattr(r, key))
        if k in tab.index:
            out.append(tab[k])
        else:
            nearest = by_len.index[np.argmin(np.abs(by_len.index - r.run_len))]
            out.append(by_len[nearest])
    return np.array(out)


def fold_targets(data, train_idx):
    """Use only sites in the training fold to centre each group and orientation."""
    rates = logit(data[["rate_blood", "rate_tumor"]])
    train = rates.iloc[train_idx]
    if "strand" in data:
        centres = train.groupby(data.iloc[train_idx]["strand"]).median()
        offsets = centres.loc[data["strand"]].set_axis(data.index)
    else:
        offsets = train.median()
    y = (rates - offsets).mean(axis=1)
    if not np.isfinite(y).all():
        raise ValueError("Missing target or training reference in a validation fold")
    return y.to_numpy()


def folds(data, group_col, n_splits=5):
    gkf = GroupKFold(n_splits=min(n_splits, data[group_col].nunique()))
    for tr, te in gkf.split(data, groups=data[group_col]):
        y = fold_targets(data, tr)
        yield data.iloc[tr].assign(y=y[tr]), data.iloc[te].assign(y=y[te]), te


def grouped_oof(data, group_col, num, cat, base_key, n_splits=5):
    oof = {k: np.zeros(len(data)) for k in ("len_only", "ridge", "lgbm")}
    target = np.empty(len(data))
    for a, b, te in folds(data, group_col, n_splits):
        target[te] = b["y"]
        oof["len_only"][te] = fit_len_only(a, b, base_key)
        oof["ridge"][te] = fit_ridge(a, b, num, cat)
        oof["lgbm"][te] = fit_lgbm(a, b, num, cat)
    return oof, target


def boot_ci(y, pred, groups, n=1000, seed=SEED, comparator=None):
    """95% ci of spearman, resampling whole groups"""
    rng = np.random.default_rng(seed)
    idx_by_g = pd.Series(range(len(groups))).groupby(np.asarray(groups)).indices
    keys = list(idx_by_g)
    vals = []
    for _ in range(n):
        pick = rng.choice(len(keys), size=len(keys), replace=True)
        idx = np.concatenate([idx_by_g[keys[i]] for i in pick])
        value = spearmanr(y[idx], pred[idx]).correlation
        if comparator is not None:
            value -= spearmanr(y[idx], comparator[idx]).correlation
        vals.append(value)
    return [round(float(np.nanpercentile(vals, 2.5)), 3), round(float(np.nanpercentile(vals, 97.5)), 3)]


def within_len_rho(y, pred, run_len):
    """spearman inside run length 4 - shows context signal beyond length"""
    m = run_len == 4
    return float(spearmanr(y[m], pred[m]).correlation)


def evaluate(data, oof, group_col):
    y, rl = data["y"].values, data["run_len"].values
    res = {}
    for name, p in oof.items():
        res[name] = {
            "spearman": round(float(spearmanr(y, p).correlation), 3),
            "spearman_ci95": boot_ci(y, p, data[group_col].values),
            "spearman_len4": round(within_len_rho(y, p, rl), 3),
            "mae_logit": round(float(mean_absolute_error(y, p)), 3),
        }
    res["lgbm"]["delta_vs_baseline_ci95"] = boot_ci(
        y, oof["lgbm"], data[group_col].values, comparator=oof["len_only"])
    return res


def shuffled_control(data, group_col, num, cat, n_rep=20):
    """Shuffle only training labels within length, then evaluate LightGBM on untouched folds."""
    rng = np.random.default_rng(SEED)
    y = np.empty(len(data))
    predictions = np.empty((n_rep, len(data)))
    for a, b, te in folds(data, group_col):
        y[te] = b["y"]
        for p in predictions:
            shuffled = a.groupby("run_len")["y"].transform(lambda s: rng.permutation(s.values))
            p[te] = fit_lgbm(a.assign(y=shuffled), b, num, cat)
    vals = [within_len_rho(y, p, data["run_len"].values) for p in predictions]
    return {"model": "lgbm", "repeats": n_rep, "len4_spearman_mean": round(float(np.mean(vals)), 3),
            "len4_spearman_p95": round(float(np.percentile(vals, 95)), 3)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--hp", help="main.tsv with flanks (defaults next to private results)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    ds = pd.read_csv(a.dataset, sep="\t")
    ds = ds[ds["y"].notna()].reset_index(drop=True)
    hp_path = a.hp or os.path.join(os.path.dirname(os.path.dirname(a.dataset)),
                                   "results/homopolymers/main.tsv")
    flanks = pd.read_csv(hp_path, sep="\t")[["hp_id", "left_flank", "right_flank"]]

    report = {"n_sites": len(ds), "n_amplicons": int(ds["amplicon_id"].nunique()),
              "n_genes": int(ds["gene"].nunique())}

    # ---- model a: site level
    report["site"] = {}
    oof_site = None
    for gcol in ("amplicon_id", "gene"):
        oof, target = grouped_oof(ds, gcol, SITE_NUM, SITE_CAT, "base_pair")
        report["site"][gcol] = evaluate(ds.assign(y=target), oof, gcol)
        if gcol == "amplicon_id":
            oof_site = oof
            site_target = target
    report["site"]["shuffled_control"] = shuffled_control(ds, "amplicon_id", SITE_NUM, SITE_CAT)

    # ---- model b: site x strand
    ds = add_strand_targets(ds)
    st = strand_table(ds, flanks)
    st = st[st["y"].notna()].reset_index(drop=True)
    report["n_strand_rows"] = len(st)
    report["strand"] = {}
    oof_strand = None
    for gcol in ("amplicon_id", "gene"):
        oof, target = grouped_oof(st, gcol, STRAND_NUM, STRAND_CAT, "base_read")
        report["strand"][gcol] = evaluate(st.assign(y=target), oof, gcol)
        if gcol == "amplicon_id":
            oof_strand = oof
            strand_target = target
    report["strand"]["shuffled_control"] = shuffled_control(st, "amplicon_id", STRAND_NUM, STRAND_CAT)

    # fair comparison: the site model gives both strands the same value
    site_pred = dict(zip(ds["hp_id"], oof_site["lgbm"]))
    p_site_on_strand = st["hp_id"].map(site_pred).values
    report["strand"]["site_model_on_strand_target"] = {
        "spearman": round(float(spearmanr(strand_target, p_site_on_strand).correlation), 3),
        "spearman_ci95": boot_ci(strand_target, p_site_on_strand, st["amplicon_id"].values),
        "strand_minus_site_ci95": boot_ci(strand_target, oof_strand["lgbm"],
                                           st["amplicon_id"].values, comparator=p_site_on_strand),
    }

    ds.assign(y=site_target, **{f"oof_{k}": v for k, v in oof_site.items()}).to_csv(
        f"{a.outdir}/oof_site.tsv", sep="\t", index=False)
    st.assign(y=strand_target, **{f"oof_{k}": v for k, v in oof_strand.items()}).to_csv(
        f"{a.outdir}/oof_strand.tsv", sep="\t", index=False)
    json.dump(report, open(f"{a.outdir}/cv_report.json", "w"), indent=2)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
