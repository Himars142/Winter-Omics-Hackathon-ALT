"""Optional check: why do some libraries have so many candidates?

Run after step `call`. Three questions, all answered in results/qc/library_check.txt:

1. Do blood and tumour libraries with the same barcode number share their errors?
2. Are the candidates of a reviewed tumour also high in the blood library with its number?
3. Do low depth, read quality or indel rate set the reviewed libraries apart?

Blood and tumour samples are different people. If a blood and a tumour library with
the same IonXpress number deviate from their own groups at the same sites, this suggests
a shared technical effect. The correlation alone cannot identify its cause.

For each homopolymer, strand and single-base change we take the log error rate of a
library minus the median of its group, then correlate these deviations between every
blood and every tumour library. Labels are permuted to obtain a p-value. Carrier-like
samples are left out. Only samples with calls or under review are named in the output.
"""

import argparse
import csv
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from hplib import (
    BINS,
    MIN_DEPTH,
    STRANDS,
    bin_of,
    env_path,
    load_counts,
    mark_carriers,
    samtools_cmd,
)
from scipy.stats import spearmanr

MIN_STRAND_READS = 50
MIN_SHARED = 300  # site x strand x change values shared by a pair
PERMUTATIONS = 20_000
READ_FRACTION = "7.1"  # samtools -s: seed 7, 10% of the reads


def deviations(df):
    """Rows: site x strand x change. Columns: samples. Values: log rate - group median."""
    parts = []
    for strand in STRANDS:
        depth = df[[f"{strand}_{b}" for b in BINS]].sum(axis=1)
        for b in ("m1", "p1"):
            rate = np.log((df[f"{strand}_{b}"] + 0.5) / (depth + 1)).where(
                depth >= MIN_STRAND_READS
            )
            parts.append(
                pd.DataFrame(
                    {
                        "sample": df["sample"],
                        "group": df["group"],
                        "key": df["hp_id"] + strand + b,
                        "v": rate,
                    }
                )
            )
    x = pd.concat(parts).dropna()
    x["v"] -= x.groupby(["group", "key"])["v"].transform("median")
    return x.pivot_table(index="key", columns="sample", values="v")


def permutation_p(c, rows, cols, rng):
    observed = np.median(c[rows, cols])
    null = [np.median(c[rows, rng.permutation(cols)]) for _ in range(PERMUTATIONS)]
    return observed, (1 + sum(n >= observed for n in null)) / (PERMUTATIONS + 1)


def read_errors(work, sample):
    """Mean base quality and errors per 100 read bases in 10% of the on-panel reads."""
    cmd = samtools_cmd() + [
        "view",
        "-F",
        "0xB04",
        "-q",
        "20",
        "-s",
        READ_FRACTION,
        "-M",
        "-L",
        str(work / "ref/panel.bed"),
        str(work / "bam" / f"{sample}.bam"),
    ]
    bases = quality = insertions = deletions = mismatches = 0
    for line in subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines():
        f = line.split("\t")
        bases += len(f[9])
        quality += sum(f[10].encode("ascii")) - 33 * len(f[10])
        gaps = [(int(n), op) for n, op in re.findall(r"(\d+)([ID])", f[5])]
        insertions += sum(op == "I" for _, op in gaps)
        deletions += sum(op == "D" for _, op in gaps)
        nm = next(int(x[5:]) for x in f[11:] if x.startswith("NM:i:"))
        mismatches += nm - sum(n for n, _ in gaps)
    return {
        "sample": sample,
        "quality": quality / bases,
        "insertions": 100 * insertions / bases,
        "deletions": 100 * deletions / bases,
        "mismatches": 100 * mismatches / bases,
    }


def candidate_overlap(args, counts):
    """Rank of the blood library with the same number at every tumour candidate allele."""
    o = pd.read_csv(args.work / "calls/observed_alleles.tsv", sep="\t", low_memory=False)
    o = o[(o["group"] == "tumor") & o["candidate"].astype(bool)]
    lines = []
    blood = counts[(counts["group"] == "blood") & (counts["depth"] >= MIN_DEPTH)]
    for sample, part in o.groupby("sample"):
        kept = part["real"].astype(bool)
        if not kept.any():
            continue
        partner, ranks = "B" + sample[1:], []
        for row in part.itertuples():
            site = blood[blood["hp_id"] == row.hp_id].set_index("sample")
            af = site[f"n_{BINS[bin_of(row.delta)]}"] / site["depth"]
            if partner not in af.index:
                continue
            ranks.append(int(af.rank(ascending=False, method="min")[partner]))
            if row.real:
                lines.append(
                    f"  {sample} {row.hp_id} {row.delta:+d}: {100 * row.af:.1f}%; {partner} "
                    f"{100 * af[partner]:.1f}%, rank {ranks[-1]} of {len(af)} blood samples "
                    f"(median {100 * af.median():.1f}%)"
                )
        lines.append(
            f"  {sample}: {partner} ranks first at {sum(r == 1 for r in ranks)} and in the top "
            f"three at {sum(r <= 3 for r in ranks)} of {len(ranks)} comparable candidate alleles"
        )
    return lines


def library_quality(args):
    with open(args.work / "samples.tsv") as handle:
        samples = [r["sample"] for r in csv.DictReader(handle, delimiter="\t")]
    with ThreadPoolExecutor(4) as pool:
        q = pd.DataFrame(pool.map(lambda s: read_errors(args.work, s), samples))
    s = pd.read_csv(args.work / "calls/sample_summary.tsv", sep="\t")
    q = q.merge(s[["sample", "group", "candidates", "review"]], on="sample").merge(
        pd.read_csv(args.work / "sample_qc.tsv", sep="\t")[["sample", "median_depth"]], on="sample"
    )
    lines = []
    for group, part in q.groupby("group"):
        rho, p = spearmanr(part["median_depth"], part["candidates"])
        lines.append(
            f"  {group}: depth against number of candidates, Spearman rho = {rho:.2f}, p = {p:.2g}"
        )
        for row in part[part["review"].astype(bool)].itertuples():
            values = [
                f"{c} {getattr(row, c):.3g} (median {part[c].median():.3g}, rank "
                f"{int(part[c].rank(ascending=False, method='min')[row.Index])} of {len(part)})"
                for c in ("median_depth", "quality", "insertions", "deletions", "mismatches")
            ]
            lines.append(f"  {row.sample}: " + "; ".join(values))
    return lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    counts = load_counts(args.work)
    df = counts[(counts["depth"] >= MIN_DEPTH) & ~mark_carriers(counts)]
    m = deviations(df)
    blood = [s for s in m if s.startswith("B")]
    tumor = [s for s in m if s.startswith("T")]
    corr = m.corr(min_periods=MIN_SHARED).loc[blood, tumor]
    c = corr.to_numpy()
    pairs = [(b, "T" + b[1:]) for b in blood if "T" + b[1:] in tumor]
    rows = np.array([blood.index(b) for b, _ in pairs])
    cols = np.array([tumor.index(t) for _, t in pairs])
    other = np.ones(c.shape, bool)
    other[rows, cols] = False
    rng = np.random.default_rng(1)
    r, p = permutation_p(c, rows, cols, rng)
    first = sum(corr.loc[b].idxmax() == t for b, t in pairs)
    lines = [
        f"pairs with the same barcode number: {len(pairs)}; other blood-tumour pairs: {other.sum()}",
        (
            f"median correlation: same number {r:.3f}, other pairs {np.median(c[other]):.3f}, "
            f"permutation p = {p:.2g}"
        ),
        f"positive correlation in {int((c[rows, cols] > 0).sum())} of {len(pairs)} same-number pairs",
        (
            f"the same number is the best match among {len(tumor)} tumours for {first} of "
            f"{len(pairs)} blood samples (expected by chance: {len(pairs) / len(tumor):.1f})"
        ),
    ]
    top = max(range(len(pairs)), key=lambda i: c[rows[i], cols[i]])
    b, t = pairs[top]
    rest = np.delete(np.arange(len(pairs)), top)
    r2, p2 = permutation_p(c, rows[rest], cols[rest], rng)
    lines += [
        (
            f"strongest pair: {b}-{t}, r = {c[rows[top], cols[top]]:.3f}; largest r of {t} with "
            f"another blood sample: {corr[t].drop(b).max():.3f}; largest r of any other pair: "
            f"{np.max(np.delete(c.ravel(), rows[top] * c.shape[1] + cols[top])):.3f}"
        ),
        f"without {b}-{t}: median correlation {r2:.3f}, permutation p = {p2:.2g}",
    ]
    lines = (
        ["1. Shared errors by barcode number"]
        + ["  " + x for x in lines]
        + ["", "2. Tumour candidates in the blood library with the same number"]
        + candidate_overlap(args, counts)
        + ["", "3. Library quality (errors per 100 read bases)"]
        + library_quality(args)
    )
    text = "\n".join(lines) + "\n"
    (args.results / "qc").mkdir(parents=True, exist_ok=True)
    (args.results / "qc/library_check.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
