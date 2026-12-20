"""Sample, strand and read-quality checks for homopolymer candidates."""

import subprocess
from collections import defaultdict

import numpy as np
import pandas as pd
from hplib import (
    MIN_DEPTH,
    MIN_FIT_SAMPLES,
    STRANDS,
    measure_run,
    parse_cigar,
    samtools_cmd,
)

MIN_BACKGROUND_SITES = 30
MIN_STRAND_DEPTH = 20
QUALITY_GAP = 3.0
CLASSES = ("noise", "germline_heterozygous", "somatic", "unclassified")


def sample_scales(df):
    """Median relative discordance at other callable, non-carrier sites.

    Only inflate the null. Do not reward clean libraries with smaller p-values.
    """
    clean = df["discordant"].where((df.depth >= MIN_DEPTH) & ~df.carrier)
    peers = clean.groupby([df.group, df.hp_id])
    baseline = peers.transform("median")
    ratio = clean / baseline.where((baseline > 0) & (peers.transform("count") >= MIN_FIT_SAMPLES))
    scales = pd.Series(1.0, index=df.index)
    for _, part in ratio.groupby(df["sample"]):
        values = part.to_numpy()
        valid = np.isfinite(values)
        if valid.sum() < MIN_BACKGROUND_SITES:
            continue
        if valid.sum() == MIN_BACKGROUND_SITES:
            scales.loc[part.index[~valid]] = max(1, np.nanmedian(values))
            continue
        # Each column omits the corresponding target from its own background.
        others = np.broadcast_to(values[:, None], (len(part), len(part))).copy()
        np.fill_diagonal(others, np.nan)
        enough = valid.sum() - valid.astype(int) >= MIN_BACKGROUND_SITES
        scales.loc[part.index[enough]] = np.maximum(1, np.nanmedian(others[:, enough], axis=0))
    return scales


def check_strands(t, candidates):
    """Compare each strand to the same strand in independent peer libraries."""
    t["strand_excess"] = pd.Series(pd.NA, index=t.index, dtype="boolean")
    for strand in STRANDS:
        t[f"af_{strand}"] = t[f"alt_{strand}"] / t[f"depth_{strand}"].replace(0, np.nan)
        t[f"peer95_{strand}"] = np.nan
    for i in t.index[candidates]:
        r = t.loc[i]
        peers = t[
            (t.group == r.group)
            & (t.hp_id == r.hp_id)
            & (t.delta == r.delta)
            & (t["sample"] != r["sample"])
            & ~t.carrier
        ]
        passed = []
        for strand in STRANDS:
            depth = f"depth_{strand}"
            af = f"af_{strand}"
            rates = peers.loc[peers[depth] >= MIN_STRAND_DEPTH, af]
            if len(rates) >= MIN_FIT_SAMPLES and r[depth] >= MIN_STRAND_DEPTH:
                cutoff = rates.quantile(0.95)
                t.at[i, f"peer95_{strand}"] = cutoff
                passed.append(r[af] > cutoff)
        if len(passed) == 2 or not all(passed):
            t.at[i, "strand_excess"] = all(passed)


def sample_review(t):
    """Flag unusual candidate burdens and shared barcode signals before strand filtering."""
    summary = t.groupby(["group", "sample"]).agg(
        tested=("alt", "size"),
        median_scale=("sample_scale", "median"),
        candidates=("candidate", "sum"),
    )
    hits = t[t.candidate].copy()
    rate = summary.candidates / summary.tested
    groups = rate.groupby(level="group")
    upper = groups.transform("quantile", q=0.75)
    fence = upper + 3 * (upper - groups.transform("quantile", q=0.25))
    # A sporadic hit in a group with zero IQR should not flag an entire library.
    summary["high_burden"] = (rate > fence) & (summary.candidates >= 3)
    hits["barcode"] = hits["sample"].str.extract(r"^[BT]([0-9]+)$", expand=False)
    shared = hits.groupby(["barcode", "hp_id", "delta"]).group.transform("nunique") > 1
    matches = hits[shared].groupby(["group", "sample"]).size()
    summary["shared_barcode_hits"] = matches.reindex(summary.index, fill_value=0)
    summary["review"] = summary.high_burden | (summary.shared_barcode_hits >= 2)
    return summary


def read_quality(work, sample, run, delta, expected, min_mapq):
    """Compare mean Phred scores within strand, weighting by alternate support."""
    region = f"{run['chrom']}:{run['start'] + 1}-{run['end']}"
    cmd = samtools_cmd() + [
        "view",
        "-F",
        "0xB04",
        "-q",
        str(min_mapq),
        str(work / "bam" / f"{sample}.bam"),
        region,
    ]
    scores = defaultdict(list)
    n_alt = 0
    for line in subprocess.check_output(cmd, text=True).splitlines():
        f = line.split("\t")
        flag = int(f[1])
        if f[2] != run["chrom"] or flag & 0xB04 or int(f[4]) < min_mapq or f[9] == "*":
            continue
        status, length = measure_run(
            int(f[3]) - 1,
            parse_cigar(f[5]),
            f[9],
            run["start"],
            run["end"],
            run["base"],
            run["left_flank"],
            run["right_flank"],
        )
        if status != "ok":
            continue
        change = length - run["length"]
        n_alt += change == delta
        if change in (0, delta) and f[10] != "*":
            scores[flag & 16, change].append(sum(f[10].encode("ascii")) / len(f[10]) - 33)
    if n_alt != expected:
        raise ValueError(f"{sample} {region}: BAM and counts disagree. Rerun count and cohort.")
    gaps, weights = [], []
    for strand in (0, 16):
        ref, alt = scores[strand, 0], scores[strand, delta]
        if len(ref) < MIN_STRAND_DEPTH or not alt:
            return np.nan
        gaps.append(np.mean(ref) - np.mean(alt))
        weights.append(len(alt))
    return np.average(gaps, weights=weights)


def assign_classes(t, calls):
    """Abstain on weak or ambiguous signals. Preserve the detailed caller label."""
    observed = t.loc[t.alt > 0].join(calls[["label", "confidence", "evidence"]])
    observed["class"] = pd.Series(pd.NA, index=observed.index, dtype="string")
    observed.loc[observed.label == "germline_het", "class"] = "germline_heterozygous"
    observed.loc[observed.label == "likely_somatic", "class"] = "somatic"
    observed.loc[~observed.real, ["label", "confidence", "evidence"]] = [
        "unresolved",
        "low",
        "insufficient evidence for a class",
    ]
    observed["noise_reason"] = pd.Series(pd.NA, index=observed.index, dtype="string")
    incomplete = observed.candidate & observed.strand_ok & observed.strand_excess.isna()
    observed.loc[incomplete, "evidence"] = "insufficient strand background"
    for mask, code, reason in (
        (observed.p >= 0.05, "background", "compatible with adjusted background"),
        (observed.stutter, "stutter", "stutter of stronger allele"),
        (observed.candidate & ~observed.strand_ok, "strand_support", "failed strand support"),
        (
            observed.candidate & observed.strand_ok & ~observed.strand_excess,
            "strand_background",
            "at least one strand within peer background",
        ),
    ):
        selected = mask & ~observed.real
        observed.loc[selected, ["class", "label", "noise_reason", "evidence"]] = [
            "noise",
            "noise",
            code,
            reason,
        ]
    return observed
