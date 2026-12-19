#!/usr/bin/env python3
"""Step 03: is the panel BED insert-only, and do reads still contain primers?

For reads of a few samples per group, compare the 5' end of each read with the
border of its amplicon (best overlap). Offset > 0 = read starts inside:

  median offset ~  0  -> reads are trimmed to the insert and the BED is the insert
  median offset <= -10 -> reads still contain the primer (BED is insert-only)
  median offset >= +10 -> the BED is wider than the reads (BED contains primers)

Soft-clipped 5'/3' ends (sequence that does not map) reveal technical sequence
such as adapters. Output is pooled over samples: nothing per patient.
"""
import argparse
import csv
import os
import subprocess
import sys
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
from statistics import median

from hplib import DEFAULT_MAPQ, env_path, parse_cigar, ref_end_of, samtools_cmd

CLIP = 5        # soft clip of >= 5 nt counts as technical/poorly mapping end
NEAR = 3        # "at the border" = within 3 nt


def load_panel(path):
    by_chrom = defaultdict(list)
    for line in open(path):
        if line.strip() and not line.startswith(("track", "#", "browser")):
            chrom, start, end, name = line.rstrip("\n").split("\t")[:4]
            by_chrom[chrom].append((int(start), int(end), name))
    for items in by_chrom.values():
        items.sort()
    return by_chrom


def best_amplicon(items, start, end):
    """Amplicon with the largest overlap (amplicons are < 1 kb)."""
    best, size = None, 0
    i = bisect_left(items, (start - 1000,))
    while i < len(items) and items[i][0] < end:
        overlap = min(end, items[i][1]) - max(start, items[i][0])
        if overlap > size:
            best, size = items[i], overlap
        i += 1
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    work = env_path("WORK_DIR", "work")
    ap.add_argument("--work", type=Path, default=work)
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    ap.add_argument("--samples-per-group", type=int, default=5)
    ap.add_argument("--min-mapq", type=int, default=int(os.getenv("MIN_MAPQ", DEFAULT_MAPQ)))
    args = ap.parse_args()

    panel_bed = args.work / "ref/panel.bed"
    panel = load_panel(panel_bed)
    chosen, seen = [], defaultdict(int)
    for row in csv.DictReader(open(args.work / "samples.tsv"), delimiter="\t"):
        if seen[row["group"]] < args.samples_per_group:
            seen[row["group"]] += 1
            chosen.append(row)

    # (group, amplicon) -> lists; pooled over the chosen samples
    data = defaultdict(lambda: {"off5": [], "clip5": 0, "clip3": 0, "n": 0})
    for row in chosen:
        cmd = samtools_cmd() + ["view", "-F", "0xB04", "-q", str(args.min_mapq),
                                "-M", "-L", str(panel_bed),
                                str(args.work / "bam" / f"{row['sample']}.bam")]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                f = line.split("\t", 10)
                ops = parse_cigar(f[5])
                start = int(f[3]) - 1
                end = ref_end_of(start, ops)
                amp = best_amplicon(panel.get(f[2], []), start, end)
                if amp is None:
                    continue
                lead = ops[0][0] if ops[0][1] == "S" else 0
                tail = ops[-1][0] if ops[-1][1] == "S" else 0
                d = data[row["group"], amp[2]]
                if int(f[1]) & 16:
                    off5, clip5, clip3 = amp[1] - end, tail, lead
                else:
                    off5, clip5, clip3 = start - amp[0], lead, tail
                d["n"] += 1
                d["off5"].append(off5)
                d["clip5"] += clip5 >= CLIP
                d["clip3"] += clip3 >= CLIP
        if proc.returncode:
            sys.exit(f"samtools view failed for {row['sample']}")

    qc = args.results / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    pooled = defaultdict(lambda: [0, 0, 0, 0, 0, []])
    with open(qc / "primer_check_amplicons.tsv", "w", newline="\n") as out:
        out.write("group\tamplicon_id\tn_reads\tmedian_5p_offset\tfrac_at_border\t"
                  "frac_beyond_border\tfrac_5p_softclip\tfrac_3p_softclip\n")
        for (group, name), d in sorted(data.items()):
            at = sum(abs(x) <= NEAR for x in d["off5"])
            beyond = sum(x < -NEAR for x in d["off5"])
            med = median(d["off5"])
            n = d["n"]
            out.write(f"{group}\t{name}\t{n}\t{med:g}\t{at / n:.3f}\t{beyond / n:.3f}\t"
                      f"{d['clip5'] / n:.3f}\t{d['clip3'] / n:.3f}\n")
            p = pooled[group]
            for i, v in enumerate((n, at, beyond, d["clip5"], d["clip3"])):
                p[i] += v
            p[5].append(med)
    lines = [f"samples used: {dict(seen)}"]
    for group, (n, at, beyond, c5, c3, medians) in sorted(pooled.items()):
        med = median(medians)
        verdict = ("reads trimmed to the insert; BED is insert-only" if abs(med) < 10
                   else "reads still contain primers; BED is insert-only" if med <= -10
                   else "BED is wider than the reads: it probably contains primers")
        lines.append(
            f"{group}: {n} reads, median 5' offset over amplicons {med:g} nt, "
            f"{at / n:.1%} start at the border (+/-{NEAR}), {beyond / n:.1%} beyond it, "
            f"soft clip >= {CLIP} nt: 5' {c5 / n:.1%}, 3' {c3 / n:.1%} -> {verdict}")
    if not pooled:
        lines.append("NO READS on the panel: check the alignment")
    text = "\n".join(lines) + "\n"
    (qc / "primer_check.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
