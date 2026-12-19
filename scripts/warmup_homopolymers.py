#!/usr/bin/env python3
"""Warm-up: find and rank every homopolymer longer than 3 nt in the panel.

Uses only the Python standard library. All coordinates are hg19, 0-based,
half-open (BED convention).

Only bases inside an amplicon count. A run cut by an amplicon border is
trimmed to its part inside, and stays in the main results if that part still
has at least MIN_LEN bases. Every cut run is also listed, with its full
genomic length, in a separate outlier table.

Outputs, in --out:
  homopolymers_ranked.tsv    runs with >= MIN_LEN bases inside, longest first;
                             coordinates, length and flanks stop at the border
  homopolymers_outliers.tsv  all runs cut by a border, in the main table or not
  homopolymer_hotspots.bed   candidate +/-1 and +/-2 nt indels at the runs of
                             the main table, in REF/OBS/ANCHOR hotspot format
"""
import argparse
import gzip
import mmap
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MIN_LEN = 4
FLANK = 10  # bases of sequence context reported on each side
PAD = 100  # bases read around an amplicon so cut runs get their full length

MAIN_COLUMNS = [
    "rank", "chrom", "start", "end", "nucleotide", "length", "status",
    "edge_distance", "gene", "amplicon_id", "amplicon_start", "amplicon_end",
    "left_flank", "right_flank",
]
OUTLIER_COLUMNS = [
    "chrom", "full_start", "full_end", "nucleotide", "full_length",
    "length_in_amplicon", "cut_side", "in_main_table", "gene", "amplicon_id",
    "amplicon_start", "amplicon_end",
]


class Fasta:
    """Random access to a FASTA whose lines have equal width within a contig."""

    def __init__(self, path):
        self._handle = open(path, "rb")
        self._data = mmap.mmap(self._handle.fileno(), 0, access=mmap.ACCESS_READ)
        self._index = {}
        pos = self._data.find(b">")
        while pos >= 0:
            eol = self._data.find(b"\n", pos)
            name = self._data[pos + 1:eol].split()[0].decode()
            width = self._data.find(b"\n", eol + 1) - eol - 1
            self._index[name] = (eol + 1, width)
            pos = self._data.find(b">", eol)

    def fetch(self, chrom, start, end):
        offset, width = self._index[chrom]
        raw = self._data[offset + start + start // width:offset + end + end // width]
        seq = raw.replace(b"\n", b"").decode().upper()
        if len(seq) != end - start:
            raise ValueError(f"could not read {chrom}:{start}-{end}")
        return seq


def read_amplicons(path):
    amplicons = []
    with open(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith(("track", "#", "browser")):
                chrom, start, end, name = line.rstrip("\n").split("\t")[:4]
                amplicons.append((chrom, int(start), int(end), name))
    return amplicons


def read_genes(path):
    """Transcripts per chromosome from a UCSC genePred table."""
    genes = defaultdict(list)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            field = line.rstrip("\n").split("\t")
            genes[field[2]].append((int(field[4]), int(field[5]), field[12]))
    return genes


def gene_at(genes, chrom, start, end):
    names = {name for tx_start, tx_end, name in genes[chrom]
             if tx_start < end and tx_end > start}
    return ",".join(sorted(names)) or "."


def find_homopolymers(fasta, amplicons, genes):
    pattern = re.compile(r"([ACGT])\1{%d,}" % (MIN_LEN - 1))
    found = []
    for chrom, amp_start, amp_end, amplicon in amplicons:
        origin = amp_start - PAD
        window = fasta.fetch(chrom, origin, amp_end + PAD)
        for match in pattern.finditer(window):
            full_start, full_end = origin + match.start(), origin + match.end()
            start, end = max(full_start, amp_start), min(full_end, amp_end)
            if start >= end:
                continue
            cut = (full_start, full_end) != (start, end)
            left = window[max(start - FLANK, amp_start) - origin:start - origin]
            right = window[end - origin:min(end + FLANK, amp_end) - origin]
            found.append({
                "chrom": chrom, "start": start, "end": end,
                "nucleotide": match.group(1),
                "length": end - start,
                "status": "partial" if cut else "complete",
                # bases between the run and the nearest amplicon border
                "edge_distance": min(start - amp_start, amp_end - end),
                "gene": gene_at(genes, chrom, start, end),
                "amplicon_id": amplicon,
                "amplicon_start": amp_start, "amplicon_end": amp_end,
                "left_flank": left or ".", "right_flank": right or ".",
                # genome base before the run, required by the hotspot format
                "anchor": window[start - origin - 1],
                "full_start": full_start, "full_end": full_end,
                "full_length": full_end - full_start,
                "length_in_amplicon": end - start,
                "cut_side": "start" if full_start < amp_start else "end",
                "in_main_table": "yes" if end - start >= MIN_LEN else "no",
            })
    return found


def chrom_key(chrom):
    name = chrom.removeprefix("chr")
    return (0, int(name), "") if name.isdigit() else (1, 0, name)


def rank(runs):
    """Sort by length inside the amplicon; runs of equal length share a rank."""
    runs.sort(key=lambda r: (-r["length"],
                             chrom_key(r["chrom"]), r["start"]))
    lengths = sorted({r["length"] for r in runs}, reverse=True)
    for run in runs:
        run["rank"] = lengths.index(run["length"]) + 1
    return runs


def write_tsv(path, columns, runs):
    with open(path, "w") as out:
        out.write("\t".join(columns) + "\n")
        for run in runs:
            out.write("\t".join(str(run[c]) for c in columns) + "\n")


def write_hotspots(path, runs):
    ordered = sorted(runs, key=lambda r: (chrom_key(r["chrom"]), r["start"]))
    with open(path, "w") as out:
        out.write('track name="Homopolymer_HotSpots" '
                  'description="Candidate homopolymer indels" type=bedDetail\n')
        for run in ordered:
            base, length = run["nucleotide"], run["length"]
            name = f"HP_{run['chrom']}_{run['start']}_{base}{length}"
            for change in (-2, -1, 1, 2):
                allele = (f"REF={base * length};OBS={base * (length + change)};"
                          f"ANCHOR={run['anchor']}")
                out.write("\t".join([run["chrom"], str(run["start"]), str(run["end"]),
                                     name, allele, run["amplicon_id"]]) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--panel", type=Path,
                        default=ROOT / "data/OncoPanel_Hotspot_210_Designed.bed")
    parser.add_argument("--reference", type=Path, default=ROOT / "data/hg19.fasta")
    parser.add_argument("--genes", type=Path,
                        default=ROOT / "data/external/ncbiRefSeqSelect.txt.gz")
    parser.add_argument("--out", type=Path, default=ROOT / "results/warmup")
    args = parser.parse_args()

    amplicons = read_amplicons(args.panel)
    runs = find_homopolymers(Fasta(args.reference), amplicons, read_genes(args.genes))
    main_runs = rank([r for r in runs if r["length"] >= MIN_LEN])
    outliers = sorted((r for r in runs if r["status"] == "partial"),
                      key=lambda r: (-r["length"], chrom_key(r["chrom"]), r["start"]))

    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "homopolymers_ranked.tsv", MAIN_COLUMNS, main_runs)
    write_tsv(args.out / "homopolymers_outliers.tsv", OUTLIER_COLUMNS, outliers)
    write_hotspots(args.out / "homopolymer_hotspots.bed", main_runs)

    status = Counter(r["status"] for r in main_runs)
    print(f"amplicons: {len(amplicons)}")
    print(f"homopolymers: {len(main_runs)} "
          f"({status['complete']} complete, {status['partial']} partial)")
    print(f"outliers cut by a border: {len(outliers)} "
          f"({sum(r['in_main_table'] == 'no' for r in outliers)} not in the main table)")
    print("by length inside the amplicon:",
          dict(sorted(Counter(r["length"] for r in main_runs).items())))
    print("by nucleotide:", dict(Counter(r["nucleotide"] for r in main_runs)))
    print("complete but touching an amplicon border:",
          sum(r["edge_distance"] == 0 and r["status"] == "complete" for r in main_runs))
    print("without gene:", sum(r["gene"] == "." for r in main_runs))


if __name__ == "__main__":
    main()
