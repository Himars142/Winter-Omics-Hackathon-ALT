"""Step 01 (warm-up): homopolymers > 3 nt of the panel + Deliverable A.

Every run of >= 4 identical bases that overlaps an amplicon is taken with its
full genomic coordinates, de-duplicated (amplicons overlap), and assigned to:

  main.tsv             at least one amplicon contains the run AND >= FLANK_K
                       bases on both sides -> its length can be measured
  edge_exceptions.tsv  every other run, with the reason:
                       cut_by_amplicon_edge  run continues beyond the amplicon
                       too_close_to_edge     run fits, but no room for the flanks
                       (reads end at the amplicon edge: length not measurable)

Deliverable A (Homopolymer_Hotspots.bed) lists -2/-1/+1/+2 nt alleles of every
main run in the Ion Torrent bedDetail format of Homopolymer_Hotspots_Example.bed.
"""

import argparse
import re
from collections import Counter, defaultdict
from pathlib import Path

from hplib import (
    DELTAS,
    FLANK_K,
    MIN_RUN,
    Fasta,
    allele_strings,
    chrom_key,
    env_path,
    hp_id,
    read_bed,
)

FLANK_REPORTED = 10  # flank bases written to the tables
PAD = 100  # bases read around an amplicon so border runs are complete
MAIN_COLUMNS = [
    "rank",
    "hp_id",
    "chrom",
    "start",
    "end",
    "base",
    "length",
    "gene",
    "amplicon_id",
    "edge_distance",
    "left_flank",
    "right_flank",
]
EDGE_COLUMNS = [
    "hp_id",
    "chrom",
    "start",
    "end",
    "base",
    "length",
    "length_in_amplicon",
    "reason",
    "gene",
    "amplicon_id",
    "left_flank",
    "right_flank",
]


def amplicon_genes(amplicons, hotspots):
    """Gene of an amplicon = gene(s) of the CHPv2 rows inside it.

    CHPv2 names its amplicons CHP2_<GENE>_<n>, so no external annotation is
    needed. Amplicons without a hotspot get the gene of the nearest CHPv2 row
    within 50 kb, marked with '~' to indicate an inferred assignment;
    otherwise '.'.
    """
    by_chrom = defaultdict(list)
    for row in hotspots:
        if len(row) >= 6:
            parts = row[5].split("_")
            by_chrom[row[0]].append((int(row[1]), int(row[2]), "_".join(parts[1:-1])))
    genes = {}
    for chrom, start, end, name in amplicons:
        inside = {g for s, e, g in by_chrom[chrom] if s < end and e > start}
        if inside:
            genes[name] = "/".join(sorted(inside))
            continue
        near = min(
            ((max(s - end, start - e, 0), g) for s, e, g in by_chrom[chrom]), default=(None, None)
        )
        genes[name] = "~" + near[1] if near[0] is not None and near[0] <= 50_000 else "."
    return genes


def find_runs(fasta, amplicons):
    """{(chrom, start, end): run} with the list of amplicons touching each run."""
    pattern = re.compile(rf"([ACGT])\1{{{MIN_RUN - 1},}}")
    runs = {}
    for chrom, a_start, a_end, name in amplicons:
        origin = max(a_start - PAD, 0)
        window = fasta.fetch(chrom, origin, a_end + PAD)
        for m in pattern.finditer(window):
            start, end = origin + m.start(), origin + m.end()
            if end <= a_start or start >= a_end:
                continue
            run = runs.setdefault(
                (chrom, start, end),
                {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "base": m.group(1),
                    "length": end - start,
                    "left_flank": fasta.fetch(chrom, start - FLANK_REPORTED, start),
                    "right_flank": fasta.fetch(chrom, end, end + FLANK_REPORTED),
                    "amplicons": [],
                },
            )
            run["amplicons"].append((name, a_start, a_end))
    return list(runs.values())


def classify(runs, genes):
    main, edge = [], []
    for run in runs:
        run["hp_id"] = hp_id(run["chrom"], run["start"], run["base"], run["length"])
        # distance of the run to the amplicon border, best amplicon first
        dist = {name: min(run["start"] - s, e - run["end"]) for name, s, e in run["amplicons"]}
        usable = [n for n, d in dist.items() if d >= FLANK_K]
        names = usable or list(dist)
        run["amplicon_id"] = ";".join(names)
        run["gene"] = ";".join(sorted({genes[n] for n in names}))
        run["edge_distance"] = max(dist.values())
        if usable:
            main.append(run)
            continue
        run["reason"] = "too_close_to_edge" if run["edge_distance"] >= 0 else "cut_by_amplicon_edge"
        run["length_in_amplicon"] = max(
            min(run["end"], e) - max(run["start"], s) for _, s, e in run["amplicons"]
        )
        edge.append(run)

    def order(run):
        return -run["length"], chrom_key(run["chrom"]), run["start"]

    main.sort(key=order)
    edge.sort(key=order)
    lengths = sorted({r["length"] for r in main}, reverse=True)
    for run in main:
        run["rank"] = lengths.index(run["length"]) + 1
    return main, edge


def write_tsv(path, rows, columns):
    with open(path, "w", newline="\n") as out:
        out.write("\t".join(columns) + "\n")
        out.writelines("\t".join(str(row[c]) for c in columns) + "\n" for row in rows)


def write_deliverable_a(path, runs):
    """Ion Torrent bedDetail: 6 columns, track line as in the example file."""
    with open(path, "w", newline="\n") as out:
        out.write(
            'track name="Homopolymer_HotSpots" '
            'description="Homopolymer_length_variants" type=bedDetail\n'
        )
        for run in sorted(runs, key=lambda r: (chrom_key(r["chrom"]), r["start"])):
            gene = re.split(r"[;/]", run["gene"])[0].lstrip("~")
            label = f"{gene if gene != '.' else 'NA'}_{run['amplicon_id'].split(';')[0]}"
            for delta in DELTAS:
                ref, obs = allele_strings(run["base"], run["length"], delta)
                # ANCHOR = reference base immediately before the run
                out.write(
                    "\t".join(
                        [
                            run["chrom"],
                            str(run["start"]),
                            str(run["end"]),
                            run["hp_id"],
                            f"REF={ref};OBS={obs};ANCHOR={run['left_flank'][-1]}",
                            label,
                        ]
                    )
                    + "\n"
                )


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    work = env_path("WORK_DIR", "work")
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--panel", type=Path, default=work / "ref/panel.bed")
    ap.add_argument("--hotspots", type=Path, default=work / "ref/hotspots.bed")
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    args = ap.parse_args()

    amplicons = [(f[0], int(f[1]), int(f[2]), f[3]) for f in read_bed(args.panel)]
    genes = amplicon_genes(amplicons, list(read_bed(args.hotspots)))
    with Fasta(args.reference) as reference:
        main_runs, edge_runs = classify(find_runs(reference, amplicons), genes)

    hp_dir = args.results / "homopolymers"
    out_dir = args.results / "deliverables"
    hp_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(hp_dir / "main.tsv", main_runs, MAIN_COLUMNS)
    write_tsv(hp_dir / "edge_exceptions.tsv", edge_runs, EDGE_COLUMNS)
    write_deliverable_a(out_dir / "Homopolymer_Hotspots.bed", main_runs)

    print(
        f"amplicons: {len(amplicons)}; main homopolymers: {len(main_runs)}; "
        f"edge exceptions: {dict(Counter(r['reason'] for r in edge_runs))}"
    )
    print("main by length:", dict(sorted(Counter(r["length"] for r in main_runs).items())))
    print("main by base:", dict(sorted(Counter(r["base"] for r in main_runs).items())))


if __name__ == "__main__":
    main()
