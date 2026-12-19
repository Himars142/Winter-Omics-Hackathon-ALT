#!/usr/bin/env python3
"""Step 00: harmonise chromosome names and build the sample sheet.

  * compares the contig names of the reference (.fai) with both BED files and,
    if one side uses "chr1" and the other "1", rewrites the BEDs (never the
    reference) into WORK/ref/;
  * lists the FASTQ files of tumor/ and blood/ and gives each a pseudonymous
    id (B001 / T035). The file names stay in WORK (not committed).

The panel's sex-chromosome content is reported as well (see docs/METHODS.md).
"""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

from hplib import Fasta, env_path, samtools_cmd


def rename(chrom, contigs):
    """Name of a BED chromosome in the reference, or None."""
    bare = chrom.removeprefix("chr")
    options = [chrom, bare, "chr" + bare]
    if bare in ("M", "MT"):
        options += ["chrM", "MT", "M", "chrMT"]
    return next((o for o in options if o in contigs), None)


def harmonise(src, dst, contigs):
    """Copy a BED with harmonised names; returns (rows, renamed, missing, beyond, chroms)."""
    rows = renamed = beyond = 0
    missing, chroms = Counter(), Counter()
    with open(src, encoding="utf-8-sig") as inp, open(dst, "w", newline="\n") as out:
        for line in inp:
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(("track", "browser", "#")):
                out.write(line + "\n")
                continue
            field = line.split("\t")
            rows += 1
            name = rename(field[0], contigs)
            if name is None:
                missing[field[0]] += 1
                continue
            renamed += name != field[0]
            chroms[name] += 1
            beyond += int(field[2]) > contigs[name]
            field[0] = name
            out.write("\t".join(field) + "\n")
    return rows, renamed, missing, beyond, chroms


def sample_sheet(data_dir):
    rows = []
    for group, prefix in (("blood", "B"), ("tumor", "T")):
        seen = set()
        files = sorted(p for p in (data_dir / group).glob("*.fastq*") if p.is_file())
        for path in files:
            match = re.search(r"IonXpress_(\d+)", path.name)
            if not match:
                sys.exit(f"cannot read a barcode number from a file in {group}/")
            sample = f"{prefix}{int(match.group(1)):03d}"
            if sample in seen:
                sys.exit(f"duplicate barcode {sample} in {group}/")
            seen.add(sample)
            rows.append({"sample": sample, "group": group, "fastq": str(path)})
    return rows


def check_inputs(args):
    """Invalidate old results before reusing a sample ID with different reads."""
    done = args.work / ".done"
    def invalidate():
        if done.exists():
            for marker in done.iterdir():
                if marker.is_file():
                    marker.unlink()

    try:
        rows = sample_sheet(args.data)
        counts = Counter(r["group"] for r in rows)
        expected = {"blood": args.expected_blood, "tumor": args.expected_tumor}
        if args.smoke:
            rows = [r for group in expected for r in
                    [x for x in rows if x["group"] == group][:2]]
            valid = len(rows) == 4
        else:
            valid = counts == expected and min(expected.values()) > 0
        if not valid:
            target = "at least 2 per group" if args.smoke else (
                f"{expected['blood']} blood, {expected['tumor']} tumor")
            sys.exit(f"expected {target}, found {counts['blood']} blood, {counts['tumor']} tumor")
        manifest = {}
        for row in rows:
            path = Path(row["fastq"])
            if not path.stat().st_size:
                sys.exit(f"empty FASTQ for {row['sample']}")
            with path.open("rb") as handle:
                manifest[row["sample"]] = [str(path.resolve()), hashlib.file_digest(handle, "sha256").hexdigest()]
    except (SystemExit, OSError):
        invalidate()
        raise

    path = args.work / "fastq.json"
    old = json.loads(path.read_text()) if path.exists() else {}
    if old != manifest:
        invalidate()
        for sample in old.keys() | manifest.keys():
            if re.fullmatch(r"[BT][0-9]+", sample) and old.get(sample) != manifest.get(sample):
                for suffix in ("bam", "bam.bai"):
                    (args.work / "bam" / f"{sample}.{suffix}").unlink(missing_ok=True)
                (args.work / "counts" / f"{sample}.tsv").unlink(missing_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(manifest, sort_keys=True))
        tmp.replace(path)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", type=Path, default=env_path("DATA_DIR", "data"))
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--panel", type=Path, required=True)
    ap.add_argument("--hotspots", type=Path, required=True)
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    ap.add_argument("--expected-blood", type=int, default=os.getenv("EXPECTED_BLOOD", "29"))
    ap.add_argument("--expected-tumor", type=int, default=os.getenv("EXPECTED_TUMOR", "38"))
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    samples = check_inputs(args)
    if args.resume and (args.work / ".done/data").exists():
        return

    ref_dir = args.work / "ref"
    qc_dir = args.results / "qc"
    ref_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    index = Path(str(args.reference) + ".fai")
    if not index.exists() or not index.stat().st_size:
        subprocess.run([*samtools_cmd(), "faidx", str(args.reference)], check=True)
    contigs = Fasta(args.reference).contigs()
    report = [f"reference contigs: {len(contigs)} (e.g. {', '.join(list(contigs)[:3])})"]
    fatal = False
    for label, src, dst in (("panel", args.panel, "panel.bed"),
                            ("CHPv2 hotspots", args.hotspots, "hotspots.bed")):
        rows, renamed, missing, beyond, chroms = harmonise(src, ref_dir / dst, contigs)
        report.append(f"{label}: {rows} rows, {renamed} renamed, "
                      f"{sum(missing.values())} on contigs missing from the reference, "
                      f"{beyond} past a contig end")
        sex = {c: n for c, n in chroms.items() if c.removeprefix("chr") in "XY"}
        report.append(f"{label}: chrX/chrY rows = {sex or 'none'}")
        fatal |= bool(missing) or bool(beyond)
    n = Counter(r["group"] for r in samples)
    report.append(f"samples: {n['blood']} blood, {n['tumor']} tumor")
    report.append("VERDICT: " + ("PROBLEM - see above" if fatal else "names consistent"))

    with open(args.work / "samples.tsv", "w", newline="\n") as out:
        writer = csv.DictWriter(out, ["sample", "group", "fastq"], delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(samples)
    text = "\n".join(report) + "\n"
    (qc_dir / "naming_check.txt").write_text(text)
    print(text, end="")
    if fatal or not samples:
        sys.exit("stopped: fix the inputs first")


if __name__ == "__main__":
    main()
