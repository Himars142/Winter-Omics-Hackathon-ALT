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

from hplib import DEFAULT_MAPQ, Fasta, env_path, samtools_cmd


def rename(chrom, contigs):
    """Name of a BED chromosome in the reference, or None."""
    bare = chrom.removeprefix("chr")
    options = [chrom, bare, "chr" + bare]
    if bare in ("M", "MT"):
        options += ["chrM", "MT", "M", "chrMT"]
    return next((o for o in options if o in contigs), None)


def harmonise(src, dst, contigs, *, hotspots=False):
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
            if len(field) < (6 if hotspots else 4):
                raise ValueError(f"{src.name}: incomplete BED row {rows + 1}")
            start, end = int(field[1]), int(field[2])
            if start < 0 or end < start or (start == end and not hotspots):
                raise ValueError(f"{src.name}: invalid interval {start}..{end}")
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
    if not rows:
        raise ValueError(f"{src.name}: no BED rows")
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
            rows = [r for group in expected for r in [x for x in rows if x["group"] == group][:2]]
            valid = len(rows) == 4
        else:
            valid = counts == expected and min(expected.values()) > 0
        if not valid:
            target = (
                "at least 2 per group"
                if args.smoke
                else (f"{expected['blood']} blood, {expected['tumor']} tumor")
            )
            sys.exit(f"expected {target}, found {counts['blood']} blood, {counts['tumor']} tumor")
        manifest = {}
        for row in rows:
            path = Path(row["fastq"])
            if not path.stat().st_size:
                sys.exit(f"empty FASTQ for {row['sample']}")
            with path.open("rb") as handle:
                manifest[row["sample"]] = [
                    str(path.resolve()),
                    hashlib.file_digest(handle, "sha256").hexdigest(),
                ]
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


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify_cache(args, samples):
    """Invalidate dependent stages before any marker can skip a required output."""
    w, r = args.work, args.results
    done = w / ".done"
    state = w / "inputs.json"
    old = json.loads(state.read_text()) if state.exists() else {}
    inputs = {
        "reference": digest(args.reference),
        "panel": digest(args.panel),
        "hotspots": digest(args.hotspots),
        "results": str(r.resolve()),
        "min_mapq": int(os.environ.get("MIN_MAPQ", DEFAULT_MAPQ)),
    }
    if not 0 <= inputs["min_mapq"] <= 255:
        sys.exit("MIN_MAPQ must be between 0 and 255")
    ref_changed = old.get("reference") != inputs["reference"]
    panel_changed = old.get("panel") != inputs["panel"]
    meta = w / "counts/min_mapq.txt"
    mapq_changed = old.get("min_mapq") != inputs["min_mapq"] or (
        meta.is_file() and meta.read_text().strip() != str(inputs["min_mapq"])
    )
    required = {
        "data": [
            w / "samples.tsv",
            w / "ref/panel.bed",
            w / "ref/hotspots.bed",
            w / "ref/reference.sha256",
            r / "qc/naming_check.txt",
        ],
        "index": [],  # The shared index has its own reference digest in run.sh.
        "homopolymers": [
            r / "homopolymers/main.tsv",
            r / "homopolymers/edge_exceptions.tsv",
            r / "deliverables/Homopolymer_Hotspots.bed",
        ],
        "align": [],
        "primers": [r / "qc/primer_check.txt", r / "qc/primer_check_amplicons.tsv"],
        "count": [w / "counts/min_mapq.txt"],
        "cohort": [
            w / "sample_qc.tsv",
            r / "qc/sample_qc_summary.tsv",
            *[
                r / "cohort" / f"{x}.tsv"
                for x in ("region_stats", "noise_model", "site_context", "site_targets")
            ],
        ],
        "gnomad": [r / "cohort/gnomad.tsv"],
        "call": [
            r / "deliverables/cohort_stats.tsv",
            r / "variants/variant_summary.tsv",
            r / "variants/noise_summary.tsv",
            *[
                w / "calls" / f"{x}.tsv"
                for x in (
                    "classification",
                    "observed_alleles",
                    "sample_summary",
                    "calls_per_sample",
                    "rejected_candidates",
                )
            ],
        ],
        "report": [r / "report/auto_summary.md"],
    }
    report = required["report"][0]
    if report.is_file():
        required["report"].extend(
            report.parent / name
            for name in re.findall(r"!\[\]\((fig\w+\.png)\)", report.read_text())
        )
    obsolete = []
    for row in samples:
        name = row["sample"]
        bam = [w / "bam" / f"{name}.{suffix}" for suffix in ("bam", "bam.bai")]
        count = w / "counts" / f"{name}.tsv"
        required["align"].extend(bam)
        required["count"].append(count)
        if ref_changed:
            obsolete.extend(bam)
        if (
            ref_changed
            or panel_changed
            or mapq_changed
            or any(not f.is_file() or not f.stat().st_size for f in bam)
            or (count.exists() and not count.stat().st_size)
        ):
            obsolete.append(count)
    stale = inputs != old or mapq_changed
    for stage, paths in required.items():
        marker = done / stage
        if marker.exists() and any(not f.is_file() or not f.stat().st_size for f in paths):
            stale = True
        if stale:
            marker.unlink(missing_ok=True)
    return inputs, ref_changed, obsolete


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
    inputs, ref_changed, obsolete = verify_cache(args, samples)
    index = Path(str(args.reference) + ".fai")
    if (
        args.resume
        and not obsolete
        and (args.work / ".done/data").exists()
        and index.exists()
        and index.stat().st_size
        and index.stat().st_mtime_ns >= args.reference.stat().st_mtime_ns
    ):
        return

    ref_dir = args.work / "ref"
    qc_dir = args.results / "qc"
    ref_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    if (
        ref_changed
        or not index.exists()
        or not index.stat().st_size
        or index.stat().st_mtime_ns < args.reference.stat().st_mtime_ns
    ):
        subprocess.run([*samtools_cmd(), "faidx", str(args.reference)], check=True)
    with Fasta(args.reference) as reference:
        contigs = reference.contigs()
    report = [f"reference contigs: {len(contigs)} (e.g. {', '.join(list(contigs)[:3])})"]
    fatal = False
    for label, src, dst in (
        ("panel", args.panel, "panel.bed"),
        ("CHPv2 hotspots", args.hotspots, "hotspots.bed"),
    ):
        rows, renamed, missing, beyond, chroms = harmonise(
            src, ref_dir / dst, contigs, hotspots=label != "panel"
        )
        report.append(
            f"{label}: {rows} rows, {renamed} renamed, "
            f"{sum(missing.values())} on contigs missing from the reference, "
            f"{beyond} past a contig end"
        )
        sex = {c: n for c, n in chroms.items() if c.removeprefix("chr") in "XY"}
        report.append(f"{label}: chrX/chrY rows = {sex or 'none'}")
        fatal |= bool(missing) or bool(beyond)
    n = Counter(r["group"] for r in samples)
    report.append(f"samples: {n['blood']} blood, {n['tumor']} tumor")
    report.append("VERDICT: " + ("PROBLEM - see above" if fatal else "names consistent"))

    with open(args.work / "samples.tsv", "w", newline="\n") as out:
        writer = csv.DictWriter(
            out, ["sample", "group", "fastq"], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(samples)
    text = "\n".join(report) + "\n"
    (qc_dir / "naming_check.txt").write_text(text)
    print(text, end="")
    if fatal or not samples:
        sys.exit("stopped: fix the inputs first")
    # Retire stale derived data only after both BEDs and the reference validate.
    for path in obsolete:
        path.unlink(missing_ok=True)
    (ref_dir / "reference.sha256").write_text(inputs["reference"] + "\n")
    tmp = args.work / "inputs.json.tmp"
    tmp.write_text(json.dumps(inputs, sort_keys=True))
    tmp.replace(args.work / "inputs.json")


if __name__ == "__main__":
    main()
