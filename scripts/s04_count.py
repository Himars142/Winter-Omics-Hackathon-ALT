"""Step 04: homopolymer length distribution per sample x homopolymer.

One pass over the on-panel reads of each BAM (samtools view -> Python). Each
read that spans a run plus FLANK_K matching bases on both sides gives one
length (hplib.measure_run). Output WORK/counts/<sample>.tsv holds 6 length
bins (-2,-1,ref,+1,+2,|d|>2) x 2 strands and the non-informative reads.

Per-patient data: stays in WORK. Finished samples are skipped, so the step can
be restarted at any time.
"""

import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from hplib import (
    COUNT_COLUMNS,
    DEFAULT_MAPQ,
    EXTRA_COLUMNS,
    ReadCounter,
    env_path,
    load_runs,
    load_samples,
    samtools_cmd,
)


def count_sample(sample, bam, panel, runs, out_path, min_mapq):
    counter = ReadCounter(runs)
    cmd = samtools_cmd() + [
        "view",
        "-F",
        "0xB04",
        "-q",
        str(min_mapq),
        "-M",
        "-L",
        str(panel),
        str(bam),
    ]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            counter.add_sam_line(line, min_mapq)
    if proc.returncode:
        raise RuntimeError(f"samtools view failed for {sample}")
    if counter.n_reads == 0:
        raise RuntimeError(f"{sample}: no on-panel reads - bad BAM or wrong reference")
    part = out_path.with_suffix(".part")
    with open(part, "w", newline="\n") as out:
        out.write("\t".join(["hp_id"] + COUNT_COLUMNS + EXTRA_COLUMNS) + "\n")
        out.writelines(
            "\t".join([run["hp_id"]] + [str(x) for x in counter.counts[run["hp_id"]]]) + "\n"
            for run in runs
        )
    os.replace(part, out_path)  # only complete files get the final name
    return sample, counter.n_reads


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", type=Path, default=env_path("WORK_DIR", "work"))
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    ap.add_argument("--threads", type=int, default=int(os.environ.get("THREADS", "2")))
    ap.add_argument("--min-mapq", type=int, default=int(os.getenv("MIN_MAPQ", str(DEFAULT_MAPQ))))
    args = ap.parse_args()

    runs = load_runs(args.results / "homopolymers/main.tsv")
    out_dir = args.work / "counts"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = out_dir / "min_mapq.txt"
    previous = int(meta.read_text()) if meta.exists() else DEFAULT_MAPQ
    if not 0 <= args.min_mapq <= 255:
        ap.error("min-mapq must be between 0 and 255")
    if previous != args.min_mapq:
        for path in out_dir.glob("[BT][0-9]*.tsv"):
            path.unlink()
    meta.write_text(str(args.min_mapq) + "\n")
    jobs = []
    for row in load_samples(args.work):
        out = out_dir / f"{row['sample']}.tsv"
        if not out.exists():
            jobs.append(
                (
                    row["sample"],
                    args.work / "bam" / f"{row['sample']}.bam",
                    args.work / "ref/panel.bed",
                    runs,
                    out,
                    args.min_mapq,
                )
            )
    print(f"{len(jobs)} sample(s) to count, {len(runs)} homopolymers", flush=True)
    failed = 0
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        for future in [pool.submit(count_sample, *job) for job in jobs]:
            try:
                sample, n = future.result()
                print(f"  {sample}: {n} on-panel reads", flush=True)
            except Exception as err:  # noqa: BLE001 - Collect worker failures without cancelling other samples.
                failed += 1
                print(f"  FAILED: {err}", file=sys.stderr, flush=True)
    if failed:
        sys.exit(f"{failed} sample(s) failed; fix and re-run (finished ones are kept)")


if __name__ == "__main__":
    main()
