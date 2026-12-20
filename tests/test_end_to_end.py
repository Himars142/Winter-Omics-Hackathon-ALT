"""End-to-end test: run.sh on a synthetic cohort with planted variants.

No real data. 18 blood + 17 tumour samples, 6 amplicons, ~300 reads per
amplicon. Planted truth (PLAN) must come back with the right label, and nothing
else may be called. Needs bash, numpy, pandas, scipy, matplotlib; takes 1-2 min.
On Windows set BASH_EXE to Git Bash (plain "bash" may be WSL).
"""

import csv
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BLOOD, TUMOR, DEPTH = 18, 17, 300
# one amplicon per contig; runs given as (position in amplicon, base, length)
AMPLICONS = {
    "chr1": [(50, "A", 6)],
    "chr2": [(50, "T", 8)],
    "chr3": [(40, "C", 5), (75, "G", 4)],
    "chr4": [(50, "A", 13)],
    "chr5": [(50, "T", 5)],
    "chr7": [(117, "A", 6)],
}
A_START, A_LEN = 300, 120
# (contig, run index) -> {sample: (delta, allele fraction, strands)}
PLAN = {
    ("chr1", 0): {"B001": (-1, 0.5, "both"), "B002": (-1, 1, "both"), "T003": (-1, 0.5, "both")},
    ("chr2", 0): {"T005": (-1, 0.15, "both")},  # somatic
    ("chr3", 0): {"T007": (1, 0.20, "both")},  # somatic on a hotspot
    ("chr5", 0): {"T009": (1, 0.20, "fwd")},  # one strand only: artefact
}
EXPECTED = {
    ("chr1", -1, "blood", "germline_het", 1),
    ("chr1", -1, "blood", "germline_hom", 1),
    ("chr1", -1, "tumor", "germline_het", 1),
    ("chr2", -1, "tumor", "likely_somatic", 1),
    ("chr3", 1, "tumor", "likely_somatic", 1),
}


def noise(length):
    return {4: 0.004, 5: 0.006, 6: 0.01, 8: 0.03, 13: 0.30}[length]


def make_reference(rng):
    ref = {}
    for chrom, runs in AMPLICONS.items():
        seq = []
        while len(seq) < 800:  # no accidental homopolymers
            base = rng.choice("ACGT")
            if not seq or seq[-1] != base:
                seq.append(base)
        for pos, base, length in runs:
            start = A_START + pos
            other = [b for b in "ACGT" if b != base]
            seq[start - 1] = rng.choice([b for b in other if b != seq[start - 2]])
            seq[start : start + length] = base * length
            seq[start + length] = rng.choice([b for b in other if b != seq[start + length + 1]])
        ref[chrom] = "".join(seq)
    return ref


def reads(rng, ref, sample):
    factor = rng.uniform(0.7, 1.3)  # sample-specific noise level
    for chrom, runs in AMPLICONS.items():
        for i in range(DEPTH):
            reverse = i % 2
            end = A_START + A_LEN
            if rng.random() < 0.1:  # truncated read
                end -= rng.randrange(30, 80)
            seq, cigar, pos = [], [], A_START
            for k, (offset, base, length) in enumerate(runs):
                start = A_START + offset
                if start + length > end:
                    break
                delta = 0
                plan = PLAN.get((chrom, k), {}).get(sample)
                if plan and rng.random() < plan[1] and (plan[2] == "both" or not reverse):
                    delta = plan[0]
                if rng.random() < noise(length) * factor:
                    delta += rng.choice([-1, -1, 1])
                seq.append(ref[chrom][pos:start] + base * (length + delta))
                cigar.append((start - pos + min(length, length + delta), "M"))
                if delta:
                    cigar.append((abs(delta), "I" if delta > 0 else "D"))
                pos = start + length
            seq.append(ref[chrom][pos:end])
            cigar.append((end - pos, "M"))
            text = "".join(seq)
            cig = "".join(f"{n}{op}" for n, op in cigar if n)
            # Low-quality alternate reads should lower confidence without
            # erasing an otherwise supported somatic candidate.
            quality = "5" if sample == "T005" and chrom == "chr2" and "D" in cig else "I"
            yield (
                f"@r{i}|{16 if reverse else 0}|{chrom}|{A_START + 1}|{cig}\n"
                f"{text}\n+\n{quality * len(text)}\n"
            )


def build(folder):
    rng = random.Random(7)
    ref = make_reference(rng)
    data = folder / "data"
    track = 'track name="x" type=bedDetail\n'
    for group, n, letter in (("blood", BLOOD, "B"), ("tumor", TUMOR, "T")):
        (data / group).mkdir(parents=True)
        for i in range(1, n + 1):
            with open(data / group / f"IonXpress_{i:03d}-X.fastq", "w", newline="\n") as out:
                out.writelines(reads(rng, ref, f"{letter}{i:03d}"))
    with open(data / "hg19.fasta", "w", newline="\n") as out:
        out.writelines(
            f">{chrom}\n" + "\n".join(seq[i : i + 60] for i in range(0, 800, 60)) + "\n"
            for chrom, seq in ref.items()
        )
    # BEDs use "1" instead of "chr1": the harmonisation has to fix that
    with open(data / "OncoPanel_Hotspot_210_Designed.bed", "w", newline="\n") as out:
        out.write(
            track
            + "".join(
                f"{c[3:]}\t{A_START}\t{A_START + A_LEN}\tAMPL{c[3:]}\t.\tPool=1\n" for c in ref
            )
        )
    with open(data / "hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed", "w", newline="\n") as out:
        out.write(track)
        out.writelines(
            f"{c[3:]}\t310\t311\tCOSM0\tREF={ref[c][310]};OBS=;ANCHOR={ref[c][309]}"
            f"\tCHP2_GENE{c[3:]}_1\n"
            for c in ref
        )
        out.write(f"3\t340\t340\tCOSM777\tREF=;OBS=C;ANCHOR={ref['chr3'][339]}\tCHP2_GENE3_1\n")


def posix(path):
    """C:\\x -> /c/x for Git Bash; unchanged elsewhere."""
    text = Path(path).as_posix()
    return f"/{text[0].lower()}{text[2:]}" if text[1:2] == ":" else text


class EndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="hp_test_"))
        build(cls.tmp)
        bin_dir = cls.tmp / "bin"
        bin_dir.mkdir()
        fake = f'"{Path(sys.executable).as_posix()}" "{(ROOT / "tests/fake_tools.py").as_posix()}"'
        for tool in ("bwa", "samtools"):
            path = bin_dir / tool
            path.write_text(f'#!/bin/sh\nexec {fake} {tool} "$@"\n', newline="\n")
            path.chmod(0o755)
        # a private copy of the code: its gnomAD cache is synthetic
        repo = cls.tmp / "repo"
        shutil.copytree(
            ROOT / "scripts", repo / "scripts", ignore=shutil.ignore_patterns("__pycache__")
        )
        shutil.copy(ROOT / "run.sh", repo / "run.sh")
        (repo / "resources").mkdir()
        cache = {
            f"HP_{c}_{A_START + p}_{b}{n}": [] for c, runs in AMPLICONS.items() for p, b, n in runs
        }
        cache[f"HP_chr1_{A_START + 50}_A6"] = [
            {
                "pos": A_START + 51,
                "ref": "AA",
                "alt": "A",
                "exome": None,
                "genome": {"ac": 900, "an": 30000, "filters": []},
            }
        ]
        (repo / "resources/gnomad_cache.json").write_text(json.dumps(cache))
        cls.env = dict(
            os.environ,
            EXPECTED_BLOOD=str(BLOOD),
            EXPECTED_TUMOR=str(TUMOR),
            DATA_DIR=posix(cls.tmp / "data"),
            THREADS="4",
            WORK_DIR=(cls.tmp / "work").as_posix(),
            RESULTS_DIR=(cls.tmp / "results").as_posix(),
            PATH=str(bin_dir) + os.pathsep + os.environ["PATH"],
            PYTHON=posix(sys.executable),
            SAMTOOLS=f"{fake} samtools",
        )
        cls.repo = repo
        cls.first = cls.run_sh()

    @classmethod
    def run_sh(cls, *args, **extra):
        bash = os.environ.get("BASH_EXE", "bash")
        return subprocess.run(
            [bash, "run.sh", *args],
            cwd=cls.repo,
            check=False,  # Failure cases assert the exit status and message.
            env=dict(cls.env, **extra),
            capture_output=True,
            text=True,
        )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def table(self, name):
        text = (self.tmp / "results" / name).read_text(encoding="utf-8")
        return list(csv.DictReader(text.splitlines(), delimiter="\t"))

    def test_1_pipeline_finishes(self):
        self.assertEqual(self.first.returncode, 0, self.first.stdout[-3000:] + self.first.stderr)
        self.assertIn("RUN FINISHED", self.first.stdout)

    def test_2_homopolymers_and_edges(self):
        self.assertEqual(len(self.table("homopolymers/main.tsv")), 6)
        edge = self.table("homopolymers/edge_exceptions.tsv")
        self.assertEqual(
            [(r["chrom"], r["length"], r["length_in_amplicon"], r["reason"]) for r in edge],
            [("chr7", "6", "3", "cut_by_amplicon_edge")],
        )

    def test_3_planted_variants_and_nothing_else(self):
        got = {
            (r["hp_id"].split("_")[1], int(r["delta"]), r["group"], r["label"], int(r["n_samples"]))
            for r in self.table("variants/variant_summary.tsv")
        }
        self.assertEqual(got, EXPECTED)
        hot = [r for r in self.table("variants/variant_summary.tsv") if r["gene"] == "GENE3"]
        self.assertEqual((hot[0]["chpv2_same_allele"], hot[0]["confidence"]), ("COSM777", "high"))

    def test_4_noise(self):
        stats = {r["chrom"] + r["base"]: r for r in self.table("cohort/region_stats.tsv")}
        self.assertEqual(stats["chr4A"]["instability_rank"], "1")  # the 13-mer
        self.assertEqual(stats["chr4A"]["n_carrier_like"], "0")  # noise, not carriers
        self.assertAlmostEqual(float(stats["chr4A"]["noise_mean"]), 0.30, delta=0.05)
        self.assertEqual(stats["chr1A"]["n_carrier_like"], "3")
        self.assertAlmostEqual(float(stats["chr1A"]["noise_mean"]), 0.01, delta=0.005)

    def test_classification(self):
        def private(name):
            with (self.tmp / "work/calls" / name).open() as stream:
                return list(csv.DictReader(stream, delimiter="\t"))

        classified = private("classification.tsv")
        self.assertEqual(
            {r["class"] for r in classified}, {"noise", "germline_heterozygous", "somatic"}
        )
        self.assertTrue(all(int(r["alt"]) > 0 and int(r["depth"]) >= 100 for r in classified))

        def key(row):
            return row["sample"], row["hp_id"].split("_")[1], row["delta"]

        rows = {key(r): r for r in private("observed_alleles.tsv")}
        self.assertEqual(rows["B002", "chr1", "-1"]["class"], "")  # homozygous
        self.assertEqual(rows["T009", "chr5", "1"]["class"], "noise")
        low = rows["T005", "chr2", "-1"]
        self.assertEqual((low["class"], low["confidence"]), ("somatic", "low"))
        self.assertGreater(float(low["quality_gap"]), 3)
        for allele in self.table("deliverables/cohort_stats.tsv"):
            for group in ("blood", "tumor"):
                for name in ("noise", "somatic", "germline_heterozygous"):
                    n = sum(
                        r["group"] == group
                        and r["class"] == name
                        and r["hp_id"] == allele["id"]
                        and r["delta"] == allele["delta"]
                        for r in classified
                    )
                    self.assertEqual(int(allele[f"n_{group}_{name}"]), n)

    def test_5_deliverables(self):
        bed = (self.tmp / "results/deliverables/Homopolymer_Hotspots.bed").read_bytes()
        lines = bed.decode().splitlines()
        self.assertNotIn(b"\r", bed)
        self.assertTrue(lines[0].startswith('track name="') and "type=bedDetail" in lines[0])
        self.assertTrue(all(len(x.split("\t")) == 6 for x in lines[1:]))
        b = self.table("deliverables/cohort_stats.tsv")
        keys = [
            (
                r["chrom"],
                r["start"],
                r["end"],
                r["id"],
                f"REF={r['REF']};OBS={r['OBS']};ANCHOR={r['ANCHOR']}",
            )
            for r in b
        ]
        self.assertEqual(keys, [tuple(x.split("\t")[:5]) for x in lines[1:]])

    def test_6_results_hold_no_sample_ids(self):
        for path in (self.tmp / "results").rglob("*.*"):
            if path.suffix in (".tsv", ".txt", ".md", ".bed"):
                self.assertNotRegex(
                    path.read_text(encoding="utf-8"), r"\b[BT]0\d\d\b|IonXpress", path.name
                )

    def test_7_resume_smoke_and_status(self):
        again = self.run_sh()
        self.assertEqual(again.returncode, 0, again.stderr)
        self.assertNotIn("START", again.stdout)
        self.assertIn("done     report", self.run_sh("status").stdout)
        smoke = self.run_sh(SMOKE="1")
        self.assertEqual(smoke.returncode, 0, smoke.stdout[-3000:] + smoke.stderr)
        self.assertEqual(len(list((self.tmp / "work/smoke/counts").glob("*.tsv"))), 4)

    def test_7b_cache_dependencies(self):
        work = self.tmp / "work"
        report = self.tmp / "results/report/auto_summary.md"
        report.unlink()
        retry = self.run_sh()
        self.assertEqual(retry.returncode, 0, retry.stdout)
        self.assertIn("START report", retry.stdout)
        self.assertNotIn("START call", retry.stdout)
        (work / ".done/gnomad").unlink()
        missing = self.run_sh("call")
        self.assertNotEqual(missing.returncode, 0)
        self.assertIn("requires a completed gnomad", missing.stdout)
        lock = work / "shared/run.lock"
        lock.mkdir()
        try:
            self.assertNotEqual(self.run_sh(SMOKE="1").returncode, 0)
        finally:
            lock.rmdir()
        other = self.tmp / "other-results"
        result = self.run_sh(RESULTS_DIR=str(other))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((other / "deliverables/cohort_stats.tsv").is_file())
        result = self.run_sh()
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_8_resume_after_failure_and_input_change(self):
        work = self.tmp / "work"
        failed = self.run_sh("count", SAMTOOLS="false")
        self.assertNotEqual(failed.returncode, 0)
        self.assertFalse((work / ".done/count").exists())
        self.assertFalse((work / ".done/report").exists())
        retry = self.run_sh()
        self.assertEqual(retry.returncode, 0, retry.stdout[-1000:])
        self.assertIn("START count", retry.stdout)
        read = next((self.tmp / "data/blood").glob("IonXpress_001*"))
        original = read.read_bytes()
        self.addCleanup(read.write_bytes, original)
        read.write_bytes(original.replace(b"@r0|", b"@changed|", 1))
        changed = self.run_sh("align")
        self.assertEqual(changed.returncode, 0, changed.stdout)
        self.assertIn("align B001", changed.stdout)
        self.assertNotIn("align B002", changed.stdout)
        self.assertFalse((work / "counts/B001.tsv").exists())
        self.assertTrue((work / "counts/B002.tsv").exists())

    def test_8b_reference_and_bed_changes(self):
        data, work = self.tmp / "data", self.tmp / "work"
        panel = data / "OncoPanel_Hotspot_210_Designed.bed"
        ref = data / "hg19.fasta"
        old_panel, old_ref = panel.read_bytes(), ref.read_bytes()
        self.addCleanup(panel.write_bytes, old_panel)
        self.addCleanup(ref.write_bytes, old_ref)
        initial = self.run_sh()
        self.assertEqual(initial.returncode, 0, initial.stdout)
        panel.write_bytes(old_panel.replace(b"300", b"-1", 1))
        self.assertNotEqual(self.run_sh().returncode, 0)
        self.assertFalse((work / ".done/report").exists())
        panel.write_bytes(old_panel)
        before = (work / "shared/bwa/hg19.complete").read_bytes()
        ref.write_bytes(old_ref + b"\n")
        changed = self.run_sh("index")
        self.assertEqual(changed.returncode, 0, changed.stdout)
        self.assertNotEqual((work / "shared/bwa/hg19.complete").read_bytes(), before)
        self.assertFalse((work / "bam/B001.bam").exists())
        self.assertFalse((work / "counts/B001.tsv").exists())

    def test_9_incomplete_cohort(self):
        result = self.run_sh(EXPECTED_BLOOD="29", EXPECTED_TUMOR="38")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected 29 blood, 38 tumor", result.stdout)
        self.assertFalse((self.tmp / "work/.done/data").exists())


if __name__ == "__main__":
    unittest.main()
