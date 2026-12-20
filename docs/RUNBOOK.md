# Running the ALT analysis

Run commands in Bash from the repository root. Keep the dataset, logs, per-sample
tables and alignments local. Use the bundled [environment](../environment.yml)
for the core pipeline. The [ML workflow](../ml_bonus/README.md) has its own environment.

## Set up

Allow about 25 GB of working space plus the original dataset, and at least 8 GB of free RAM.
On Windows use WSL2 and keep the working directory on the Linux filesystem.

```bash
conda env create -f environment.yml
conda activate homopolymers
python -m unittest discover -s tests
python tests/validate_panel_noise.py
```

The unit suite includes an end-to-end test with 35 synthetic samples and simulated
alignment tools. The separate negative control uses the bundled run coordinates
and 80 synthetic libraries. It produced zero candidates in 130,240 tests with seed 245.

## Supply inputs

Place the original ZIP in `data/` or supply the extracted directory below it.
The pipeline looks for a directory containing these entries.

```text
hg19.fasta
OncoPanel_Hotspot_210_Designed.bed
hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed
blood/
tumor/
```

FASTQ filenames must match `*.fastq*` and contain `IonXpress_` followed by a number.
Each barcode number must be unique within its group. The full run expects 29 blood
and 38 tumour files. A different cohort requires explicit `EXPECTED_BLOOD` and
`EXPECTED_TUMOR` settings and a review of the study assumptions.

Defaults are `data/`, `work/` and `results/`. To change paths, copy
[config.example.env](../config.example.env) to `config.env` and edit it.
The runner sources that file after reading the environment. A setting in the file
overrides the corresponding shell variable. Use absolute paths for custom directories.
A full run writes to `RESULTS_DIR`. Set it to a separate location to preserve the published snapshot.

## Run and resume

```bash
SMOKE=1 bash run.sh
bash run.sh
bash run.sh status
```

The smoke run tests real BWA and samtools with two samples per group and at most
50,000 reads each. Its outputs stay under `WORK_DIR/smoke`. The smoke and full runs
share the unpacked archive, BWA index and lock. Run them sequentially. A first index
build can take over an hour. The smoke run has too few samples for interpretation.

| Step | Code | Output |
|---|---|---|
| `data` | [prepare](../scripts/s00_prepare.py) | Input manifests, harmonised BEDs and private sample sheet |
| `index`, `align` | [runner](../run.sh) | Shared BWA index and sorted, indexed BAMs |
| `homopolymers` | [find runs](../scripts/s01_homopolymers.py) | Ranked runs, exceptions and hotspot BED |
| `primers` | [primer check](../scripts/s03_primer_check.py) | Read starts relative to amplicon edges |
| `count` | [count reads](../scripts/s04_count.py) | Private counts by sample, run, strand and length change |
| `cohort` | [cohort statistics](../scripts/s05_cohort.py) | Site ranking, background parameters and site features and targets |
| `gnomad` | [population lookup](../scripts/s06_gnomad.py) | Cached frequencies and lookup status |
| `call` | [caller](../scripts/s07_call.py) and [quality checks](../scripts/call_qc.py) | Cohort statistics, class summaries and private evidence |
| `report` | [summary](../scripts/s08_report.py) | Generated Markdown and figures 1–3 |

[Shared functions](../scripts/hplib.py) handle read measurement, model fitting and label rules.

Run `bash run.sh` again after an interruption. Check `WORK_DIR/logs/run.log` for failures.
The runner verifies FASTQ, FASTA and BED checksums before using cached results.
A changed reference requires a fresh index and alignments. To replace a ZIP, use a
fresh working directory so an earlier extracted copy cannot take precedence.

Code changes require an explicit rerun. Named steps clear downstream completion
markers. Include each dependent step in order or run `bash run.sh` afterward.
For example, use `bash run.sh call report` after editing only the caller.
An explicit `count` rerun discards cached counts. A normal resume keeps completed samples.

## Check the run

- Verify the naming report and the expected sample counts in `results/qc/naming_check.txt`.
- Expect 407 eligible runs and 41 edge exceptions for this reference and panel.
- Review `primer_check.txt` and `sample_qc_summary.tsv` under `results/qc/`.
  A median start near the border supports trimming but cannot settle primer status.
- Inspect `results/cohort/noise_model.tsv`. The published run used 3,200 site and group
  fits, 48 fits pooling groups and 8 fixed priors.
- Inspect `WORK_DIR/calls/rejected_candidates.tsv` for filter failures and
  `sample_summary.tsv` for review flags. Keep these files private.

## Optional checks

After the full run, generate additional evidence for the written report.
These scripts read exported variables and do not source `config.env` themselves.

```bash
if [ -f config.env ]; then source config.env; fi
export WORK_DIR RESULTS_DIR
python scripts/evidence_figures.py
python scripts/library_check.py
```

[Evidence figures](../scripts/evidence_figures.py) writes the filter counts and figures 4–5.
[Library review](../scripts/library_check.py) uses the indexed BAMs and writes
`results/qc/library_check.txt`. Its read subsample uses MAPQ 20. Both checks assume
the study's barcode structure. Neither changes class assignments.

Review [the generated summary](../results/report/auto_summary.md) before updating
[the written report](REPORT.md). The narrative, optional checks and ML results are
separate from the core run and can become stale.

## Troubleshooting

| Symptom | Action |
|---|---|
| BWA stops or the system kills it | Check available RAM and lower `THREADS` for alignment. |
| `another run.sh is active` | Check for both smoke and full runs. Remove a stale lock directory only after confirming neither is running. |
| `broken BAM` | Check free disk space and the sample log, then resume. |
| gnomAD unavailable | Missing entries receive `not_checked`. Retry with `bash run.sh gnomad call report`. |
| A step requires an earlier step | Run `bash run.sh` to finish pending dependencies. |
