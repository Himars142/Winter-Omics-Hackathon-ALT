# Homopolymer length variants on an Ion Torrent panel

Which homopolymers (runs of 4 or more identical bases) of a 210-amplicon cancer panel are
unstable on Ion Torrent, and which length changes are real variants rather than
sequencing noise? Cohort: 29 blood samples and 38 tumours from different people,
with no matched pairs. Reference: hg19.

## Run

Needs Linux, macOS or Windows with WSL2; 8 GB of free RAM and about 25 GB of disk.

```bash
conda env create -f environment.yml
conda activate homopolymers
cp config.example.env config.env     # set DATA_DIR and WORK_DIR

python -m unittest discover tests       # synthetic data, no patient data needed
python tests/validate_panel_noise.py     # fixed full-panel negative control
SMOKE=1 bash run.sh                     # 2+2 samples, 50k reads each
bash run.sh                             # full run
bash run.sh status                      # progress
```

`DATA_DIR` may hold the original zip; it is unpacked automatically. The run can be
interrupted at any time: start `bash run.sh` again and it continues. To repeat one step,
name it, e.g. `bash run.sh call report`. [docs/RUNBOOK.md](docs/RUNBOOK.md) has the detailed
procedure, the checks between steps and troubleshooting.

## Steps

| Step | Script | Output |
|---|---|---|
| data | `s00_prepare.py` | unpacked data, chromosome naming check, sample sheet |
| index | `run.sh` | bwa index of hg19 |
| homopolymers | `s01_homopolymers.py` | warm-up table, edge exceptions, **Deliverable A** |
| align | `run.sh` | sorted, indexed BAM per sample |
| primers | `s03_primer_check.py` | is the BED insert-only? |
| count | `s04_count.py` | run length per read: length bin x strand, per sample |
| cohort | `s05_cohort.py` | stability ranking, noise model |
| gnomad | `s06_gnomad.py` | population frequency of each length allele |
| call | `s07_call.py` | variant calls, **Deliverable B** |
| report | `s08_report.py` | figures, `results/report/auto_summary.md` |

Optional, after `call`: `python scripts/library_check.py` tests whether depth, read quality or a shared
barcode number explains samples with many candidates (`results/qc/library_check.txt`).

`scripts/hplib.py` holds the shared logic: read measurement, noise model, decision table.
Every decision and threshold is explained in [docs/METHODS.md](docs/METHODS.md).

## Results

| File | Content |
|---|---|
| `results/homopolymers/main.tsv` | homopolymers of the main analysis, longest first |
| `results/homopolymers/edge_exceptions.tsv` | runs cut by, or too close to, an amplicon edge |
| `results/deliverables/Homopolymer_Hotspots.bed` | **Deliverable A**: hotspot BED for Ion Reporter |
| `results/deliverables/cohort_stats.tsv` | **Deliverable B**: statistics, same rows as A |
| `results/cohort/region_stats.tsv` | stability, callable and all-sample median depth, count of non-carriers |
| `results/cohort/site_context.tsv` | sequence features and amplicon grouping for future validation |
| `results/cohort/site_targets.tsv` | measured site discordance and denominators for runs with usable data |
| `results/variants/noise_summary.tsv` | noise counts by group and reason |
| `results/variants/variant_summary.tsv` | variants at cohort level, no sample ids |
| `docs/REPORT.md` | interpretation |
| [ML bonus](ml_bonus/README.md) | grouped validation and new-panel scoring instructions |
| [Panel scores](results/ml/panel_risk.tsv) | reference-only risk estimates for all 407 runs |

`results/warmup/` and `scripts/warmup_homopolymers.py` are the first version of the
warm-up, replaced by step `homopolymers`.

## Classification

Run `bash run.sh` once after upgrading. Use `bash run.sh call report` on a completed cohort to
refresh the labels, group counts in Deliverable B and report.
[Methods](docs/METHODS.md#three-class-output) describes the classes and abstentions.

Private outputs under `work/calls/` include the following files.

| File | Contents |
|---|---|
| `classification.tsv` | Predicted `noise`, `germline_heterozygous` and `somatic` observations, with confidence and evidence |
| `observed_alleles.tsv` | All observed callable length alleles, including those without a class |
| `sample_summary.tsv` | Sample background multiplier, tested alleles, class counts, high burden and shared barcode flags |
| `calls_per_sample.tsv` | Passing calls with detailed labels and strand and quality checks |
| `rejected_candidates.tsv` | Significant candidates rejected by strand or stutter rules |

## Data protection

The data is under NDA. `data/`, `work/`, FASTQ, BAM and per-patient tables are ignored by
git. `results/` holds cohort-level tables only; the report may name single samples by
pseudonymous id (`T007`). The only network access is step `gnomad`,
which sends public panel coordinates.
