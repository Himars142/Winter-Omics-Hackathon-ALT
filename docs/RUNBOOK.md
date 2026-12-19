# Runbook: full run on a local computer

For the person or agent who runs the pipeline. Rules first:

- **NDA.** Never print FASTQ/BAM content, never upload data, never commit `work/` or
  anything per patient. Logs and tables in `results/` are safe to read.
- Do not change thresholds after seeing the calls. If one must change, change it in
  the relevant caller module, note why in `docs/METHODS.md`, and run `bash run.sh cohort gnomad call report`.

## 1. Set up

1. Windows only: install WSL2 (`wsl --install`) and work inside Ubuntu. WSL gets half of
   the RAM by default; on a 16 GB machine set `memory=12GB` in `%UserProfile%\.wslconfig`.
   Keep `WORK_DIR` on the Linux disk (`~/work`), not under `/mnt/c`, which is much slower.
2. Create the environment (README). Check: `bwa 2>&1 | grep Version; samtools --version | head -1`.
3. `cp config.example.env config.env`, set `DATA_DIR` and `WORK_DIR`.

## 2. Test

1. `python -m unittest discover tests` must end with `OK`.
2. `SMOKE=1 bash run.sh` must end with `RUN FINISHED`. It builds the bwa index (1-1.5 h,
   once; the full run reuses it). Its statistics are meaningless with 4 samples.

## 3. Run

```bash
nohup bash run.sh > /dev/null 2>&1 &     # log: $WORK_DIR/logs/run.log
bash run.sh status
```

Each run reads the FASTQs to verify checksums, including when all steps are marked done.
The first run after upgrading rebuilds BAMs and counts without a matching private manifest.
The pipeline validates FASTA and BED digests, the output path and required outputs.
A changed reference triggers a fresh index and alignments. Smoke and full runs share
`$WORK_DIR/shared/run.lock` and cannot run together. Set `MIN_MAPQ` in `config.env`
to change the shared mapping-quality threshold (default 20).
After changing caller code rerun the relevant steps explicitly.
After changing FASTQs, use `bash run.sh` to rebuild all dependent outputs.
A failed step and later steps remain pending. Ignore old output files until their steps finish.

Full runs stop if sample counts differ from 29 blood and 38 tumour. Check the dataset first.
For a separately confirmed cohort, set `EXPECTED_BLOOD` and `EXPECTED_TUMOR` in `config.env`
and update the study description to match.

Alignment takes longest. After an interruption start `bash run.sh` again.

## 4. Check before trusting the results

| Look at | Expect | If not |
|---|---|---|
| `results/qc/naming_check.txt` | `names consistent`, 29 blood + 38 tumor, no chrX/chrY | fix the inputs |
| output of step `homopolymers` | 407 main, 41 edge exceptions (22 cut, 19 too close) | wrong panel BED or reference |
| `results/qc/primer_check.txt` | BED is insert-only | if it says the BED contains primers: tell the mentor, edge homopolymers are unreliable |
| `results/qc/sample_qc_summary.tsv` | `fwd_frac` near 0.5, most sites callable | if reads come from one strand only, the both-strands rule rejects everything: report it |
| `results/cohort/noise_model.tsv`, column `source` | mostly `site_group` | many `prior`: depth too low |
| `n_misaligned` in `work/counts` | small against the informative reads | flanks fail to align: inspect these sites |
| germline calls | similar frequency in blood, tumour and gnomAD | a label with many tumours and no blood is a batch effect, not biology |
| `work/calls/rejected_candidates.tsv` | a recorded reason for every rejection | investigate missing strand or depth evidence |
| `work/calls/sample_summary.tsv` | review flags for unusual burden or shared signals | check run and library metadata before interpreting flagged calls |

## 5. Finish

1. Read `results/report/auto_summary.md`, then replace every `TODO` in `docs/REPORT.md`.
   Key calls may name a sample by its pseudonymous id ("T007, allele fraction 20%", from
   `work/calls/calls_per_sample.tsv`). Never use FASTQ file names, and do not commit the table itself.
2. Optional: load `results/deliverables/Homopolymer_Hotspots.bed` into Ion Reporter.
3. Commit `results/`, `resources/` and `docs/`. Check `git status` first: no file from `work/` or `data/`.

## Troubleshooting

| Symptom | Fix |
|---|---|
| `bwa` is killed | not enough RAM: close programs, lower `THREADS`, raise the WSL memory limit |
| `another run.sh is active`, but none is | delete the folder named in the message |
| `broken BAM` | disk full? free space, run again |
| gnomAD not reachable | the run goes on, alleles are marked `not_checked`; later `bash run.sh gnomad call report` |
| step `call` after changing code | `bash run.sh call report`; alignment and counts are kept |
