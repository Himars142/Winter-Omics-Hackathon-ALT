# ALT bonus: predicting homopolymer noise from sequence context

Team Quad Core, Winter Omics Hackathon (KSE, Dec 2026). ML bonus of the ALT track.

**Goal.** Learn from the cohort where homopolymer noise appears, so ALT can score a new panel
from the reference genome alone, before it is ordered.

## Results on the refreshed 67-sample cohort

The most useful design rule is to score both orientations. Among 124 four-base G/C runs,
median discordance was 4.45% when read as C and 1.63% when read as G. Blood and tumour
rankings correlated at ρ = 0.822 across the 405 sites measured in both groups.

| Prediction of strand noise | Held-out amplicons, ρ | 95% interval | Four-base runs, ρ |
|---|---:|---:|---:|
| Median by length and base as read | 0.675 | 0.624–0.720 | 0.364 |
| Strand LightGBM | 0.669 | 0.619–0.712 | 0.350 |
| Strand ridge regression | 0.663 | 0.612–0.717 | 0.348 |
| One site LightGBM prediction assigned to both strands | 0.567 | 0.502–0.625 | — |

The paired 95% interval for strand LightGBM minus the site model was +0.065 to +0.145.
Against the strand baseline it was −0.036 to +0.023. The data support using orientation.
The extra sequence features showed no clear gain over length and base as read.
With whole genes held out, strand LightGBM scored 0.678 and the baseline scored 0.676.
After adjusting for length and base, distance from the read start showed little
association with discordance (ρ = −0.039, nominal p = 0.262).

[Validation metrics](../results/ml/cv_report.json) · [Observed rates](../results/ml/rules_len_base.tsv) ·
[Panel scores](../results/ml/panel_risk.tsv) · [Presentation notes](slides.md)

## What is in this folder

| File | Step |
|---|---|
| `build_dataset.py` | site table: reference-only features from the panel BED + flanks, noise labels from the team's read counts, with carriers and called variants masked |
| `train.py` | site model and site x strand model, grouped CV by amplicon and by gene, group-bootstrap CI, shuffled-label control |
| `analyze.py` | final strand-aware LightGBM, SHAP, length x base rule table, read-position test, CHPv2/COSMIC overlap, per-strand noise background |
| `score.py` | **CLI for a new panel**: BED + hg19 -> expected noise per run and strand, risk tier, top reasons, hotspots |
| `figures.py` | three presentation figures |
| `run_all.sh` | the whole pipeline in one command |

## Reproduce

From the repository root, use a fresh private directory and the current classified package.
The count and call tables must stay outside Git. The example assumes hg19 and the two
original BED files are in `data/`.

```bash
python3 -m venv work/ml-venv
work/ml-venv/bin/pip install -r ml_bonus/requirements.txt
unzip work/ml-private-classified.zip -d work/ml-current
work/ml-venv/bin/python ml_bonus/test_validation.py
PYTHON=work/ml-venv/bin/python bash ml_bonus/run_all.sh work/ml-current data
```

The run reads `private/counts.tsv`, `private/calls/calls_per_sample.tsv`,
`results/homopolymers/main.tsv` and `results/cohort/region_stats.tsv` from the package.
The refreshed data used 19 carrier-like and eight called sample–site masks. Masks can overlap.
[Selected aggregate outputs](../results/ml/) are included here. The fitted model is in
[`model/`](model/). It holds sequence features and tree thresholds only. All other intermediates remain
in the private directory under `ml_work/`.

Score another panel with the trained model.

```bash
work/ml-venv/bin/python ml_bonus/score.py --fasta data/hg19.fasta --bed new_panel.bed \
    --modeldir ml_bonus/model --library tumor --out work/new_panel_risk.tsv
```

Use a BED with unique amplicon IDs and chromosome names matching the FASTA.
The CLI also accepts an optional `--hotspots` BED. Risk tiers use the higher centred
strand score and the training distribution's median and 80th percentile. They are
relative screening priorities. The site percentage averages the two strand predictions.
Scores on the original panel come from the final model fitted to all labelled runs.
Use the grouped validation results above for performance estimates.

## Method

**Unit and target.** One row per homopolymer of 4+ bases that fits inside an amplicon with 2+ bases
on each side (407 runs, the team's main-analysis set). Target: the pooled fraction of reads with a wrong
run length, on the logit scale. Samples that look like carriers (an allele at 30%+ and 20 points above
the group's 20th percentile) and sample-sites with a called germline or likely somatic variant are left
out first. Blood and tumour are centred on their own median before averaging, so the library difference
does not leak into the label. The pooled group rates correlate at ρ = 0.999 with their corresponding cohort noise
means. The main analysis weights samples equally. This model pools reads and excludes
additional called variants. It uses 406 labelled sites. NPM1 T13 is scored only.

**Strand model.** Ion Torrent reads are single-end, so each strand reads the run in its own direction.
The strand table re-orients every feature to the read: base as read, the two bases before and after the
run in read order, flank GC on each side, distance from the read start.

**Features (reference only).** Run length and base; flanking bases; interrupted runs (AAAAGA); flank GC,
entropy, longest other run, dinucleotide repeats; distance to amplicon ends, relative position, amplicon
length, pool; distance to the nearest other 4+ run. Depth and read quality are not features, so the
model applies to a panel that has not been sequenced yet.

**Models.** The baseline uses median noise by length and A/T versus G/C for sites, or length and the oriented base for strands. Ridge on one-hot features. LightGBM with small trees
(3 levels, 6 leaves), L2 = 5 and a monotone constraint on run length.

**Validation.** Five grouped folds hold out whole amplicons and, separately, whole genes.
Both strands stay together. Each fold estimates group and strand medians only on its training
sites. We apply those medians to both parts of the fold. Point estimates pool out-of-fold
predictions. We resample whole groups 1,000 times, pairing predictions when comparing models.
The negative control shuffles training targets within run length for 20 repeats and refits
LightGBM. On four-base runs the mean control ρ was −0.013 for strands and 0.001 for sites.

## Limits

- One panel and one platform (Ion Torrent). The rules describe this chemistry and protocol; another
  platform needs its own training.
- Runs of 8+ bases are rare (6 runs). The model underestimates very long runs: ERBB4 A14 is predicted
  at 33.4% with tumour calibration. Measured pooled discordance exceeds 95%.
- Blood and tumour differ in tissue, sex and probably batch, so their noise levels cannot be compared
  directly; the model only uses the ranking within each group.
- No external panel was available. Grouped CV by amplicon and by gene is the best proxy for a new panel
  we have; real validation needs ALT's next panel.
