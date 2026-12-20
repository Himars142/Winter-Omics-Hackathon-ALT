# ALT bonus: predicting homopolymer noise from sequence context

Team Quad Core · Winter Omics Hackathon · ALT track

Estimate how often read lengths will disagree with the reference using hg19 and
the proposed amplicon coordinates. The trained model can score a panel before sequencing.
The main variant caller uses measured cohort backgrounds independently of this model.

## Results on the 67-sample cohort

Score both read directions. Among 124 four-base G/C runs,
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

## Workflow

| File | Step |
|---|---|
| `build_dataset.py` | Build sequence and panel features, then join targets from masked read counts. |
| `train.py` | Compare site and strand models with grouped cross-validation, bootstrap intervals and a shuffled-label control. |
| `analyze.py` | Fit the final model, explain predictions and summarise observed rates, read position and hotspot overlap. |
| `score.py` | Score a new panel and report strand percentages, relative risk and the features contributing to each prediction. |
| `figures.py` | Plot group agreement, noise by oriented base and validation performance. |
| `run_all.sh` | Run all ML steps from a classified private package. |

## Score a new panel

The [bundled model](model/) includes fitted trees, preprocessing parameters, calibration
medians and risk thresholds. Scoring requires no private cohort files. Run from the repository root.

```bash
python3 -m venv work/ml-venv
work/ml-venv/bin/pip install -r ml_bonus/requirements.txt
work/ml-venv/bin/python -m unittest discover -s ml_bonus
work/ml-venv/bin/python ml_bonus/score.py --fasta data/hg19.fasta --bed new_panel.bed \
    --modeldir ml_bonus/model --library tumor --out work/new_panel_risk.tsv
```

Use insert coordinates with four tab-separated fields for chromosome, zero-based start,
exclusive end and unique amplicon ID. Contig names must match the FASTA. Column six can
include `Pool=N`. Supply `--hotspots` with a CHPv2 BED for gene names and nearby hotspot IDs.
Without it, the gene column uses amplicon IDs.

- `noise_fwd_pct` and `noise_rev_pct` use the requested library calibration (`tumor` by
  default or `blood`). `noise_site_pct` averages the two percentages.
- `worse_strand` identifies the larger calibrated percentage. `top_reasons` lists three
  model features ranked by contribution on that strand. These are model explanations.
- `risk_tier` compares the larger **centred** strand prediction with the training median
  and 80th percentile. This relative priority can differ from the ranking by site percentage.
  The published panel has 122 high, 154 medium and 131 low priority runs.

## Reproduce

Training needs the private classified package, supplied separately. The core runner writes
individual sample count files. It does not create this archive. Use the environment above
and a fresh extraction directory. The reference and both BEDs must be directly in `data/`
or in the directory passed as the second argument.

```bash
unzip work/ml-private-classified.zip -d work/ml-current
PYTHON=work/ml-venv/bin/python bash ml_bonus/run_all.sh work/ml-current data
```

The package must contain `private/counts.tsv`, `private/calls/calls_per_sample.tsv`,
`results/homopolymers/main.tsv` and `results/cohort/region_stats.tsv` from the same run.
The script writes into `work/ml-current/ml_work/`. See `phase2/` for held-out predictions
and metrics, `phase3/` for model files and scores, and `figures/` for presentation plots.
SHAP point placement can vary between runs. The command leaves [published results](../results/ml/)
and the bundled model unchanged.

The published panel scores use the final fit and tumour calibration.
[Hotspot overlap](../results/ml/cosmic_overlap.tsv) instead averages predictions across
both calibrations and both directions. Overlap includes adjacent positions and does
not imply that the hotspot represents the same length change.

## Method

**Targets.** Of 407 eligible sites, 406 had usable measurements. NPM1 T13 was scored
without a training target. For each sample and site, require 100 informative reads.
Exclude likely carriers when an alternate fraction reaches 30% and exceeds the group’s
20th percentile by at least 20 percentage points. Also exclude sites in samples with a
called germline or likely somatic allele. The 19 carrier-like and eight call-based exclusions
can overlap.

Pool discordant reads within each group, adding half a read to both reference and
discordant counts. Transform rates to log odds, subtract the group median and average
across available groups. The strand model repeats this separately for each orientation.
The main cohort analysis weights samples equally. The ML targets pool reads.

**Predictors.** Use run length, base, neighbouring sequence, GC content, sequence complexity,
distances to other runs and amplicon ends, insert length and pool. The strand model reverses
and complements the sequence for reverse reads. The amplicon edge approximates the read
start. Depth affects target eligibility, pooled rates and training weights. No read counts enter the scoring features.

**Models.** The baseline groups sites by length and A/T versus G/C. For strand predictions
it groups by length and the base in read orientation. Each group gets its training median.
Missing groups use the median at the nearest available length. Ridge regression uses
standardised features with one-hot encoding. LightGBM uses trees of depth at most three,
up to six leaves, L2 regularisation of 5 and a monotone constraint on run length.

**Validation.** Five grouped folds hold out whole amplicons and, separately, whole genes.
Both strands stay together. Each fold estimates group and strand medians only on its training
sites. We apply those medians to both parts of the fold. Point estimates pool out-of-fold
predictions. We resample whole groups 1,000 times, pairing predictions when comparing models.
The negative control shuffles training targets within run length for 20 repeats and refits
LightGBM. On four-base runs the mean control ρ was −0.013 for strands and 0.001 for sites.

## Limits

- Training and testing used one Ion Torrent panel. Transfer to other panels or platforms remains untested.
- Only five of six runs of eight or more bases had training targets. The model predicted
  33.4% discordance at ERBB4 A14 with tumour calibration. Measured pooled discordance exceeded 95%.
- Blood and tumour differ in tissue, sex and probably batch, so their noise levels cannot be compared
  directly. Group-specific calibration preserves that difference.
- Grouped validation estimates performance within this panel. Use held-out metrics for comparisons.
