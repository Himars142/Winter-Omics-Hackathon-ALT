# ALT bonus: predicting homopolymer noise from sequence context

Team Quad Core, Winter Omics Hackathon (KSE, Dec 2026). ML bonus of the ALT track.

**Goal.** Learn from the cohort where homopolymer noise appears, so ALT can score a new panel
from the reference genome alone, before it is ordered.

## Result in three lines

1. Noise is a property of the site: blood (29 people) and tumour (38 people) rank the 406 runs
   almost the same way (Spearman 0.82), although their libraries differ about 2x in overall noise.
2. On Ion Torrent the noise depends on run length **and on the base the read sees**. A run read as
   C or A is noisier than the same run read from the other strand as G or T. For 4-base runs that is
   4.5% for C as read against 1.6% for G. Strand-aware prediction reaches Spearman 0.67 on held-out
   amplicons against 0.58 for one value per run.
3. Wider context (flank GC, entropy, neighbouring runs, position in the amplicon, pool) adds a small
   but real signal: inside 4-base runs LightGBM reaches 0.25 against 0.19 for the baseline and about 0
   with shuffled labels. Distance from the read start shows no effect (Spearman -0.04, p 0.27).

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

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
PYTHON=.venv/bin/python bash run_all.sh ~/Desktop/ml-private ~/Desktop/ksehack/BioHackathon_ALT_2026
```

Inputs it expects (none of them are in git):

- `ml-private/` from the team pipeline: `private/counts.tsv`, `private/calls/calls_per_sample.tsv`,
  `results/homopolymers/main.tsv`, `results/cohort/region_stats.tsv`
- dataset folder: `hg19.fasta`, `OncoPanel_Hotspot_210_Designed.bed`,
  `hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed`

All outputs go to `ml-private/ml_work/`, outside the repository. The full run takes about 15 s
on a laptop, plus about 20 s once to index hg19.

Score any other panel:

```bash
python score.py --fasta hg19.fasta --bed new_panel.bed --hotspots CHPv2_Hotspots.bed \
    --modeldir ml-private/ml_work/phase3 --library tumor --out new_panel_risk.tsv
```

## Method

**Unit and target.** One row per homopolymer of 4+ bases that fits inside an amplicon with 2+ bases
on each side (407 runs, the team's main-analysis set). Target: the pooled fraction of reads with a wrong
run length, on the logit scale. Samples that look like carriers (an allele at 30%+ and 20 points above
the group's 20th percentile) and sample-sites with a called germline or likely somatic variant are left
out first. Blood and tumour are centred on their own median before averaging, so the library difference
does not leak into the label. The labels agree with the team's `noise_mean` at Spearman 0.999.

**Strand model.** Ion Torrent reads are single-end, so each strand reads the run in its own direction.
The strand table re-orients every feature to the read: base as read, the two bases before and after the
run in read order, flank GC on each side, distance from the read start.

**Features (reference only).** Run length and base; flanking bases; interrupted runs (AAAAGA); flank GC,
entropy, longest other run, dinucleotide repeats; distance to amplicon ends, relative position, amplicon
length, pool; distance to the nearest other 4+ run. Depth and read quality are not features, so the
model applies to a panel that has not been sequenced yet.

**Models.** Baseline: median by (length, base). Ridge on one-hot features. LightGBM with small trees
(3 levels, 6 leaves), L2 = 5 and a monotone constraint on run length.

**Validation.** 5-fold GroupKFold by amplicon and, separately, by gene (no run of a held-out amplicon
or gene is seen in training). 95% CI by bootstrap over whole amplicons. Negative control: labels
shuffled within run length, 20 repeats.

## Limits

- One panel and one platform (Ion Torrent). The rules describe this chemistry and protocol; another
  platform needs its own training.
- Runs of 8+ bases are rare (6 runs). The model underestimates very long runs: ERBB4 A14 is predicted
  at about 34% against about 95% observed.
- Blood and tumour differ in tissue, sex and probably batch, so their noise levels cannot be compared
  directly; the model only uses the ranking within each group.
- No external panel was available. Grouped CV by amplicon and by gene is the best proxy for a new panel
  we have; real validation needs ALT's next panel.
