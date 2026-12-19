# Signal or noise? Homopolymer length changes on an Ion Torrent cancer panel

**Winter Omics Hackathon, ALT track, team Quad Core**

A homopolymer is a run of identical bases, such as `AAAAAA`. Ion Torrent often misreads its length by
one or two bases, which looks exactly like a real insertion or deletion. This repository answers three
questions for a 210-amplicon cancer panel sequenced in 29 blood samples and 38 tumours:

1. **Where** is the panel unstable?
2. **Which** observed length changes are noise, which are inherited and which could be somatic?
3. **Can the noise be predicted** for a new panel before it is ordered?

**Contents:**
[Results at a glance](#results-at-a-glance) ·
[Biological question](#the-biological-question) ·
[Method](#method-step-by-step) ·
[Results](#results) ·
[Machine learning](#bonus-predicting-noise-for-a-new-panel) ·
[Testing](#how-we-tested-the-pipeline) ·
[Limits](#limits) ·
[Recommendations](#recommendations-for-alt) ·
[Run it](#run-it) ·
[Files](#repository-map)

## Results at a glance

| Question | Answer |
|---|---|
| How many homopolymers? | 448 runs of 4 or more bases touch an amplicon. **407 can be measured**, 41 are cut by or too close to an amplicon edge |
| What drives the noise? | **Each extra base roughly doubles it** (×2.09). The read direction also matters: PDGFRA G4 is wrong in 1% of forward and 86% of reverse reads |
| Where is the panel least stable? | ERBB4 A14 (96% wrong reads), ATM T8 (44%), PDGFRA G4 (36%). 14 sites reach 20% |
| What are the length changes? | 53,574 observations are noise, **1 is germline heterozygous** (PTEN, 52% of reads), **7 are somatic candidates**, 2,690 stay unclassified |
| Do we trust the somatic candidates? | **None is confirmed.** Six of the seven come from one tumour, and most look like a technical effect |
| Can noise be predicted? | Yes, in part. Run length and the base *as it is read* rank new sites with ρ = 0.68. A complex model does no better |

### Where to find each part of the task

| Task | Output | Explanation |
|---|---|---|
| Warm-up: homopolymers ranked by length | [`main.tsv`](results/homopolymers/main.tsv), [`edge_exceptions.tsv`](results/homopolymers/edge_exceptions.tsv) | [Step 1](#1-find-the-homopolymers) |
| Hotspot BED for Ion Reporter | [`Homopolymer_Hotspots.bed`](results/deliverables/Homopolymer_Hotspots.bed) | [Step 1](#1-find-the-homopolymers) |
| Cohort statistics per region and allele | [`cohort_stats.tsv`](results/deliverables/cohort_stats.tsv) | [Steps 3 and 4](#3-measure-the-run-length-in-every-read) |
| Ranking of unstable regions | [`region_stats.tsv`](results/cohort/region_stats.tsv) | [Unstable regions](#where-the-panel-is-unstable) |
| Noise, germline or somatic | [`variant_summary.tsv`](results/variants/variant_summary.tsv), [`noise_summary.tsv`](results/variants/noise_summary.tsv) | [Step 6](#6-classify-noise-germline-or-somatic) |
| Short interpretation | [`docs/REPORT.md`](docs/REPORT.md) | [Results](#results) |
| Bonus: machine learning | [`panel_risk.tsv`](results/ml/panel_risk.tsv), [`score.py`](ml_bonus/score.py) | [Bonus](#bonus-predicting-noise-for-a-new-panel) |

## The biological question

**Why homopolymers are hard for this platform.** Ion Torrent adds one type of nucleotide at a time and
measures the released protons. A whole homopolymer is built in a single flow, so its length is read from
the *strength* of one signal. Going from 3 to 4 bases raises the signal by 33%, but going from 13 to 14 raises it
by only 8%. The longer the run, the harder it is to tell n from n + 1.

**What each origin should look like.** A changed length has three possible sources, and they leave
different traces. The classification is built on this table.

| | Sequencing noise | Germline heterozygous | Somatic mutation |
|---|---|---|---|
| Share of reads | low, but reaches 30% and more in long runs | near 50% | any, often below 50% because tumours contain normal cells and subclones |
| Other samples at the same site | all show it at a similar level | clean, apart from other carriers | clean |
| Two read directions | often unequal | equal | equal |
| Blood samples | present | may be present | absent |
| gnomAD | unreliable record or none | often present if common | usually absent |

**What the study design allows.** The 67 samples are 67 different people: 29 blood donors and
38 tumour donors. There is no healthy tissue from the tumour patients.

- Blood serves as a control group. It shows inherited alleles and technical artefacts, because a
  low-fraction signal in blood should not be a somatic mutation.
- Without a matched normal sample **no variant here can be proven to be somatic**. We therefore speak of
  somatic *candidates*. The class is called `somatic` in the tables because the task uses that word.

## Method, step by step

```mermaid
flowchart TD
    REF["hg19 + panel BED<br/>210 amplicons"] --> HP["1. Find homopolymers<br/>407 measurable runs"]
    FQ["FASTQ<br/>29 blood + 38 tumour"] --> AL["2. Align to the whole genome<br/>bwa mem, MAPQ 20 or more"]
    REF --> AL
    HP --> CO["3. Measure the run length<br/>inside every read, per strand"]
    AL --> CO
    CO --> ST["4. Cohort statistics and ranking<br/>of unstable regions"]
    CO --> NM["5. Noise model<br/>per site, allele and group"]
    NM --> CL["6. Classify every observation"]
    GN["gnomAD v2.1.1"] --> CL
    CL --> N["noise"]
    CL --> G["germline<br/>heterozygous"]
    CL --> S["somatic<br/>candidate"]
    CL --> U["unclassified"]
    CO --> ML["Bonus: predict noise<br/>from sequence alone"]
```

The reason for every rule and threshold is in [docs/METHODS.md](docs/METHODS.md). This section explains the main ideas.

### 1. Find the homopolymers

We scan hg19 for every run of 4 or more identical bases that touches an amplicon. Of these 448 runs,
**407 enter the analysis**: the run and at least 2 bases on each side lie inside an amplicon. The other 41
are listed separately. In 22 of them the amplicon ends inside the run. In 19 fewer than 2 bases remain beside it, so
a short run could not be told from a read that simply ended.

For each run the hotspot BED contains four alleles (−2, −1, +1 and +2 bases), 1,628 rows in total.

### 2. Align the reads

`bwa mem` aligns the reads to the **whole genome**, not only to the panel. Reads from pseudogenes such as
*PTENP1* then map to their true origin and do not create false variants in *PTEN*. We keep duplicates on
purpose. In amplicon sequencing all reads of an amplicon share their ends, so duplicate removal would
discard almost all the data.

### 3. Measure the run length in every read

An aligner may place the same deletion anywhere in a run, so we do not count gaps in the alignment. We
find the 2 reference bases on each side of the run **in the read itself** and count the bases between them.
The example uses the reference sequence around PTEN A6 (the reads are illustrations):

```text
                  anchor  run     anchor
reference   ...TTTA  AC  AAAAAA   TG  ATCT...
read 1      ...TTTA  AC  AAAAAA   TG  ATCT...    6 bases   reference length
read 2      ...TTTA  AC  AAAAAAA  TG  ATCT...    7 bases   +1
read 3      ...TTTA  AC  AAAAA    TG  ATCT...    5 bases   -1
read 4      ...TTTA  AC  AAA                     no right anchor: not counted
read 5      ...TTTA  AC  AACAAA   TG  ATCT...    other base inside: not counted
```

This gives 39.9 million length measurements. Every read is assigned to one of six groups (−2, −1, reference,
+1, +2, larger change), separately for forward and reverse reads.

### 4. Rank the regions

The **discordant fraction** of a site is the share of reads whose run length differs from the reference. We
use samples with at least 100 informative reads and average over samples.

Samples that look like carriers of a real variant are left out of this average. Otherwise a common harmless
polymorphism would look like an unstable region. Noise raises all samples at a site, whereas a
polymorphism raises only its carriers.

### 5. Model the noise of each site

A change is only interesting if it exceeds what is normal *for that site*. A level of 5% is expected at one
homopolymer and striking at another. We therefore fit a background model for every run,
allele and group from the cohort itself:

```math
X \sim \mathrm{BetaBinomial}(n,\ \mu\kappa,\ (1-\mu)\kappa)
```

- *X* is the number of reads with the changed length and *n* is the number of informative reads.
- **μ** is the usual error rate at this site.
- **κ** describes how well samples agree with each other. A small κ means that the error rate differs a lot between
  samples, so a high value in one sample is less surprising.

**Why not a simple binomial test?** It assumes the same error rate in every library, so each
slightly noisier library appears to carry variants. With the same means, a binomial test would give
**398 candidates instead of 53**.

Three safeguards protect the model:

- **A variant must not hide itself.** The samples with the highest signal are left out of the first fit and
  taken back only if they agree with it.
- **Noisy libraries are tested more strictly.** Each sample gets a multiplier equal to its typical excess noise at the
  *other* sites. It can only make the test stricter.
- **Blood and tumour have separate models,** because the two groups of libraries differ in their noise level.

### 6. Classify: noise, germline or somatic

```mermaid
flowchart TD
    A["One sample, one site, one length change (100+ informative reads)"] --> B["Above the background of the site?"]
    B -- "no, p of 0.05 or more" --> N(["noise"])
    B -- yes --> C["Strong signal? Adjusted p up to 0.001, 20+ reads, 3%+ of reads"]
    C -- no --> U(["unclassified"])
    C -- yes --> D["Seen in both read directions, above other samples in each?"]
    D -- no --> N
    D -- yes --> E["Share of reads between 30% and 70%?"]
    E -- yes --> G(["germline heterozygous"])
    E -- no --> F["Tumour, quiet site, allele not known from blood or gnomAD?"]
    F -- yes --> S(["somatic candidate"])
    F -- no --> U
```

The diagram shows the main path. [METHODS](docs/METHODS.md#7-calling-s07_callpy) lists the full rules, including homozygous
alleles and missing data.

**The "unclassified" class is intentional.** A signal that is too strong for clear noise but too weak for a
call should not be forced into a class.

**How many observations pass each filter** ([`calling_funnel.tsv`](results/variants/calling_funnel.tsv)):

| Stage | Observations left |
|---|---:|
| Tests: 100+ informative reads, four alleles per site | 106,756 |
| At least one read with a changed length | 56,272 |
| Adjusted p (Benjamini-Hochberg) ≤ 0.001 | 71 |
| 20+ changed reads and at least 3% of reads | 53 |
| Supported in both read directions, and above the 95th percentile of other samples in each | **10** |

Of these 10 calls, 1 is germline, 7 are somatic candidates and 2 are low-fraction signals in blood that stay unclassified.

**Three real examples.** "Expected" is the number of changed reads that the noise of the site predicts.

| | PTEN A6 +1, sample B001 | ALK C6 −1, sample T018 | VHL T5 −1, sample B018 |
|---|---|---|---|
| Changed reads | 266 of 508 (52.4%) | 170 of 889 (19.1%) | 107 of 778 (13.8%) |
| Expected | 13 | 46 | 52 |
| Adjusted p | 6e-256 | 1e-24 | 5e-4 |
| Forward / reverse | 49% / 54% | 21% / 17% | 7% / 21% |
| Reasoning | both directions agree, share near 50% | both directions agree, share too low for a heterozygote, not in gnomAD | forward reads are within the range of other samples (95th percentile 10%) |
| **Class** | **germline heterozygous** | **somatic candidate, low confidence** | **noise** |

Depth and significance alone would have accepted the VHL signal. The comparison of read directions rejects it.

**Population frequencies.** We query all 407 sites in gnomAD v2.1.1 (hg19) and count only records that pass gnomAD's
own filters, because gnomAD suffers from the same homopolymer errors. Example: a one-base deletion in NPM1 T13 has a
frequency near 30% in exomes, where it fails the filter, and about 4% in genomes.

## Results

### Where the panel is unstable

![Noise by homopolymer length](results/report/fig2_noise_by_length.png)

| Run length | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|
| Sites | 281 | 89 | 23 | 8 | 4 |
| Median wrong reads | 2.1% | 5.2% | 10.7% | 18.7% | 33.2% |

- **Length is the main driver.** Each extra base multiplies the noise by 2.09 (95% CI 1.96-2.24, up to 8 bases).
- **Long runs mostly lose bases.** At 8 bases the median is 27% deletions against 5% insertions.
- **G/C runs are noisier** than A/T runs of the same length (×1.39, 95% CI 1.23-1.57).
- **Length is not the whole story.** Some 4-base runs are among the worst sites because only one read
  direction fails:

| Rank | Site | Run | Wrong reads, mean | Forward | Reverse |
|---:|---|---|---:|---:|---:|
| 1 | ERBB4 chr2:212578379 | A14 | 95.7% | 93.8% | 96.1% |
| 2 | ATM chr11:108204733 | T8 | 43.8% | 36.9% | 57.3% |
| 3 | PDGFRA chr4:55144123 | **G4** | 36.3% | **1.2%** | **85.8%** |
| 4 | ATM chr11:108204717 | T8 | 34.9% | 38.2% | 35.0% |
| 5 | PTEN chr10:89711833 | T8 | 31.6% | 15.2% | 50.2% |

The mean averages over samples, while the two direction columns pool all reads, so the mean is not their midpoint.
ERBB4 A14 cannot be genotyped with this method, and NPM1 T13 has too few complete reads to be assessed at all.

<details>
<summary>The 20 least stable homopolymers (figure)</summary>

![Twenty least stable homopolymers in blood and tumour](results/report/fig1_top_unstable.png)

</details>

### What the length changes are

![Germline and somatic calls against the background of their own group](results/report/fig4_calls_vs_background.png)

**One germline variant.** Blood sample B001 carries an extra A in PTEN exon 8 in 52.4% of reads, equally in both
directions. This fits a heterozygous inherited variant. It shifts the reading frame of a tumour suppressor, and the
same length change is listed as a hotspot in CHPv2. It could be clinically relevant if an independent method confirms it.

Finding only one is plausible. Just four length alleles at our 407 sites have a reliable gnomAD frequency of 0.1%
or more, and three of them lie in ERBB4 A14 and NPM1 T13, which cannot be genotyped here.

**Seven somatic candidates, none confirmed.**

| Sample | Change | Changed reads | Same change in the blood sample with the same barcode number |
|---|---|---:|---|
| T018 | ALK C6 −1 | 19.1% | highest of 29 blood samples |
| T018 | ERBB2 G5 −1 | 16.7% | 9th of 29 |
| T018 | MET T4 +1 (intron) | 13.1% | highest of 29 |
| T018 | PIK3CA T6 −1 | 12.9% | highest of 29 |
| T018 | PIK3CA C5 −1 | 9.1% | 3rd of 29 |
| T018 | ATM A4 +1 | 4.9% | 10th of 29 |
| T024 | FLT3 C4 −1 | 9.0% | highest of 29 |

The biology is also weak for most of them. ALK, ERBB2, FLT3 and PIK3CA are oncogenes that drive cancer when they
are *activated*. A one-base shift of the reading frame usually destroys the protein instead. Loss of ATM would make
sense, but that signal has the lowest share of reads of the seven (30 of 610).

### Why do six candidates come from one tumour?

This was the most interesting observation in the data, so we tested four explanations.

| Explanation | Evidence | Verdict |
|---|---|---|
| Low depth | T018 has the lowest depth of the tumours (median 1,008 against 1,934), but depth does not predict the number of signals (ρ = −0.04). A tumour with a depth of 1,194 has none | not sufficient |
| Read quality | T018 has the lowest base quality of the tumours and three times the usual insertion rate | supported |
| Effect linked to the barcode | B018 is blood from a *different person* with the same barcode number. At 17 of 26 comparable T018 signals it is the highest of all blood samples | best supported |
| Microsatellite instability | This should affect long runs most. T018 is below the tumour median at 6 of 10 long runs | not supported, not excluded |

The 26 comparable signals are those before the read-direction filters.

![Correlation of site-specific errors between blood and tumour libraries](results/report/fig5_barcode_similarity.png)

The effect is not limited to one pair. For every blood-tumour pair we correlated how far each library deviates from its own
group at each site. **All 27 pairs with the same barcode number correlate positively**, although they come from different
people (permutation p = 0.00005). The shared pattern is weak in most pairs and strong in 018.

**Our reading:** different people are unlikely to share the same set of mutations, so a technical effect explains most of these
signals better. The data do not show what causes it. If T018 is removed and the models are refitted, no somatic candidate
remains. We therefore report **no convincing somatic length change**. Repeating the samples with another barcode, next to
healthy tissue of the same patients, would show which signals are real.

## Bonus: predicting noise for a new panel

**Goal.** Score the homopolymers of a new panel from its sequence alone, before anything is ordered or sequenced.

**The key finding is the read direction.** The same G/C run is read as C from one strand and as G from the other.
Four-base runs have a median of **4.45% wrong reads when read as C and 1.63% when read as G**. A single value per site hides
this difference.

![Noise by run length and by base as it is read](results/ml/fig2_risk_curve.png)

**Validation.** Predictions were tested on amplicons that the model had never seen (five folds), then again on unseen genes.

| Prediction | ρ, unseen amplicons | ρ, unseen genes |
|---|---:|---:|
| Simple rule: median by length and base as read | **0.675** | 0.676 |
| LightGBM, each direction scored separately | 0.669 | 0.678 |
| Ridge regression, each direction scored separately | 0.663 | 0.670 |
| LightGBM, one value per site | 0.567 | |

- **Scoring both directions clearly helps:** 0.567 → 0.669 (95% CI of the gain +0.065 to +0.145).
- **The complex model does not beat the simple rule** (95% CI of the difference −0.036 to +0.023). A designer can use length and base as read.
- **Negative control:** with shuffled labels the performance on 4-base runs falls from 0.350 to −0.013.

`score.py` takes the BED file of a new panel and returns the expected noise and a risk tier for every homopolymer. On this
panel it marks 122 of 407 sites as high priority. It underestimates very long runs (ERBB4 A14). Details: [ml_bonus/README.md](ml_bonus/README.md).

## How we tested the pipeline

There is no ground truth for these samples, so we tested the method itself.

| Check | Result |
|---|---|
| Unit tests for read measurement, noise model, decision rules and input errors | pass |
| End-to-end run on 35 synthetic samples with planted variants | germline and somatic variants are found with the right label, a one-strand artefact is rejected, nothing else is called |
| Negative control: 80 synthetic libraries that contain only noise | 0 false candidates in 130,240 tests |
| Removing T018 and refitting the models | the germline call does not depend on it, the somatic candidates do |

**What was fixed in advance.** The thresholds for depth, read number, allele fraction, adjusted p and germline range were set
before we saw any result. The sample multiplier, the comparison of each direction with other samples and the read-quality check were added
after the first run, which had given 12 somatic candidates. These later rules are exploratory and need independent data.

## Limits

- **No matched normal samples.** A somatic origin cannot be proven, and a somatic variant near 50% would be labelled germline.
- **"Noise" means compatible with the background.** A weak true variant at a noisy site can be hidden in this class.
- **Blood and tumour differ** in tissue, sex and probably sequencing batch, so we do not interpret why blood is noisier.
- **Runs of 3 bases that grow to 4** in a patient are not detected, because sites are taken from the reference.
- **The machine-learning rule was tested on one panel only.**

## Recommendations for ALT

1. Do not trust length calls at the 14 sites with 20% or more wrong reads. Do not genotype ERBB4 A14 or NPM1 T13 with this panel.
2. Always compare both read directions. An average can hide a direction that fails.
3. Compare each candidate with other samples that used the same barcode number. Repeat T018 with another barcode.
4. Score a new panel before ordering it, and check the worse direction near important hotspots.

## Run it

Needs Linux, macOS or Windows with WSL2, 8 GB of free RAM and about 25 GB of disk.

```bash
conda env create -f environment.yml
conda activate homopolymers
cp config.example.env config.env          # set DATA_DIR and WORK_DIR

python -m unittest discover tests         # synthetic data, no patient data needed
python tests/validate_panel_noise.py      # negative control

SMOKE=1 bash run.sh                       # technical test: 2 + 2 samples, 50,000 reads each
bash run.sh                               # full run
bash run.sh status                        # progress
```

- `DATA_DIR` may hold the original zip. It is unpacked automatically.
- The bwa index takes 1-1.5 hours once. From alignment to report, the full cohort took 17 minutes on a 4-core laptop.
- The run can be interrupted at any time. Start `bash run.sh` again and it continues. To repeat single steps, name them:
  `bash run.sh call report`.
- Input files are checked by SHA-256. If one changes, everything that depends on it is rebuilt.

Two optional scripts run after the pipeline and produce the evidence behind the candidates. They read `work/` by default. Set
`WORK_DIR` in the shell if yours is elsewhere.

```bash
python scripts/evidence_figures.py        # filter table, figures 4 and 5
python scripts/library_check.py           # depth, read quality and barcode tests
```

To score another panel:

```bash
python -m venv venv
venv/bin/pip install -r ml_bonus/requirements.txt
venv/bin/python ml_bonus/score.py --fasta data/hg19.fasta --bed new_panel.bed \
    --modeldir ml_bonus/model --library tumor --out new_panel_risk.tsv
```

[docs/RUNBOOK.md](docs/RUNBOOK.md) has the detailed procedure, the checks between steps and troubleshooting.

## Repository map

| Path | Content |
|---|---|
| [`docs/REPORT.md`](docs/REPORT.md) | full results and interpretation |
| [`docs/METHODS.md`](docs/METHODS.md) | every rule and threshold with its reason |
| [`docs/RUNBOOK.md`](docs/RUNBOOK.md) | how to run and check the pipeline |
| [`run.sh`](run.sh) | the whole pipeline, resumable |
| [`scripts/`](scripts) | one script per step, see below |
| [`ml_bonus/`](ml_bonus) | training, validation, trained model and `score.py` |
| [`tests/`](tests) | unit tests, end-to-end test and negative control |
| [`results/`](results) | all cohort-level tables and figures |

<details>
<summary>Pipeline steps and scripts</summary>

| Step | Script | Output |
|---|---|---|
| `data` | `s00_prepare.py` | unpacked data, chromosome naming check, sample sheet |
| `index` | `run.sh` | bwa index of hg19 |
| `homopolymers` | `s01_homopolymers.py` | homopolymer table, edge exceptions, hotspot BED (Deliverable A) |
| `align` | `run.sh` | sorted, indexed BAM per sample |
| `primers` | `s03_primer_check.py` | check that the BED holds inserts without primers |
| `count` | `s04_count.py` | run length per read, by length change and strand |
| `cohort` | `s05_cohort.py` | stability ranking, noise model |
| `gnomad` | `s06_gnomad.py` | population frequency of each length allele |
| `call` | `s07_call.py`, `call_qc.py` | classification, cohort statistics (Deliverable B) |
| `report` | `s08_report.py` | figures 1-3, [`auto_summary.md`](results/report/auto_summary.md) |

`scripts/hplib.py` holds the shared logic: read measurement, noise model and decision table.
`results/warmup/` and `scripts/warmup_homopolymers.py` are the first version of the warm-up, replaced by step `homopolymers`.

</details>

<details>
<summary>Result files</summary>

| File | Content |
|---|---|
| `results/homopolymers/main.tsv` | 407 analysed homopolymers with coordinates, base, length and gene, longest first |
| `results/homopolymers/edge_exceptions.tsv` | 41 runs cut by, or too close to, an amplicon edge |
| `results/deliverables/Homopolymer_Hotspots.bed` | **Deliverable A**: hotspot BED for Ion Reporter |
| `results/deliverables/cohort_stats.tsv` | **Deliverable B**: cohort statistics, same rows as A |
| `results/cohort/region_stats.tsv` | stability ranking with mean, median and SD, by group and direction |
| `results/cohort/noise_model.tsv` | fitted μ and κ for every site, allele and group |
| `results/cohort/gnomad.tsv` | gnomAD status and frequency of each allele |
| `results/variants/variant_summary.tsv` | passing calls at cohort level, without sample ids |
| `results/variants/noise_summary.tsv` | noise counts by reason |
| `results/variants/calling_funnel.tsv` | observations left after each filter |
| `results/qc/` | naming, primer, depth and library checks |
| `results/ml/` | validation metrics, panel risk scores and figures |

Tables per sample stay in `work/calls/` and are not published: `classification.tsv` (classes with evidence),
`observed_alleles.tsv` (all observations), `calls_per_sample.tsv`, `rejected_candidates.tsv` and `sample_summary.tsv`.

</details>

## Data protection

The data is under NDA. `data/`, `work/`, FASTQ, BAM and per-patient tables are ignored by git. `results/` holds cohort-level
output only. Single samples are named by pseudonymous id (`T018`). The only step that uses the network is `gnomad`, which sends public
panel coordinates.
