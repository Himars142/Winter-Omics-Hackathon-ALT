# Methods: what was done at each step, and why

> Full cohort run on 19 December 2026. The separate ML analysis uses counts and calls from the same 67 samples.

The principal thresholds are defined in [hplib.py](../scripts/hplib.py),
[call_qc.py](../scripts/call_qc.py) and [s07_call.py](../scripts/s07_call.py).
The cohort lacks independently confirmed labels.

**What was decided before and after seeing results.** The thresholds of the first caller (depth,
alternate reads, allele fraction, adjusted p, strand share, germline bands) were fixed before any result
was seen. The first full run then gave 12 likely somatic alleles, 11 of them in one tumour (T018).
After that we added the sample background multiplier, the strand comparison with peer samples, the
read-quality gap, the lower confidence for alleles also seen off-band in blood, and the three-class
output. With them, 7 somatic candidates remain, 6 of them in T018. These later rules are
therefore exploratory: they were not tested on independent data.

## Study design

- The 67 samples are 67 people: 29 blood donors (female cancer patients, non-haematological)
  and 38 tumour donors (male). Equal barcode numbers do not mean the same person.
- Blood provides a comparison group for recurrent alleles and technical patterns.
  A low-fraction signal in blood may reflect artefact or mosaicism. The caller leaves
  such passing signals outside the three task classes.
- A tumour without its matched normal cannot prove that a variant is somatic. The detailed label is
  therefore `likely_somatic`. The three-class output uses the task's word `somatic` for the same
  calls, which remain candidates.

## 0. Input checks (`s00_prepare.py`)

- Full runs require 29 blood and 38 tumour FASTQs by default. Smoke runs select two per group.
  Before resuming, the pipeline compares FASTQ paths and SHA-256 digests with the private manifest.
  A second manifest covers the FASTA and both BED digests, output directory and MAPQ.
  The shared BWA index records the reference digest. Changed reads invalidate the corresponding
  BAMs and counts. A changed reference invalidates all alignments. The pipeline checks that
  completed stages still have their required files before skipping them.
- BED starts must be nonnegative. Zero-width intervals are allowed only for hotspots.
  Each sample must provide exactly one row per expected run with nonnegative integer counts.
- Contig names of the reference and both BEDs are compared. If one uses `chr1` and the other
  `1`, the BED copy is renamed, never the reference.
- The panel contains no chrX or chrY amplicons. The caller assumes male tumour donors
  and treats chrX/Y as haploid. Review that assumption before applying it to another cohort.

## 1. Homopolymers (`s01_homopolymers.py`)

- Every run of 4 or more identical bases that touches an amplicon is taken at its full genomic
  length and listed once.
- **Main analysis (407 runs):** the run and at least 2 bases on each side lie inside an amplicon.
- **Edge exceptions (41 runs), two reasons:**
  - `cut_by_amplicon_edge` (22): the run continues beyond the amplicon, its length cannot be seen.
  - `too_close_to_edge` (19): the run fits, but fewer than 2 bases remain beside it. Reads end at
    the amplicon edge, so a short run cannot be told from a read that stopped early.
- Gene names come from the CHPv2 file (`CHP2_<GENE>_<n>`) by overlap with the amplicon. They
  use the nearest CHPv2 entry within 50 kb when no entry overlaps. The prefix `~` marks this fallback.

## 2. Alignment (`run.sh align`)

- `bwa mem` against the whole genome, not only the panel. Reads from pseudogenes (for example
  PTENP1) can then map outside the panel, reducing the risk of false calls.
- Only primary alignments with mapping quality of 20 or more are used.
- Duplicates are not removed: in amplicon sequencing all reads of an amplicon share their ends,
  so duplicate marking would discard nearly everything.

## 3. Are primers trimmed? (`s03_primer_check.py`)

The 5' end of each read is compared with the amplicon border in 5 samples per group.

| Median offset | Meaning |
|---|---|
| about 0 | reads are trimmed, BED is insert-only |
| -10 or less (reads start outside) | reads still contain primers, BED is insert-only |
| +10 or more (reads start inside) | the BED contains primers |

Soft-clipped read ends are counted too: they reveal adapters or other technical sequence.

Result: the median offset is -3 nt in blood and -4 nt in tumour, so the script reports trimmed reads
and an insert-only BED. In 15 (blood) and 16 (tumour) of 210 amplicons the median is -10 or less. An
offset near 0 would also appear if both the reads and the BED contained primers.

## 4. Counting (`s04_count.py`)

- The length is measured on the read itself, not taken from the alignment gaps. An aligner may put
  the same deletion at any position in a run, or beside it. We find the 2 reference bases on each
  side of the run in the read and count the bases between them.
- A read counts only if it covers the run and both flanks and the flanks match the reference.
  Other reads are counted separately (`n_edge`, `n_misaligned`). A read with another base inside
  the run goes to `n_impure`, because substitutions are out of scope.
- Each informative read–run measurement falls into one bin, -2, -1, reference, +1, +2, or a change of more than 2 nt.
  Strands are counted separately.

## 5. Stability and noise (`s05_cohort.py`)

- **Discordant fraction** = reads whose length differs from the reference / informative reads.
- A sample contributes to a homopolymer with 100 or more informative reads. Below that, one read is
  over 1% and the fraction is too coarse.
- `median_depth` and `n_samples` refer to callable samples. `median_depth_all` includes
  low-depth samples. `n_noise` counts callable non-carriers and equals `n_blood + n_tumor`.
- **Two versions are reported.** `raw` uses all callable samples. `noise` leaves out samples that look like
  carriers of a real variant. The ranking uses the `noise` mean: otherwise a common harmless
  polymorphism would look like an unstable region.
- **Carrier-like** = an allele at 30% or more and at least 20 points above the site's baseline
  (the 20th percentile of the group). If that baseline reaches 80%, the main caller uses the 30%
  cutoff alone because the reference allele may be rare. The ML mask always requires both conditions.
- **Noise model:** a beta-binomial per homopolymer, allele and group. A plain binomial with a fixed mean
  can underestimate variation between libraries and inflate the number of candidates.
- We minimise the beta-binomial negative log likelihood by bounded L-BFGS-B with analytic
  derivatives. Failed or nonfinite solutions trigger a bounded Nelder–Mead retry. A second
  failure stops the run. The caller rejects invalid model inputs and nonfinite probabilities
  before multiple-testing correction.
- **Robust fit:** the 10% of samples with the highest fraction are left out of the first fit, and
  each iteration reassesses every sample. At most the same number of observations with
  upper-tail p below 0.0001 are excluded. The fit stops at stable membership or after four refits.
- Blood and tumour have separate models because their libraries may differ. With fewer than 15 usable
  samples the model pools both groups, then runs of equal base and length. If neither has enough observations, it uses μ = 0.02 and κ = 20.
- In the full run 3,200 of 3,256 models use their own site and group, 48 use both groups and 8 use a
  fixed vague prior. The 8 belong to NPM1 T13, where no sample reaches 100 informative reads.

## 6. Population frequency (`s06_gnomad.py`)

- gnomAD v2.1.1, the release on hg19/GRCh37. All 407 runs are queried by public coordinates, so the
  requests contain no patient data. The step reads `resources/gnomad_cache.json` first and queries only missing sites.
- For a matching length change, sum allele counts and denominators over exome and genome
  records with nonzero counts. `gnomad_af_pass` uses only records that pass filtering.
  `gnomad_af_raw` also includes filtered records. A `filtered_only` result indicates uncertain
  evidence. `absent` means no matching record was found. `not_checked` means no result was available.
- Of the 1,628 alleles (407 runs x 4 length changes), 36 have a reliable record, 15 only a filtered one
  and 1,577 none. Only 4 reach a reliable frequency of 0.1%.

## 7. Calling (`s07_call.py`)

### Sample background and strand checks

For each callable non-carrier run, divide the sample's discordant fraction by
the median among callable non-carriers of its group at the same run. Skip
zero medians and groups with fewer than 15 usable libraries. For each target,
take the median of these ratios at **other** runs. Use 1 if fewer than 30
ratios remain and floor the multiplier at 1. This protects against isolated
outliers and avoids relaxing the test for cleaner libraries.

Multiply the fitted allele mean by this factor (cap at 0.99999), keeping
the fitted concentration. Use this adjusted mean for the beta-binomial
upper tail. For tails below 1e-8, sum the probability mass directly to reduce
subtraction error. Apply Benjamini–Hochberg separately in each group over
all callable sample–allele tests, including zero counts, before filtering.
The original regional statistics and fitted model stay available for comparison.

The first three rules define a candidate. The remaining rules decide whether it passes
to detailed labelling. The internal column `real` indicates passage through these filters.
It makes no claim about biological origin.

| Rule | Reason |
|---|---|
| 100+ informative reads | reliable fraction |
| 20+ alt reads and allele fraction of 3% or more | analysis thresholds to limit weak signals |
| adjusted p (Benjamini-Hochberg) of 0.001 or less against the site's noise | up to 407 x 4 x 67 = 109,076 tests, so correction is needed |
| 3+ alt reads on each strand, 10-90% of them forward | flow-signal errors often favour one strand |
| strand AF above each strand’s peer 95th percentile | control for asymmetric background at the same site |
| not below 20% of a called neighbouring variant allele | reads of a true -1 allele also slip to -2 |

For each strand compare alternate reads divided by informative reads on
that strand to other non-carrier samples in the same group at that allele.
Require 20 informative reads on that strand in the target and each peer,
and 15 eligible peers. A failed comparison rejects the candidate. If a
comparison is unavailable and the other does not fail, withhold the class
and record insufficient strand background.

### Review of clustered signals

The median multiplier may miss a few very noisy sites. We therefore flag libraries with at least
three pre-strand candidates whose candidate rate exceeds the upper quartile plus three
interquartile ranges within the group. The denominator counts all callable allele tests.
We also flag both samples when a blood and tumour barcode number shares at least two
candidate alleles. Matching requires the same run and signed length change. Equal barcode
numbers do not establish shared donors or a common sequencing run.

These exploratory checks reduce confidence to low for every passing call in a flagged library.
They leave p-values, class assignments and cohort membership intact. Both checks flag
B018 and T018 in this dataset. `work/calls/sample_summary.tsv` gives both checks per library.

### Library check (`library_check.py`, optional)

This check was added after the candidates had been seen. It explains them and does not change any label.
Run it after `call`: `python scripts/library_check.py`. It writes `results/qc/library_check.txt`.

- **Shared errors by barcode number.** For each run, strand and single-base change we take the log error
  rate of a library minus the median of its group. Carrier-like samples, sites below 100 informative
  reads and strands below 50 are left out. We correlate these deviations between every blood and every
  tumour library, then compare pairs with equal barcode numbers with all others. The p-value comes
  from 20,000 permutations of the tumour labels.
- **Candidate overlap.** For tumours with passing calls, we rank the blood library with the same
  number among all blood libraries at each candidate allele.
- **Library quality.** Base quality, insertions, deletions and mismatches per 100 bases in a 10%
  sample of the on-panel reads, and the rank correlation of depth with the number of candidates.

### Evidence table and figures (`evidence_figures.py`, optional)

Run it after `call`: `python scripts/evidence_figures.py`. It changes no label. It writes
`results/variants/calling_funnel.tsv` (observations left after each filter) and figures 4 and 5 in
`results/report/`. The last rows of the table repeat the test with a plain binomial at the same
adjusted means: 398 instead of 53 observations pass the significance, read and fraction limits.
This shows the effect of modelling the variation between samples.

### Detailed labels and confidence

| Sample | Allele fraction | Other evidence | Label |
|---|---|---|---|
| blood | 30-70% / 80%+ | | `germline_het` / `germline_hom` |
| blood | other | | `blood_lowaf_technical_or_mosaic` |
| tumour | 30-70% / 80%+ | | `germline_het` / `germline_hom`; confidence `high` if also in blood or gnomAD (0.1%+), else `medium` |
| tumour | other | germline in blood, or gnomAD 0.1%+ | `germline_offband` (possible germline allele at an atypical fraction) |
| tumour | other | noisy site | `noisy_site_unclassified` |
| tumour | other | gnomAD 0.01-0.1%, or filtered record only | `uncertain_population_evidence` |
| tumour | other | none of the above and fewer than 15 callable blood samples | `insufficient_blood_coverage` (low confidence) |
| tumour | other | none of the above and at least 15 callable blood samples | **`likely_somatic`** |

- A callable blood sample has at least 100 informative reads at this run. The minimum of 15
  uses the same sample count as the site model as a conservative heuristic. It has not been
  validated as a cutoff for somatic origin. It applies only to otherwise likely somatic calls.
- The 30-70% band is wider than for substitutions because slippage and amplification bias shift the
  fraction of length alleles.
- A site is noisy if its median noise is 20% or more, or if at least 2 and at least 5% of blood samples
  have a passing off-band call at the same allele.
- `likely_somatic` has confidence `high` if the allele is a CHPv2 hotspot at 5% or more, `low` below 5%
  or if gnomAD was not checked, otherwise `medium`.

For passing calls, reread the indexed BAM with the counting filters and
compare whole-read mean Phred scores within each strand. Weight reference
minus alternate differences by alternate read count. A gap of at least 3
lowers confidence. So does missing comparison data (except for homozygotes)
or an off-band blood call at a likely somatic allele. Each strand needs
20 reference reads with quality scores and at least one scored alternate.
Whole-read quality is an indirect measure and cannot establish the origin of an indel.

### Three-class output

`work/calls/observed_alleles.tsv` retains each tested allele with ≥1 alternate
read, the model inputs, evidence and detailed label. A blank class means
the model abstained. `work/calls/classification.tsv` includes only assignments.

| Class | Evidence |
|---|---|
| `noise` | raw upper-tail p ≥0.05 under the sample-adjusted model, stutter, or significant candidate rejected by strand checks |
| `germline_heterozygous` | passing `germline_het` |
| `somatic` | passing `likely_somatic`, with confidence retained |

The gap between the background screen and the stricter corrected discovery
threshold allows abstention. Significant but too small observations, ambiguous
passing labels and homozygotes also remain outside these three classes.
The `noise_reason` field distinguishes background compatibility, failed strand support,
failure against the strand-specific peer background and stutter. The group totals are in
`results/variants/noise_summary.tsv`. Noise assignments retain low confidence because the
mechanism is inferred. Zero alternate reads and insufficient depth supply no examples. Deliverable B
counts observed samples per group, allele and class, including abstentions.
Detailed label counts overlap the task class counts. Do not add them together.

## Known limits

- Thresholds are heuristics. Background compatibility can reflect low power.
  These predictions are unsuitable as independent validation labels.
- A single multiplier cannot capture local library errors. A true widespread
  mutational burden could raise the multiplier and mask real events.
  The empirical strand thresholds and read-quality gap need independent validation.
- A clonal somatic variant in a pure tumour has a fraction near 50% and is labelled germline. Only a
  matched normal could separate the two; such private calls have confidence `medium`.
- An inherited variant in a tumour with copy-number change may leave the 30-70% band and, if it is
  absent from blood and gnomAD, be called `likely_somatic`.
- At noisy sites a true low-fraction variant is missed. In simulations, a 15% allele was usually
  detected at 1% noise and almost never at 5% noise with strong variation between samples.
- Group equals sex, tissue and probably library batch, so a difference between blood and tumour noise
  cannot be given a single cause.
- The somatic candidates depend on one sample. Without T018, refitted models give no somatic call.

## Sequence context and ML validation

Join `results/cohort/site_context.tsv` (407 runs) to `site_targets.tsv` (406 usable runs)
by `hp_id`. Use sequence, run length, base, flanks and edge distance as candidate predictors.
Use `noise_mean` as a continuous measured outcome. Keep the group-specific outcomes and
sample counts for evaluation. A missing target is unknown. The caller’s three predicted
classes have no independent ground truth and are highly imbalanced.

For future validation, keep each `split_group` intact. This groups runs sharing an amplicon,
including transitive overlaps. Use identifiers for grouping only. The [ML bonus](../ml_bonus/README.md) instead builds a strand-specific target from
the same underlying read counts. Each group rate uses pooled non-reference reads
with a half-read pseudocount, excluding carrier-like sample–sites and called germline
or likely somatic variants. Rates are logit-transformed, centred within group and
orientation, then averaged across available groups. Training weights use log total depth.
Group medians for validation come exclusively from each training fold.

Five-fold validation groups by amplicon, then by gene. The two strands of each site stay
together. Paired bootstrap intervals use the same 1,000 group resamples for both models.
The negative control refits LightGBM after permuting training labels within length.
The final CLI uses all labelled sites and stores group-specific calibration separately.
See the [validation report](../results/ml/cv_report.json) for the full metrics.

## How the code was tested

- Unit tests: read measurement (gaps at every position, clipped ends, truncated reads), noise model,
  decision table, variant matching, sample multiplier and strand comparison. Regression tests also cover invalid inputs, failed fits and cache dependencies.
- End-to-end test on 35 synthetic samples: planted germline and somatic variants return with the right
  label, a one-strand artefact is rejected and nothing else is called. bwa and samtools are simulated
  there; the smoke run covers them.
- `python tests/validate_panel_noise.py` generated 80 synthetic libraries at 407 real run
  coordinates. With seed 245, none of 130,240 tests passed the candidate screen. This
  single negative control tests the count model and filtering code. It does not simulate
  every sequencing artefact or estimate clinical accuracy.
