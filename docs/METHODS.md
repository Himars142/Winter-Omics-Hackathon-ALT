# Methods: what was done at each step, and why

All thresholds are constants at the top of `scripts/hplib.py` and were fixed before
any result was seen. There is no ground truth, so every rule has a stated reason.

## Study design

- The 67 samples are 67 people: 29 blood donors (female cancer patients, non-haematological)
  and 38 tumour donors (male). Equal barcode numbers do not mean the same person.
- Blood is expected to hold germline variants only. It has two uses here: it shows which
  length alleles are inherited, and it exposes technical artefacts, because a low-fraction
  signal in blood should not be a somatic mutation.
- A tumour without its matched normal cannot prove that a variant is somatic. We therefore
  write `likely_somatic`, never `somatic`.

## 0. Input checks (`s00_prepare.py`)

- Full runs require 29 blood and 38 tumour FASTQs by default. Smoke runs select two per group.
  Before resuming, the pipeline compares FASTQ paths and SHA-256 digests with the private manifest.
  Changed inputs invalidate the affected BAMs and counts and require fresh cohort results.
- Contig names of the reference and both BEDs are compared. If one uses `chr1` and the other
  `1`, the BED copy is renamed, never the reference.
- The panel has no chrX or chrY amplicon, so the sex difference between the groups does not
  affect this analysis. The code still treats chrX/chrY in male tumours as haploid (a 50%
  allele there is reported as `anomalous_haploid`), in case another panel is used.

## 1. Homopolymers (`s01_homopolymers.py`)

- Every run of 4 or more identical bases that touches an amplicon is taken at its full genomic
  length and listed once.
- **Main analysis (407 runs):** the run and at least 2 bases on each side lie inside an amplicon.
- **Edge exceptions (41 runs), two reasons:**
  - `cut_by_amplicon_edge` (22): the run continues beyond the amplicon, its length cannot be seen.
  - `too_close_to_edge` (19): the run fits, but fewer than 2 bases remain beside it. Reads end at
    the amplicon edge, so a short run cannot be told from a read that stopped early.
- Gene names come from the CHPv2 file (`CHP2_<GENE>_<n>`) by overlap with the amplicon. They
  agree with RefSeq for all runs.

## 2. Alignment (`run.sh align`)

- `bwa mem` against the whole genome, not only the panel. Reads from pseudogenes (for example
  PTENP1) then align to their true origin instead of creating false variants.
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

## 4. Counting (`s04_count.py`)

- The length is measured on the read itself, not taken from the alignment gaps. An aligner may put
  the same deletion at any position in a run, or beside it. We find the 2 reference bases on each
  side of the run in the read and count the bases between them.
- A read counts only if it covers the run and both flanks and the flanks match the reference.
  Other reads are counted separately (`n_edge`, `n_misaligned`). A read with another base inside
  the run goes to `n_impure`, because substitutions are out of scope.
- Each read falls into one bin: -2, -1, reference, +1, +2, or a change of more than 2 nt.
  Strands are counted separately.

## 5. Stability and noise (`s05_cohort.py`)

- **Discordant fraction** = reads whose length differs from the reference / informative reads.
- A sample contributes to a homopolymer with 100 or more informative reads. Below that, one read is
  over 1% and the fraction is too coarse.
- **Two versions are reported.** `raw` uses all samples. `noise` leaves out samples that look like
  carriers of a real variant. The ranking uses the `noise` mean: otherwise a common harmless
  polymorphism would look like an unstable region.
- **Carrier-like** = an allele at 30% or more and at least 20 points above the site's baseline
  (the 20th percentile of the group). The second condition matters for very long runs, where noise
  alone can reach 30% in every sample. Noise raises all samples; a polymorphism leaves some near 0.
- **Noise model:** a beta-binomial per homopolymer, allele and group. A plain binomial assumes that
  all samples have the same error rate, which would turn each poorer library into a "variant".
- **Robust fit:** the 10% of samples with the highest fraction are left out of the first fit, and
  those compatible with it are taken back. Without this, one strong somatic sample widens the model
  enough to hide itself; our synthetic test showed exactly that.
- Blood and tumour have separate models because their libraries may differ. With fewer than 15 usable
  samples the model falls back to both groups, then to runs of equal base and length.

## 6. Population frequency (`s06_gnomad.py`)

- gnomAD v2.1.1, the release on hg19/GRCh37. All 407 runs are queried by public coordinates, so the
  requests reveal nothing about the patients. Answers are cached in `resources/`.
- **Only records that pass gnomAD's own filters count as evidence.** gnomAD suffers from the same
  homopolymer errors: deletion of one T in the 13-T run of NPM1 has a frequency near 30% in exomes,
  where it fails a filter, but about 4% in genomes. Alleles seen only in filtered records are
  marked `filtered_only`: neither support nor proof of absence.

## 7. Calling (`s07_call.py`)

A length allele is real in a sample if all of these hold:

| Rule | Reason |
|---|---|
| 100+ informative reads | reliable fraction |
| 20+ alt reads and allele fraction of 3% or more | task rule; below 3% Ion Torrent indels are not credible |
| adjusted p (Benjamini-Hochberg) of 0.001 or less against the site's noise | up to 407 x 4 x 67 = 109,076 tests, so correction is needed |
| 3+ alt reads on each strand, 10-90% of them forward | flow-signal errors often favour one strand |
| not below 20% of a called neighbouring variant allele | reads of a true -1 allele also slip to -2 |

Labels:

| Sample | Allele fraction | Other evidence | Label |
|---|---|---|---|
| blood | 30-70% / 80%+ | | `germline_het` / `germline_hom` |
| blood | other | | `blood_lowaf_technical_or_mosaic` |
| tumour | 30-70% / 80%+ | | `germline_het` / `germline_hom`; confidence `high` if also in blood or gnomAD (0.1%+), else `medium` |
| tumour | other | germline in blood, or gnomAD 0.1%+ | `germline_offband` (inherited, shifted by copy-number change) |
| tumour | other | noisy site | `noisy_site_unclassified` |
| tumour | other | gnomAD 0.01-0.1%, or filtered record only | `uncertain_population_evidence` |
| tumour | other | none of the above and fewer than 15 callable blood samples | `insufficient_blood_coverage` (low confidence) |
| tumour | other | none of the above and at least 15 callable blood samples | **`likely_somatic`** |

- A callable blood sample has at least 100 informative reads at this run. The new minimum of 15
  uses the same sample count as the site model as a conservative heuristic. It has not been
  validated as a cutoff for somatic origin. It applies only to otherwise likely somatic calls.
- The 30-70% band is wider than for substitutions because slippage and amplification bias shift the
  fraction of length alleles.
- A site is noisy if its median noise is 20% or more, or if at least 2 and at least 5% of blood samples
  show the allele at a non-germline fraction.
- `likely_somatic` has confidence `high` if the allele is a CHPv2 hotspot at 5% or more, `low` below 5%
  or if gnomAD was not checked, otherwise `medium`.

## Known limits

- A clonal somatic variant in a pure tumour has a fraction near 50% and is labelled germline. Only a
  matched normal could separate the two; such private calls have confidence `medium`.
- An inherited variant in a tumour with copy-number change may leave the 30-70% band and, if it is
  absent from blood and gnomAD, be called `likely_somatic`.
- At noisy sites a true low-fraction variant is missed. In simulations, a 15% allele was usually
  detected at 1% noise and almost never at 5% noise with strong variation between samples.
- Group equals sex, tissue and probably library batch, so a difference between blood and tumour noise
  cannot be given a single cause.

## How the code was tested

- Unit tests: read measurement (gaps at every position, clipped ends, truncated reads), noise model,
  decision table, variant matching.
- End-to-end test on 35 synthetic samples: planted germline and somatic variants return with the right
  label, a one-strand artefact is rejected and nothing else is called. bwa and samtools are simulated
  there; the smoke run covers them.
- Simulated noise for 80 samples and the 407 real homopolymer positions gave no false call.
