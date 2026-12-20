# Signal or noise? Homopolymer length changes on an Ion Torrent panel

**Winter Omics Hackathon · ALT track · Team Quad Core**

A homopolymer is a run of identical bases, such as `AAAAAA`. A sequencing error that
changes its apparent length can look like an insertion or deletion. We measured how often
the length of each run differed from the reference, then looked for changes that stood
out against that site’s background.

We analysed **29 blood samples and 38 tumours from 67 different people** on a panel of
210 amplicons. The blood samples provide a comparison group. No tumour has a matched normal sample.

[Full report](docs/REPORT.md) · [Methods and thresholds](docs/METHODS.md) ·
[Run instructions](docs/RUNBOOK.md) · [ML model and scoring](ml_bonus/README.md)

## Main findings

- **448 runs** of at least four bases overlap the panel. **407** have enough flanking
  sequence for measurement. **406** reached the depth threshold in at least one sample.
  NPM1 T13 had insufficient coverage in every sample.
- **14 sites** had at least 20% mean discordance. ERBB4 A14 was the least stable at 95.7%.
  Read direction mattered even in short runs. At PDGFRA G4, discordance was 1.2% forward
  and 85.8% reverse.
- **Seven somatic candidates remain unconfirmed.** Six came from T018. A blood library
  from a different donor with the same barcode number showed similar errors. A shared
  technical effect is plausible. [The report examines T018 in detail](docs/REPORT.md#6-somatic-candidates).
- **Strand-aware predictions ranked sites better** than a single prediction per site.
  On held-out amplicons, the simple length and oriented-base rule scored 0.675 and
  LightGBM scored 0.669 by Spearman correlation. Only one panel was available.

![Discordance by homopolymer length](results/report/fig2_noise_by_length.png)

## What the counts mean

One observation is one sample, one reference run and one signed length change
(−2, −1, +1 or +2 bases). It requires at least 100 informative reads at that run
and at least one read supporting the change. Several observations can come from one site.

| Outcome | Observations | Interpretation |
|---|---:|---|
| `noise` | 53,574 | Compatible with background or rejected by strand checks in this cohort |
| `germline_heterozygous` | 1 | PTEN A6 +1 in blood, supported by 266 of 508 reads |
| `somatic` | 7 | Tumour candidates requiring independent confirmation |
| Unclassified | 2,690 | Insufficient or ambiguous evidence for a task class |
| **Total** | **56,272** | Observations with alternate reads |

The [filter counts](results/variants/calling_funnel.tsv) start with 106,756 tests, including
those with zero alternate reads. Of 53 candidates passing significance, read count and
fraction thresholds, 10 passed strand and stutter checks. Two of those 10 were ambiguous
blood signals and remain unclassified. The [variant summary](results/variants/variant_summary.tsv)
includes all 10. A blank `class` means the caller abstained.

## How the analysis works

1. **Find runs.** Scan hg19 for runs touching each amplicon. Keep a run when an amplicon
   contains it and at least two bases on both sides. BED starts are zero-based and ends exclusive.
2. **Measure length.** Align single-end reads to hg19 with `bwa mem`. Use matching flanks
   to locate the run in each read. Count uninterrupted bases between the anchors separately
   for forward and reverse reads. This avoids dependence on where the aligner places a gap.
3. **Rank sites.** Compute the fraction of informative reads that differ from the reference.
   Average across callable samples after excluding likely carriers. This measure includes
   changes larger than two bases. The four allele tests cover only changes of one or two bases.
4. **Test alleles.** Fit a beta-binomial background for each run, length change and sample group.
   Adjust for library noise and multiple testing. Require support above the peer background
   in both directions. Use allele fraction, blood evidence and gnomAD to assign candidate labels.
5. **Review confidence.** Check read quality, unusual candidate counts and shared barcode signals.
   Several checks were added after examining this cohort. Their performance needs independent validation.

For example, these illustrative reads use the anchors around PTEN A6. The same six
reference bases define the site in all samples.

```text
             left   run       right   result
reference     AC    AAAAAA     TG     six bases
read 1        AC    AAAAAAA    TG     +1 insertion
read 2        AC    AAAAA      TG     −1 deletion
read 3        AC    AAAAAA            missing right anchor, excluded
read 4        AC    AACAAA     TG     interrupted run, excluded
```

![Calls compared with other samples in the same group](results/report/fig4_calls_vs_background.png)

## Results and deliverables

| Question | Files |
|---|---|
| Which runs overlap the panel? | [Ranked runs](results/homopolymers/main.tsv) and [41 edge exceptions](results/homopolymers/edge_exceptions.tsv) |
| Which alleles are specified for Ion Reporter? | **A** · [Hotspot BED](results/deliverables/Homopolymer_Hotspots.bed) with four entries per run |
| How often does each allele appear? | **B** · [Cohort statistics](results/deliverables/cohort_stats.tsv) in the same order as the 1,628 BED entries |
| Which sites are unstable? | [Site ranking](results/cohort/region_stats.tsv), [noise model](results/cohort/noise_model.tsv) and [population frequencies](results/cohort/gnomad.tsv) |
| Why were changes classified as noise? | [Reasons by group](results/variants/noise_summary.tsv) and [decision rules](docs/METHODS.md#three-class-output) |
| What supports the interpretation? | [Generated summary](results/report/auto_summary.md), [library checks](results/qc/library_check.txt) and [barcode comparison](results/report/fig5_barcode_similarity.png) |
| Can we flag risky sites before sequencing? | [Panel scores](results/ml/panel_risk.tsv), [validation metrics](results/ml/cv_report.json) and [scoring instructions](ml_bonus/README.md) |

For a single site, join tables on `hp_id` (`id` in deliverable B). Include `delta`
when comparing alleles. A negative delta means a deletion. The detailed label counts
and the three task class counts overlap. Adding both sets double-counts observations.

## Run locally

Use Bash on Linux, macOS or WSL2. From the repository root, create the environment
and run the synthetic tests without private data.

```bash
conda env create -f environment.yml
conda activate homopolymers
python -m unittest discover -s tests
python tests/validate_panel_noise.py
```

The full run requires the authorised dataset. Place it in `data/` or configure paths
in `config.env` using [the example](config.example.env). See the [runbook](docs/RUNBOOK.md)
for filenames, storage, cache behaviour and troubleshooting.

```bash
SMOKE=1 bash run.sh        # Two samples per group, up to 50,000 reads each
bash run.sh                # Run or resume the full cohort
bash run.sh status         # Show completion markers and recent log entries
```

[run.sh](run.sh) produces the core tables, summary and figures 1–3.
The two [optional checks](docs/RUNBOOK.md#optional-checks) generate the filter counts,
figures 4–5 and library review. The [ML workflow](ml_bonus/README.md) runs separately.
Its predictions do not affect the variant calls.

## Data handling

Keep raw reads, alignments, private tables and logs outside Git. The published results
include cohort summaries and selected pseudonymous examples. Review new outputs before
sharing them. The gnomAD step uses the bundled cache and queries public panel coordinates
when entries are missing.
