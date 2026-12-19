# Homopolymer instability on the Ion Torrent panel

> Full run on 67 samples, 19 December 2026. Samples are named by pseudonymous id only.

## Summary

We measured 407 homopolymers of 4 or more bases in 29 blood samples and 38 tumours from different
people.

1. **Where the panel is unstable.** Noise roughly doubles with every additional base. The least
   stable sites are ERBB4 A14, ATM T8 and PDGFRA G4.
2. **Length is not the only cause.** The same run can be clean in one read direction and wrong in the
   other. PDGFRA G4 has 1% wrong reads forward and 86% reverse.
3. **What is real.** Of the observed length changes, 53,574 were classified as noise, one as a
   heterozygous germline variant (PTEN, 52% of reads) and seven as possible somatic mutations. 2,690
   stayed unclassified.
4. **The seven somatic candidates are probably mostly technical.** Six come from one tumour, T018. For
   five of the seven, the blood sample with the same barcode number has an unusually high signal
   at the same site, although it comes from a different person. We do not report any of them as a
   confirmed mutation.
5. **New panels.** Run length and the base as it is read predict much of the noise ranking before
   sequencing. Each read direction must be scored separately.

An observation is one sample, run and length change with alternate reads at depth 100 or more.

## 1. Data quality

| Check | Blood (29) | Tumour (38) |
|---|---:|---:|
| Median informative depth, median over samples | 587 | 1,934 |
| Sites with 100+ informative reads, mean | 96.1% | 99.2% |
| Forward reads, mean | 49.1% | 49.8% |
| Discordant reads, median site, mean over samples | 4.1% | 2.0% |
| Read start relative to the amplicon border, median | -3 nt | -4 nt |

- Chromosome names and coordinates of the reference and both BED files agree.
- The primer check supports an insert-only BED and reads without full primers. The check cannot
  exclude the case where both the reads and the BED contain primers.
- Blood is noisier than tumour at 375 of 405 comparable sites (92.6%). Group coincides with sex, tissue and probably
  library batch, so the cause cannot be determined. The two groups have separate noise models.

## 2. Homopolymers of the panel

Of 448 runs that touch an amplicon, 407 can be measured. The other 41 are listed as edge
exceptions: 22 cross an amplicon border and 19 leave fewer than 2 bases beside the run. Most runs
are short (281 of 4 nt, 89 of 5 nt). The longest are ERBB4 A14 and NPM1 T13.

## 3. Least stable regions

Discordance is the share of informative reads whose length differs from the reference, averaged over
callable samples without carrier-like signals. The sample column gives the number used for this mean.

| Rank | Site | Run | Samples | Mean | Median | SD | Forward | Reverse |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | ERBB4 chr2:212578379 | A14 | 27 | 95.7% | 96.2% | 2.7% | 93.8% | 96.1% |
| 2 | ATM chr11:108204733 | T8 | 60 | 43.8% | 43.6% | 10.2% | 36.9% | 57.3% |
| 3 | PDGFRA chr4:55144123 | G4 | 67 | 36.3% | 39.7% | 9.1% | 1.2% | 85.8% |
| 4 | ATM chr11:108204717 | T8 | 58 | 34.9% | 33.8% | 5.9% | 38.2% | 35.0% |
| 5 | PTEN chr10:89711833 | T8 | 67 | 31.6% | 31.2% | 4.7% | 15.2% | 50.2% |
| 6 | PTEN chr10:89711855 | T8 | 67 | 25.7% | 24.9% | 3.9% | 17.1% | 30.9% |
| 7 | KDR chr4:55979651 | A7 | 67 | 25.7% | 25.1% | 4.0% | 66.2% | 10.1% |
| 8 | SMAD4 chr18:48575746 | T7 | 67 | 23.1% | 20.6% | 4.7% | 13.1% | 27.7% |
| 9 | TP53 chr17:7579409 | G4 | 67 | 23.0% | 24.3% | 5.0% | 1.4% | 50.1% |
| 10 | KDR chr4:55962565 | G4 | 67 | 22.2% | 21.5% | 6.6% | 41.1% | 0.9% |

The full ranking is in `results/cohort/region_stats.tsv`.

![Least stable homopolymers](../results/report/fig1_top_unstable.png)

- Half of the measurable sites have at most 3.1% discordant reads. 115 reach 5%, 38 reach 10% and
  14 reach 20%. Calls at sites with a median of 20% or more receive low confidence.
- Leaving out carrier-like samples changes the mean by at most 1.6 percentage points (STK11
  chr19:1221245). Common inherited variants therefore do not explain the ranking.
- **ERBB4 A14 cannot be genotyped with this method.** Nearly half of its reads differ from the
  reference by more than 2 bases, and only 35 samples reach 100 informative reads. Eight of those 35 were excluded as carrier-like.
- **NPM1 T13 could not be assessed.** No sample has more than 84 informative reads there. It is
  missing from the ranking because of missing data, not because it is stable.

## 4. What drives the noise

![Noise by length](../results/report/fig2_noise_by_length.png)

- **Length is the main factor.** The median site noise rises from 2.1% at 4 nt to 5.2%, 10.7%, 18.7%
  and 33.2% at 5, 6, 7 and 8 nt. In a descriptive log-linear model (R2 = 0.55), each base up to 8 nt
  multiplies the noise by 2.09 (95% CI 1.96-2.24).
- **Base.** G/C runs are 1.39 times as noisy as A/T runs after adjustment (95% CI 1.23-1.57).
- **Flanking GC and distance to the amplicon edge** show no clear association.
- **Direction.** Single-base deletions dominate in long runs: at 8 nt the medians are 27.2% deletions
  and 5.4% insertions. At 4 nt the two are almost equal (0.8% and 0.7%).
- **Strand.** At 14 sites the two directions differ by more than 20 percentage points. PDGFRA G4
  is read correctly on forward reads and wrong in 86% of reverse reads. TP53 and KDR contain similar
  G4 sites. Length alone would not flag these sites, so a caller should compare strands. Section 8
  shows the general pattern: 4-base G/C runs are noisier when they are read as C.

The length effect fits the chemistry. Ion Torrent reads a whole homopolymer in one flow, and the signal
grows with the number of bases. The step from 3 to 4 bases adds 33% of signal, the step from
13 to 14 only 8%.

## 5. Germline variants

One blood sample, B001, carries a PTEN A6 insertion (+1) in exon 8 at 52.4% (266 of 508 reads). Both
strands agree (49% and 54%) and the site background is 2.6%. The fraction fits a heterozygous
inherited variant. The variant is absent from the queried gnomAD records. The same length change is
listed in CHPv2 (COSM4990, COSM4994, COSM23626). It shifts the reading frame of a tumour suppressor.
If an independent method confirms it, it could be clinically relevant.

Finding few germline variants is plausible. Only four length alleles at our 407 sites have a reliable
gnomAD frequency of 0.1% or more. Three lie in ERBB4 A14 and NPM1 T13, which we cannot genotype. The
fourth, ATM T8 +1 (0.47%), would be expected in fewer than one of 67 people.

Two blood signals at atypical fractions remain unresolved: ALK C6 -1 and PIK3CA T5 -1, both in B018.

## 6. Somatic candidates

| Sample | Change | Location | Alternate reads | Background | Adjusted p | Same change in the blood sample with the same barcode number |
|---|---|---|---:|---:|---:|---|
| T018 | ALK C6 -1 | exon 23 | 170/889 (19.1%) | 5.2% | 1e-24 | 13.0%, highest of 29 |
| T018 | ERBB2 G5 -1 | exon 21 | 118/706 (16.7%) | 8.8% | 3e-4 | 12.3%, 9th of 29 |
| T018 | MET T4 +1 | intron, 3 nt before exon 14 | 93/712 (13.1%) | 2.5% | 1e-16 | 13.8%, highest of 29 |
| T018 | PIK3CA T6 -1 | exon 2 | 189/1,465 (12.9%) | 4.9% | 8e-7 | 10.1%, highest of 29 |
| T018 | PIK3CA C5 -1 | exon 2 | 134/1,465 (9.1%) | 2.3% | 2e-9 | 5.1%, 3rd of 29 |
| T018 | ATM A4 +1 | exon 8 | 30/610 (4.9%) | 0.7% | 7e-5 | 0.7%, 10th of 29 |
| T024 | FLT3 C4 -1 | exon 20 | 236/2,617 (9.0%) | 3.7% | 5e-4 | 22.8%, highest of 29 |

The caller gives low confidence to all six T018 calls and medium confidence to FLT3. The last column
was examined after the calling and does not change the labels. It argues against FLT3 as well.

None of the alleles is present in the queried gnomAD records. Confidence is a rule-based label, not a
probability.

**Biological plausibility is weak for most of them.** A one-base change in a coding exon shifts the
reading frame and usually destroys the protein. ALK, ERBB2, FLT3 and PIK3CA are oncogenes, which
typically drive cancer when activated, so their loss is not an expected driver event. Loss of ATM, a
tumour suppressor, would be plausible, but that call has low confidence. The MET change lies beside
the splice site of exon 14. Skipping of this exon is a known driver event, but these data do not
show whether the insertion affects splicing. The two PIK3CA sites share an amplicon and are
not independent evidence.

### Why does one tumour have so many candidates?

T018 has 27 significant signals before the strand checks. The other tumours have at most 2. The first
version of the caller reported 11 likely somatic alleles in T018. Five failed the later comparison with
other samples on each strand, and six remain. We tested four explanations.

| Explanation | What we found | Verdict |
|---|---|---|
| Low read depth | T018 has the lowest median depth of the tumours (1,008 against 1,934). But depth does not predict the number of signals (Spearman rho = -0.04, p = 0.83). T020 has 1,194 and no signal. Blood has a median depth of 587, and only B018 and B030 have more than 2 signals. The test also takes depth into account. | Contributes at most, not sufficient |
| Poor library or run quality | T018 has the lowest base quality of the tumours (28.1 against 29.2) and three times the usual insertion rate (0.46 against 0.16 per 100 bases). Mismatches are only 1.2 times higher. In the six remaining calls, the alternate reads have lower quality than the reference reads. | Supported |
| Error linked to the barcode | B018 has the same barcode number, comes from a different person, and also has the lowest quality and the highest insertion rate of its group. At 26 comparable T018 signals, B018 is the highest of the blood samples at 17 and in the top three at 23. | Best supported |
| Microsatellite instability (MSI) | MSI should raise length errors most in long runs. At 10 measurable runs of 7 or more bases, T018 is below the tumour median at 6 and the lowest of all tumours at 4. Insertions and deletions are equally common among its signals (13 and 14). | Not supported, not excluded |

**The barcode effect is not limited to number 018.** We compared the site-specific errors of all 27
blood-tumour pairs that share a barcode number with 1,075 pairs that do not. All 27 correlate
positively (median r = 0.088 against -0.001, permutation p = 0.00005). For 11 of 27 blood samples the best
match among 38 tumours is the one with the same number. Chance would give fewer than one. The effect
remains without the 018 pair (median r = 0.078). It is weak in most pairs and strong in 018 (r = 0.42).

The donors are unrelated according to the mentor. In a one-off check, B018 and T018 also agreed at 64%
of 28 common SNP positions, close to the median of 68% for all pairs. The read names separate the blood and
tumour libraries into two groups, which suggests separate runs. A mix-up of the same person is therefore
unlikely. What in the barcode causes the errors (its sequence, the reagent or the handling) cannot be
seen in these data.

**Sensitivity check.** We removed T018, refitted the models and repeated the calling. No somatic
candidate remained: the adjusted p of FLT3 in T024 rose from 0.0005 to 0.0017, above the limit of 0.001.
The primary analysis keeps all 67 samples.

**Conclusion.** The cohort contains no convincing somatic length change at these homopolymers. The
candidates need a repeat with a different barcode, and a matched normal sample if they persist.
`results/qc/library_check.txt` contains the numbers for depth, quality and barcode.

## 7. Limits

- There is no matched normal sample. A somatic origin cannot be proven, and a clonal somatic variant
  near 50% would be labelled germline.
- The sample, strand, read-quality and barcode checks were added after the first results had been
  seen. The remaining calls are exploratory and need independent data.
- The noise model does not include the barcode. Signals in samples that share a barcode number
  across groups should be compared before a variant is reported.
- Of 53,574 noise predictions, 53,531 matched the background, 31 failed strand support and
  12 failed the strand-specific peer comparison. Weak true variants can be hidden in this class.
- Runs of 3 bases that become 4 or more in a patient are not detected, because sites are
  taken from the reference.

See also "Known limits" in [METHODS.md](METHODS.md).

## 8. Predicting noise for new panels

**Score both read orientations when reviewing a new panel.** At the 124 four-base G/C
runs, median discordance was 4.45% when read as C and 1.63% when read as G. Blood
and tumour noise rankings agreed across the 405 sites measured in both groups
(Spearman ρ = 0.822). This correlation describes agreement between groups.

![Noise by run length and read orientation](../results/ml/fig2_risk_curve.png)

The model used 406 labelled runs from 188 amplicons across 50 genes. We estimated
strand noise from pooled counts after masking carrier-like samples and called variants.
Predictors came from the reference sequence and panel design. We held out entire
amplicons in five folds, then repeated the evaluation with genes held out.

| Model | Held-out amplicons, ρ | Held-out genes, ρ |
|---|---:|---:|
| Median by length and base as read | 0.675 | 0.676 |
| Strand LightGBM | 0.669 | 0.678 |
| Strand ridge regression | 0.663 | 0.670 |

Giving both strands a single site prediction scored 0.567 on held-out amplicons.
The strand LightGBM improvement had a paired 95% bootstrap interval of +0.065 to +0.145.
The comparison with the simpler strand baseline was inconclusive (−0.036 to +0.023).
Among four-base runs alone, the baseline scored 0.364 and LightGBM scored 0.350.
Shuffling training labels within length reduced LightGBM’s mean to −0.013 in 20 repeats.

![Held-out prediction of strand noise](../results/ml/fig3_models.png)

For a new panel, [the scoring CLI](../ml_bonus/README.md#reproduce) takes hg19 and
amplicon coordinates. Review the worse strand, especially near intended hotspots.
It recovered [all 407 original runs](../results/ml/panel_risk.tsv) and flagged 122
as high priority using relative training thresholds. These are fitted panel scores.
NPM1 T13 lacked a training measurement, and the model substantially underestimated
ERBB4 A14. Long runs need independent checks. An external panel remains untested.

## 9. Recommendations for ALT

1. Treat the 14 sites with 20% or more discordant reads as unreliable for length calls, and do not
   genotype ERBB4 A14 or NPM1 T13 with this panel.
2. Check both read directions. A signal in one direction only is not enough for a call.
3. Compare every candidate with other samples that used the same barcode number. Review barcode 018 first.
4. Score new panels with the length and base rule or the scoring tool before ordering, and check the
   worse direction near important hotspots.

## Open points

- Ask ALT whether barcode 018 is known to cause problems and whether the two runs shared reagents.
- The machine-learning model has not been tested on another panel.
