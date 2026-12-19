# Homopolymer instability on an Ion Torrent panel: report

> Status: waiting for the full run. Every `TODO` is filled from
> `results/report/auto_summary.md`. Single samples may be named by their pseudonymous id
> ("T007, allele fraction 20%"; from `work/calls/calls_per_sample.tsv`), never by file name.

## Summary

TODO: three sentences: how many homopolymers, the least stable ones, how many germline and
likely somatic alleles.

## 1. Data quality

TODO: naming check, primer check, depth and strand balance.

## 2. Homopolymers of the panel

407 homopolymers of 4 nt or more can be measured. 41 more are listed as edge exceptions: 22 are cut
by the amplicon edge and 19 leave no room for the flanking bases. Most runs are short (281 of 4 nt,
89 of 5 nt). The longest are A14 in ERBB4 and T13 in NPM1.

## 3. Least stable regions

TODO: top regions with mean, median and SD (figure 1). Do raw and carrier-free values differ, and
where does a real polymorphism explain that?

## 4. What drives the noise

TODO, each with its number from the summary:
- length (figure 2): how much does one more base multiply the noise?
- base at equal length (figure 3);
- context: GC of the flanks, distance to the amplicon edge;
- direction: are deletions more common than insertions? One strand worse than the other?

Expected mechanism, to compare with the data: Ion Torrent reads a whole homopolymer in one flow, and
the signal grows with the number of bases. The step from 3 to 4 bases is 33% of the signal, the step
from 13 to 14 only 8%, so long runs are miscounted more often.

## 5. Germline variants

TODO: per allele: carriers in blood and tumour, allele fraction range, gnomAD frequency. Do the
observed carrier numbers fit the gnomAD frequency?

## 6. Likely somatic variants

TODO: per allele: gene, change, tumours, allele fraction range, alt reads, noise at the site, adjusted p,
strand balance, gnomAD, CHPv2. Does the length change shift the reading frame, and does that fit the
gene's role (loss of a tumour suppressor is plausible, of an oncogene is not)? Is one of the
ambiguous calls in `work/calls/rejected_candidates.tsv` worth mentioning?

## 7. Limits

See "Known limits" in [METHODS.md](METHODS.md). TODO: those that matter for the calls above.
