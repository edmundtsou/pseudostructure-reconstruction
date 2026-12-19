# Opposite PT gradients can preserve a relative expression pattern

**Exploratory Fig. 5 alternative, 2026-12-18.** Keep the reversal overview and use
the example space to ask what remains shared when both genes flip. This analysis
leaves the locked panels unchanged. The spatial cohort is two mice and two
healthy cortical sections from one human donor. All comparisons are descriptive.

## What changes along the tubule?

Both *Miox* and *Dcxr* fall along mouse PT. Both rise in human. Yet in the later
part of both PT profiles, MIOX becomes less abundant relative to DCXR. In mouse,
Miox drops steeply. In human, DCXR rises faster than MIOX. These are two ways of
producing the same direction of relative change.

The table shows middle-to-late log₂ changes on the COAST refit excluding 73
targets. Gene columns use counts per million non-mitochondrial reads. Subtracting
the two changes gives the change in their log₂ count ratio.

| Section | MIOX | DCXR | MIOX / DCXR | 95% tile interval for ratio change |
|---|---:|---:|---:|---:|
| Mouse 1 | −1.87 | −0.41 | −1.46 | −1.65 to −1.27 |
| Mouse 2 | −1.98 | −0.42 | −1.56 | −1.76 to −1.37 |
| Human 1 | +0.31 | +0.82 | −0.51 | −0.69 to −0.34 |
| Human 2 | +0.25 | +1.06 | −0.80 | −1.00 to −0.61 |

The early-to-middle changes in the ratio were −0.40, −0.46, +0.27 and −0.01.
The larger late drop persists in all four sections on both axes, including the
lower-mitochondrial half and all nine combinations of cuts at 0.35/0.40/0.45
and 0.60/0.65/0.70. These are sensitivity checks on the same specimens.

## Interpretation and alternatives

Use a [compositional log ratio](https://pmc.ncbi.nlm.nih.gov/articles/PMC6084572/)
to separate the overall expression trend from the changing mix of transcripts.
A common library denominator and constant gene-specific capture factors cancel
in a within-section change in log ratio. Position-dependent capture and changing
cell composition can still influence the result. Pooled counts weight units by
their RNA contribution. COAST gives relative molecular position along the PT.

[MIOX](https://pubmed.ncbi.nlm.nih.gov/15778219/) converts myo-inositol to
glucuronate. [DCXR](https://www.ncbi.nlm.nih.gov/gene/51181) can reduce L-xylulose
farther downstream and also acts on other substrates. Intervening steps are
unresolved. The result concerns relative RNA abundance. It cannot establish
enzyme stoichiometry, transport, flux, compensation or a mechanism for all 61
inversions. A direct follow-up would quantify both proteins in the same tubules
along independently marked PTs in additional donors. A flux claim would require
a functional assay such as tracing labelled myo-inositol into downstream products.

* Among the 33 and 28 genes in the two reversal directions, there are 906
  within-direction pairs. For 289 the ratio has the same sign of change from
  early to late in all four sections on both fits. For 44 the step in that
  direction is also larger later in all eight comparisons, including MIOX/DCXR.
  These pairs share genes and were selected for their individual gradients.
  The counts give context, with no enrichment or significance interpretation.
* **External segment check, for Extended Data only.** The ratio falls from S2
  to S3 in 9/10 [Lake](https://doi.org/10.1038/s41586-023-05769-3) normal cortical
  donors, 6/6 mature [Census mice](https://doi.org/10.1038/s41588-025-02161-x)
  and 3/3 [microdissected mice](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150338).
  The S2-to-S3 change is more negative than S1-to-S2 in 8/10, 6/6 and 2/3,
  respectively. These comparisons use raw counts pooled by donor and label
  with ≥30 nuclei per label in all three labels, or mean technical-replicate
  TPM per mouse and segment. Label boundaries do not validate a COAST location.
* **Why keep SLC5A11 secondary?** MIOX/SLC5A11 falls overall in the spatial
  sections, with a larger fall earlier in human and later in mouse. All three
  microdissected mice show a rise from S2 to S3, contradicting that mouse
  timing. One has a near-zero overall change (+0.027 log₂ without offsets).
  The strict human S2 interiors have only 23 and 7 SLC5A11 reads. The
  [earlier aggregate analysis](hvm-inositol-candidate.md) remains the evidence
  for an opposing within-S2 expression trend.

## Reproduction

Run `python analysis/paper/fig5_hvm_inositol_balance.py` in the analysis
environment after the reversal row and inositol audit. It accepts the usual
data and results roots. See `paper_figures/fig5/inositol_balance/` under the
results root for `miox_dcxr.pdf`, `miox_slc5a11.pdf` and the underlying tables.

Use shared PT units on the two mouse-referenced fits. Divide [0.15, 0.90] into
three equal coordinate intervals, assigning interior edges to the later interval.
Sum raw counts before taking ratios, without offsets. Lines show 12 equal-width
bins centered on the mean log value of the first two bins. Shading marks the
middle third. Points compare ratios pooled over thirds. Solid lines and filled
points mark each species' first section. Resample whole 1,000-pixel tiles within
section 2,000 times for percentile intervals, keeping the coordinate fixed.
These intervals describe spatial sampling within a section.

A separate grouped binomial model predicts the MIOX fraction of MIOX + DCXR
counts. Zero-total units contribute no information. Compare segment indicators,
log library size, mitochondrial fraction, log area, bin coverage and cubic
hull depth against the same design plus position and position squared.
Five-fold whole-tile holdout reduces summed binomial deviance by 5.8% and
9.3% in mouse and 1.2% and 2.1% in human on the withheld axis. The reference
axis gives 7.0%, 11.4%, 1.3% and 1.7%. These are within-section gains conditional
on fitted positions. Labels already capture much of the pattern.
