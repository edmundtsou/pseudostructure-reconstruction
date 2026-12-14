# What remains after accounting for position along the proximal tubule?

## Recommendation for the paper

Use the single fibrinogen figure below for the supplement. The mean injury response changes sharply at S2–S3. Even at similar positions, injured proximal tubule (PT) profiles differ in a way that maps back onto the tissue. Nearby profiles tend to share higher or lower fibrinogen RNA than expected, and *Lrg1* follows that pattern. This gives the spatial assay a role beyond estimating a one-dimensional gradient.

I would change “ischemic injury reshapes the PT as one step” to “the dominant **mean positional** response to ischemia changes at the S2–S3 transition.” Keep the two observations separate. Segment labels and technical covariates alone leave a similar fibrinogen signal. The value of continuous position here is the ability to ask whether a pattern survives finer anatomical adjustment. The data do not establish that COAST uniquely discovers it.

The analysis is exploratory. The earlier [injury exploration](../paper/fig6-story-draft.md) examined a broader acute-phase score including *Lrg1* and *C3*. Here the three fibrinogen chains alone define the score. *Lrg1* is a separate, previously examined readout. Neither the program nor the distance bands were prospectively selected. Two mice per group limit condition-level claims. All comparisons below give mouse 1 followed by mouse 2 within each condition.

### Proposed supplementary figure (before and after, 2026-12-14)

The user asked for the basic idea only: a clear before and after of removing the axis, and what that
uncovers. Skip section differences, tiles and held-out tests in the supplement. The checks further down
remain as background.

**Supplementary Fig. Sx | Removing proximal tubule position separates two injury responses that position had hidden.** **a,b**, Mean fibrinogen RNA (mean log-normalized *Fga*, *Fgb* and *Fgg*) across ten intervals of COAST position before (a) and after (b) subtracting the smooth positional trend, in each injured mouse (3,385 and 5,104 PT cross-sections). **c–e**, Observed signal, the part expected from position and what remains, in injured mouse 2. Common scale; 125 µm averaging for display only. Scale bar, 1 mm. **f**, Correlation of each gene with fibrinogen across PT profiles before (x) and after (y) removing position from both, averaged over the two injured mice (9,334 genes detected in ≥5% of profiles). Grey: |r| > 0.25 before and < 0.06 after. Red: appear or flip after removal. Dark: |r| ≥ 0.1 with the same sign throughout. **g**, Selected genes from each group. Open circle, before; filled circle, after.

**Before removing the axis.** Fibrinogen looks like an S1 gene. Its partners are early-PT identity genes
(*Slc5a2*, *Slc34a1*, *Miox*, *Gatm*; r ≈ 0.3), and it looks opposed to KIM-1 (*Havcr1*, r = −0.29)
and to dedifferentiation and cycling genes (*Krt8* −0.44, *Rrm2* −0.36, *Mki67* −0.22). The obvious reading is
"fibrinogen marks early PT, which is less injured than late PT". That reading is entirely positional:
fibrinogen falls along the PT (a) while KIM-1, *Krt8* and cycling rise (position r = +0.69, +0.54, +0.25).

**After removing the axis.**
- **Explained by position (28 genes).** All the S1 identity genes and KIM-1 drop to r ≈ 0. At a given
  position, fibrinogen-high profiles are not less injured by KIM-1.
- **Uncovered (14 genes).** Inflammatory genes that were invisible before (r ≈ 0) now track fibrinogen:
  - the neutrophil chemokine *Cxcl1*, plus *Cxcl14*;
  - *Lcn2*;
  - the oncostatin M receptor *Osmr*;
  - the acute-phase transcription factor *Cebpd*;
  - *Serpina10*.

  These genes sit later along the PT than fibrinogen (position r +0.1 to +0.25), so the gradient
  cancelled their association. *Col1a1/2* also appear; they likely come from adjacent stroma and should
  not be interpreted as epithelial.
- **Kept (125 genes).** *Lrg1* and *C3* stay with fibrinogen. *Krt8*, *Krt20*, *Anxa3*, *Lgals3* and
  S-phase genes (*Rrm2*, *Pcna*, *Mcm*, *Mki67*) stay opposed, at about half their original strength.

**Biological story.** Position hides a choice that injured PT cells make. Read naively, fibrinogen is an
early-PT marker of milder injury. Once position is removed, injured PT at the same point along the nephron,
with the same KIM-1 level, splits two ways:
- **Inflammatory and secretory:** fibrinogen, *Lrg1*, *C3*, *Cebpd*, *Osmr*, *Cxcl1*, *Lcn2*. Mature
  transporters are kept (*Slc13a1*, *Slc34a2*).
- **Regenerative:** dedifferentiation (*Krt8*, *Krt20*, *Anxa3*) and DNA replication (*Rrm2*, *Pcna*,
  *Mki67*).

Panel e shows the two occupying different patches of tissue.

**Why this matters.**
- KIM-1, the standard injury marker, cannot tell these states apart, and segment labels or a naive
  correlation would misattribute the split to S1 versus S3.
- Fibrinogen chains, *Lrg1*, *Cebpd* and *Osmr* are classic members of the IL-6/OSM–STAT3/C/EBP
  acute-phase programme, and *Cxcl1* recruits neutrophils. So the inflammatory patches are candidate
  signalling hubs of the injured cortex. The regenerative patches are where the epithelium is
  rebuilding.
- If the two states lead to different outcomes (resolution vs persistent inflammation or fibrosis),
  the patch maps give a way to sample them at matched nephron position.

Next experiments, not done:
- Score the same patches on H&E for injury severity.
- Use a later time point to see which patches recover.
- Use protein or RNA imaging for fibrinogen with Ki-67 or KRT8 to confirm the split within cells.

**Caveats.**
- Two mice and one time point, so this is descriptive.
- Profiles are tubule cross-sections, so some signal (collagens, possibly *Lrg1*) may come from
  neighbouring cells.
- Literature novelty is unchecked. Read the IRI single-cell atlases in full before claiming that the
  split itself is new. The likely new part is that it is hidden by position and is spatially segregated
  at matched position.

Source: `analysis/paper/niche/patch_program.py` → `patch_genes.csv`; then `fibrinogen.py`.

**Reading the subtraction.** The smooth positional fit accounts for 32.6% and 23.6% of variation across profiles in these two sections. This is an in-sample estimate. Each observed and fitted value is centered on the same section mean. All three terms in c–e are divided by the original section standard deviation, averaged over the same centroid neighborhoods including the center profile, and displayed at ±1.15 s.d. The subtraction precedes color clipping. The flatter curves in b are expected from the fit. Panels f and g test whether the remaining variation has spatial and biological structure.

**Counting neighbors.** We used the same section-specific quartiles for f and g. Of 846 and 1,276 upper-quartile profiles, 355 and 575 had matched partners in both distance bands. Partners had the same segment, position within 0.05, capsule depth within 150 µm and library size within twofold, with the diameter exclusion described below. We computed each anchor's fraction of upper-quartile partners in each band, then averaged over the same anchors. The near and far fractions were 37.1% versus 30.4% and 34.2% versus 28.6%. The top-quarter comparison is an exploratory way to illustrate the earlier continuous distance contrast. Profiles can share partners.

**Sensitivity.** The new figure isolates continuous position. With the full adjustment for segment, capsule depth, sequencing depth and geometry, the corresponding proportions were 33.0% versus 29.8% and 31.6% versus 28.1% (371 and 625 eligible anchors). Using those fully adjusted fibrinogen quartiles, observed *Lrg1* detection rose from 18% to 44% and from 18% to 42%. These are observed detection rates. The adjusted percentage-point contrasts in the Results paragraph below also control for covariates in the detection outcome. RNA coexpression alone cannot identify a mechanism or show that injury caused clustering.

### Earlier method illustrations for reference

**Supplementary Fig. Sx | What remains after removing the proximal tubule expression gradient?** Each row shows the same PT cross-sections in all three columns. From left to right, colors show log-normalized RNA abundance relative to the section-wide PT mean, the assigned S1, S2 or S3 mean, or the smooth mean at the inferred COAST position. The latter two fits start from the same observations. **a**, Segment means capture much of the broad *Slc5a2* gradient. **b**, The *Pigr* band persists after segment adjustment and weakens after continuous adjustment. **c**, Patches of higher and lower fibrinogen RNA (mean of *Fga*, *Fgb* and *Fgg*) remain visible in injured tissue. Panels a and b show control 2 (2,757 profiles) and c shows injured mouse 2 (5,104 profiles). Red and blue denote positive and negative deviations on a fixed scale within each row (±1.15 original standard deviations). For display only, we averaged deviations over profiles within 125 µm of each centroid, including the profile itself. Scale bar, 1 mm.

**Supplementary Fig. Sy | Continuous position captures a narrow expression peak and changes the neighborhood screen.** **a**, Mean *Pigr* expression in 20 equal intervals of COAST position in control 2 (dots), mean segment-based predictions in the same intervals (dashed line) and the continuous fit (solid line). **b**, In a separate analysis, we screened associations between expression in PT cells and abundance of nearby cell types within 50 µm. Bars give median counts across five complementary gene splits. After adjustment for library size and segment, 168 pairs (range 166–168) passed the screen with the same direction in both controls. Of these, 164 (163–165) passed after adding within-segment shuffled position and 56 (46–62) after adding COAST position. All splits reuse the same two controls. Loss of association can reflect shared anatomical position, and persistence does not establish signaling.

### Checks for the illustrated examples

The maps isolate the positional term. Each section was fitted separately using either segment means or an eight-degree-of-freedom cubic spline of control-referenced position. Unlike the full model below, these maps omit other covariates and retain the original expression standard deviation for every column. In controls 1 and 2 the segment fit explained 7.5% and 8.9% of *Pigr* variation, compared with 31.5% and 44.2% for COAST. The smooth fit still underestimates the peak. These are in-sample summaries of unsmoothed profiles. Local averaging itself induces spatial similarity. The distance contrasts below use unaveraged data.

We also repeated the *Pigr* comparison using each Fig. 3 gene half that excluded *Pigr* from the integration feature pool. We ranked the available profiles across the two controls and fitted the regression coefficients in five folds, withholding whole 500 µm tiles. We compared mean squared prediction error on the same withheld profiles against a section mean estimated on the training folds. Across the five splits the median reductions for segment means were 7.4% and 8.9%, versus 27.5% (range 22.8–28.8%) and 40.7% (32.1–41.6%) for COAST. Available profiles ranged from 2,853–2,862 of 2,864 and 2,753–2,757 of 2,757. Only the outcome regression held out tiles. Coordinate construction used the full tissue, and label assignment and normalization may still use *Pigr*. This check measures within-section prediction.

### Proposed Results paragraph

> We next asked whether profiles at similar positions along the injured proximal tubule also resembled one another in tissue. We examined the three fibrinogen transcripts *Fga*, *Fgb* and *Fgg*, previously associated with injured proximal tubules expressing S1 and S2 markers. After accounting for COAST position, segment, distance from the capsule, sequencing depth and profile morphology, fibrinogen expression remained spatially patterned in both injured kidneys. Residual similarity was higher for profiles 75–150 µm apart than for those 300–500 µm apart, including when we restricted counts to the interiors of the profiles. Compared with the lowest quartile of residual fibrinogen expression, the highest quartile showed 27 and 25 percentage points more frequent detection of *Lrg1* in the two kidneys, whereas *Havcr1* detection differed by less than one point after adjustment. In two public spatial datasets, nearby PT-enriched spots also shared residual fibrinogen expression and its association with *Lrg1* in all eight injured sections examined. Thus, the mean change along the proximal tubule coexisted with local variation in the injury response.

Use [Melo Ferreira et al.](https://insight.jci.org/articles/view/147703) for the prior PT cluster. [Earlier localization experiments](https://journals.physiology.org/doi/full/10.1152/ajprenal.00418.2012) distinguish cortical tubular fibrinogen RNA from the distribution of immunoreactive protein. [Renal Lrg1 expression after ischemia](https://www.nature.com/articles/s41598-024-84798-y) also has precedent. The contribution here is the spatial association at comparable inferred positions. RNA measurements cannot establish protein deposition, secretion, signaling between tubules, or a mechanism of repair.

### Supporting sensitivity figure legend

**Local variation in fibrinogen transcripts after accounting for PT position.** **a**, Mean log-normalized expression of *Fga*, *Fgb* and *Fgg* in 20 consecutive intervals of control-referenced COAST position. Each line represents one mouse. **b,c**, Each point marks one injured PT cross-section at its measured centroid, colored by its standardized residual. Colors saturate at ±1.8 s.d. Scale bars, 1 mm. **d**, Mean products of standardized residuals for nearby pairs (75–150 µm) minus distant pairs (300–500 µm). Full, primary adjustment. Blind, coordinate refitted excluding 3,635 injury-responsive genes from the integration feature pool. Core, interior bins only. Matched, comparison within each anchor's matched partners. Blue-gray and orange indicate control and injury, respectively. Circles and triangles indicate mice 1 and 2. **e**, Same distance contrast in PT-enriched public Visium spots. Each line connects fibrinogen–fibrinogen and fibrinogen–*Lrg1* comparisons in the same section, with the two transcripts or scores measured in different spots. **f**, Difference in adjusted marker detection between the highest and lowest residual fibrinogen quartiles in each injured section. Mouse panels include 2,864 and 2,757 control profiles and 3,385 and 5,104 injured profiles before sensitivity restrictions. Points are section estimates. Neighbor pairs share observations and do not represent biological replicates.

## Evidence and limits

| Distance contrast | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 |
|---|---:|---:|---:|---:|
| Unadjusted | .031 | .034 | .123 | .097 |
| Segment, depth, library and geometry | .012 | .008 | .085 | .081 |
| Also continuous COAST position | .009 | .009 | .087 | .086 |
| Position refitted without injury genes | .012 | .010 | .082 | .081 |
| Separate splines within segments | .008 | .009 | .089 | .086 |
| Held-out spatial tiles | .011 | .014 | .101 | .091 |
| Histology also called PT | .009 | .010 | .088 | .086 |
| Also injury and cycling scores | .009 | .009 | .073 | .074 |
| Interior bins only | .003 | −.005 | .055 | .059 |
| Matched partners | −.009 | .020 | .073 | .099 |
| Also 500 µm tile intercepts | −.001 | −.006 | .016 | .055 |

- **Spatial scale.** The two injured sections had near similarities of .159 and .138 against far similarities of .072 and .052. The central 95% ranges of 499 stratified shuffles were −.013 to .020 and −.010 to .011. Deleting all pairs incident to one 500 µm tile at a time gave .076–.092 and .080–.091. No single tile accounts for the pattern. Allowing each tile its own mean attenuated it, especially in IR2A2. Broad regional variation contributes. Repeated cuts through a single nephron, regional perfusion and spatial variation in capture remain possible explanations.
- **Read depth.** At least one fibrinogen chain was detected in 78% and 85% of injured profiles versus 22% and 29% of controls. Independently thinning injured chain counts to the pooled control abundance per total UMI reduced median contrasts to .016 and .013 in 100 draws. The central 95% ranges (−.002 to .032 and .0004 to .024) overlap observed controls. The data support structure within injured tissue. They cannot establish that injury created clustering absent in healthy tissue.
- **Biological readouts.** In injured profiles the raw detection rates from lowest to highest residual quartile were 18% to 44% and 18% to 42% for *Lrg1*, 32% to 18% and 24% to 14% for *Mki67* or *Top2a*, and 91% to 90% and 88% to 87% for *Havcr1*. After adjustment the differences were +27.2/+24.8, −12.4/−10.3 and −0.3/−1.0 percentage points, respectively. High *Havcr1* detection limits its dynamic range. Interior-only differences were +16.0/+14.0 and −9.6/−5.5 points for *Lrg1* and cycling-marker detection.
- **Different profiles.** Measuring fibrinogen in one profile and *Lrg1* in another gave near-minus-far contrasts of .035 and .040 (.031 and .021 with interior counts). After also projecting out the second profile's own fibrinogen score these fell to .007 and .015. Most of the association is consistent with spatial clustering of coexpression. A neighborhood-specific interaction is unproven.
- **Cell composition.** *Lrg1* was also abundant in cells labeled as stromal or neutrophil, and the Plvap-positive cluster had fibrinogen levels comparable to PT. We retained profiles containing ≥500 UMIs in annotated PT cells (3,082 and 4,930). Adding log1p mean neighborhood counts for five cell groups and total cells within 50 µm left self-similarity contrasts of .090/.078. Restricting expression to counts from annotated PT cells as well gave .082/.075 and fibrinogen–*Lrg1* contrasts of .023/.029. After accounting for the partner's own fibrinogen these cross-readout contrasts were approximately zero and .012. The data support spatially patterned coexpression without resolving the source of every transcript.
- **Within a profile.** Among reconstructed PT cells in the same cross-section, detecting at least two chains versus fewer was associated with +3.1/+1.4 points of *Lrg1* detection and only −0.2/−0.9 points for *Mki67* or *Top2a*. These comparisons used 12,858 and 17,803 cells in 1,356 and 2,159 profiles containing both groups. Cell assignment uses the same tissue and reads. Avoid a binary cell-state or proliferation-arrest interpretation.

### Public data check

The analysis covered 11,781 spots from [Cheung et al., GSE200115](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200115) and [Gharaie et al., GSE233512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233512). The 55 µm spots contain mixtures. This tests comparable tissue organization with a marker-based position proxy. It cannot independently verify tubule boundaries, cell origin or COAST accuracy.

| Series and time | Sections | Fibrinogen × fibrinogen | Fibrinogen × *Lrg1* |
|---|---:|---:|---:|
| Cheung control | 3 | −.057 to .052 | −.023 to .008 |
| Cheung 12 h | 3 | .166 to .257 | .063 to .091 |
| Cheung day 1 | 3 | .113 to .320 | .051 to .172 |
| Gharaie control | 2 | .013 to .061 | −.012 to −.001 |
| Gharaie 24 h | 2 | .255 to .303 | .130 to .154 |

All eight injured sections exceeded their section's upper shuffle bound for fibrinogen self-similarity, as did one of five control sections. Both contrasts stayed positive in all eight injured sections after retaining only the top quarter by estimated PT content. Two day-1 sections had median libraries of only 2,564 and 958 UMIs in selected spots. The fibrinogen–cycling spatial contrast had mixed signs across the public data. Keep cycling secondary.

## Healthy control analysis

In the controls, many apparent associations with surrounding cell types weakened when we accounted for position within a segment. In contrast, conditioning on continuous position had little additional impact on injured fibrinogen geography after segment and covariate adjustment. The two analyses use different observations and endpoints. They illustrate different uses of the same coordinate.

| Integration split | Shared after labels | Retained with COAST | Retained with shuffled position |
|---|---:|---:|---:|
| 0 | 168 | 62 | 165 |
| 1 | 166 | 56 | 165 |
| 2 | 168 | 62 | 163 |
| 3 | 167 | 46 | 164 |
| 4 | 168 | 49 | 163 |

For each control we analyzed annotated PT cells inside verified PT masks (20,916 and 20,922 cells). For each gene detected in ≥5% of these cells, we regressed log1p counts per 10,000 on log1p neighbor count within 50 µm, log library and the original tubule segment label. A neighbor type had to occur near ≥1% of eligible cells. The two extended models added a six-degree-of-freedom cubic spline on within-section PT position or on position permuted among eligible tubules sharing a segment. All cells in a tubule received the same rank or shuffled rank. Each comparison used identical complete cases. Each gene was withheld from the integration feature pool in the complementary Fig. 3 rerun. Labels, normalization and marker scoring can still depend on it.

The baseline screen required a pair to exceed the two-sided normal Bonferroni threshold in both controls with the same sign. Retention required both adjusted estimates to clear that threshold and retain the original sign. Cutoffs used all 33,124 and 42,003 tests per split, before removing genes with more than twice PT expression in the tested neighbor type in either section. Across splits the median ratio of adjusted to original absolute coefficients was .625–.707 for position and .999–1.001 for shuffled position. Excluding genes enriched in **any** of the 13 tested neighbor types left 147–149 pairs after labels, 38–52 after COAST and 145–147 after shuffling. These are screening counts. Tubule-clustered sandwich errors allow dependence within a profile but omit dependence across nearby profiles. The five fits reuse the same two mice. A genuine spatial process aligned with position could also be attenuated. Do not count attenuated pairs as false discoveries or surviving pairs as interactions.

## Methods for the residual analysis

**Inputs and registration.** We analyzed all 14,110 PT profiles of the mouse COAST fit, using raw counts and the final v4fix masks. We verified PT centroids against polygon geometry, checked physical pixel size against slide calibration and exactly reproduced the original full-profile counts from the assigned 2 µm bins. We recalculated distance to the convex-hull-adjacent capsule boundary from 16-fold downsampled H&E images using current centroids. The older depth table predates v4fix and its unit numbers cannot be reused. One IR2A2 centroid fell outside the estimated tissue mask and was retained with its measured distance.

**Conditioning.** Each gene was transformed as ln(1 + 10,000 × counts / library). We averaged the three chain values without weighting. Separately in each section, we regressed each readout on segment labels and cubic B-splines of control-referenced COAST position (8 df), capsule distance (6 df), log total counts and log area (4 df each), with linear terms for solidity, bin coverage and log aspect ratio. We divided centered residuals by their within-section standard deviation. The adjustment estimates conditional associations. The expression-derived coordinate is imperfect and conditioning on expression, counts or morphology may remove part of the response. Neither residuals nor position are an intervention.

**Spatial contrast.** We averaged products of standardized residuals over unordered centroid pairs at 75–150 µm and subtracted the corresponding mean at 300–500 µm. We excluded pairs separated by ≤1.25 times the mean equivalent diameter. This reduces contact yet cannot prove the two profiles derive from different nephrons. For two readouts we averaged both assignments to each pair. The result is a difference of mean products, without the interpretation of a percent change or a correlation coefficient. For the additional own-profile check we subtracted the within-profile residual correlation times fibrinogen self-similarity from the cross-readout contrast. We shuffled fibrinogen residuals within segment × position decile × capsule depth tertile × library tertile, holding locations fixed. This reference removes spatial structure by design and does not supply a mouse-level P value.

**Sensitivity.** Five-fold prediction withheld whole 500 µm tiles when fitting the regression coefficients. A separate model included tile intercepts. A more flexible model used 10 df per segment. Another restricted profiles to those called proximal on H&E. The injury-restricted coordinate retained 3,275 and 5,029 injured profiles. Its integration exclusion list includes all three fibrinogen genes and *Lrg1*. For the core check we reconstructed counts at least three grid steps (6 µm) from the edge bins, refit on interior libraries of ≥200 counts and retained 3,049 and 4,904 injured profiles. The matched comparison required the same segment, position within 0.05, capsule distance within 150 µm and library within twofold of the anchor. We averaged the anchor residual times the difference in mean near and far partner residuals over anchors with both (1,476 and 2,566 injured profiles).

**Readouts.** We residualized each detection indicator using the same covariates, then compared its mean residual between top and bottom quartiles of adjusted fibrinogen in the same section. The within-profile analysis used a linear probability model with a profile intercept, four-df splines on log library and log cell area, and the supplied PT cell label. We included only profiles with both detection groups. We used the original bin2cell annotations and verified containment of all 94,799 PT nuclei analyzed across the four sections.

**External analysis.** We rejoined raw expression by section and Visium grid position to [notebook 105](pt-external-spatial-iri.md) spot selections. We used the top 40% by estimated PT content within section, repeated at the top 25%. We used the 43-marker position rank, a cubic spline of log library and distance from tissue edge (4 df each), the 8-df position spline, PT weight and all reference cell-type weights. No fibrinogen chain or *Lrg1* appears in the positional or deconvolution marker lists. Each section was fitted separately. Spot spacing is 100 µm, so the near band captures immediately adjacent selected spots. Shuffles use position, depth and library strata. Different platforms, mixtures and geometry preclude direct comparison of contrast size with Visium HD.

## Reproduction and source data

Use the analysis environment from the repository root. Set the usual data and results roots. The inputs are the existing COAST AKI fit including stage 01 assignments, Fig. 3 gene-half fits and 16× H&E thumbnails, the Fig. 6 injury-restricted fit, the annotated mouse bin2cell bundle, notebook 105 spot table and corresponding public matrices. The core script accepts the Visium root flag or environment variable and otherwise reads input locations from the stage 01 manifest.

```bash
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python analysis/paper/niche/build.py
python analysis/paper/niche/screen.py
python analysis/paper/niche/screen_summary.py
python analysis/paper/niche/core_counts.py
python analysis/paper/niche/external_counts.py
python analysis/paper/niche/residuals.py
python analysis/paper/niche/patch_program.py
python analysis/paper/niche/fibrinogen.py
python analysis/paper/niche/cell_check.py
python analysis/paper/niche/figure.py
python analysis/paper/niche/axis_maps.py
python -m pytest tests/test_niche_residuals.py tests/test_niche_screen.py
```

Outputs stay under `paper_figures/supplementary/niche/` in the selected results root. Use `fibrinogen.pdf` for the single supplementary figure; render it after `residuals.py` and `patch_program.py`. Source values are in `fibrinogen_profiles.parquet`, `fibrinogen_positions.csv` and `patch_genes.csv`.

The earlier illustrations are `axis_maps_2` and `axis_utility_2`. The suffix `_1` selects the other sections and `_individual` on the maps shows unaveraged profiles at ±1.8 original standard deviations. Source values are in `axis_maps.parquet`, `axis_variance_remaining.csv`, `axis_peak_heldout.csv` and `screen_counts.csv`.

For the sensitivity figure (`pt_residuals`), panels a–c use `profiles.parquet`, d uses `mouse.csv` and `matched.csv`, e uses `external.csv`, and f uses `matched.csv`. Other checks use `thinning.csv`, `cell_check.csv`, `lineage_rates.csv`, `composition.csv` and `screen_pairs.csv`. The complete healthy screen is `screen_splits.parquet`. The previous single-split screen is preserved separately. These private outputs stay outside Git.
