# Literature-derived comparison of human and mouse PT transporter deployment

December 20, 2026 | v4fix / COAST | Fig. 5 interpretation

## Conclusion

The strongest new candidate for Fig. 5 is the spatial deployment of **PAT2 (SLC36A2) and B0AT3 (SLC6A18)**. In human, early PT RNA is dominated by PAT2 among these two genes, while B0AT3 RNA rises and PAT2 falls toward late PT. In mouse, PAT2 RNA is nearly undetected and B0AT3 RNA increases along the PT. In both human sections, continuous COAST position substantially improves prediction of the relative abundance of the two transcripts after adjustment for conventional subsegment, morphology, library and depth. The gain persists in PT-assigned cell RNA and across all correctly oriented joint-target-withheld fits.

There is established functional precedent. Human iminoglycinuria genetics implicates PAT2 in renal glycine/imino-acid transport, mouse B0AT3 knockout produces glycinuria, and the tested human B0AT3 protein lacks transport activity in heterologous experiments. Human PAT2 localization to early PT was reported previously, and mouse PAT2 protein has been detected despite sparse RNA. Thus the new contribution is the **quantitative continuous deployment of expression in a system with known species-dependent transporter usage**, including continuous information beyond discrete PT labels. The RNA fraction is a relative transcript measurement. It cannot establish an exchange from functioning PAT2 to functioning B0AT3 in healthy human tubules. [Bröer 2008](https://doi.org/10.1172/JCI36625), [Singer 2009](https://pubmed.ncbi.nlm.nih.gov/19478081/), [Fairweather 2015](https://doi.org/10.1074/jbc.M115.648519), [Vanslambrouck 2010](https://doi.org/10.1042/BJ20091667).

Phosphate is a second, complementary example. The human RNA fraction represented by NaPi-IIc exceeds that in mouse, with a shared early-to-late decrease. Incremental continuous prediction is modest in human, and weaker in the half-pool PT-cell fits. The existing glucose crossover remains the clearest positional-shift example. The originally selected inositol score retains reproducible opposite gradients over the whole PT after adjustment for labels, but the strictly matched human S2 gradients and prediction gains do not replicate reliably across the new fits.

This study remains descriptive. The human sections are cortex from one donor, and the healthy mouse reference contains two kidneys. The cell-restricted analysis uses the same assay and tissue, and alternative coordinate fits test computational robustness.

## Predefined tests and controls

We froze targets from the [human–mouse literature synthesis](../research/hvm-literature-synthesis.md), L-019–L-024 and Q-012–Q-014. Twenty targets were measured in the common COAST input. SLC6A20 and SLC9A3R1 were unavailable in the shared analysis universe; we omit them from the main tests. The analysis reuses the reference v4fix COAST input and geometry, verifies polygon centroids, and creates six new reconstructions. One uses the full offered gene pool minus every measured target. The other five use separate seeded gene-half pools with every target removed, including the three inositol genes. The exclusion applies to integration features, with the established labelling and axis-orientation machinery retained. PAT2 and B0AT3 are absent from the direct HVM label panels and axis anchors.

All fitted PT units were aligned to the reference and position was expressed on a mouse-reference quantile axis. In every comparison, the reference and withheld fit share the same units, labels and positional interval. We required agreement on the PT subsegment and reference/withheld position in [0.15, 0.90]. The full-PT baseline includes the conventional segment label, nuclear count library, mitochondrial fraction, log cross-section area, bin coverage and flexible radial tissue-depth proxy. Addition of one continuous-position term is evaluated on five folds of whole 500-µm spatial tiles. The cell-aggregate model additionally includes PT-cell count. The strict S1, central S2 and S3 analysis windows were [0.15, 0.38], [0.38, 0.64] and [0.68, 0.90]. Fit comparisons use identical folds within each axis-specific matched set. Different refits may retain different matched sets.

For two-gene balance tests we use binomial models conditional on the two genes' summed observed counts for each cross-section, allowing zero expression of either partner. Zero-total rows are excluded, and tests with fewer than 20 reads for either partner, fewer than 30 nonzero units, fewer than five tiles, separation or nonconvergence are unavailable. A positive gain is a reduction in pooled held-out binomial deviance. The reported signed continuous coefficient is in log₂ transcript odds per normalized axis unit. For gene and inositol-score tests we use log(1 + counts per 10,000 nuclear reads), mean log expression across the three frozen inositol genes, and held-out SSE reduction. Tile-adjusted correlations remove the technical covariates and tile means; correlations without enough non-singleton-tile residual degrees of freedom are unavailable.

The joint-full reconstruction agrees with reference PT position at rho 0.961 (11,776 shared PT units, 93.3% label agreement). Four of five random halves retain PT S1-to-S3 orientation (rho 0.826–0.901, 82.8–84.7% label agreement). Half 0 reverses PT (rho −0.806), so it is explicitly a reconstruction failure, retained in the diagnostic CSV and excluded from interpretable directional summaries. Half 3 retains correct PT segment order, with global nephron segment-order rho 0.333. Results are also robust to omitting this half. We summarize all five correctly PT-oriented fits, including the full fit. There is no reorientation after viewing targets.

The same-tissue cell check aligns 2,515/2,584 mouse and 2,781/2,567 human PT cross-sections to the cell annotations (19,408/20,026 and 20,620/14,862 PT-assigned cells respectively), checks mapped nuclei against current polygons and uses the raw observed cell transcript counts of the shared orthologues. Without additional independent donors these data test composition and annotation effects.

## 1. Glycine-associated transporters (Q-012)

The proportion of PAT2 RNA among the combined PAT2 and B0AT3 counts falls from approximately 99.7% in the earliest common-position bin to 16–17% in the last bin in the two human sections. It is effectively zero along the mouse PT. In the matched S1, S2 and S3 labels, the proportions are:

| Section | S1 | S2 | S3 |
|---|---:|---:|---:|
| Mouse 1 | 0% | 0% | 0% |
| Mouse 2 | 0% | 0.015% | 0% |
| Human 1 | 99.1% | 97.1% | 55.8% |
| Human 2 | 98.6% | 94.8% | 42.1% |

The joint-full fit common-support RNA contains 0/1 PAT2 reads and 11,581/14,767 B0AT3 reads in mouse, compared with 10,956/9,041 PAT2 and 236/271 B0AT3 reads in human. Neither mouse section supports a within-unit two-carrier ratio regression. Human S1 and S2 have very few B0AT3 reads, so the estimates below use the full PT with segment indicators in the baseline.

| Human section / expression source | Full-fit gain | Range across four correctly oriented half fits | Direction across full and four halves |
|---|---:|---:|---|
| H1, tubule | 7.97% | 0.69–7.59% | 5/5 decreasing PAT2 odds |
| H2, tubule | 20.87% | 5.14–18.61% | 5/5 decreasing PAT2 odds |
| H1, PT cells | 11.68% | 0.60–5.90% | 5/5 decreasing PAT2 odds |
| H2, PT cells | 21.10% | 3.46–23.15% | 5/5 decreasing PAT2 odds |

The adjusted PAT2 log₂ odds slopes in the joint-full fit are −8.35/−12.19 (tubule) and −9.85/−13.59 (PT cells). They remain negative in all correctly oriented half fits. The H1/H2 full-PT gains persist after conditioning on the label even though S3-only prediction varies across fits. For human S3, the full-fit tubule ratio gains are 3.69%/20.94%; several half fits have negative gain and the cell-restricted S3 sample is sparse. The robust incremental result is the full label-adjusted comparison. The human S1 PAT2 gene-only gain is negligible, and we cannot establish a within-S2 carrier transition. The retained effect does not prove a uniform intrasegment shift.

The cell-level ratios in S1, S2 and S3 are 99.0/98.5/62.0% for H1 and 98.3/95.5/39.1% for H2. Across 13 independent Lake control cortical donors with at least 30 cells in both S1 and S3, the PAT2 fraction is lower in S3 in all 13 (paired median S1 99.36%, S3 49.42%). Six adult Census mice have median zero PAT2 fraction in S1 and S3. Chen microdissection has very low PAT2 TPM, and S3 median zero; the mouse protein literature remains evidence of assay/detection differences. Rat B0AT3 protein is detected in S2/S3, with no S1 signal in the KTEA data; PAT2 is unavailable in that protein table. External results are segment-level replication, not independent continuous localization.

Supporting targets are consistent with heterogeneous transporter deployment. SLC6A19/B0AT1 decreases markedly across mouse S1–S3 (511→9 and 610→12 CPM) but remains substantial at human late PT (1,342→811 and 1,227→548 CPM). Independent Lake and mouse segment references support this distinction. Across full-PT fitted units, SLC6A19 continuous gain is 9.1%/16.6% in mouse and 0.15%/1.91% in human; CLTRN is also substantially flatter in human. These are supportive observations, with no direct measurements of collective amino-acid flux. SLC6A20 was unavailable in the shared COAST input.

**Manuscript opportunity.** The diagnostic figure `results/paper_figures/fig5/literature_hypotheses/glycine_deployment.pdf` shows both expression curves, their relative RNA composition and the held-out deviance gains. Solid and dashed lines distinguish the two sections in each species. Each open marker is a correctly oriented joint-withheld half-pool fit, each filled diamond the joint-full fit, and H1/H2 derive from one donor. The figure uses our own data. A three-panel candidate row could combine the two raw gene profile plots, show the transcript fraction and show the label-adjusted predictive gain. A caveat in the Results text about human B0AT3 function is necessary.

## 2. Phosphate, with glucose as a physiological comparator (Q-012)

The pre-specified NaPi-IIc/IIa RNA balance distinguishes the two species. The matched S1 fraction SLC34A3/(SLC34A3+SLC34A1) is 1.9%/1.8% in mouse and 10.9%/11.8% in human. In S3 it is 0.3%/0.2% versus 3.8%/3.2%. PT-assigned cell RNA S1 fractions are 2.0%/1.9% versus 9.7%/9.8%. The full-fit log₂ odds slopes are negative in all four sections (−4.74/−9.78 mouse, −2.04/−3.18 human), and all four half fits reproduce the negative direction.

| RNA source | Mouse 1/2 gain | Human 1/2 gain |
|---|---:|---:|
| Full joint-withheld tubules | 2.10% / 8.36% | 1.64% / 3.73% |
| Full joint-withheld PT cells | 1.40% / 8.80% | 0.59% / 2.63% |

Tubule gain is positive in every correctly oriented half fit for both species (human ranges 0.29–1.53% and 1.19–3.21%). The PT-cell gain is less stable (one negative H1 half and one negative M1 half). The independent 13 paired Lake donors have median S1 10.83% and S3 5.24%; 10/13 decline. All three Chen mice and five of six adult Census mice show a decline. Thus the main new phosphate observation is a higher human IIc RNA share on a similarly declining axial balance, with modest continuous information. It does not imply a later relative IIc/IIa switch. The previously observed SLC34A3 relative peak-position shift (F-070) and overall pair ratio need distinct interpretation.

This is compatible with the recent isolated cortical brush-border-vesicle study showing a much greater functional contribution of NaPi-IIc in adult human renal phosphate transport, although the measured RNA fractions are very different from transporter activity fractions. [Fernandes and Lang et al., 2026](https://doi.org/10.1111/apha.70271).

The SGLT1/SGLT2 transcript ratio increases in both species in the joint-full fit. Adding position reduces held-out deviance by 13.22%/22.08% in mouse, 3.41%/9.93% in human (cell RNA 9.95%/23.47% and 3.55%/8.51%). Human half-fit prediction gains are mixed with sparse SGLT1 capture in early human PT. This is compatible with the stronger, previously measured crossover location difference (0.392→0.681, F-070), which uses normalized fitted expression profiles and a separate estimand. The published localization and physiological evidence anchor the glucose example. [Vrhovac 2015](https://doi.org/10.1007/s00424-014-1619-7), [Madunić 2017](https://doi.org/10.1007/s00424-017-2056-1).

## 3. Inositol score and glucose coupling (Q-013)

The full PT result is reproducible after controlling for segment. The fixed three-gene score (SLC5A11/MIOX/DCXR) has opposite covariate- and tile-adjusted correlations in mouse and human in every correctly PT-oriented fit, including the cell-restricted analysis. In the joint-full fit the correlations are −0.23/−0.25 vs +0.19/+0.19 (tubule), −0.17/−0.22 vs +0.17/+0.17 (PT cells). Held-out gain is positive in every section and correctly oriented fit:

| RNA source | Joint-full mouse | Joint-full human | Human gain range, correctly oriented halves |
|---|---:|---:|---:|
| Tubule | 7.26% / 7.43% | 4.57% / 4.89% | 0.12–3.93% / 0.90–3.82% |
| PT cells | 4.21% / 5.58% | 3.05% / 2.95% | 0.37–3.29% / 0.07–3.01% |

The central S2 result is much weaker. The joint-full fit has 559/658 mouse and 129/80 human matched central S2 units, with 524/243 summed human target reads. Gains in mouse are 6.71/5.19%, in human 0.99/9.12% (the within-tile correlation is unavailable in H2 due residual support). None of the four correctly oriented half fits provides positive central-S2 gain in both human sections for the score (mouse gains positive in all four). Likewise in PT-assigned cell counts no correctly oriented fit yields positive central-S2 gain in both human sections, including the original 73-gene-held-out fit under the new blocked-validation definition. This is more stringent than the original F-034 tissue-level test. The full PT result remains a credible transcript-expression contrast after label adjustment, while precise central-S2 localization should be qualified.

MIOX/DCXR relative RNA declines between S1 and S3 in 12/13 paired Lake donors, six of six Census mice and three of three Chen mice. Its continuous conditional full-PT log₂ odds slopes differ in the two human sections (+1.03/−0.80 joint-full), with only small prediction gains. This reconciles conserved late-to-early segment balance with uncertainty in finer positional behavior. The literature-derived MIOX/glucose coupling test added the individual SGLT and GLUT transcripts to a segment-, technical-, position- and tile-adjusted model of MIOX expression. Full-PT human gains are weak and inconsistent (largest across correct fits 0.51% for any of the four glucose transporters in H1 and 0.38% in H2). Central-S2 fits are also inconsistent. The prior high-glucose primary-cell experiment supplies physiological context for a perturbation mechanism, with no convincing local steady-state transcript coupling in these healthy tissues. [Primary PTEC perturbation](https://pubmed.ncbi.nlm.nih.gov/33081406/).

## 4. Independent regulatory reference (Q-014)

We retrieved the official Nature Aging 2026 supplementary workbook from the [publisher's supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-026-01221-z/MediaObjects/43587_2026_1221_MOESM3_ESM.xlsx). It is stored under `data/external/human_mouse_kidney_methylome_2026/` (SHA-256 864986094a27ab54cefb39f327259f8806b7556a2f40a5300cbd242b6a05c862). Table S3 reports 2,180 consensus orthologous genomic bins, including 99 PT and 2,081 other cell-type bins. Table S4 gives motif enrichment and S5 gives GO term enrichment for conserved and divergent PT DMRs, without their full interval-to-gene lists. S6 lists altered-state PT DMRs, which answer a separate disease-state question. The processed deposits contain per-CpG methylome data and would require a substantial independent DMR reconstruction for a complete Q-014 test.

We performed a narrower exploratory screen by linking the conserved consensus bins to human gene TSS proximity (10 kb and 50 kb), using the existing GRCh38 Ensembl coordinate cache and the gene-half COAST conservation/amplitude metrics. We compared genes near PT bins to genes near other-cell-type conserved bins, excluding overlapping membership. The shape metric uses genes with axial amplitude ≥0.5 in both species. At 10 kb, 24 PT-associated and 35 other-associated genes have median profile correlation 0.501 vs −0.025; after adjustment for both amplitudes, gene-half expression, detection, LOEUF and CDS length, the difference is +0.055 (descriptive HC3 interval −0.366 to +0.475). At 50 kb, 41 vs 113 genes give medians 0.400 vs 0.084, adjusted difference +0.100 (−0.111 to +0.311). The flattening comparison changes after adjusting for mouse amplitude, expression, detection and constraint (10 kb coefficient +0.378, 50 kb +0.127, less stable). These are associations with a subset of conserved PT-specific regions and TSS proximity, without a divergent PT regulatory reference or correlated-gene calibration. The shape result weakens substantially after adjustment and is insufficient to claim a regulatory explanation for axial conservation. Q-014 remains open for direct comparative PT DMR-to-gene annotation.

## 5. Proposed manuscript alternatives

**Preferred wording after the existing transporter-transition paragraph (pending figure choice).**

The distinct molecular organization was also evident in transport systems known to differ in function between species. In human, SLC36A2, which encodes the glycine and imino-acid transporter PAT2, was abundant across early PT and declined toward late PT, whereas the transcript for B0AT3 (SLC6A18) increased with position. In mouse, B0AT3 expression predominated among the two transcripts throughout PT. Consequently, the human PAT2 fraction of the combined PAT2 and B0AT3 RNA pool progressively declined from approximately 99.7% to 16–17% across the reconstructed cortical PT. When conventional segment labels, anatomical and technical covariates were included in the baseline, adding continuous position reduced held-out prediction deviance for the transcript balance by 8.0% and 20.9% in the two human sections from one donor. The improvement persisted when both genes were withheld with the predefined outcomes from integration features across alternative gene pools, and when expression was restricted to PT-assigned cells (11.7% and 21.1% in the joint-full fit). This spatial organization complements the established genetic and biochemical differences in human and mouse glycine transport; human B0AT3 transcripts cannot be interpreted as evidence of active glycine transport.

A complementary example is phosphate transport, for which adult human and mouse kidney differ in the contribution of NaPi-IIa and NaPi-IIc. The human PT displayed a greater relative abundance of SLC34A3 RNA than mouse, and the SLC34A3/SLC34A1 transcript balance declined with position in both species. Together, the transporter systems illustrate conservation of major renal functions with species-dependent expression of the transport machinery and different transitions along a common PT architecture.

**Alternative retaining the inositol example.** Retain the whole-PT reversal screen and three-gene profile, then display the matched full-PT prediction gains conditional on label and technical covariates. The targeted central-S2 result can be included as a qualification and sensitivity in Extended Data. This preserves the original observation of opposite expression gradients and a continuous positional increment, with weaker independent-split support within narrowly matched human S2.

The glycine candidate has direct literature-defined target selection and strong continuous prediction support in the human sections. This improves the physiological interpretation of the transition story. It does not establish new transporter activity or evolutionary causality, and the proposed row is a review candidate under D-013. The external donor references belong in Extended Data under D-010. Main Fig. 5 can retain panels a–d and show only one chosen e–g row.

## Reproduction and outputs

Run the scripts using the kidney-pseudospace environment and configured data/results roots. The joint integration-only exclusion fits take several minutes.

- `analysis/paper/hvm_literature_hypotheses.py --fit all` creates six COAST target-withheld fits. The same script without the fit flag creates prediction, profile, matched-segment expression, coupling and axis-quality tables.
- `analysis/paper/hvm_literature_cell_test.py` creates the PT-cell-restricted comparisons and records sample cell support.
- `analysis/paper/hvm_literature_external.py` creates donor/animal and segment-replicate tables from the public Lake, Census, Chen and rat sources.
- `analysis/paper/hvm_literature_regulatory.py` reproduces the narrower Table S3 conserved-region comparison from the publisher workbook and prior COAST constraint cache.
- `analysis/paper/hvm_literature_figure.py` produces the diagnostic glycine deployment plot. Its rendered alignment, PDF collision and font checks passed. The PNG is a diagnostic preview.

All outputs are under `results/paper_figures/fig5/literature_hypotheses/`, outside Git. The final PDF is `glycine_deployment.pdf`. No new private data are committed.
