# Final evidence review before drafting the AKI and cross-species results

2026-12-19. Current COAST fits and v4fix mouse segmentation. The primary cohort is two control mice, two injured mice and two healthy human cortical sections from one donor. The analyses are descriptive, with spatial holdouts evaluating prediction within sections.

The [Draft 2 replacement passages](../paper/results_fig4_fig5_final_rows.md) use the findings below alongside the audited 31-gene AKI and 61-gene cross-species results. The final checks focused on four hypotheses from Rounds 1–7.

## 1. AKI S2 regulatory and metabolic programmes (F-057)

The final audit uses the same 676, 786, 717 and 1,196 control A2, control A4, AKI A2 and AKI A4 interior S2 profiles as the audited final row. Fine labels agree between the reference and 3,629-gene-withheld fits. For each section, test the score against position after adjusting for library size, mitochondrial fraction, depth, polygon area, bin coverage and 500-µm tile fixed effects. For prediction, hold out entire spatial tiles in five folds. Report per-section correlations and the reduction in held-out squared error. The E2F Hallmark score and signed CollecTRI footprints use explicit shared mouse–human orthologs.

| Programme | Withheld-axis rho, control mice | Withheld-axis rho, AKI mice | Withheld-axis error reduction, AKI mice |
|---|---|---|---|
| E2F Hallmark (135 excluded targets) | +0.049 / +0.003 | +0.271 / +0.140 | 5.8% / 2.3% |
| E2F1 signed footprint (113 excluded targets) | +0.033 / +0.002 | +0.304 / +0.154 | 7.8% / 2.4% |
| FAO (9 enzymes, 2 excluded) | +0.209 / +0.182 | −0.036 / +0.085 | −0.3% / +0.4% |
| Gluconeogenesis (3 excluded targets) | −0.167 / −0.236 | −0.219 / −0.168 | 4.4% / 2.3% |
| Nuclear OXPHOS (10 genes, none excluded) | +0.039 / −0.040 | −0.030 / −0.032 | −0.1% / −0.5% |

The E2F increase persists under target exclusion. The FAO rise seen in healthy central S2 is markedly attenuated in AKI. The complete module contains seven genes retained in the integration feature pools, so this is a sensitivity to the injury-withheld axis. The complete five-gene gluconeogenesis module falls strongly in AKI, but already falls in the controls. Its three-gene withheld subset gives mixed relative changes, and the glycolysis tilt is weak. PPARA/RXRA/HNF4A target scores lose much of their healthy positional pattern, although the target-withheld subsets do not show a consistent absolute negative gradient for all three TFs. NF-κB signed scores tend to rise, with weaker predictive gain than E2F. Use E2F-associated expression and FAO gradient attenuation as supportive interpretation. The signatures concern transcript abundance, and the design cannot establish regulatory causation or temporal injury stages.

Source: `results/paper_figures/fig5/parallel_explore/final_aki_regulatory_audit/{programme_gradients,programme_membership}.csv`. Reproduce with `python analysis/paper/fig5_aki_programme_validation.py` in the kidney-pseudospace environment.

## 2. Independent membrane polarity annotation (F-038, F-044, F-051)

The curated transporter panel remains a set of informative examples, but a broader, independently annotated class comparison does not reproduce greater apical positional divergence. Downloaded QuickGO annotations for human and mouse (2026-12-19; exact taxa, protein products, all evidence codes, excluding negative annotations). Use the descendants of [apical plasma membrane (GO:0016324)](https://amigo.geneontology.org/amigo/term/GO%3A0016324), [basolateral plasma membrane (GO:0016323)](https://amigo.geneontology.org/amigo/term/GO%3A0016323) and transporter activity (GO:0005215) over is_a, part_of and occurs_in. The mouse-only, human-only and concordant-species sets are analyzed separately. Dual localizations are excluded. Intersect the sets with independently screened, measured shared PT orthologs. Reuse Round 2 reference and 73-target-withheld profile metrics, controlling for both species' amplitude and abundance, section disagreement in center of mass, and distance of mouse expression center from the axis midpoint.

| Independent transporter selection | Apical / basolateral genes | Mean absolute shift, apical / basolateral | Adjusted apical-minus-basolateral shift |
|---|---|---|---|
| Mouse GO | 45 / 14 | 0.0655 / 0.0744 | +0.0018 |
| Human GO | 43 / 17 | 0.0688 / 0.0733 | −0.0019 |
| Concordant mouse and human GO | 40 / 14 | 0.0698 / 0.0744 | +0.0019 |

The concordant set gives an adjusted difference of +0.0030 on the withheld fit (gene-level HC3 p = 0.81); adjusted shape divergence is +0.002 (p = 0.99). Neither the broader membrane lists nor the independent Chen–Lake and Census–Lake segment comparisons provide a reproducible class-wide shift. The primary implication is that the curated-list effect is selection-dependent. Retain the validated examples, such as inositol-associated expression, and contextualize their transport biology. Do not present apical lability versus basolateral anchoring as an established general principle.

Source: `data/external/quickgo_2026-12-19/SOURCE.txt` and six TSV files (not tracked), `results/paper_figures/fig5/parallel_explore/round2_apical_basolateral/master_gene_metrics.csv`, and `final_polarity_distal_audit/{go_polarity_comparisons,go_polarity_membership}.csv`. Reproduce with `python analysis/paper/fig5_polarity_annotation_audit.py`. [QuickGO API](https://www.ebi.ac.uk/QuickGO/api/).

## 3. Distal nephron continuity and cross-species gradients (F-052, F-055)

Ten nominated genes were excluded from both COAST integration feature pools in a fresh HVM fit. The refit recovered ordered segment medians (rho = 1, zero inversions). The centroid audit verified 1,653 QC polygons across the two current mouse and two human segmentations, with zero pixel error. Require concordant fine labels and membership in the fixed DCT1 [0.56, 0.69] or CNT [0.70, 0.91] window on both coordinates. DCT1 retains 313, 264, 344 and 367 units in section order; CNT retains 398, 358, 435 and 438. Matching both windows removes a few extreme positions despite concordant labels. Thin human counts to the matched mouse library distribution in 20 independent binomial draws, conditioning on depth, library size, mitochondrial share, morphology and local tile. The pair score is the difference of two log-normalized expression values. Predict within sections using held-out spatial tiles.

| Target (thinned, withheld fit) | Mouse tile-adjusted rho | Human tile-adjusted rho | Mouse / human held-out error reductions |
|---|---|---|---|
| DCT1 Slc12a3/Slc8a1 | −0.510 / −0.694 | −0.583 / −0.578 | 24% / 49%; 35% / 35% |
| DCT1 Spp1 | +0.320 / +0.558 | −0.423 / −0.409 | 14% / 33%; 13% / 5% |
| DCT1 Defb1 | +0.233 / +0.239 | −0.315 / −0.214 | 6% / 8%; 4% / 1% |
| DCT1 Trpm7 | −0.056 / +0.080 | −0.242 / −0.219 | ≤0%; 6% / 2% |
| CNT Clu | −0.549 / −0.673 | +0.126 / +0.204 | 34% / 60%; 0.3% / 5% |
| CNT Ckb | +0.016 / +0.017 | −0.072 / −0.096 | <1% in all sections |

This supports additional within-segment resolution outside the PT. The DCT1 Slc12a3/Slc8a1 relay and Spp1 reversal are particularly robust; Trpm7 provides a human-biased gradient. Defb1 also reverses. The CNT Clu effect is stronger in mouse than human. Ckb no longer has a meaningful mouse gradient with these controls. Lake segment-level order is useful external context, but DCT1-to-DCT2-to-CNT and CNT-to-CCD comparisons do not directly validate a gradient within DCT1 or CNT. These examples are available for a later manuscript extension.

Source: `results/paper_figures/fig5/parallel_explore/final_polarity_distal_audit/{distal_withheld.json,centroids.json,distal_summary.csv,distal_draws.csv}`. Reproduce with `python analysis/paper/fig5_distal_target_validation.py --refit` (four threads for the COAST refit).

## 4. Human focal stress, cell-restricted expression and independent donors (F-054, F-056)

Use the six seeds from Round 7 (SPP1, CLU, VCAM1, C3, IGFBP7, FGA) and a disjoint set of 25 shared genes selected in the existing human-versus-mouse focal-niche analysis as the intersection of the top 100 genes by human linear-CPM association and by mouse fibrinogen/SPP1 association. Analyze an independent 14-gene amino-acid/gluconeogenesis score, limited to mapped genes. Repeat with four seeds excluding C3 and FGA.

The annotated human Bin2Cell cells were mapped to the exact current tubule polygon feature IDs. Nucleus containment and centroid agreement were verified. Of the analyzed cell aggregates, 2,553 and 2,338 tubules contained 19,446 and 13,942 PT-assigned cells, respectively, after requiring at least 500 other nuclear transcripts per aggregate. The strict epithelial sensitivity requires at least two of seven PT identity transcripts in each retained cell. Scores use log1p counts per 10,000 other nuclear transcripts, excluding all target genes from the normalization denominator. Adjust for COAST position, segment, depth, library size, mitochondrial share, area, coverage, cell count, non-PT cell fraction, non-PT-cell neighborhood abundance within 45 µm and 500-µm tile fixed effects.

| Assay subset | Shared-up score adjusted rho | AA/GNG score adjusted rho | Seed Moran's I after technical and positional adjustment |
|---|---|---|---|
| PT-assigned cells | +0.162 / +0.139 | −0.113 / −0.137 | 0.024 / 0.051 |
| PT-assigned, ≥2 identity markers (2,483 / 2,204 tubules) | +0.154 / +0.142 | −0.118 / −0.137 | 0.022 / 0.048 |
| Matched whole-tubule seed (strict identity subset) | — | — | 0.060 / 0.075 |

The associations persist in PT-assigned cells, with attenuation of the spatial clustering relative to complete cross-sections. Segmented cell RNA uses the same physical assay and may still contain adjacent transcripts. Other cells inside the tubule masks also show a weaker signature. In the independent Lake 2023 normal cortical canonical PT nuclei, conditional associations within donor and segment are positive for the 25-gene score in 10/14 donors (median rho +0.073) and negative for the metabolic score in 8/14 (median −0.011). This supplies limited external molecular concordance, with no independent spatial measurement of the focal niche. The single-donor cortical observation is an exploratory Extended Data candidate. Avoid identifying it as chronic injury, proven atrophy or a failed-repair fate.

Source: `results/paper_figures/fig5/parallel_explore/final_human_epithelial_audit/{gene_sets.json,cell_associations.csv,lake_associations.csv}`. Reproduce with `python analysis/paper/fig5_human_focal_validation.py`. The Round 7 gene-discovery tables and pre-existing curated human cell object are local prerequisites.

## Synthesis

For the current proximal-tubule writing pass, the strongest direct continuity tests are the opposing injury-associated gradients in central S2 and the cross-species within-S2 inositol-associated programme. The evidence for focal stress in human cortex is useful for a bounded exploratory extension. Interpret regulatory and polarity results at the level supported by the sensitivity analyses. Retain the locked main figure rows and use Extended Data for targeted replication and exploratory PT biology. Preserve the completed DCT1 and CNT investigation for a later extension of the manuscript.
