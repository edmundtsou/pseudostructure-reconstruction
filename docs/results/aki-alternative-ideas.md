# Alternatives to the AKI final row (2026-12-18)

This round extends the [audited injury-programme row](aki-final-row-audit.md), G-001, on the same v4fix COAST run. The goal is to find a different, biologically interpretable effect that a segment-level analysis would conceal. It uses two control and two injured mice. All counts, mixed-split comparisons and candidate selection are descriptive. There are only six balanced specimen relabelings, so the minimum two-sided exact specimen-level p-value is 2/6.

## Leading alternative: erosion of the SLC6A13/SLC6A19 RNA ratio gradient within S2

The strongest alternative is the loss of a normal transporter-expression balance gradient inside S2. Both genes are expressed in PT, with different established transport roles. B0AT1 (*Slc6a19*) mediates apical neutral amino-acid uptake. GAT2 (*Slc6a13*) is a GABA/taurine transporter localized to basolateral membranes of parts of mouse PT. B0AT1 downregulation in murine IRI has been reported. Transport activity and membrane polarity in our tissue require separate protein or functional measurements. [Mouse B0AT1 characterization](https://pmc.ncbi.nlm.nih.gov/articles/PMC1180725/), [GAT2 knockout and localization](https://pmc.ncbi.nlm.nih.gov/articles/PMC3471754/), [IRI single-cell study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10165188/).

The pair already appeared in the earlier handoff analysis as *Slc6a19* → *Slc6a13* with an upstream shift of the min–max-scaled curve crossing. The new result is an absolute transcript ratio, evaluated within the interior of the same S2 label and validated using counts from PT-assigned cells. The relative expression describes two proteins with different substrates and membrane localizations. [Earlier handoff analysis](../paper/fig6-aki-along-pt.md).

### Discovery screen

For each PT label, take early and late windows covering the pooled-control 10–35th and 65–90th percentiles of the control-quantile COAST coordinate within that label. Each window comprises two equal-control-frequency microbins. Require ≥20 profiles in every microbin for every mouse, and equal-weight their raw-count CP10k rates (nuclear library denominator, 0.5 count pseudocount). Define the pair's log2 ratio as log2 of the numerator rate over the denominator rate, and measure the late-minus-early change of this ratio in each mouse. All four AKI–control interaction contrasts must have the same sign and absolute magnitude ≥1 log2. The segment-pooled ratio contrast must have |Δ| <0.5 in all four pairings. Both genes must be detected in ≥5% of profiles in each microbin in each mouse. Repeat the whole rule for both directions of both mixed splits.

The family catalogue is frozen from NB101's HGNC-based, one-to-one ortholog transporter assignments. Of 944 unordered within-family pairs with both genes in the current measured PT universe, 699/736/569 satisfy the detection rule in S1/S2/S3. Only **one** pair passes in any segment: *Slc6a13/Slc6a19* in S2. Mixed call counts for S2 are `[0,0,0,0]` (S1 zero, S3 `[1,1,0,0]`). It also passes among the 49 measured, previously confirmed mouse handoff pairs (38 eligible in S2). This screen is exploratory and the pair was selected from these data.

In all reference S2 profiles, the ratio normally rises from about −0.79/−1.16 to +1.70/+2.17 log2 in the two controls. In AKI it rises only from −0.71/−0.88 to +0.60/+0.30. The minimum interaction magnitude is 1.17 log2, whereas the largest segment-pooled pairwise ratio change is 0.40. Both genes were explicitly withdrawn from the current sensitivity integration feature pool. On identical, concordantly S2-labelled profiles, the association survives on both coordinates:

| RNA source and position | All four early AKI–control ratio contrasts (range, log2) | All four late contrasts (range, log2) | Minimum interaction magnitude (log2) | Maximum whole-S2 contrast (log2) |
|---|---:|---:|---:|---:|
| Tubule counts, reference | −0.00 to +0.51 | −1.96 to −1.01 | 1.17 | 0.36 |
| Tubule counts, target-withheld | +0.15 to +0.70 | −1.46 to −1.30 | 1.50 | 0.36 |
| PT-assigned cell counts, reference | +0.13 to +0.49 | −2.19 to −1.05 | 1.18 | 0.23 |
| PT-assigned cell counts, target-withheld | +0.51 to +0.93 | −1.47 to −1.37 | 1.89 | 0.23 |

All four mixed orientations return zero qualifying pairs on each of these screens. In the original reference S2 windows, *Slc6a19* is lower early (−0.55 to −0.27 log2) and higher late (+0.46 to +1.31). *Slc6a13* is modestly lower at both ends (early −0.36 to −0.10, late −0.66 to −0.54). Thus the ratio's attenuation is driven in part by a redistribution of the early transporter expression and a loss of relative late expression. Transport rates require functional measurements.

### Continuous count model and spatial holdout

Use only S2-concordant tubules within the control 10–90% interval on **both** positions. The intersection has 607/723 control and 622/1,044 AKI profiles. Fit a conditional binomial model of the two raw counts (no library offset is needed for their relative abundance), with log library, cubic convex-hull depth proxy, log profile area and bin coverage as nuisance predictors. Scale position to the common interior's control endpoints. In full-section sensitivity fits additionally include 500 µm tile intercepts. Conditional log-loss is calculated on whole-tile five-fold held-out outcomes using a nuisance-only model versus nuisance plus linear position. The reconstructed coordinates use the full tissue.

| Position | Control A2/A4 log2 ratio slope | AKI A2/A4 slope | Control A2/A4 tile-adjusted slope | AKI A2/A4 tile-adjusted slope | Held-out log-loss gain controls / AKI |
|---|---|---|---|---|---|
| Reference | 3.73 / 4.27 | 1.88 / 1.58 | 3.93 / 4.45 | 2.36 / 1.51 | 6.1% / 13.0%, 1.7% / 1.5% |
| Target-withheld | 3.59 / 3.56 | 1.22 / 1.26 | 3.84 / 3.82 | 1.46 / 1.21 | 5.3% / 8.4%, 0.49% / 0.56% |

The ratio retains a positive slope in AKI, with a much smaller amplitude. The fit and validation quantify erosion of the expression-ratio gradient within the segment. Measurements of membrane localization and substrate transport would be required to infer functional changes.

The alternative figure row is `fig5_aki_ratio_candidate.{pdf,svg,png}` under `results/paper_figures/fig5_aki/alternative_ideas/`. It shows the family-wide screen (a), count-model ratios in the matched S2 interior using the reference (b) and target-withheld (c) axes, and early, late and segment-pooled condition contrasts for tubule and PT-cell counts (d). Lines in b/c are conditional count-model estimates at each mouse's mean nuisance covariates, points are observed pooled ratios in eight position bins, blue control/red AKI, solid/circle A2 and dashed/square A4. In d, points are means across four AKI–control comparisons and bars give their min–max ranges. The four comparisons reuse the same two mice per condition. The 183 × 58 mm PDF passed the alignment and 5 pt glyph checks. The collision QA's one raster-box-edge warning on the highlighted pair is clear on visual review.

### External cohort check (Kirita GSE139107)

We trained a target-excluded positional proxy on the two current healthy mice's concordant S2 profiles, selecting 20 early and 20 late genes by their weakest within-control residual correlation with the withheld COAST coordinate. Exclude all 3,629 genes withdrawn from that fit. Across Kirita's six time points, *Slc5a3* has a missing DGE row and is excluded from both the external and internal proxy. The common marker panel is 20 early and 19 late genes. The log2 late/early panel-count ratio tracks the current withheld coordinate (ρ 0.776/0.804 controls, 0.711/0.711 AKI). It orders the published PTS1/S2/S3 sham labels monotonically. Physical subsegment order in the dissociated nuclei remains unverified by this marker proxy.

Restrict to PTS2-annotated nuclei with at least ten panel counts. Healthy-reference early/late windows (10–35%, 65–90% of pooled sham proxy positions) reproduce rising *Slc6a13/Slc6a19* ratios in all three sham mice (+2.36, +1.99, +1.16 log2). At four hours only one of three mice has ≥30 nuclei and ≥20 pair counts per window, with a ratio change of +0.52. At 12 hours none meet support. At two days only one meets support on the common reference (+2.34), and at six weeks two do (+2.56/+3.92). The within-mouse percentile sensitivity is also limited by counts. **Independent replication of the injury-dependent attenuation remains unresolved.** Sparse target counts also leave the recovery time course unresolved.

## Strengthening the earlier injury-programme result using PT-assigned cells

The cached v4fix cell-to-tubule assignments were rejoined to the current COAST units by section and feature index. Every analyzed PT nucleus was independently checked to lie within its assigned current v4fix polygon. The count libraries match the cached cell annotations. Keep tubules with ≥500 reads assigned to annotated PT cells, totaling 20,888/20,921 control and 21,106/30,950 AKI PT-assigned cells (2,751/2,702 and 3,035/4,883 tubules, respectively). Cell segmentation provides an orthogonal segmentation/annotation check within the same molecular assay, tissue and animals.

In concordantly labelled interior S2, even after adjusting for library, cross-section morphology, cell number, hull-boundary depth, 50 µm neighborhood counts and 500 µm tile intercepts, the epithelial RNA scores have opposing gradients on the target-withheld coordinate:

| PT-assigned-cell score | Control A2/A4 tile-adjusted ρ | AKI A2/A4 ρ | AKI held-out SSE reduction |
|---|---|---|---|
| Fibrinogen | −0.04/−0.02 | −0.30/−0.25 | 5%/5% |
| KIM-1/dediff | +0.05/−0.06 | +0.28/+0.18 | 2%/4% |

Early and late observed cell fractions (averaged across tubules) on the withheld axis show fibrinogen-chain detection falling from 56%/56% to 39%/40% in AKI. KIM-1 detection rises from 72%/63% to 88%/80%. The two-chain fibrinogen criterion falls from 24%/25% to 13%/14%. Controls show almost no KIM-1 and near-flat low fibrinogen detection. Co-detection of at least one fibrinogen chain and *Havcr1* is frequent in injured PT cells (41%/35% early and 35%/33% late), so the programmes coexist in a substantial fraction of individual annotated PT cells. The cell-only analysis strengthens F-021 against composition/contamination as the primary explanation.

In the 50 µm neighborhood count screen, capillary abundance has a positive interior-S2 positional trend in both conditions, and neutrophil/fibroblast count gradients are weak. Measuring capillary perfusion or recruitment would require independent functional data.

## Other alternatives screened

- **Single-gene sign reversals within a segment.** Require all four injury/control pairs ≥0.5 log2 in opposite directions between the fixed interior windows. None pass on the reference axis among 7,537, 7,774 and 7,225 eligible nonmitochondrial genes (S1, S2, S3). The more permissive hidden-interaction rule returns one S1 (*Cblc*), zero S2 and two S3 (*Azgp1*, *Sik1*). The S1 result fails the target-withheld repeat, and concordant S3 has insufficient common support (<20 profiles in multiple bins). *Agt* has opposite directions in all four comparisons within S2 on both coordinates, but clears the strict reversal magnitude only on the withheld axis. Cell-restricted counts fail the ≥5% detection rule in at least one microbin. The cell-restricted reference contrasts also disagree in the late window. This deprioritizes *Agt* as a standalone lead.
- **Coordinated pathway reversal.** Among 1,420 measured curated sets (10–500 genes, mean member log-rate contrast), none have ≥0.3 log2 opposite-direction effects in both windows under all four injury/control pairs. There are also no hidden-interaction or local-only set calls under the above 1 log2 rule.
- **Conditional transporter coexpression.** Use the 50 previously confirmed mouse pairs (49 both measured, 37 eligible over PT, 34/37/15 within S1/S2/S3), requiring ≥10% detection of both genes in each mouse. Adjust each mouse's log-normalized expression for label, library, depth spline, area, coverage and a COAST spline, and repeat with tile fixed effects. No pair has a consistent ≥0.20 residual-correlation change across all four AKI–control comparisons. The strongest whole-PT pair is *Slc7a9/Slc7a13* (worst-pair contrast 0.168, dropping to 0.082 with tile adjustment), so this is weaker than the ratio result.
- **cTAL (AKI portion of Q-002).** Current cTAL has 531/635 control and 596/571 AKI profiles. Target-withheld positions agree moderately with reference (ρ 0.75–0.84). Of these, 434/568/534/531 also retain the cTAL label. On the full reference 8,857-gene screen with library, hull-depth, area and coverage adjustment, 13 genes meet F-021's descriptive magnitude and control-flatness criteria against mixed counts `[2,1,0,7]`. Withheld coordinates yield 36 vs `[0,2,0,2]`. Within the concordant reference interior, only *Tmem189*, *Ccnd1* and *Chchd10* pass the magnitude screen on both axes. No gene passes the within-tile maximum-statistic diagnostic in either axis's interior or all-label analysis. The earlier 97-gene count remains unverified under this explicit specification. Leave non-PT gradients exploratory.

## Decision

The SLC6 ratio is the best new alternative of this round. It directly quantifies the loss of continuous organization inside a single label even when that label's average is almost unchanged, and the count model and cell-restricted analysis both reproduce it. The original opposing injury-programme gradients gain substantial cellular-source validation, so preserve that row as a competing/complementary result. The ratio pair is biologically interpretable and previously highlighted in the handoff screen, which limits novelty, but the absolute within-S2 ratio analysis specifically highlights what segment means miss. No new main-figure ordering is frozen by this exploration.

## Reproduce

Use the activated `kidney-pseudospace` environment, current COAST stage-02/04, the fresh target-withheld validation from F-021, the frozen transporter family and pathway catalogues, and v4fix PT-cell bundle inputs. Run with four BLAS/OpenMP threads (set `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4`):

```bash
python analysis/paper/fig5_aki_alternative_ideas.py
python analysis/paper/fig5_aki_cell_validation.py
python analysis/paper/fig5_aki_ratio_validation.py
python analysis/paper/fig5_aki_ratio_candidate.py
pytest tests/test_aki_alternative_ideas.py
```

All source tables, figures, eligibility diagnostics and external support counts are under `results/paper_figures/fig5_aki/alternative_ideas/` and excluded from Git. The existing final row and its outputs remain available under `last_row/`.
