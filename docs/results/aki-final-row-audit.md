# AKI final-row audit (2026-12-18)

This audit rechecks G-001 against the current v4fix COAST fit (stage 02 and 04 written 2026-12-14). Two control and two injured mouse kidneys are the biological replicates. All screens and comparisons are exploratory. Previous numbers in F-012, F-016, F-018 and F-020 are historical measurements or undocumented screens; use this report for the current row.

The [next exploratory round](aki-alternative-ideas.md) adds PT-assigned-cell validation of the opposing programmes and a separate, validated SLC6 transporter-ratio candidate row. It also records weaker differential hypotheses and their controls.

## Coordinate and cohort

The preceding row scaled COAST with the control 1st and 99th percentiles but shaded the S2 boundaries from the main paper's control-quantile axis. The corrected script uses the same `quantile_axis` and control-derived boundary estimator as the main paper. The current S1–S2 and S2–S3 cuts are 0.327 and 0.676. The sample counts are 2,863, 2,758, 3,352 and 5,071 PT profiles (control, then AKI, A2 before A4).

Centroids of all 36,610 retained QC units were independently recomputed from their `feature_index` in the four v4fix GeoJSON files (64,080 polygons). The maximum discrepancy from the QC centroid coordinates was zero pixels in every section. Tile coordinates use each polygon's area-derived pixel scale (section medians 0.4407–0.4409 µm/px).

The old injury-withheld result was generated on November 12. Its PT subset shared 13,391 units with the current fit, of which 1,501 changed fine labels. We generated a new two-pass COAST fit on the current QC object (COAST 0.3.0, checkout f23d9bc, seven independent curve starts evaluated in parallel), withdrawing 3,629 genes from integration feature selection (3,626 current injury-responsive genes plus all figure and validation targets). Label assignment, normalization and coordinate orientation can still use withdrawn genes. The fit recovered monotonic fine-label medians with zero inversions. The current reference PT and new fit share 2,561, 2,532, 2,990 and 4,426 units. Reference labels are held fixed when comparing positions; a stricter sensitivity uses only units labelled S2 by both fits.

## Main result and choice of row

The opposing gradients within S2 are the strongest continuity-specific result. With log-library size and convex-hull boundary depth adjusted, the fibrinogen programme (mean log-normalized *Fga/Fgb/Fgg*) falls through S2 and the KIM-1/dedifferentiation programme (mean *Havcr1/Krt8/Krt20/Anxa2/Anxa3*) rises. Their residual Spearman correlations with position are:

| Programme | Control A2 | Control A4 | AKI A2 | AKI A4 |
|---|---:|---:|---:|---:|
| Fibrinogen, reference (all reference S2) | +0.03 | +0.03 | −0.47 | −0.39 |
| KIM-1/dediff, reference (all reference S2) | +0.07 | +0.06 | +0.62 | +0.62 |
| Fibrinogen, withheld (shared reference S2) | +0.03 | +0.02 | −0.46 | −0.38 |
| KIM-1/dediff, withheld (shared reference S2) | +0.06 | +0.05 | +0.53 | +0.51 |

### Interior S2 and spatially held-out outcome prediction

Restrict to the middle 80% of control S2 positions (0.361–0.638 on the reference coordinate) and require S2 labels in both fits. This retains 676, 786, 717 and 1,196 profiles. Fit within each specimen, adjusting for log-library, cubic hull depth, log-area and bin coverage. Additional fixed effects for 500 µm centroid tiles give the following correlations. For prediction, split whole tiles into five deterministic folds and compare held-out SSE from a nuisance-only regression against nuisance plus a linear position term. The reconstruction itself used the full tissue. These are within-section prediction estimates conditional on the fitted reconstruction.

| Programme and axis | Control A2/A4 tile-adjusted ρ | AKI A2/A4 tile-adjusted ρ | AKI A2/A4 held-out SSE reduction |
|---|---|---|---|
| Fibrinogen, reference | 0.00 / +0.03 | −0.36 / −0.29 | 9% / 8% |
| Fibrinogen, withheld | 0.00 / +0.03 | −0.33 / −0.29 | 6% / 6% |
| KIM-1/dediff, reference | +0.13 / +0.08 | +0.50 / +0.46 | 23% / 21% |
| KIM-1/dediff, withheld | +0.10 / +0.07 | +0.36 / +0.30 | 6% / 9% |

The control predictions gain at most approximately 1%. The central S2 restriction reduces the effects but preserves the opposing directions in both injured kidneys, so boundary label ambiguity alone is insufficient to explain the pattern. The rest of the row provides axial peak context (a), the primary gradients (b), the held-out prediction test (c), and the descriptive genome-wide S2 screen (d). The peak intervals resample tubules from each injured section conditional on the pooled control profile; they do not estimate between-mouse uncertainty. Broad early fibrinogen/Spp1 and later KIM-1/dedifferentiation peaks persist on the new withheld axis, whereas the acute-phase peak shifts substantially (one mouse from 0.725 to 0.375). A strict ordering of every programme is therefore uncertain.

## Gene-level interpretation

The original descriptive rule (both AKI residual |ρ| ≥ 0.20 with the same sign, both controls |ρ| < 0.15, 100 within-section tubule permutations with p ≤ 0.01) now selects **31 of 9,716 genes** (14 rising, 17 falling) and zero in each of the four oriented mixed splits. The prior rank implementation arbitrarily broke ties and the null only evaluated one direction of each split. A second screen additionally adjusts for 500 µm tile fixed effects and uses the maximum absolute correlation across all genes in each of 499 within-tile shuffles as a conditional reference. It selects 32 genes with the same magnitude and flatness cutoffs and maximum-statistic p ≤ 0.01 in each AKI section, also zero for all four mixed orientations. Twenty-six genes pass both screens, including *Fga/Fgb/Fgg*, *Spp1*, *Igfbp7*, *Spink1*, *Havcr1*, *Anxa2/3*, *Krt8/20* and *Hmox1*. Residual spatial dependence within tiles and gene selection on the fitted coordinate remain possible. Neither diagnostic supplies disease-level significance at n = 2 versus 2; the six balanced specimen relabelings set a two-sided exact p-value floor of 2/6.

On the corrected reference axis, *Igfbp7* (−0.25/−0.22), *Spink1* (−0.30/−0.21), *Spp1* (−0.33/−0.37), *Fgg* (−0.44/−0.36) and *Fga* (−0.37/−0.31) decline in both injured kidneys. *Havcr1* (+0.54/+0.56), *Hmox1* (+0.33/+0.30) and *Anxa3* (+0.43/+0.38) rise. The weaker *Slc48a1* gradient (+0.24/+0.20 before rounding) misses the strict 0.20 magnitude criterion in one mouse; its sign persists in the validation. Within the concordant interior, *Igfbp7* and *Hmox1* directions hold but their weaker effects need qualification. The results concern RNA in tubule cross-sections and establish neither urinary protein biomarker performance nor a heme-handling mechanism. No literature novelty verdict is asserted.

*Cyp24a1* loses its healthy falling S2 gradient (−0.30/−0.33 to −0.05/+0.04). On matched S3 profiles after adjusting for library, depth and morphology, it falls in both AKI mice (−0.51/−0.37; target-withheld −0.28/−0.31) and remains close to flat in controls. This is evidence of a distal redistribution of the expression gradient.

## Former programme-coupling and morphology lead (F-018)

The old narrow window with an abrupt collapse after 0.8 depended on the original axis scaling. On the common control-quantile axis, programme residual correlations in [0.7, 0.8) are −0.63/−0.43 and in [0.8, 0.9) are −0.52/−0.42. The sharp collapse fails to reproduce. After restricting to shared profiles and additionally adjusting for segment, depth and area, the negative correlations persist over several deciles on the withheld axis. Sparse bins and the coarse decile scheme prevent a precise window claim. The new panel c uses the stronger held-out S2 analysis. The data are cross-sectional and cannot establish a fate bifurcation.

The area association is reproducible on the matched profiles: after segment, depth, library and a fifth-degree polynomial in position, fibrinogen tracks larger log cross-section area (AKI +0.15/+0.11, controls +0.03/+0.02; withheld +0.15/+0.11). *Havcr1* has the opposite association (−0.06/−0.09; withheld −0.10/−0.10). Cross-section area is influenced by shape and cutting angle, so this is an association with morphology, not proof of dilation or injury severity.

## Independent residual screen audit (F-020)

The original H5/H6 screen sources, thresholds and saved result tables were missing. We therefore cannot reproduce the original exact counts. A new explicit screen covers the same 9,716 genes detected in ≥5% of pooled PT profiles. Residualize log-normalized RNA per mouse against fine labels, log library, depth spline (5 df) and position spline (8 df). Compute directed row-standardized six-nearest-neighbor Moran's I (H5) and residual standard deviation (H6); compare with the same four oriented mixed splits. The full results are saved by `fig5_aki_residual_audit.py`.

- H5 requires I ≥ 0.20 in both injured mice and I < 0.10 in both controls. Two genes pass (*Spp1*, *Mgp*), versus zero in all four mixed orientations. *Spp1* ranks first by the smaller AKI I (0.291), *Fgg* eighth (0.176), *Fga* tenth (0.168). Both fibrinogen chains are spatially patterned but miss this cutoff. With label, depth and library adjustment alone the AKI I values for *Fgg* are 0.222/0.171 (0.211/0.176 after COAST) and *Fga* 0.214/0.163 (0.207/0.168 after COAST). The old claim of exactly three uniquely selected genes is unsupported under this explicit specification. The result can support the residual geography supplementary story, where spatial structure remains after position adjustment.
- H6 requires the smaller AKI residual SD to be at least 1.5× the larger control SD. 451 genes pass versus zero in all four mixed orientations, often driven by altered abundance and detection (e.g. *Havcr1*). Of 575 genes with log-normalized means within 20% and detection within 5 percentage points across the four mice, only *Igfbp7* and *Itm2b* pass the SD rule. This sensitivity subset is descriptive and not an abundance-matched count model. The proposed 110 metabolic genes losing canalization are not verified and should not support the manuscript.

## Reproduce

From the analysis environment, run the following with four BLAS/OpenMP threads (set `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4`). Add `--results-root` if needed. The sensitivity script refreshes its fit when input fingerprints change. The figure script requires the matching validation output.

```bash
python analysis/paper/fig5_aki_sensitivity.py --refit-blind
python analysis/paper/fig5_aki_last_row.py
python analysis/paper/fig5_aki_residual_audit.py
pytest tests/test_aki_last_row.py
```

Outputs are under `results/paper_figures/fig5_aki/last_row/` (figure PDF/SVG/PNG, summary, peaks, genes, validation tables) and `results/paper_figures/fig5_aki/residual_audit/` (Moran and dispersion results). The private per-unit and per-gene files remain local.

The 183 × 58 mm row passed the rendered panel-alignment check and 5 pt PDF glyph floor. The collision report flagged a single text/raster bounding-box edge overlap at *Havcr1*; visual inspection shows the label clear of points and lines. PDF and SVG retain editable text.
