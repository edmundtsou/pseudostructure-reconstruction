# Supplementary Figs. 8 and 9 — Legends & Reproduction (Reference COAST PT Axis)

Generated on the unified reference COAST PT axis (no injury-blind or gene-half/withheld refits):
- `analysis/paper/supp_fig8_aki_controls.py` → `results/paper_figures/supplementary/supp_fig8_aki_controls.{pdf,png,svg}`
- `analysis/paper/supp_fig9_nad_controls.py` → `results/paper_figures/supplementary/supp_fig9_nad_controls.{pdf,png,svg}`

---

## Supplementary Fig. 8

**Supplementary Fig. 8 | Per-kidney support for the AKI proximal-tubule injury continuum (Fig. 4e–h).** All panels use the reference COAST PT axis (`n = 2` control and `2` AKI male mouse kidneys; blue, controls; red, AKI; solid/circles, kidney 1; dashed/squares, kidney 2). **a** Covariate-adjusted injury contrast (`KIM-1/dedifferentiation − fibrinogen`, mean $\ln$ expression) across eight position bins within interior PT-S2 (10th–90th percentile of control S2; `n = 676` and `786` control, `717` and `1,196` AKI cross-sections), adjusting for library size, cortical depth, tubule area, bin coverage, medullary-ray indicator and glomerular distance; shaded bands, ±1 s.e. **b** Five-fold spatially blocked cross-validated prediction error reduction (%) when adding continuous PT position to the anatomical covariate model (holding out whole 500-µm tissue tiles; Roberts et al., 2017), shown for whole cross-sections (`16.5%` and `15.1%` in AKI vs. `0.3%` and `0.3%` in controls) and for counts summed over PT-assigned Bin2Cell cells (`14.7%` and `13.7%` in AKI vs. `−0.4%` and `0.1%` in controls). **c** Position-adjusted residual spatial correlation among PT-S2 cross-sections across inter-tubule distance (0–560 µm), shown separately for each kidney across five injury programmes. **d** Per-kidney agreement between the two AKI kidneys across all 743 AKI-induced PT genes for residual 2D spatial clustering (Moran's *I*, *k* = 6 neighbors; Pearson *r* = 0.85, left) and within-S2 correlation with injury PC1 (Pearson *r* = 0.89, right). All comparisons are descriptive.

---

## Supplementary Fig. 9

**Supplementary Fig. 9 | Cell-level support for tryptophan–NAD⁺ branch profiles along the mouse and human PT (Fig. 5e–g).** All panels use the reference COAST PT axis (`n = 2` control mouse kidneys in blue; `2` healthy cortical sections from one human donor in red; solid/circles, replicate 1; dashed/squares, replicate 2). **a** Fraction-of-peak expression profiles of *SLC6A19*, *HAAO*, *ACMSD* and *ASPDH* across PT positions 0.1–0.9 computed exclusively from PT-assigned Bin2Cell single cells summed per cross-section (`n = 2,515` and `2,584` mouse, `2,781` and `2,567` human PT cross-sections); correlations are Pearson *r* between species-mean $\log_2(\mathrm{CPM} + 2)$ profiles across unsmoothed bins (`r = 0.87`, `0.60`, `−0.82` and `−0.53`). **b** Late-versus-early $\log_2$ expression change (last five bins vs. first five bins, +5 CPM) for *ACMSD* and *ASPDH* in every individual section, comparing whole PT cross-sections and PT-assigned cells. All comparisons are descriptive.
