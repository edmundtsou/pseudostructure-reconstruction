# Supplementary Figs. 8 and 9: legends and citation points

Scripts: `analysis/paper/supp_fig8_aki_controls.py` and `analysis/paper/supp_fig9_nad_controls.py`.
Outputs: `results/paper_figures/supplementary/supp_fig{8_aki,9_nad}_controls.{pdf,svg,png}` with a
`_stats.json` beside each.

## Supplementary Fig. 8 (supports Fig. 4e–h)

**Supplementary Fig. 8** Injury programs along S2 in each kidney. **a** Difference between the KIM-1/dedifferentiation and fibrinogen programs in S2 cross-sections, in eight bins of PT position per kidney, adjusted for library size, cross-sectional area, bin coverage, tissue depth, distance to glomeruli and medullary-ray location (points, adjusted means; bands, ± regression s.e.). **b** Reduction in held-out prediction error for the difference in **a** when PT position is added to the same covariates, in whole cross-sections and in PT-assigned cells (five-fold cross-validation over 500-µm blocks). **c** Fig. 4g shown for each kidney: residual correlation between S2 cross-sections by distance, after adjustment for library size, tissue depth and PT position. **d** The 743 genes of Fig. 4h measured in each AKI kidney: residual spatial clustering across the PT (left) and correlation with the injury PC1 within S2 (right); dashed line, equality; *r*, Pearson correlation. Blue, control; red, AKI; circles and solid lines, kidney 1; squares and dashed lines, kidney 2. PT position comes from axes rebuilt without injury-responsive genes (3,629 genes withheld in **a**,**b** and 3,635 in **c**,**d**). n = 676 and 786 control and 717 and 1,196 AKI S2 cross-sections in **a**,**b** (646, 767, 693 and 1,170 with PT-assigned cells), from two control and two AKI mice. Comparisons are descriptive.

Cite at:
- "...by 6.5% and 8.0% in the two injured kidneys (Supplementary Fig. 8a,b)."
- "...KIM-1, dedifferentiation and E2F targets (Fig. 4g; Supplementary Fig. 8c)."
- The Fig. 4h gene-level sentence: "(Fig. 4h; Supplementary Fig. 8d)."

## Supplementary Fig. 9 (supports Fig. 5e–g)

**Supplementary Fig. 9** Human–mouse differences in tryptophan and NAD⁺ genes persist in PT-assigned cells and on axes rebuilt without each gene. **a** Expression along PT position using only transcripts from PT-assigned cells, as a fraction of each section's peak. *r*, Pearson correlation between the mouse and human mean profiles. **b** Expression in whole cross-sections along five axes, each rebuilt without the plotted gene; each line is the mean of two mouse kidneys (blue) or two human sections (red) on one axis, and *r* is the median across the five. **c** Change in *ACMSD* and *ASPDH* from the early (0.1–0.3) to the late (0.7–0.9) PT in each section, on the main axis (black bars) and the five rebuilt axes (points). In every section and on every axis, both genes fall in mouse and rise in human. Shading in **a**,**b**, S1, S2 and S3. n = 2,710 and 2,740 mouse and 3,141 and 3,390 human PT cross-sections (2,515, 2,584, 2,781 and 2,567 with PT-assigned cells), from two mice and two cortical sections of one human donor. Comparisons are descriptive.

Cite at:
- "The opposing gradients of ACMSD and ASPDH persisted across reconstructions excluding the respective genes and when expression measurements were restricted to PT-assigned cells (Supplementary Fig. 9)."

*ASPDH* caveat: the direction holds everywhere, but the change is small (mouse −0.09 to −0.29,
human +0.03 to +0.77 log₂) and its PT-cell profile correlation on the rebuilt axes is weak
(−0.45 to +0.26). *ACMSD* carries the result.
