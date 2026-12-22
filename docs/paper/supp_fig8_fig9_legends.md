# Supplementary Figs. 8 and 9 — Legends & Reproduction

Generated with:
- `analysis/paper/supp_fig8_aki_controls.py` → `results/paper_figures/supplementary/supp_fig8_aki_controls.{pdf,png,svg}`
- `analysis/paper/supp_fig9_nad_controls.py` → `results/paper_figures/supplementary/supp_fig9_nad_controls.{pdf,png,svg}`

---

## Supplementary Fig. 8

**Supplementary Fig. 8 | Validation and spatial-geometry controls for the AKI proximal-tubule injury continuum (Fig. 4e–h).** **a** Five-fold cross-validated mean-squared-error (MSE) reduction (%) when adding continuous COAST position to a baseline model containing library size, cortical depth spline and 500-µm tissue tiles for predicting the opposing interior-S2 injury contrast (`KIM-1 + Dediff. − Fibrinogen − Spp1`) in matched interior PT-S2 tubules (`n = 676` and `786` control; `717` and `1,196` AKI) and PT-assigned Bin2Cell single-cell aggregates (`n = 646` and `767` control; `694` and `1,171` AKI), evaluated on both the reference COAST axis and the 3,629-gene-withheld injury-blind axis. Circles and squares, kidneys 1 and 2 per condition; grey, control; purple, AKI. **b** Variance partitioning ($R^2$, %) of the pan-PT injury-state continuum (PC1, fitted on PT-assigned cell programme profiles across PT-S1, PT-S2 and PT-S3) in both AKI kidneys (`IR2A2` circles, `IR2A4` squares): incremental variance explained by continuous COAST position beyond 500-µm tiles (`27.6%` and `40.0%`), by 500-µm tiles beyond COAST position (`5.4%` and `4.5%`), shared variance (`28.3%` and `10.1%`), and cortical depth alone (`23.1%` and `6.0%`). **c** Within-tubule single-cell correlation (*r*) between each injury programme and a homeostatic PT identity score (*Slc34a1*, *Lrp2*, *Acsm2*, *Slc13a3*, *Pck1*, *Slc5a2*, *Slc22a6*, *Gpx3*) across Bin2Cell PT-assigned cells inside individual AKI PT-S2 cross-sections (≥ 4 PT cells per tubule; `n = 4,877` cells in `687` tubules for `IR2A2`, `8,450` cells in `1,207` tubules for `IR2A4`), after subtracting tubule means and residualizing cell library size. **d** Within-tubule single-cell synchronization measured by one-way random-effects intraclass correlation (ICC) across the same AKI PT-S2 cross-sections, comparing secretory-pole (teal) and dedifferentiated/cycling-pole (purple) programmes. *n* = 2 control and 2 AKI male mouse kidneys; all comparisons are descriptive.

### Results callout updates (in `results_fig4_draft2_complete.md`)
Replace the four `Extended Data Fig. X` placeholders with:
- Prediction improvement in interior S2 → **`Supplementary Fig. 8a`**
- Within-tubule single-cell homeostatic PT identity loss → **`Supplementary Fig. 8c`**
- Variance partitioning of PC1 → **`Supplementary Fig. 8b`** (note: the whole-PT PC1 numbers are 27.6%/40.0% unique position and 5.4%/4.5% unique 500-µm tiles; update inline text if quoting pan-PT PC1 directly)
- Within-tubule synchronization of *Fibrinogen* and *Spp1* → **`Supplementary Fig. 8d`**

---

## Supplementary Fig. 9

**Supplementary Fig. 9 | Cell-level, gene-withheld and spatial validation of the HAAO–ACMSD *de novo* NAD⁺ branch (Fig. 5e–g).** **a** Fraction-of-peak expression profiles of *SLC6A19*, *QPRT*, *HAAO* and *ACMSD* along PT position (0.1–0.9, 20 smoothed bins) computed exclusively from PT-assigned Bin2Cell single cells on the reference COAST axis (blue, two control mouse kidneys; red, two healthy cortical sections from one human donor; solid and dashed lines, replicate 1 and 2). Titles show human–mouse profile Pearson *r* in PT-assigned cells (`+0.90`, `−0.17`, `+0.65`, `−0.93`). **b** Left, human–mouse profile correlation (*r*) in PT-assigned cells across the reference axis (open diamonds) and five independent gene-withheld COAST refits (filled circles; horizontal bars, withheld medians: `+0.91` for *SLC6A19*, `+0.54` for *HAAO*, `−0.78` for *ACMSD*). Right, late-minus-early $\log_2$ fold change of *ACMSD* across all PT tubules, the cleanest half of tubules per bin (`clean_half`), and late tubules with ≤ 10% early-PT neighbors (`no_early_neighbor_late`), confirming opposite mouse (negative) and human (positive) directions under every contamination filter. **c** Whole-section spatial maps of *ACMSD* expression ($\log_2(\mathrm{CPM} + 1)$, scaled per section from the 5th to 98th percentile of PT cross-sections) in representative mouse (`Ctrl1A2`) and human cortex (`HUK1_COR1`) sections; grey, non-PT structures; scale bars, 1 mm. **d** Segment-level pseudobulk expression (CPM) of *Haao*, *Aldh8a1*, *Aspdh* (PT-S3) and *Acmsd* (PT-S1) in two control (blue) and two AKI (red) mouse kidneys, illustrating selective late-PT suppression of *Haao* (537/581 to 78/109 CPM), *Aldh8a1* (533/580 to 193/287 CPM) and *Aspdh* (102/100 to 7/12 CPM) after ischemia–reperfusion injury. All comparisons are descriptive.

### Results callout updates (in `results_fig5_nad_acmsd.md`)
- After `"The opposing ACMSD profiles persisted when the analysis was restricted to PT-assigned cells"` → add **`(Supplementary Fig. 9a–c)`**.
- In the Discussion sentence noting mouse IRI loss of *Haao* in late PT → optionally cite **`(Liu et al., 2017; Supplementary Fig. 9d)`**.
