# COAST Final Figure Rows (G-001, G-002) and Multi-Organ Expansion (G-003)

Recorded 2026-12-18 under `segmentation=v4fix`, `method=coast`, `paper_story=2026-12-07`.

## 1. G-001 — AKI mouse figure final row (`analysis/paper/fig5_aki_last_row.py`)

**Why this highlights COAST:** Discrete S1/S2/S3 segment means are zero by construction inside S2 after label adjustment, and 2D cortical depth cannot resolve axial order within convoluted tubules. Removing `C(segment_class) + log(library) + poly(depth, 3)` isolates strictly continuous, beyond-label structure.

- **Outputs:** `results/paper_figures/fig5_aki/last_row/fig5_aki_last_row.{pdf,png}`, `aki_last_row_summary.json`, `programme_peaks.csv`, `within_s2_gradients.csv`.
- **Panel a (Axial staging of 7 AKI programmes):** 20-bin AKI-minus-Control profiles with 200-draw tubule-bootstrap 95% CIs separate Fibrinogen (`0.275`) and *Spp1* (`0.325`) at the S1/S2 boundary from Acute-phase (`Lrg1/C3`, `0.525–0.675`), Proliferation (`Mki67/Top2a/Pcna`, `0.625–0.775`), KIM-1 (`Havcr1`, `0.675–0.725`), Dedifferentiation (`Krt8/20, Anxa2/3`, `0.775–0.825`), and Cell-cycle arrest (`Cdkn1a`, `0.825`).
- **Panel b–c (Opposing AKI-only gradients inside PT-S2):** Across 9,716 screened genes, **29** genes pass replicated AKI-only within-S2 gradient criteria (`|ρ| ≥ 0.20` same sign in both AKI kidneys, permutation `p ≤ 0.01`, control `|ρ| < 0.15`), against **`[0, 0]`** calls in both balanced mixed-pair swaps.
  - **Fibrinogen (`Fga/Fgb/Fgg`):** Control `+0.007 / +0.017` vs AKI **`−0.455 / −0.395`**; injury-blind axis (3,635 injury genes withheld): **`−0.427 / −0.371`**.
  - **KIM-1 / Dedifferentiation (`Havcr1/Krt8/Krt20/Anxa2/Anxa3`):** Control `+0.062 / +0.058` vs AKI **`+0.607 / +0.633`**; injury-blind axis: **`+0.495 / +0.517`**.
  - **Opposing clinical-biomarker & heme-handling polarization inside S2 (novel sub-segment finding):** Beyond Fibrinogen (`Fga/Fgb/Fgg`, `−0.32 to −0.43`) and *Spp1* (`−0.32/−0.38`), the falling early-S2 AKI axis includes the FDA-approved NephroCheck biomarker **`Igfbp7`** (`−0.263/−0.215`, injury-blind `−0.235/−0.199`, control `−0.033/−0.075`) and **`Spink1`** (`−0.325/−0.212`), whereas the rising late-S2 axis pairs **`Havcr1`** (KIM-1, `+0.506/+0.578`) and dedifferentiation (`Anxa3/2`, `Krt20/8`) with the coupled **heme-catabolism / heme-transport pair `Hmox1` (`+0.315/+0.311`) + `Slc48a1` (HRG1, `+0.228/+0.203`)**. Meanwhile, vitamin D catabolism (`Cyp24a1`) loses its normal within-S2 gradient (`Ctrl −0.297/−0.328` → `AKI −0.075/+0.030`).
- **Caveats:** Two mice per group (descriptive, calibrated via balanced swaps); late AKI S2 includes dedifferentiated S3 tubules that lost canonical S3 markers (which itself motivates continuous positioning over discrete labels).

## 2. G-002 — Human-vs-mouse figure final row (`analysis/paper/fig4_hvm_last_row.py`)

**Why this highlights COAST:** Mirrors the exact same beyond-labels framework on the cross-species arm (`results/coast_runs/hvm`, 8,081 shared nuclear genes), additionally covarying **mitochondrial fraction** (`log_lib + mito_frac + poly(depth, 3)`) and excluding `mt-*` genes so results cannot be attributed to human/mouse mitochondrial differences.

- **Outputs:** `results/paper_figures/fig5/last_row/fig4_hvm_last_row.{pdf,png}`, `hvm_last_row_summary.json`, `within_segment_gradients.csv`.
- **Panel a (Within-segment nuclear gradient counts across S1/S2/S3):**
  - **PT-S1:** `66` mouse-only, `26` conserved, `10` human-only, `1` inverted (balanced mixed-species swap nulls: **`[0, 0]`** across all three divergent classes).
  - **PT-S2:** `31` mouse-only (null `[15, 0]`), `14` conserved, `6` human-only (`null [0, 0]`), `2` inverted (`null [0, 0]`).
  - **PT-S3:** `38` mouse-only, `13` conserved, `1` human-only (nulls **`[0, 0]`**).
- **Panel b–c (Intra-segment rewiring & inversions invisible to segment means):**
  - Mouse carries strong intra-S1 ramps (`Acy3`, `Slc27a2`, `Slc22a6`/OAT1, `Slc5a12`) that are flat in human; human carries distinct intra-S1 metabolic/transport gradients (`Pdk4 −0.41`, `Psat1 −0.36`, `Slc22a7`/OAT2 `+0.28`, `Ctsh −0.26`, `Agt +0.24`).
  - **Novel human-specific intra-S1 organic-anion drug-transporter handoff (`OAT3 → OAT2`, `null [0, 0]`):** Published atlases group *SLC22A8* (OAT3) and *SLC22A7* (OAT2) together as cortical S1/S2 markers. COAST resolves an **intra-S1 X-crossing handoff unique to human**: *SLC22A8* (OAT3) **falls** across human S1 (`−0.354 / −0.412`) while *SLC22A7* (OAT2) **rises** across human S1 (`+0.295 / +0.267`), whereas in mouse S1 *Slc22a8* rises (`+0.189 / +0.386`, **inverted**, `delta_rho = −0.67`) and *Slc22a7* is flat (`+0.048 / −0.043`).
  - **Novel intra-segmental inversions of fuel-switching (`PDK4`) and the neprilysin–angiotensin axis (`MME` vs `AGT`, `null [0, 0]`):** Both **`PDK4`** (pyruvate-vs-fatty-acid oxidation switch) and **`MME`** (neprilysin, drug target of sacubitril) rise across mouse S2 (`+0.19/+0.15` and `+0.24/+0.25`) but **fall across BOTH human S1 and S2** (`PDK4`: `−0.43/−0.39` in S1, `−0.33/−0.33` in S2; `MME`: `−0.23/−0.21` in S1, `−0.26/−0.28` in S2), while **`AGT`** (angiotensinogen) rises counter-gradient to `MME` inside human S1 (`+0.23/+0.25`, flat in mouse) alongside human-only declining **`PSAT1`** (`−0.36/−0.35`).
- **Caveats:** Two mouse kidneys vs two healthy cortical sections from one human donor; descriptive and calibrated against balanced mixed-species swaps.

## 3. G-003 — Multi-organ COAST expansion (`analysis/other_tissues/`)

1. **Mouse Liver Lobules — cleanly cell-segmented MERFISH hepatocytes** (`analysis/other_tissues/liver_merfish/run_liver_merfish.py`, Figshare `19310672`, `n = 26,615` hepatocytes, 307 genes):
   - **Independent physical truth:** `d_portal / (d_portal + d_central)` computed strictly from non-hepatocyte vascular/ductal landmarks (`periportal endothelial + bile duct` vs `pericentral endothelial`).
   - **Result:** COAST (expression only, no `x/y`) achieves **Spearman ρ = `0.691`** vs non-hepatocyte vascular landmarks (`PC1 = 0.161`, `PC2 = 0.806`, 50-shuffle null max `|ρ| = 0.021`), **ρ = `0.813`** vs hepatocyte zone annotation, and orders canonical portal→central markers monotonically (`Cyp2f2 −0.74`, `Pck1 −0.57`, `Hal −0.53`, `Oat +0.67`, `Glul +0.30`), visibly reconstructing repeating hepatic lobules in 2D tissue space.
   - **Boundary condition confirmed:** Directly validates `X-002`'s `reopen_if` hypothesis—cleanly segmented single-cell-type units succeed where mixed-cell-type Visium HD square liver tiles failed (`0.01–0.47`).
2. **Mouse Brain Cortex — segmented excitatory neurons** (`analysis/other_tissues/cortex/run_cortex.py`, Figshare `29318465`, `n = 844` neurons, 648 genes):
   - **Result:** COAST (expression only, no `x/y`, no layer labels) recovers all 6 cortical layers in **100% strict monotonic anatomical order** (`L2/3 IT 0.145 → L4 0.286 → L5 IT 0.544 → L6 IT 0.683 → L6 CT 0.808 → L6b 0.885`), achieving **Spearman ρ = `0.749`** vs anatomical layer order (`PC1 = 0.721`, 100-shuffle null max `|ρ| = 0.095`), visibly reconstructing curved laminar bands in 2D tissue space.
