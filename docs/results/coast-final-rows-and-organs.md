# COAST Final Figure Rows (G-001, G-002) and Multi-Organ Expansion (G-003)

Recorded 2026-12-18 under `segmentation=v4fix`, `method=coast`, `paper_story=2026-12-07`.

**AKI update (2026-12-18):** The [reproducible G-001 audit](aki-final-row-audit.md) supersedes the AKI numbers and panel choice below. The corrected common coordinate, four oriented mixed swaps, freshly target-withheld fit and spatially held-out interior S2 analysis support the opposing gradients; the sharp programme-coupling window and exact H5/H6 counts did not reproduce under the current audit. Use the new final-row figure and report for manuscript claims. The following AKI records preserve the earlier analysis for provenance.

## 1. G-001 — AKI mouse figure final row (`analysis/paper/fig5_aki_last_row.py`)

**Why this highlights COAST:** Discrete S1/S2/S3 segment means are zero by construction inside S2 after label adjustment, and 2D cortical depth cannot resolve axial order within convoluted tubules. Removing `C(segment_class) + log(library) + poly(depth, 3)` isolates strictly continuous, beyond-label structure.

- **Outputs:** `results/paper_figures/fig5_aki/last_row/fig5_aki_last_row.{pdf,png}`, `aki_last_row_summary.json`, `programme_peaks.csv`, `within_s2_gradients.csv`.
- **Panel a (Axial staging of 7 AKI programmes):** 20-bin AKI-minus-Control profiles with 200-draw tubule-bootstrap 95% CIs separate Fibrinogen (`0.275`) and *Spp1* (`0.325`) at the S1/S2 boundary from Acute-phase (`Lrg1/C3`, `0.525–0.675`), Proliferation (`Mki67/Top2a/Pcna`, `0.625–0.775`), KIM-1 (`Havcr1`, `0.675–0.725`), Dedifferentiation (`Krt8/20, Anxa2/3`, `0.775–0.825`), and Cell-cycle arrest (`Cdkn1a`, `0.825`).
- **Panel b–c (Opposing AKI-only gradients inside PT-S2):** Across 9,716 screened genes, **29** genes pass replicated AKI-only within-S2 gradient criteria (`|ρ| ≥ 0.20` same sign in both AKI kidneys, permutation `p ≤ 0.01`, control `|ρ| < 0.15`), against **`[0, 0]`** calls in both balanced mixed-pair swaps.
  - **Fibrinogen (`Fga/Fgb/Fgg`):** Control `+0.007 / +0.017` vs AKI **`−0.455 / −0.395`**; injury-blind axis (3,635 injury genes withheld): **`−0.427 / −0.371`**.
  - **KIM-1 / Dedifferentiation (`Havcr1/Krt8/Krt20/Anxa2/Anxa3`):** Control `+0.062 / +0.058` vs AKI **`+0.607 / +0.633`**; injury-blind axis: **`+0.495 / +0.517`**.
  - **Opposing clinical-biomarker & heme-handling polarization inside S2 (novel sub-segment finding):** Beyond Fibrinogen (`Fga/Fgb/Fgg`, `−0.32 to −0.43`) and *Spp1* (`−0.32/−0.38`), the falling early-S2 AKI axis includes the FDA-approved NephroCheck biomarker **`Igfbp7`** (`−0.263/−0.215`, injury-blind `−0.235/−0.199`, control `−0.033/−0.075`) and **`Spink1`** (`−0.325/−0.212`), whereas the rising late-S2 axis pairs **`Havcr1`** (KIM-1, `+0.506/+0.578`) and dedifferentiation (`Anxa3/2`, `Krt20/8`) with the coupled **heme-catabolism / heme-transport pair `Hmox1` (`+0.315/+0.311`) + `Slc48a1` (HRG1, `+0.228/+0.203`)**. Meanwhile, vitamin D catabolism (`Cyp24a1`) translates its falling gradient distally from S2 (`Ctrl −0.297/−0.328` → `AKI −0.075/+0.030`) into S3 (`Ctrl −0.002/−0.033` → `AKI −0.314/−0.349`, injury-blind `−0.285/−0.252`).
- **Panel c (Position-resolved Fate-Bifurcation Window + H&E morphology coupling):** Computing the residual partial correlation between Inflammatory/Secretory (`Fga/b/g, Lrg1, C3, Cxcl1, Lcn2, Cebpd, Osmr`) and Regenerative (`Krt8/20, Anxa3, Rrm2, Mki67, Pcna`) programmes inside each COAST decile (`t` and `log_lib` removed) reveals a sharp **S2–S3 Fate-Bifurcation Window (`t = 0.6–0.8`)** where neighboring tubules at identical axial position diverge maximally (`IR2A2 / IR2A4`: `r = −0.50 / −0.37` in `[0.6,0.7)` and **`−0.60 / −0.48`** in `[0.7,0.8)`), collapsing abruptly in terminal S3 (`[0.8,0.9)`: `−0.10 / −0.04`). At matched COAST position (`poly(t,5) + segment + log_lib`), H&E tubule dilation (`log(area_um2)`) specifically tracks the inflammatory/fibrinogen state (`+0.152 / +0.086` AKI vs `+0.016 / +0.011` control) and opposes KIM-1 (`−0.063 / −0.090`).
- **Caveats:** Two mice per group (descriptive, calibrated via balanced swaps); late AKI S2 includes dedifferentiated S3 tubules that lost canonical S3 markers (which itself motivates continuous positioning over discrete labels).

## 2. G-002 — Human-vs-mouse figure final row (`analysis/paper/fig4_hvm_last_row.py`)

**Update (2026-12-18):** The [human-vs-mouse audit](hvm-final-row-audit.md) supersedes this section. At matched position OAT3 and OAT2 run
the same way in both species, so the "human-specific handoff" and the OAT3 inversion were produced by the S1 label covering a longer stretch in
human. The pair "complete inversions" are common by chance. *MME* and *PCK1* still reverse. Use the new row (`fig5_transitions_figure.py`). The text
below is kept for provenance.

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
  - **Novel coupled-pair complete axial inversions (`Panel c`, `|r_M − r_H| > 1.8`):** Along continuous COAST `[0.19, 0.875]`, **`MME` (neprilysin) vs `AGT`** flips from `+0.99 / +0.99` (mouse) to **`−0.98 / −0.93`** (human), and **`MME` vs `ACE`** flips from `+0.92 / +0.91` to **`−0.97 / −0.99`** (while `ACE` vs `AGT` stays conserved `+0.88 → +0.93`). An unbiased within-SLC-family scan additionally reveals a **complete inversion of the `SLC16` monocarboxylate transporter family**: `Slc16a1` (MCT1) vs `Slc16a4` (MCT5) flips `−0.98/−0.98 → +0.92/+0.95`, `Slc16a1` vs `Slc16a9` (MCT9) flips `−0.95/−0.96 → +0.90/+0.98`, and `Slc16a1` vs `Slc16a12` (MCT12) flips `+0.99/+0.99 → −0.93/−0.79`.
  - **Bonus multi-donor check (CELLxGENE Census, 8 human vs 18 mouse donors, gene-blind COAST):** The human-vs-mouse inversions of `MME` (`p = 1.28e-6` all PT; `1.74e-4` PCT), `PDK4` (`p = 2.43e-5` PCT), and `PSAT1` (`p = 1.54e-5` PCT) replicate across all 8 independent human donors.
- **Caveats:** Two mouse kidneys vs two healthy cortical sections from one human donor; descriptive and calibrated against balanced mixed-species swaps.

## 4. Exhaustive Hypothesis Matrix (`H1`–`H9`) on Our Own COAST Data

To ensure no stronger COAST-specific biological story was missed, all 9 orthogonal hypothesis classes were systematically screened on `results/coast_runs/{aki,hvm}` with balanced mixed-pair swap nulls:

| Class | Hypothesis | AKI Result (swap nulls) | HvM Result (swap nulls) | Verdict |
|---|---|---|---|---|
| **H1** | Within-segment gradients beyond labels, depth, library (+ mito in HvM) | **29** AKI-only S2 genes (`[0,0]`): *Igfbp7/Fga/b/g/Spp1/Spink1* vs *Havcr1/Hmox1/Slc48a1/Anxa3/Krt20*; *Cyp24a1* shifts S2→S3 | **66** M-only / **10** H-only S1 (`[0,0]`): *OAT3→OAT2* handoff, *PDK4/MME* inverted in S2 (`[0,0]`), *Agt/Psat1* in S1 | **Lead winner (Fig. 4 & 5 final rows)** |
| **H2** | Axial programme peak staging along `[0,1]` | 7 AKI programmes ordered `0.275 → 0.825` (bootstrap CIs, injury-blind verified) | Covered by Fig. 4a/d switch delays | **Included in Fig. 5a** |
| **H3** | Position-resolved fate-bifurcation window (`Corr(Infl, Regen \| t)`) | Sharp S2–S3 window `t=0.6–0.8` (`r = −0.60/−0.48`), collapses `>0.8` (`−0.10/−0.04`) | N/A (healthy tissue) | **Included in Fig. 5c** |
| **H4** | Coupled functional gene-pair axial inversions | Covered by H1/H3 | **`MME` vs `AGT/ACE`** (`+0.99 → −0.96`), full **`SLC16` family** (`±0.98 → ∓0.94`), `NPT4/URAT1`, `OAT3/MRP2` | **Included in Fig. 4c** |
| **H5** | Unbiased genome-wide 1D-COAST-residualized 2D Moran's I | **3** genes genome-wide (`[0,0]`): **`Spp1`, `Fgg`, `Fga`** (proves fibrinogen/Spp1 focus is unbiased) | **1** gene (`[0,0]`): *Egr1* (likely focal surgical ischaemia in human margin; do not overclaim) | **Confirms AKI Fig. 6/S; skip HvM** |
| **H6** | Residual dispersion / loss of canalization (`≥1.5×` at matched `t`) | **110** hyper-variable metabolic genes (`[0,0]`): *Acsm3, Inmt, Lpl, Acy3, Acat1, Pah, Cyp2e1, Miox* (`2.1–2.8×`) | 264 human hyper-variable (confounded by lower human UMI/count depth; do not claim) | **Strong supporting AKI finding (`F-020`)** |
| **H7** | Sharp interior/boundary peaks missed by 3 segments | `0` AKI-specific peaks (`[0,0]`) | `0` human-specific; `3` mouse-only boundary peaks at `t≈0.68` lost in human (*Pigr, Hpd, Susd2*) | **Ruled out as lead (`X-007`)** |
| **H8** | Genome-wide H&E tubule area coupling at matched `t` | `1` gene (`[0,0]`): *Mgp* (`+0.17/+0.18`); programme-level dilation tracks infl (`+0.15/+0.09`) | `1` gene (`[0,0]`): *Ctsb* (`−0.19/−0.15`) | **Supporting only (`X-007`)** |
| **H9** | Beyond-PT distal nephron segments (`mTAL, cTAL, DCT1, CNT, CCD`) | `cTAL`: **97** AKI-only (`[0,0]`), `8` inverted; `mTAL`: 3 (`[0,0]`) | `DCT1`: **35** H-only (`[0,0]`, *Spp1* inv); `CNT`: **35** H-only (`[0,1]`, *Trpm6*) | **Open follow-up lead (`Q-002`)** |

## 3. G-003 — Multi-organ COAST expansion (`analysis/other_tissues/`)

**Update (2026-12-18):** [COAST against a single principal component](coast-vs-single-component.md) qualifies this section. In the liver PC2 alone
(0.806) beats COAST (0.690), and in the cortex PC1 (0.721) is within 0.03 of COAST (0.749). Both tissues show that COAST recovers a known axis. Neither
shows that the curve is needed.

1. **Mouse Liver Lobules — cleanly cell-segmented MERFISH hepatocytes** (`analysis/other_tissues/liver_merfish/run_liver_merfish.py`, Figshare `19310672`, `n = 26,615` hepatocytes, 307 genes):
   - **Independent physical truth:** `d_portal / (d_portal + d_central)` computed strictly from non-hepatocyte vascular/ductal landmarks (`periportal endothelial + bile duct` vs `pericentral endothelial`).
   - **Result:** COAST (expression only, no `x/y`) achieves **Spearman ρ = `0.691`** vs non-hepatocyte vascular landmarks (`PC1 = 0.161`, `PC2 = 0.806`, 50-shuffle null max `|ρ| = 0.021`), **ρ = `0.813`** vs hepatocyte zone annotation, and orders canonical portal→central markers monotonically (`Cyp2f2 −0.74`, `Pck1 −0.57`, `Hal −0.53`, `Oat +0.67`, `Glul +0.30`), visibly reconstructing repeating hepatic lobules in 2D tissue space.
   - **Boundary condition confirmed:** Directly validates `X-002`'s `reopen_if` hypothesis—cleanly segmented single-cell-type units succeed where mixed-cell-type Visium HD square liver tiles failed (`0.01–0.47`).
2. **Mouse Brain Cortex — segmented excitatory neurons** (`analysis/other_tissues/cortex/run_cortex.py`, Figshare `29318465`, `n = 844` neurons, 648 genes):
   - **Result:** COAST (expression only, no `x/y`, no layer labels) recovers all 6 cortical layers in **100% strict monotonic anatomical order** (`L2/3 IT 0.145 → L4 0.286 → L5 IT 0.544 → L6 IT 0.683 → L6 CT 0.808 → L6b 0.885`), achieving **Spearman ρ = `0.749`** vs anatomical layer order (`PC1 = 0.721`, 100-shuffle null max `|ρ| = 0.095`), visibly reconstructing curved laminar bands in 2D tissue space.
