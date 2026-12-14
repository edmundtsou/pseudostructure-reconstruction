# PT niche associations: tubule labels vs COAST position (handoff, 2026-12-14)

**Follow-up.** The [five-split screen and injury residual analysis](pt-residual-geography.md)
supersede the single-split estimates and screen commands below. This page preserves the original exploration.

Status: exploratory, healthy mouse only, **not in the manuscript**. Proposed for Extended Data. Do not
edit the manuscript or results drafts without the user's approval.

## Question

A spatial niche test asks whether a PT cell's expression depends on which cell types sit nearby. PT
expression changes along the nephron, and neighbour types also sit at particular depths. Labels
(S1/S2/S3, the field's usual conditioning on cell type) leave the within-segment gradient in place, so
it can show up as a niche. Does adjusting for continuous COAST position remove such associations, and
is that more than the effect of adding spline parameters?

## Data and model

- Cells: bin2cell reconstruction of the mouse bundle, with the bundle's own cell-type annotation
  (`cell_metadata.parquet`; labels kept as given). PT cells inside v4fix PT tubules
  (`cell_to_tubule.parquet`), 94,799 cells in four sections. Each cell takes the COAST position of its
  tubule (`results/coast_runs/aki/04_pseudospace`), ranked within section.
- Regression per section: outcome ~ z(log1p count of a neighbour type within 50 µm) + loglib +
  covariates. SEs clustered by tubule.
- Covariate sets: none; `C(segment_class)`; label + `bs(position, df=6)`; label + the same spline on
  position shuffled within label (the parameter-matched control).
- Held-out axes: the gene-half COAST reruns from `fig3_robustness.py`
  (`paper_figures/fig3/robustness/aki/reruns/gene_half_s{k}_{A|B}.parquet`; rng
  `default_rng([4, seed])` over the non-excluded pool, cut at half). Each gene is adjusted with the axis
  that never saw it. All 11 injury-programme genes are in the pool, so the main axis saw them.
- Moran's I: kNN (k = 10 for cells, 6 for tubules) on residuals.

## Scripts (`analysis/paper/niche/`)

All take `--data-root`/`--results-root` (or `PSEUDOSPACE_*`) and write to
`<results>/paper_figures/supplementary/niche/`. Run `build.py` first; the rest read `cells.parquet`.

| Script | What it does | Output |
|---|---|---|
| `build.py` | per-PT-cell table: position, labels, programme scores, neighbour counts | `cells.parquet` |
| `models.py` | injury/prolif/acute vs 5 neighbour groups under 7 covariate sets; Moran's I | `coef.csv`, `moran.csv`, `r2.csv` |
| `tubule_df.py`, `heldout.py`, `null20.py` | tubule-level Moran's I after labels / position bins; held-out axes; shuffled null | `heldout.csv` |
| `sc_boundary.py` | cell-level Moran's I by adjustment | `sc_boundary.csv` |
| `example.py`, `genes.py` | fibroblast → injury example; per-gene drivers (Spp1, Clu) | `example_fib_injury.csv` |
| `fig_example.py` | draft Spp1 example figure (panels a–e) | `fig_example.png`, `example_spp1.csv` |
| `screen.py` | systematic screen, controls only (below) | `screen.parquet` |
| `screen_summary.py` | Bonferroni counts, replication, per-neighbour table | stdout |

## Results

**Single example (Ctrl1A4).** PT Spp1 vs fibroblasts within 50 µm: t = 7.5 unadjusted, 4.7 after
labels, 2.06 after COAST (held-out axes without Spp1: median 2.05, range 1.97–3.52). Moran's I of the
Spp1 residual 0.16 → 0.075 → 0.024. Spp1 falls ~10-fold through S1, and fibroblasts are enriched near
early PT. Ctrl1A2 shows little association to start with (2.66 → 2.46 → 1.41). Fibroblast counts are
similar (359 vs 380), but 14.4% of early-PT cells (first 15% of the axis) have a fibroblast within
50 µm in Ctrl1A4 vs 3.7% in Ctrl1A2; glomerular proximity does not explain the difference. Cause
unknown (section plane, labelling, or mouse).

**Systematic screen (both controls).** Every gene detected in ≥5% of PT cells × every non-PT neighbour
type (≥1% of cells with one nearby); 33,124 tests in Ctrl1A2, 42,003 in Ctrl1A4; Bonferroni
|t| > 4.81 / 4.86; held-out axis seed 0.

| | Ctrl1A2 | Ctrl1A4 |
|---|---|---|
| significant after label | 399 | 406 |
| still significant + COAST | 218 | 177 |
| still significant + shuffled position | 398 | 403 |
| median \|t\| ratio COAST/label (shuffled/label) | 0.80 (1.0) | 0.71 (1.0) |
| new after COAST | 10 | 12 |

Replicated after label in both sections with the same sign: 224; survive COAST in both: 99; survive
shuffled in both: 222.

Per neighbour (label → COAST), A2 / A4: Plvap+ EC 81→33 / 111→42; TAL 68→31 / 73→23; ascending thin
limb 80→42 / 45→24; CD intercalated B 81→49 / 58→22; CNT 54→36 / 51→37; DCT 19→13 / 18→11; parietal
epithelial 3→3 / 23→8; fibroblast 1→1 / 8→3. Glomerular, mesangial, podocyte and SMC ≈ 0.

Collapsed replicated examples (label t → COAST t, A2 / A4): Plvap EC–Akr1c21 6.6→0.8 / 10.3→4.4;
ATL–Slc34a1 −8.5→−2.7 / −9.1→−3.9; IC-B–Spp1 6.8→3.0 / 7.5→2.9; also TAL–Gatm/Alpl/Idh1/Car12,
Plvap–Slc6a6/Gpm6a/Cndp2/Nat8/Aldh9a1, CNT–Akr1c14.

Survivors are mostly neighbour-marker spillover into PT cells (segmentation), not niches:
TAL–Umod 25→23 / 42→40, TAL–Egf/Slc12a1/Wfdc15b, CNT and IC-B–S100g/Klk1/Calb1, CNT–Clu.

## Caveats

- A true niche located at one nephron position is also removed by position adjustment. The shuffled
  control rules out "more parameters", not this.
- Two healthy mice; AKI sections not screened. One gene-half split (seed 0).
- In `screen.py`, cells with no held-out position are excluded (`ok`), but spline knots were computed
  on the full vector with NaN set to 0. Minor; fix by building the spline on `tt[ok]`.
- Spillover pairs dominate survivors; filter neighbour-marker genes (cf. `docs/results/pt-neighbour-marker-filter.md`)
  before quoting survivor counts.

## Prior art (full texts read; copies in `results/lit/moran/`, not tracked)

- Yan, Hua & Li 2025 Nat Commun review: cell-type-specific SVG methods (CTSV, C-SIDE, spVC) condition
  on cell type; none target within-domain gradients.
- C-SIDE (Cable 2022 Nat Methods): neighbour density as covariate, adjusts for cell type only.
- GASTON (Chitra 2025 Nat Methods): isodepth, a learned continuous coordinate over x,y; C-SIDE-iso uses
  it as covariate. Closest precedent. It is a function of x,y, so cannot represent nephron position;
  COAST orders repeated units from expression.
- STcompare (Bioinformatics 2026): kidney AKI Visium, MERINGUE Moran's I, no adjustment.
- Olivieri & Salzman 2023: Moran's I on kidney splicing; null corrects spot bleed only.
- Unread leads: Belayer (downloaded, `PMC9814896.txt`), spVC, CTSV, S3R, AJT 2024 allograft (paywalled).

Pitch: "segment labels leave within-segment gradients that pose as niches", not "first to correct
Moran's I".

## Next steps (none started; confirm with the user)

1. Extended Data panel of the screen (letters only): label t vs COAST t per pair, coloured by
   neighbour, with the shuffled control.
2. Remove spillover pairs; rerun over all five gene-half seeds; fix the spline-knot detail.
3. Trim words from `fig_example.py` map titles if the Spp1 example is kept.
4. Read Belayer / spVC / CTSV / S3R if precedent matters.

## Also parked: human whole-tissue cell clustering (`analysis/paper/human_cells/`)

`cluster.py` clusters QC'd human bin2cell cells (both sections, Harmony, Leiden 1.0); `markers.py`
writes `cluster_markers.csv`; `ptsub.py` re-clusters the putative PT clusters. Outputs in
`results/paper_figures/supplementary/human_cells/`. Run from the repo root with that directory as the
argument. **Cluster labels await the user's per-cluster confirmation; no labelling scheme is
approved, and no classifier is to be trained for human.**

## Other open items from this session

- fig3_robustness KeyError (unresolved); fig5 docstring "129" → 134.
- Rerun Fig. 3/5 screens on the COAST e2bd1d0 pin (NB fits changed 2026-11-18; COAST_paper is pinned to e2bd1d0; only the Fig. 4 screen was rerun).
- Placement of the tubule-cell supplementary figure (`supp_tubule_cells.py`); fairer bits comparison.
- Uncommitted November edits to `analysis/paper/fig{1,2,4,5,6}_*.py`, `shape_clusters.py` and several
  `docs/paper/*.md` predate commit 809e016 and were not made in this session; left untouched.
