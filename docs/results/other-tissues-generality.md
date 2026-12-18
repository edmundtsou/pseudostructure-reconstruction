# COAST beyond kidney: testis, intestine, liver (2026-12-17)

Goal: show the method generalises past the nephron while kidney stays the main contribution. All three tests use public
data, keep tissue x/y out of the reconstruction, and score the coordinate against a truth COAST never sees. Scripts:
`analysis/other_tissues/<organ>/`; each runs inside that organ's data folder (kept outside the repo). Exploratory; no
protocol was frozen beforehand, so treat the numbers as a pilot.

## Verdict

| Tissue | Units | Truth | COAST | Simple baseline | Status |
|---|---|---|---|---|---|
| Testis (mouse, seqFISH+) | Sertoli cells summed per tubule, 324 tubules, 2 mice | published stage angle; germ-cell stage class | Spearman 0.96 (0.995 / 0.997 within mouse); 0.92 vs germ stage | shuffled angle ≤ 0.19 | **works; paper-ready** |
| Small intestine (mouse ileum, Visium HD) | 32 µm epithelial tiles, 13k | geodesic distance from crypt base | 0.84 crypt→villus (per gut stretch 0.81–0.88) | PC1 0.86 | works, no better than PC1 |
| — villus enterocytes only | 6.8k tiles | same | 0.03 pooled; 0.31 median per stretch | PC1 0.50 | **fails** |
| Liver (human C107, Visium HD) | 24–64 µm hepatocyte tiles | portal↔central distance ratio from bile ducts and H&E lumens | 0.01–0.47 depending on tile size and features | PC1 up to 0.60; 8-marker score 0.59 | **fails** |

## Testis

Data: Chakravorty et al. 2026 Cell, figshare 10.6084/m9.figshare.27275226 (`SertoliGroupedByTubule_*_Raw.h5ad`;
hand-drawn tubule masks; `AngleFromOrder` = scPrisma angle). This is the closest analogue to our kidney input: one cell
type, one profile per cross-section, two mice. Pipeline: `filter_units` → `normalize` → `integrate(batch_key=mouse)` →
`pseudostructure`, defaults, no marker genes.

- An open curve through a cycle cuts it once. Scored as Spearman against the angle at the best cut (1° grid, both
  directions). The cut falls at 184° (stage VIII) in both mice.
- Truth independent of scPrisma and of Sertoli expression (`germ_stage.py`): each tubule's stage class from its own germ
  cells (round-spermatid step present → I–III / IV–VI / VII–VIII; none → IX–X or XI–XII by elongating step). It agrees
  with the published angle band by band. COAST vs germ stage: 0.92.
- Mice align on the joint axis: median coordinate per 30° bin differs by ≤ 0.03 between mice.
- **Specimen-dependent coverage (the kidney identification argument, reproduced):** delete a 120° arc of stages from one
  mouse. In the joint fit its remaining tubules stay put (median |error| 0.024–0.035 against the full-coverage
  coordinate); fitted alone they shift by 0.10–0.26. With half the cycle deleted (60–240°) the gap narrows: 0.042 joint
  vs 0.065 alone. Rank order survives either way (alone 0.93–0.99), so the gain is
  placement, not ordering.
- Busulfan (germ-cell depleted): 0.83–0.90 against the angle the authors computed within busulfan; 0.48 / 0.82 when
  fitted jointly with untreated. The authors report blurred phases in busulfan, so this truth is weaker; not a claim.
- Panel draft: `out/ext_testis.png` in the data folder (coordinate vs angle per mouse coloured by germ stage;
  joint vs alone error for four deleted arcs).
- Full figure, section to genes (`fig_testis_full.py` → `out/fig_testis_full.png`; source line on top): a section
  with Sertoli cells; b tubule masks (convex hulls of each tubule's cells); c, d UMAP of per-tubule Sertoli profiles by
  mouse and with the curve; e coordinate painted on the tubules (no spatial pattern, as expected for stages); f against
  the paper's Tubule Angle, coloured by germ stage; g, h the same genes along COAST's order and along the paper's order;
  i, j comparison with the paper; k partial coverage against the paper's method.
- **Comparison with the original paper** (`fig_testis_compare_data.py`). The paper's Tubule Angle comes from scPrisma on
  whole-tubule expression (germ cells included), converted to evenly spaced angles; COAST sees Sertoli cells only. Their
  gene test (Methods; helper functions not in the deposit, so ported): log1p of counts normalised to 10,000, 6° bins,
  circular moving average over 5 bins, 1,000 angle shuffles, 99 % band, called if outside it for ≥ 50 contiguous degrees.
  Run here on per-tubule pseudobulks, not their single Sertoli cells. Along the paper's order it calls 780 genes
  (paper: "over 700"); along COAST's order (ranks → evenly spaced angles) 763; 713 shared. Shared genes: median profile
  r 0.98 between orders, median peak shift 6°. COAST's own NB test (both mice) recovers 772 of the 780 and adds 414.
  With one cut for both mice, per-mouse Spearman is 0.995 / 0.938 (0.997 for 0525 at its own best cut).
- **Genes COAST finds that the paper misses: no convincing example.** The paper's test rerun as they ran it (single
  Sertoli cells, `sc_paper_test.py`) calls 930 genes. 265 genes are called by COAST's test in both mice but by neither
  version of the paper's test. All of them sit just under the paper's 50° cutoff, have small amplitude, or come from
  other cells. Best case, Elf1 (`fig_testis_example.py`): Sertoli-enriched, same curve in both mice (r 0.94), but only a
  1.7–1.9-fold change, and the paper's own profile visibly cycles while missing the cutoff by 8°. Heyl is endothelial
  (about 100× higher there) and Hes7 is called on single cells. Within each mouse at a matched 5 % FDR, COAST's test
  calls more genes that replicate across mice (1,186 vs 739), but pooled the paper's test calls a similar number.
  The ordering adds nothing; the gain is test sensitivity, and only in per-specimen calls.

- **Partial coverage against the original method** (`testis_scprisma_stress.py`, `testis_stress_positions.py`,
  `testis_partial_compare.py`; panel k). scPrisma (github nitzanlab/scPrisma at b7bc40b, not on PyPI) as the paper ran it
  (`reconstruction_cyclic`, iterNum 2000, order → evenly spaced angles), on the same Sertoli pseudobulks (normalise to
  10,000, log1p, ComBat), 3 seeds. Its full-data order reproduces the paper's angle (circular error 0.016 of the
  cycle). The same arcs are deleted from mouse 0305 as above. Each method's coordinate is read as a stage through
  mouse 0525 (circular median paper angle of the 7 nearest 0525 tubules); error = median circular distance to the
  paper's angle.
  - Full data: COAST 10° vs scPrisma 14°.
  - Joint fits, by arc 0–120 / 120–240 / 240–360 / 60–240: COAST 10 / 13 / 16 / 12° vs scPrisma 20 / 20 / 26 / 38°
    (seed spread ≤ 2.5°).
  - Fitted alone: scPrisma 23–36° vs COAST 24–119°. Here scPrisma's cyclic coordinate gets a free rotation; COAST's open
    curve only gets a flip, and it stretches. This favours scPrisma and is not in the figure: the claim is the joint
    analysis, the design COAST is built for.

- **Something COAST keeps that the original pipeline removes: the Sertoli program's pace** (`testis_speed.py`,
  `fig_testis_speed.py`). The paper spaces tubules evenly on 0–360°, which assumes an even pace. Its own Moran's I
  result (tubules are random time points) makes its angle a time axis. COAST's coordinate is distance travelled in
  expression, so plotted against time it bends where the program speeds up.
  - Model-free check (no COAST): de-noised distance between consecutive 30° window centroids, Sertoli-enriched genes
    only (≥ 2× Sertoli vs germ cells, 614 genes).
  - Stages IV–VIII (about 60–240°) change 1.8–2.1× faster than stages IX–XII. This holds in each mouse, for 20/30/45°
    windows, and for genes ≥ 2×, ≥ 4× Sertoli-enriched, or all genes; the two mice's speed profiles agree (r 0.7–0.9).
  - The fast phase overlaps the paper's high-RA phase (120–225°). The paper describes sharp gene-level peaks but does not
    measure the program's rate (full text read).
  - Caveat: time = Tubule Angle assumes uniform sampling, the paper's own assumption.

- Supplementary figure (`fig_supp_testis_pace.py` → `out/fig_supp_testis_pace.png`): top row a section with tubules by
  stage, b UMAP with curve, c Harmonized PC1–PC2 with equal time steps; bottom row on one scale, the share of the cycle's
  expression change per 30° window: measured (no model), COAST step, and the original's even spacing (1/12 by
  construction). d same order first (COAST rank vs the original's Tubule
  Angle, median circular difference 6°); e share per window; f method share vs measured share (COAST r 0.79,
  24 windows; the original is a vertical line). COAST's one miss is the 330°→0° step (0.13–0.15 vs measured
  0.04–0.10). Correction (2026-12-18): this is not an origin artefact. The open curve's ends sit at ~184° (IV-VI /
  VII-VIII; `compare_cut.csv`), and re-measuring from stage-I onset (`s = (t0 - t) % 1`) is continuous at 0°, so the
  330°→0° step is real curve length: COAST's curve runs a long arc through XI-XII→I where the 30° window measure
  sees modest change. The germ-stage clock instead calls XI-XII→I-III relatively fast (rate 79-95), so the two
  measures disagree at this step; unresolved. Re-measuring also joins the curve's two ends at 184°, so the end-to-end
  gap is not counted in the 180° step.
- **Literature check on the pace finding (2026-12-17; full texts read unless noted).**
  - Chakravorty 2026 (PMC13326559): even angles by construction; sharp single-gene peaks; no program-level rate.
  - Gewiss et al. 2021 Biol Reprod (PMC8689118, Griswold lab): Sertoli scRNA-seq gives two main states, stages VII–VIII
    vs all others. Synchronised bulk RNA-seq in 5 stage groups: 2,390 DEGs, > 32 % peaking in VII–VIII. They cite the
    older idea of a two-state Sertoli cell centred on stage VIII (Linder et al. 1991, Ann NY Acad Sci; not read). They
    also note RA-pathway genes stay elevated in IX–X "before a sharp decline" in XI–XII. That is a few genes, but it is
    the one point that pulls against a slow IX–XII.
  - Hasegawa & Saga 2012 Development (read through the journal page, not the PDF): 419 Sertoli stage genes in 4 peak
    groups (I–III, IV–VI, VII–VIII, IX–XII); proposes a two-phase, RA-driven program (I–VI vs VII–XII).
  - Johnston et al. 2008 PNAS (rat; read through PMC page): 193 Sertoli stage-regulated probe sets, with peaks spread
    over every stage group.
  - Havel 2025 PhD thesis (WSU, Griswold lab; full PDF): first-wave maturation at stages VIII–IX, Dlk1/Notch,
    cytoskeleton; no adult rate.
  - Chen 2021 Cell Rep Slide-seq (PMC8606188): no Sertoli rate analysis.
  - Method precedent: Kafri et al. 2013 Nature (PMC3730528), ergodic rate analysis: "the number of cells in a particular
    state is related to the average transit time through that state". Ours is the tissue-section analogue.
  - Verdict: the switch-like VII–VIII state is known (discrete states, pooled stage groups, synchronised mice). New
    here: a continuous, model-free measure of pace from one unsynchronised section per mouse, replicated in two mice.
    The program moves about 2× faster through IV–VIII than through IX–XII, and COAST's coordinate keeps this where
    even spacing removes it. Frame it as quantifying and extending the two-state model, not as overturning it.

- Retinoic-acid genes (Aldh1a1/2, Rdh10, Cyp26a1/b1) are **not in the panel** of the two untreated sections used here;
  the paper added them only for section 3 and the treated conditions. The earlier note that they were "not called" was
  wrong.

## Intestine

Data: 10x Genomics public Visium HD mouse small intestine (Swiss roll, FFPE), 8 µm bins. Compartments by marker panels
(`prep_bins.py`; identity genes only). Truth: Dijkstra distance on the 8 µm grid from crypt bins within 40 µm of muscle,
through non-muscle tissue only, so a villus tip touching the next band's muscle cannot shortcut (`tiles_truth.py`).
Units: 32 µm tiles of epithelial bins (≥ 6 bins).

- Crypt→villus (all epithelium): 0.84, equal to PC1 (0.86). Splitting the roll into stretches (Harmony batches or
  separate fits) changes nothing.
- Villus enterocytes alone: the curve follows the gut's proximal-distal axis instead (coordinate vs roll radius 0.52;
  *Lct* +0.41, *Slc10a2* −0.55), and runs tip → base → tip (median truth by coordinate decile 68 → 34 → 119 µm):
  villus bases are shared, tips differ by region (SMURF reports the same), so the cloud is a V and an open curve traces
  both arms. Integrating 5 or 10 stretches out with Harmony does not fix it (0.26 / −0.10); fitting inside each of 10
  stretches gives median 0.31 (range 0.08–0.63).

## Liver

Data: Hasan et al. 2026 Sci Data, GSE311383 (C107, the best of three donors) with the authors' 8 µm cell-type labels,
bile-duct clusters and H&E lumens (Zenodo 19609466). Truth: d_portal / (d_portal + d_central), portal = bile-duct bins,
central = in-tissue lumens with no duct within 100 µm (46 of 93). Never the marker-based zonation layers (circular); those
agree in sign with the geometric truth (Spearman −0.53; their layers run central → portal).

- Default COAST on hepatocyte tiles: 0.44 at 32 µm, 0.01 at 64 µm. The curve is a V: one arm is tiles rich in Kupffer
  cell RNA (CD163, C1Q, MARCO, CD68), the other pure hepatocyte. At 8 µm "hepatocyte" bins still carry sinusoidal cells.
- Dropping genes enriched in macrophage, mesenchymal or endothelial bins (3,567 genes kept): 0.40 / 0.47 at 48 / 64 µm,
  still below PC1 (0.54 / 0.60). COAST's own cluster cleaning removes nothing: contamination is continuous.
- Stiffer curve (μ 1–10), fewer nodes (5–20), or 2–20 PCs: no setting reaches PC1. Even on 2 PCs the 50-node curve
  zig-zags. Zonation is the largest axis but carries only ~30 % of PCA variance, and the default curve assumes one
  dominant axis, as in kidney tubules.

## What this teaches the method section

1. **Works when units are pure cross-sections of one cell type** (kidney, testis Sertoli tubules): the input COAST
   was designed for. Testis adds a second tissue, a second assay (seqFISH+) and a cyclic axis.
2. **Fails in two nameable ways**, both outside the identification contract: a second biological axis within the same
   cells (intestine region × height → V), and mixed units whose composition varies as much as position (liver tiles).
3. **Truth-free fold flag:** a known early/late marker score that is non-monotone along the coordinate exposes both
   failures (liver decile marker medians zig-zag with the truth). Worth adding as a diagnostic before claiming
   generality.

## Next

- Testis: decide whether a closed curve (ElPiGraph circle) belongs in COAST or the cut stays.
- Intestine/liver: units from segmented structures (villus outlines; liver cell segmentation with hepatocytes only)
  instead of tiles, before any claim. Epididymis needs our own section (no high-resolution public data).

### Pace: placement panel and an independent clock (2026-12-17)

The supplementary figure now shows the uneven pace as tubule placement (panel e): the same tubules spaced evenly by the
original and by expression change by COAST. COAST crowds tubules in stage I-III and in late VII-VIII into IX-X
(density up to ~2.4x even) and spreads them through IV-VIII (~0.5-0.8x). Panel f keeps the measured share per 30 deg.

Evidence that the uneven pace is in the tissue and not made by COAST:
- Measured without COAST (Sertoli-enriched genes, window centroids, split-half de-noised): uneven in both mice,
  mouse-to-mouse r = 0.81 across the 12 windows; COAST's step agrees (r 0.78-0.79).
- Clock independent of both orderings (germ-cell stage, time per stage = share of tubules): IX-X -> XI-XII is the
  slowest step in both mice (rate 46 and 41 vs 65-101 for the other steps), matching the slow 240-330 deg windows.
  Five stages are too coarse to resolve the slow zone inside I-III.

Limits: two mice from one dataset; a targeted gene panel (stage coverage of the panel could shape which stages look
busy); expression distance is not functional progress; spillover from germ cells is reduced (>= 2x Sertoli genes),
not excluded. Not yet done: third untreated section, a germ-gene pace control, whole-transcriptome spatial data.

Panel c of the pace supplement now shows the COAST curve itself: the 50 ElPiGraph nodes on Harmonized PC1-2, the space
the curve is fitted in (2026-12-18). The earlier equal-time window means were dropped (they duplicated f and read as a
second curve).

### Cyclic COAST and a bookkeeping correction (2026-12-18)

COAST branch `cyclic` adds `pseudostructure(..., cyclic=True)`: an ElPiGraph principal circle, tubules projected
onto the closed polyline, coordinate = arc length / perimeter in [0, 1) with arbitrary origin and direction (test:
synthetic loop). `testis_cyclic.py` fits it on the untreated testis and compares with the open curve.

- Open and cyclic coordinates are nearly identical (median circular difference 0.7 deg after alignment). The curve's
  ends do **not** distort the pace: the earlier claim that they explain the stage-step misses was wrong.
- **Correction.** Earlier COAST steps used plain medians of the coordinate re-measured from stage-I onset. Windows
  (and stage XI-XII) that straddle the coordinate's 0/1 join got wrong medians (window 0-30 deg: 18% of tubules on
  the far side), which made the 330->0 deg "miss". With circular means the miss disappears: COAST vs measured share
  per 30 deg window r = 0.92 (was 0.79), mean |diff| 0.011; open and cyclic identical. `pace_coast_vs_modelfree.csv`
  is now written by `testis_cyclic.py`.
- Germ-stage steps still differ (both curves): COAST 1.35-1.53 vs measured 1.01-1.31 at IV-VI->VII-VIII, 0.38-0.46 vs
  0.54-0.61 at IX-X->XI-XII. Same direction, larger contrast. Not the ends and not the gene space (measured in
  Harmony space matches the Sertoli-gene measure); at 30 deg resolution the two agree, so the stage-level gap is
  likely the coarse comparison (chord between broad stage means vs arc length between their positions). Untested.
