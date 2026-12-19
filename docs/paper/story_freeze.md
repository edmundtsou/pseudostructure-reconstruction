# Story freeze (2026-12-03; Fig. 4 updated 2026-12-07)

This records the December 7 manuscript state. The current manuscript uses the [Draft 2 figure map](draft2_figure_map.md) and the subsequent audited results (D-007, D-008, D-009, D-010, D-011, D-012). The older panel numbers and transition claims below remain as provenance for that version.

Scratch sources are copied out of the session scratchpads:
- AKI loops: `results/paper_figures/fig6/story_scratch/aki_story/` (f1–f34, fig_aki_v3.py), recorded in
  `docs/paper/fig6-story-draft.md`.
- Human vs mouse and the width / within-S2 checks: `results/paper_figures/fig5/story_draft/scratch/{story,width}/`.

## Spine

COAST orders tubule cross-sections without segment labels (Fig. 2) and resolves structure that segment means miss
(Fig. 3). With that resolution, the mouse PT changes in two transitions that bracket S2. The human PT has one: its
first transition is delayed onto the second, so the S2 state is missing (Fig. 4). Ischaemic injury does the
converse: it keeps the first transition and erodes the second (Fig. 5).

## Fig. 1 · Overview

Method in four steps (segment, aggregate, harmonise, fit a curve) and the downstream analyses. No claims.

## Fig. 2 · COAST recovers nephron order without labels

| Claim | Number | Source |
|---|---|---|
| Segmentation is accurate on held-out sections | PQ 0.80 (0.78–0.83) mouse, 0.88 (0.85–0.90) human | draft, Methods |
| The curve passes PT → AL → DCT → CNT → CD in order, in every section | Spearman ρ 0.94–0.97 | Fig. 2c |
| Injured kidneys and human cortex are ordered as well as controls | same ρ range | Fig. 2b,c |
| Canonical markers peak in successive stretches, many graded across boundaries | *Slc13a3*, *Slc8a1* | Fig. 2d |

## Fig. 3 · Continuous structure that segment means miss (healthy mouse PT)

| Claim | Number | Source |
|---|---|---|
| Genes graded along the PT form a continuous sequence, not three blocks | 774 genes ≥ 2-fold in both kidneys | Fig. 3b |
| Peaks between segments that clusters cannot place | *Cyp4a14*, peak before S2–S3 | Fig. 3e |
| Metabolic programmes peak in a fixed order along the PT | 8 sets | Fig. 3c |
| Transporter handoffs at sub-segment positions | 7 pairs, 0.30–0.66 | Fig. 3d |

## Fig. 4 · Mouse PT switches twice, human once

Rebuilt 2026-12-07 on COAST e2bd1d0 (`analysis/paper/fig5_mouse_human_inputs.py`, then `fig5_mouse_human_figure.py`;
numbers in `paper_figures/fig5/mouse_human/fig4_summary.json`). The hvm fit is unchanged under e2bd1d0 (same units,
labels and positions); the screen was rerun with the new NB fits. Mouse S2 is 0.324–0.677 on the pooled-mouse axis.

| Claim | Number | Source |
|---|---|---|
| Positional gradients are more common in mouse | of 3,912 orthologs ≥ 2-fold: 191 mouse only, 52 both, 30 human only | panel a |
| Switches of genes graded the same way in both species move | 48 of 80 moved ≥ 0.10; mouse switches spread over two waves, human gather late | panel a |
| Mouse tubules leave the straight S1→S3 path through S2; human stay near it (each species on its own, every ortholog, no labels) | bend 0.48 mouse (0.43, 0.55), 0.17 human (0.18, 0.16) | panel b |
| Mouse S2-defining genes are flat or weak in human | 134 genes: C1 falls at S2 40, C2 S2 peak 34, C3 S2 trough 7, C4 on at S2 53 | panel c |
| Early-PT transport is delayed in human | SGLT2→SGLT1 crossing 0.37–0.40 mouse, 0.65–0.67 human; of 27 early-falling mouse genes 15 delayed ≥ 0.10, 9 flat in human, 0 earlier; median switch 0.37 → 0.625; late genes shift 0.003 | panel d |
| Examples of the delay; PAH is late and conserved | *SLC7A7*, *SLC7A8*, *PRODH2*; *PAH* | panel d |
| Clinically relevant genes differ in shape (genes only; no pathway passes FDR) | renin–angiotensin *MME*, *ACE*, *AGT*; bicarbonate *CAR4*, *SLC4A4*, *PCK1*; phosphate *SLC34A1*, *SLC34A3*; urate *SLC17A1*, *SLC17A3*, *SLC16A9*, *SLC22A12*; amino acid *GPT*, *ASS1*; *SLC10A2*, *SLC22A8* | panel e (hand-picked) |

Text only (no panel): prior studies on SGLT2/SGLT1 (Vrhovac 2015, Madunić 2017), staging (Lake 2019, Muto 2021,
Hinze 2022), and the PCK1 mouse direction conflict; novelty verdicts in `literature-novelty-ledger.md` §5. Transcript
level only; one human donor.

## Fig. 5 · Injury keeps the first transition and erodes the second

Draft figure: `fig6/story_scratch/aki_story/fig6_aki_v3.png`. All claims rest on GAM curves with mixed-split nulls.

| Claim | Number | Source |
|---|---|---|
| Injured tubules keep their order, also on an axis rebuilt without 3,635 injury genes | ρ 0.91–0.92 injured, 0.90–0.95 control | placement check |
| Healthy PT changes fastest at the S2→S3 transition; injury flattens that peak most | peak 3–5× any other stretch; after injury 0.31× (elsewhere 0.55–0.71×) | panel b, iterations 20–21 |
| The injury response is one step at the S2/S3 boundary | step variance 14–19× null; midpoint 0.66/0.67 (blind axis 0.705/0.715, boundary 0.71) | panel d, iterations 3, 4, 17 |
| 390 genes carry the step, equally in both mice | 161 up, 229 down in S3; ≤ 1 call in swapped splits; per gene r 0.95, slope 1.0 | panel c, iterations 13, 18, 33 |
| Loss depends on where a gene normally peaks | at its own peak: S1 −0.3 to −0.7, S3 −1.1 to −1.6 log₂; null ±0.16 | panel e, iteration 11 |
| The first boundary is kept, the second eroded | contrast kept S1–S2 0.67; S2–S3 0.46 (A2), 0.23 (A4) | panel f, iteration 7 |
| Inside S2, the ramp toward S3 disappears while S1 genes keep declining | 22 within-S2 genes: falling keep 0.58, rising keep 0.09 (other control 0.94–1.15); 11 calls vs 0 and 0 in mixed splits | `scratch/width/within_s2.py` |
| Beyond the step: S3 programmes lost, proliferation and injury gained | lost: S3 transporters, sterol/mevalonate, bile acid, nicotinate; gained: DNA replication, E2F, G2–M, p53 | panel g, iteration 14 |
| Examples | lost *Slc22a7*, *Hnf1b*, *Pck1*, *Hmgcs1*; extended *Slc22a6*, *Irx3*; gained *Havcr1*, *Pcna* | panel h |

## Bridge (Discussion, not a panel)

The species difference moves the first boundary (0.35 → 0.62) and keeps the second; injury keeps the first and erodes
the second (iteration 34; 24 and 29 genes, modest).

## Not claimed

- "Continuous beats discrete" in general (planted benchmark ties except interior shapes).
- Injured S3 "converges to S2" (54–75%) until the depth placement check passes.
- AKI transition width (+0.04 vs mixed split +0.02).
- Human within-S2 changes (they track general attenuation and the delayed wave).
- Tubule-level AKI states, the early fibrinogen state, the onset lead of cell cycle over transport loss.
- Clinical interpretation in Results (Discussion only).

## Checks that gate wording

| Check | Gates | Status |
|---|---|---|
| Depth of IR tubules placed in early S3 vs control | Fig. 5 S3 wording | to run |
| Human early-PT position vs mitochondrial fraction | Fig. 4 caveat | done: delays hold in the low-mito tertile and without human Leiden cluster 4 |
| Lysosome genes vs neighbouring macrophages | Fig. 4e lysosome row | closed: row dropped (reversal carried by mouse-only NAPSA) |
| Cystine handoff: draft said none in human, new text 0.67–0.69 | Fig. 4 text and Methods 2-fold rule | to reconcile (not in the figure) |
| Fig. 3 and Fig. 5 screens on COAST e2bd1d0 | gene counts quoted as reproducible with COAST | to rerun (both predate the NB-fit change) |
