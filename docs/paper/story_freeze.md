# Story freeze (2026-12-03)

The claims the manuscript makes, one block per main figure, each with its number and source. Writing and figure work
run against this list. Anything not listed is not claimed. New figure numbers; script and folder names keep the old
ones (fig5 = Fig. 4, fig6 = Fig. 5).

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

| Claim | Number | Source |
|---|---|---|
| Positional gradients are more common in mouse | of 3,912 orthologs: 195 mouse only, 53 both, 30 human only | panel a |
| Mouse switches in two waves bracketing S2; human in one | 48 shared genes: mouse 24 at 0.36 and 24 at 0.68; human median 0.63 | panel b, `switches.csv` (restricted to a's 53) |
| The early wave is delayed in human; the late wave is kept | 29 of 48 moved ≥ 0.10; 16 delayed, 5 early in both | panel b |
| Switch positions are precise | replicate difference 0.015 (mice), 0.025 (human) | recompute on the 48 |
| Human transitions are also broader | width +0.08 (median, 63/93 wider); +0.13 for genes ≥ 2-fold in human; replicate 0.025 / 0.05 | `scratch/width/hvm_width.csv`; recompute on the 48 |
| The two waves are decoupled in single mouse tubules, coupled in human, without using position | early − late score 0.69, 0.76 mouse; −0.03 human | panel c, `state_gaps.csv` |
| The S2 state itself is missing in human, beyond weaker gradients | S2 peak 0.11× mouse vs median range 0.35× (0.24–0.44) | panel d |
| Transporter handoffs move with the delayed wave | B0AT1→B0AT3 0.40–0.41 mouse, 0.66–0.68 human; OAT3→SVCT1 at S2–S3 in both | panel f |
| Pathway members that carry species differences | *ASS1*/*ASL*; *ACADM*, *SLC27A2*, *EHHADH*; *DCXR* and *MME* reverse | panel e (hand-picked) |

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
| Human early-PT position vs mitochondrial fraction | Fig. 4 caveat | to run |
| Lysosome genes vs neighbouring macrophages | Fig. 4e lysosome row | to run |
| Cystine handoff: draft said none in human, new text 0.67–0.69 | Fig. 4f text and Methods 2-fold rule | to reconcile |
| Panel c genes (35) vs panel b (48) | Fig. 4c legend | decide |
| Replicate and width numbers on the 48 genes | Fig. 4 text | to recompute |
