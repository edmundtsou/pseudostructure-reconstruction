# Results: Fig. 5 (control vs AKI)

Draft of 2026-12-03 against `story_freeze.md`. Figure: `results/paper_figures/fig6/story_scratch/aki_story/fig6_aki_v3.png`
(panels a–h); the within-S2 result has no panel yet. Supersedes the AKI section of `pseudonephron_draft1` (lines
475–539). [timepoint] and [ref] are still to fill.

### Ischaemic injury erodes the second transition of the proximal tubule

To ask how acute kidney injury reshapes the PT, we fitted COAST jointly to two control kidneys and two kidneys
[timepoint] after ischaemia–reperfusion injury. Injured tubules kept their order along the PT as well as control
tubules did (Spearman ρ = 0.91–0.92 against 0.90–0.95), also when the coordinate was rebuilt without 3,635
injury-responsive genes (Supplementary Fig. X), so differences along the coordinate reflect position rather than a
disordered axis.

In control kidneys, expression changed fastest at two positions along the PT, near the S1–S2 and S2–S3 boundaries.
Across 444 genes graded along the PT, the rate of change at the S2–S3 transition was 3–5 times that of any other
stretch (Fig. 5a,b). After injury, this peak fell to 0.31 of its control height, whereas the rate elsewhere fell to
0.55–0.71. Injury therefore flattened the PT most where it normally changes most.

The difference between injured and control kidneys took the form of a single step at the S2–S3 boundary (Fig. 5c,d).
Its midpoint lay at 0.66–0.67, and on the coordinate rebuilt without injury genes it moved with the boundary, to
0.71. Variation along the step was 14–19 times that between mixed pairs of one control and one injured kidney. The
step was carried by 390 genes, 161 higher and 229 lower beyond S2–S3 after injury, and its size per gene was the same
in both injured kidneys (r = 0.95).

The loss depended on where along the PT a gene is normally expressed. At the position of each gene's peak in control
kidneys, genes peaking in S1 lost 0.3–0.7 log₂ after injury and genes peaking in S3 lost 1.1–1.6 log₂, against
changes within ±0.16 log₂ between mixed pairs (Fig. 5e). Accordingly, the injured PT kept 0.67 of the control contrast
across the S1–S2 boundary but only 0.46 and 0.23 across the S2–S3 boundary (Fig. 5f).

Because COAST orders tubules within segments, we could ask where this erosion begins. In control kidneys, 22 genes
changed at least 1.7-fold within the middle of S2, away from both boundaries, and all changed in the same direction
within S2-labelled tubules. After injury, genes that fell through S2, such as *Slc5a2* (SGLT2) and *Slc6a19* (B0AT1),
kept 0.58 of their change within S2, whereas genes that rose through S2 toward S3, including *Cyp4a10*, *Cyp51* and
*Hpd*, kept 0.09; the second control kidney kept 0.94–1.15. Eleven genes changed within S2 after injury, against none
between mixed pairs. Thus, the healthy S2–S3 transition begins within S2, and injury removes this approach while the
decline of S1 genes continues.

Beyond the step, injured kidneys lost programmes of the healthy late PT and gained proliferation and injury programmes
(Fig. 5g). Steroid, cholesterol and bile acid synthesis, the mevalonate pathway and nicotinate metabolism fell, whereas
DNA replication, E2F targets, the G2–M checkpoint and p53 signalling rose. Among single genes, the organic anion
transporter *Slc22a7* (OAT2) and the transcription factor *Hnf1b* were lost from S3, and the gluconeogenic enzyme
*Pck1* (PEPCK) was kept in S1 but lost from S3 (Fig. 5h). Conversely, *Slc22a6* (OAT1) and *Irx3*, normally confined
to S1 and S2, extended into S3, and *Havcr1* (KIM-1) and *Pcna* rose toward the end of the PT.

Together, these results indicate that ischaemic injury preserves the first transition of the PT but erodes the second,
replacing the metabolic programmes of the late PT with proliferation and injury programmes from the S2–S3 boundary
onward.

## Figure legend (draft)

**Fig. 5 | Ischaemic injury erodes the second transition of the proximal tubule.** **a,** Centred fitted log₂
expression of 444 genes graded along the PT, ordered by their peak in control kidneys; control (left) and injured
(right). Dotted lines, S1–S2 and S2–S3 boundaries. **b,** Rate of positional change summed over graded genes along the
PT. **c,** Difference between injured and control profiles of 390 step genes, split by direction beyond S2–S3. **d,**
Step profile of injured kidneys (red) and of mixed pairs of one control and one injured kidney (grey). **e,** Change
after injury at each gene's control peak, against the position of that peak; points, genes; line and band, binned
median and interquartile range; grey, mixed pairs. **f,** Fraction of the control contrast kept across each boundary.
**g,** Mean step of the member genes of programmes on the step; ticks, mixed pairs; n, members. **h,** Fitted profiles
(lines) and position-bin means (points) of example genes. In **b**, **d** and **h**, solid and dashed lines are the A2 and A4
sections of each condition; grey shading marks S2. Two control and two injured mouse kidneys.

## Notes (not for the manuscript)

- Sources and iterations for every number: `story_freeze.md`, Fig. 5 table.
- The within-S2 paragraph needs a panel (suggested: *Slc5a2* beside *Cyp51*, plus the 0.58 / 0.09 bars) and its script
  moved into tracked figure code.
- "Elsewhere 0.55–0.71" and the boundary-contrast numbers come from iterations 7 and 21; recheck against the final
  figure script.
- The 390 count depends on the null split (≈330–560); quote 390 with the pooled null and say so in Methods.
- Do not write that injured S3 becomes S2 until the depth placement check passes.
- Two vs two mice: descriptive, not confirmatory.
