# Results: Fig. 4 (mouse vs human)

Draft of 2026-11-30 for the proposed layout built by `results/paper_figures/fig5/story_draft/proposed_layout/fig5_proposed.py`
(old number 5). Panels: a, positional variation; b, switch positions; c, tubule states; d, mouse S2 genes and their
clusters; e, pathways and their key genes; f, transporter handoffs. Every number comes from that script's inputs and
outputs (`switches.csv`, `state_gaps.csv`, `attenuation_band.csv`, `pathway_genes.csv`) or from the same COAST fits.
This section supersedes the human-vs-mouse section of `results_fig5_fig6.md`. [ref] marks citations still to add.

### The mouse proximal tubule switches in two steps and the human proximal tubule in one

To compare how the proximal tubule (PT) is organized in mouse and human, we fitted COAST jointly to two control mouse
kidneys and two cortical sections from one human kidney, and compared the expression profiles of 3,912 one-to-one
orthologs along the shared coordinate. Of these, 278 varied at least twofold along the PT in both sections of either
species: 195 only in mouse, 30 only in human and 53 in both (Fig. 4a). Positional gradients were therefore more
frequent in mouse.

We next located where each gene switched along the PT. Among 93 genes whose switches could be placed in both
species, mouse switches fell into two waves, 41 genes near position 0.36 and 52 near 0.65, which bracket the S2
segment. Human switches formed a single wave near 0.63 (Fig. 4b). Twenty-five genes of the early mouse wave switched
in this late wave in human, and only seven kept an early switch in both species. Genes of the late mouse wave
switched at similar positions in both species (median 0.65 in mouse and 0.61 in human). Overall, 58 of the 93 genes
switched at positions at least 0.10 apart in the two species, whereas switch positions differed by a median of 0.015
between the two mice and 0.025 between the two human sections.

To test whether the two waves depend on the coordinate, we scored each PT tubule for the early-wave and late-wave
genes from its own counts, without using its position. In mouse, tubules gained the early score before the late
score and traced an L-shaped path; in the middle third of tubules, the early score exceeded the late score by 0.69
and 0.76 in the two kidneys. In human, both scores rose together along the diagonal, with a difference of −0.03 in
each section (Fig. 4c). Thus, the mouse PT passes through an intermediate state in which the early program has
switched and the late program has not, and this state was not detected in the human sections.

In mouse, this intermediate state corresponds to the S2 segment. Of 129 genes that changed in mouse S2, 40 fell on
entry to S2, 34 peaked within it, 7 dipped and 48 rose (Fig. 4d). In the human sections, the falling and rising
clusters changed later and less, and the S2 peak was almost absent. Human gradients were weaker overall: for the 88
genes that switched off or on in mouse S2, the median human range was 0.35 of the mouse range (95% CI 0.24–0.44).
The mean S2 peak, however, reached only 0.11 of its mouse amplitude in human, so its loss is not explained by weaker
gradients alone.

The delayed switch was visible in transporters that hand over a substrate along the PT. The neutral amino acid
transporter B0AT1 (*SLC6A19*) gave way to B0AT3 (*SLC6A18*) at position 0.40–0.41 in mouse, at the start of S2, but
at 0.66–0.68 in human. Likewise, the cystine transporter b⁰,⁺AT (*SLC7A9*) gave way to AGT1 (*SLC7A13*) at 0.41–0.42
in mouse and 0.67–0.69 in human. In contrast, the late-wave handoff from the organic anion transporter OAT3
(*SLC22A8*) to the vitamin C transporter SVCT1 (*SLC23A1*) occurred at the S2–S3 junction in both species, at 0.66 in
mouse and 0.69–0.71 in human (Fig. 4f). [B0AT1/B0AT3 and b⁰,⁺AT/AGT1 roles] [ref]

The species differences extended to metabolic pathways (Fig. 4e). Because only some members of each pathway
differed, pathway means changed by less than 1 log₂, and we show each mean together with the genes that carry the
difference. In arginine biosynthesis, *ASS1* and *ASL* fell 2.9 and 2.4–2.7 log₂ along the mouse PT, whereas *ASS1*
fell 1.2–1.4 log₂ in human and *ASL* was flat. In PPAR signalling, the fatty acid oxidation genes *ACADM*, *SLC27A2*
and *EHHADH* rose 1.7–2.6 log₂ toward S3 in mouse and changed by less than 0.5 log₂ in human. In pentose and
glucuronate interconversions, *AKR1A1* and *CRYL1* fell along the mouse PT and were flat in human, and *DCXR*
reversed direction, falling 0.9–1.0 log₂ in mouse and rising 1.9–2.0 log₂ in human. In protein digestion and
absorption, the amino acid exchangers *SLC7A7* and *SLC7A8* fell along the PT in both species but later in human,
and the peptidase *MME* (neprilysin) reversed, rising 2.3–2.9 log₂ in mouse and falling 1.3–1.7 log₂ in human.
Lysosomal genes were instead more early-weighted in human: *LGMN* and *CTSB* fell 2.8–3.0 and 1.6–2.0 log₂ in human,
against 1.6–1.9 and 0.6–0.9 log₂ in mouse, and *CTSH* rose along the mouse PT but fell along the human PT.

Together, these results indicate that the mouse PT switches its transport and metabolic programs in two steps
separated by a distinct S2 state, whereas the sampled human PT switches in one step near the S2–S3 junction. Several
programs that change sharply along the mouse PT are flat or reversed in human, and lysosomal genes are more strongly
concentrated early in the human PT.

## Figure legend (draft)

**Fig. 4 | Mouse and human proximal tubules stage their programs differently.** **a,** Of 3,912 one-to-one
orthologs, the number with an at least twofold fitted range along the PT in both sections of mouse only, human only
or both. **b,** Switch positions of 93 genes that switch in both species, mouse above and human below the axis. Orange,
58 genes whose switch positions differ by at least 0.10; grey, the other 35. **c,** Each PT tubule at its early-switch
and late-switch scores, computed from its own counts without the coordinate. Black lines, median path of each
section (solid and dashed); dotted line, identity. **d,** Centred fitted log₂ expression of 129 genes that change in
mouse S2, in four clusters (C1–C4), with mouse and human rows in the same order; dotted lines, mouse S2 band. Right,
cluster means. **e,** Mean centred profile of each pathway's members expressed in both species (left; n, members) and
the members that carry the species difference (right, grey). Pathways (KEGG) and key genes were chosen by hand.
Genes are shown if their fitted maximum is at least 1.5 log₂ per 10,000 counts in both species. **f,** Profiles of
transporter pairs, each relative to its peak and scaled by the gene's largest range in either species; points,
observed position-bin means. The OAT3–SVCT1 pair, which switches at the S2–S3 junction in both species, is a control.
In **d–f**, shading marks the mouse S2 band (0.36–0.65); solid and dashed lines are the two sections of each species.
Mouse, two kidneys; human, two cortical sections from one donor.

## Notes (not for the manuscript)

- Panel c values are the mean early-minus-late score difference over the middle third of tubules ranked by the mean
  of the two scores (`state_gaps.csv`). Confirm the score units (z-scored per section?) before the Methods sentence.
  The old draft's 84%/94% vs 25%/22% fractions came from a different panel c and are not used here.
- Panel b classes in `switches.csv`: 38 late in both, 25 early in mouse and delayed in human, 4 early in mouse with
  the delay unresolved, 12 reversed, 7 earlier in human, 7 early in both. Confirm the switch definition
  (`classes_0p75.csv`) for Methods.
- Handoff crossings are where the min–max scaled on-gene curve rises above the off-gene curve, per section.
- Lysosome genes are also high in macrophages; run the neighbouring-cell check before keeping the lysosome sentence.
- Human SVCT1 range is 1.1–1.2 log₂ against 2.2 in mouse; the control pair carries different substrates.
- One human donor throughout; the human sections are not independent replicates.
- Panel e picks are hand-chosen (user, 2026-11-30); the legend says so.
