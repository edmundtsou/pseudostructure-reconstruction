# Human-vs-mouse final-row audit (2026-12-18)

This audit rechecks the first human-vs-mouse final row (F-013, F-017, F-019) and gives the row that replaces it.
It uses the COAST fit in `results/coast_runs/hvm`: two control mouse kidneys and two cortical sections from one human
donor. Positions are quantiles of the pooled mouse PT, as in the paper, where mouse S2 spans 0.324–0.677. All
contrasts are descriptive. Intervals resample tubules, so they say nothing about variation between people or mice.

## What failed

**OAT3 is not inverted in human, and the OAT3→OAT2 handoff is not human-specific (F-013, F-017).** The old row
correlated each gene with position inside the S1 label. That label covers different stretches of the PT in the two
species. Its 5th to 95th percentiles are 0.02–0.36 and 0.02–0.31 in the mouse kidneys. They are 0.15–0.64 and 0.15–0.66
in the human sections. We recomputed the same correlations with the label ignored and all four sections
subsampled to one position histogram.

| Gene | Where | Mouse | Human |
|---|---|---|---|
| *Slc22a8* (OAT3) | inside the S1 label | +0.19 / +0.39 | −0.36 / −0.42 |
| | 0.15–0.33, S1 in both species | +0.30 / +0.35 | +0.10 / +0.10 |
| | 0.15–0.65, the human S1 stretch | −0.41 / −0.51 | −0.44 / −0.44 |
| *Slc22a7* (OAT2) | inside the S1 label | +0.05 / −0.03 | +0.32 / +0.29 |
| | 0.15–0.33 | −0.01 / −0.01 | +0.03 / +0.03 |
| | 0.15–0.65 | +0.30 / +0.34 | +0.27 / +0.25 |

Both species run the same handoff over the same stretch. Draft 2 already says so: its Fig. 5c places the switch at
0.61 in mouse and 0.54 in human.

**The S1 gene counts mostly describe the label.** The old row reported 66 mouse-only genes, 10 human-only genes and 1
inverted gene in S1. The audit finds 62, 10 and 1 on the paper's axis. In the shared S1 stretch (0.15–0.33), 42 of the 62
mouse-only calls hold, and none of the 10 human-only calls or the inverted one does. Seven of the 10 human-only genes
are human-only again over 0.15–0.65, so they are real human gradients that lie beyond mouse S1. The mixed-species
swaps reported with the row could not catch this, because the label shift is the same in both human sections.

**"Inverted" is too strong for *PDK4* and *PSAT1*.** Both fall in human over 0.32–0.68 (−0.35/−0.35 and −0.29/−0.27).
Both are flat in mouse (+0.07/+0.04 and −0.02/−0.02). *AGT* rises in both species.

**The "complete axial inversions" of gene pairs carry little information (F-019).** Two smooth curves along one axis
correlate near +1 or −1 by default. Between species, 11% of all gene pairs flip by more than 1.5, and 27% do among the
176 genes that range at least 0.5 log₂ in every section. *MME*–*AGT* and *MME*–*ACE* flip because *MME* alone reverses; *AGT* and *ACE* rise
in both species. In the SLC16 family, *Slc16a1* falls in both species, and its partners change direction with human ranges of
0.3 to 0.9 log₂. The CELLxGENE Census p-values quoted with F-019 have no script in the repository.

## What holds

*MME* reverses at matched position: over 0.32–0.68 it reads +0.29/+0.30 in mouse and −0.32/−0.27 in human. *PCK1* reverses
the other way (−0.32/−0.33 against +0.24/+0.32). *Miox* passes the same rule. *MME* is already in draft 2, Fig. 5e.

## The new row

![Final row, panels f to h](../../results/paper_figures/fig5/transitions/row.png) (local file, not in Git)

The new row asks where along the PT each species changes, and which genes carry the change. It uses all 3,912 screened
orthologs and no segment labels.

**Both species change in two bursts.** We measured the squared log₂ change per step, cross-validated over
tubules. It peaks at 0.275 and 0.70 in mouse and at 0.325 and 0.725 in human. Human peaks stand 4.5 to 7.7 times above the stretch between them. Two
human peaks also appear in every check we ran:

| Check | First peak over trough, human | Second peak over trough, human |
|---|---|---|
| Shared axis | 6.7 / 4.5 | 7.1 / 7.7 |
| Axes fitted without the gene being scored | 2.9 / 2.0 | 4.8 / 4.5 |
| COAST fitted to the human sections alone | 6.9 / 6.0 | 15.5 / 12.6 |
| Tubules below the median library size | 3.9 / 1.7 | 5.0 / 4.1 |
| Tubules above the median library size | 8.3 / 6.3 | 3.1 / 4.2 |

The human curve is also high at its left end (0.15). Only 104 and 122 human tubules lie in the window before that point,
so we do not read it as a transition.

**Far fewer genes carry the human bursts.** A call needs a change of at least 0.5 log₂ with one sign in both sections of
the species. It must hold on the shared axis, on axes fitted without the gene, and after matching library size and
mitochondrial share. Shuffling tubules between the two sides of a burst gives 0 to 0.07 calls.

| | Mouse | Human | Both, same sign | Mouse calls below 0.25 in both human sections |
|---|---|---|---|---|
| First transition | 121 | 16 | 6 | 77 |
| Second transition | 229 | 29 | 18 | 89 |

**Part of the early mouse program moves to the second human burst.** Human repeats 14% (95% interval 12–15%) of the
mouse's first change at its own first burst and 20% (16–22%) at its second. It repeats 11% (10–12%) of the mouse's
second change at its second burst. The order is the same on axes fitted without the gene (9%, 17% and 9%) and after matching (14%,
20% and 12%).

### Consequence for the frozen story

[story_freeze.md](../paper/story_freeze.md) says the mouse PT switches twice and the human PT once (F-003). Draft 2 does not
repeat that claim. The audit supports part of it: most mouse S1–S2 genes are flat or late in human, and SGLT2→SGLT1 moves
from 0.39 to 0.67. It does not support a single human transition. The human PT has a first transition near the mouse position, carried by few genes and
mostly by different ones. The wording in the frozen story is the user's to change, so this audit leaves it as it is.

### What COAST adds here, and what it does not

COAST supplies the number and position of the transitions without labels. The genes behind them do not need COAST: S2 − S1 and
S3 − S2 contrasts of the segment labels give the same change vectors (de-noised cosine 1.00 to 1.08).

An idea we tested and dropped: that genes of the first mouse burst are reassigned as a group to the second human burst. It
held for hand-set windows and disappeared when both species used the same window rule. What remains is the modest shift above.

### Draft text for the manuscript

Results:

> We next asked where along the PT each species changes, and which genes carry the change (Fig. 5f–h). In both species,
> expression changed in two bursts, at 0.28 and 0.70 of the PT in mouse and at 0.33 and 0.73 in human (Fig. 5f). The human
> bursts involved far fewer genes. At the first transition, 121 orthologs changed at least 1.4-fold in both mouse kidneys
> and 16 in both human sections; at the second, 229 and 29 did (Fig. 5g). Of the 121 early mouse genes, 77 were
> flat in human, including *Alpl* (Fig. 5h). Six changed in the same direction in both species, including the urate transporter URAT1 (*Slc22a12*).
> Others changed only at the second human transition, including B0AT3 (*Slc6a18*). The first human transition also included genes that did
> not change there in mouse, such as *Dpp4*, the target of gliptins, and the lysosomal protease *Ctsb*.

Legend:

> **f,** Change in expression per step along the PT, summed over 3,912 orthologs as squared log₂ differences between
> adjacent windows of 0.1 and cross-validated across tubules. Triangles, the two peaks of each species; shading, mouse S2.
> **g,** Change of each ortholog across the first (left) and second (right) transition in mouse and human (mean of two
> sections). Colored points, genes that change by at least 0.5 log₂ in both sections of mouse only (blue), human only (red) or
> both (black); dotted line, equal change. **h,** Four genes along the PT. Points, means of position bins; lines, negative binomial fits.
> Solid and dashed lines, the two sections of each species. n = 2 mouse kidneys and 2 sections from one human donor.

## Robustness of the coordinate

Twelve COAST fits of these sections used half of the genes each. Eleven ordered the PT correctly. One (`without_half_a` in
`fig5_transition_fits.py`) placed the PT backwards, with S3 at 0.20 and S1 at 0.30, after about 1,640 unassigned units entered the fit. The
paper's fit uses all genes. The result means a fit should be checked against known markers before use.

Fitting the human sections alone gives a PT order that agrees with the shared axis at ρ = 0.70, against 0.96 for the mouse
kidneys alone. Its two bursts match the shared-axis bursts in gene content (cosine 1.07 and 1.13, against 0.24 and 0.31 for the
other burst).

## Human-only gradients beyond the PT (Q-002)

Q-002 asks whether the human-only gradients reported inside DCT1 and CNT (35 genes each) are real. We recounted them with the paper's
classes: 35 in DCT1 and 29 in CNT, with none in the section swaps.

The label artifact found in S1 does not apply here. Both labels cover the same stretch in both species: 0.56–0.69 for DCT1 and
0.70–0.91 for CNT. Read depth differs, though. Median counts per tubule in CNT are 1,520 and 2,309 in mouse against 4,800
and 4,652 in human. Thinning the human counts to the mouse library sizes leaves 24 of the 35 DCT1 genes and 6 of the 29 CNT genes.

The DCT1 result is therefore a usable lead, including *Rcan1*, *Rcan2*, *Dsg2* and *Plcg2*. Four genes run in opposite directions in DCT1 with and without
thinning: *Spp1*, *Hspa8*, *Pvalb* and *Spink1*. The CNT count is mostly a depth effect. One human donor limits both.

## Reproduce

```bash
python analysis/paper/fig5_last_row_audit.py        # what failed, what holds
python analysis/paper/fig5_transition_fits.py       # species-only and gene-half COAST fits
python analysis/paper/fig5_transitions.py           # rates, shares, gene calls
python analysis/paper/fig5_transitions_figure.py    # the row
python analysis/paper/fig5_distal_gradient_check.py # DCT1 and CNT
pytest tests/test_transition_rate.py
```

Outputs are in `results/paper_figures/fig5/{transitions,last_row_audit,distal_check}/`.
