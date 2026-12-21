# Current Figure 5 review proposal: transport versus metabolism

December 21, 2026. User requested a concise bar chart comparing transport with corresponding metabolism pathways, followed by a zoom into pathway profiles and their individual genes, with segmentation-style zoom connectors. This is the latest review assembly. The previous alternatives (F-113, F-117, F-118 and F-119) remain available as evidence and supporting-figure candidates.

## Panel map and main story

COAST compares healthy mouse and human PT expression on a shared continuous axis. The original manuscript panels a–d retain their positions and analysis. Panel e asks whether greater spatial conservation of transport extends across corresponding nutrient functions. Panel f enlarges the amino acid comparison to show how early and late pathway expression profiles differ in magnitude and shape. Panel g enlarges the same pathway sets to show their individual member genes. Outlines and connecting lines identify the amino acid comparison and its successive zooms.

- **a–d**: original Draft 2 tissue positions, gene-shape comparison, transporter switches and sequential programs.
- **e, Transport versus metabolism**: mean mouse–human profile Pearson r for transport genes minus the corresponding metabolic mean within five matched substrate categories, using the previously established mouse-graded eligible universe and one median gene-withheld correlation per gene.
- **f, Amino acid pathways**: the early- and late-enriched Reactome amino acid transport and metabolism profiles from F-118, centred within section and scaled to the mouse range as in Fig. 5d.
- **g, Individual genes**: four members of those exact Reactome gene sets, SLC7A7 and SLC3A1 (transport), OAT and HPD (metabolism), chosen to illustrate conserved early/late transport, an opposing metabolic profile and an attenuated metabolic profile, respectively. The SLC7A7 half-points are displayed explicitly.

These observations suggest that the spatial organization of solute transport is more consistently conserved than that of intracellular nutrient metabolism, with heterogeneous effects across substrate classes. The previous pathway landscape (F-119) and gene-level covariate-adjusted conservation checks (F-111/F-116/F-117) remain useful supporting analyses. The held-out spatial prediction comparisons for the selected genes remain available from F-119 as a supporting panel. The healthy human spatial cohort is one donor sampled in two cortical sections.

## Matched-substrate results

The displayed bars are differences of arithmetic mean gene-level Pearson correlations. Genes belong to corresponding substrate-specific functional sets, with overlap between roles excluded. Reactome supplies the amino acid and hexose/glucose pairs. GO supplies fatty acid, dicarboxylic acid and monocarboxylic acid pairs with symmetric mouse/human descendant annotations, restricted to consensus transport or catalytic activity. Amino acid and hexose GO analogues are included as independent annotation sensitivities. The broad chemical categories can overlap. These are descriptive contrasts of genes within the measured specimens.

| Matched substrate (annotation) | Tubule transport n | Metabolism n | Mean r, transport | Mean r, metabolism | Δr, tubules | Δr, PT cells |
|---|---:|---:|---:|---:|---:|---:|
| Amino acids (Reactome) | 13 | 92 | 0.663 | 0.228 | +0.436 | +0.466 |
| Hexoses/glucose (Reactome) | 5 | 13 | 0.579 | 0.184 | +0.395 | +0.497 |
| Fatty acids (GO) | 6 | 63 | 0.495 | 0.121 | +0.374 | +0.649 |
| Dicarboxylic acids (GO) | 17 | 34 | 0.312 | 0.184 | +0.128 | +0.193 |
| Monocarboxylic acids (GO) | 16 | 87 | 0.149 | 0.118 | +0.032 | +0.140 |
| Amino acids (GO sensitivity) | 29 | 77 | 0.372 | 0.276 | +0.096 | +0.187 |
| Hexoses (GO sensitivity) | 6 | 21 | 0.422 | −0.087 | +0.509 | +0.430 |

The correlation difference is positive for all five displayed substrate comparisons in both assays. The size of the contrast varies substantially, with smaller differences for dicarboxylic and monocarboxylic acids. The independent GO definition attenuates the amino acid difference. Small matched transport sets (hexose and fatty acid) and overlapping process categories limit inference. The previous all-gene/covariate-adjusted analysis is stronger evidence for the overarching association. The plotted amino acid enlargement uses the Reactome set from F-118 exactly, with group sizes 7 early and 6 late transporters, 44 early and 48 late metabolic genes.

## Reproduce

```bash
python analysis/paper/fig5_matched_substrate_figure.py --draft-figures "pseudonephron_supplementary_draft2 2.pdf"
```

Current full review PNG/PDF: `results/paper_figures/fig5/transport_metabolism_story/fig5_matched_substrate_complete.{png,pdf}`.

Lower replacement row: `results/paper_figures/fig5/transport_metabolism_story/fig5_matched_substrate_row.{png,pdf}`.

Exact bar source table: `results/paper_figures/fig5/transport_metabolism_story/fig5_matched_substrate_summary.csv`. GO downloaded annotations and SHA-256 provenance are cached under `results/paper_figures/fig5/matched_substrates/annotations/`. These outputs stay local. The rendered PDF collision audit passed.
