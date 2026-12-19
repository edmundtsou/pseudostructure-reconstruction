# Current manuscript figure map — Draft 2

User confirmation, 2026-12-19. The supplied Draft 2 text and Supplementary Draft 2 PDF are the authoritative manuscript. The PDF begins with the actual main figures and legends, followed by the supplementary figures. Older repository plotting exports and the December 7 story freeze are historical layouts. Their file naming alone does not establish correspondence to the current main figures.

## Source main figures

| Figure | PDF pages (1-based) | Current manuscript panel definitions |
|---|---|---|
| 1 | 1–2 | a sectioning and pseudonephron concept, b segmentation/aggregation/integration/elastic curve, c downstream analysis schematic |
| 2 | 3–4 | a joint COAST curves on integrated embeddings, b marker-derived label overlays used for evaluation, c marker cascades, d segment order distributions and Spearman correlations |
| 3 | 5–6 | a healthy mouse PT position maps, b 708 continuously varying genes compared with segment means, c Pigr and microdissection, d six transporter switches, e six positional functional programmes |
| 4 | 7–8 | a AKI PT maps and unplaced injured PT, b 3,813 condition-difference genes and spatial groups, c control-to-AKI transporter switches, d six healthy PT programmes and AKI BCAA/E2F programmes |
| 5 | 9–10 | a PT maps in both human cortical sections, b cross-species shape groups, c six transporter-switch comparisons, d four shared programmes plus fatty-acid metabolism, e original 63 direction reversals |

Supplementary Fig. 7 is on page 19. It shows label distributions along the shared PT and sampling density, with 2,800/2,793 control mouse and 3,209/3,477 human cross-sections. The two human sections are cortical samples from one donor. The first four figures in the table retain the actual supplied manuscript panel content for their existing panels. Fig. 4 has the separately audited e–h addition specified by D-008. The current PT-only writing scope is D-011.

## Current Fig. 5 and Results text

Panels a–d in the supplied Figure 5 image are:

- **a.** PT position on the two healthy human cortical sections, grey other structures, 1-mm scale bar.
- **b.** Original 3,943-ortholog shape analysis. 281 mouse and 94 human gradients pass the twofold criterion. 452 genes have different shape, of which 51 are graded in human, and 198 have similar shape. The directional classes contain 35 and 28 genes, with additional groups of 139, 85, 94 and 71. Original screening and clustering statistics are described in the Draft 2 Methods.
- **c.** The six switches in Fig. 3d, comparing switch position, overlap and human partner dynamic range. SGLT2→SGLT1 shifts from 0.39 to 0.67 and the overlap of 0.10 becomes a gap of 0.04. OAT3→OAT2 moves 0.61 to 0.54 with a broader overlap (0.04 to 0.31). The weaker partner ranges constrain interpretation of other shifts.
- **d.** Solute/amino-acid transport, glyoxylate/glycine degradation, inorganic anion transport and peroxisomal lipid metabolism have 34%, 27%, 29% and 15% of the mouse gradient magnitude, with profile correlations 0.94, 0.98, 0.99 and 0.88. Fatty-acid metabolism has human-section r = 0.96 and mouse–human profile r = −0.01. These are the source manuscript figures and numbers; the original source plotting scripts and their analysis tables were unavailable locally when the preview was assembled.

The corresponding embedded image in the manuscript figure PDF is 2,881 × 3,108 px. The review assembly extracts a–d and their original key and draws the audited panels from the current local analysis tables. See `analysis/paper/fig5_draft2_assembly.py`, which accepts the figure PDF as an explicit input. The assembled figure and source metadata are local in `results/paper_figures/fig5/draft2_assembly/`.

Reproduce in the analysis environment with the Nature figure alignment checker on `PYTHONPATH`, using `python analysis/paper/fig5_draft2_assembly.py --draft-figures <figure-pdf>`. The figure is 183 × 252 mm, with PNG, PDF, SVG and 600-dpi TIFF exports. The newly rendered panels passed the alignment, rendered collision and 5-pt PDF text audits (minimum 5.5 pt). The inherited panels are raster artwork from the supplied manuscript PDF, visually inspected at the review size. Editable text and individual panel geometry are available for the new panels; source artwork is required for a fully editable production figure.

| Updated panel | Evidence |
|---|---|
| e | All 3,912 screened orthologs on the two species' mean S3-core minus S1-core fitted log₂ expression contrasts. 61 audited reversals, 33 rising in mouse and 28 rising in human, zero calls in either mixed split. |
| f | All 61 reversal profiles standardized within species, on the common PT window. |
| g | Mme, Hpgd, Slc17a3 and Slc5a11 curves and position-bin observations on a per-section centered log₂ scale. |
| h | Four-gene Slc5a11/Miox/Dcxr/Aldh3b1 inositol-associated profile, ten PT bins and matched S2 window. |
| i | Adjusted position-score correlation on the same matched S2 tubules, reference and 73-gene-withheld axes, showing the opposite mouse and human directions. Samples M1/M2/H1/H2 contain 599/667/99/55 tubules. |

The original Fig. 5e in the supplied document used a linear-trend criterion on 3,943 orthologs. The audited e–g row (D-009) uses a distinct local eligibility screen and core contrast, requiring at least 0.5 log₂ magnitude in every section and agreement in label-in-core raw-count contrasts. The previous local row labelled its x and y measures as slopes even though the plotted columns are the fitted late-minus-early expression contrasts. The new assembly labels them accurately. The counts in the preserved original shape panel b and the updated e reflect distinct analyses; harmonizing b with the updated screen would require rebuilding the original shape analysis and source data, and the current review figure preserves the actual manuscript panel b. The complete Results text and legend explicitly distinguish the two screens.

See [the full human–mouse Results section and figure legend](results_fig5_draft2_complete.md), [the final evidence audit](../results/final-story-evidence-audit.md), and KB D-009–D-012, F-032–F-035, F-058–F-062. External replication of the reversal and inositol examples, the three-gene sensitivity, and the MIOX/DCXR relative RNA abundance analysis are Extended Data candidates. The two-burst transition analysis remains supplementary. The main figure uses the four tissue sections from the primary cohort.
