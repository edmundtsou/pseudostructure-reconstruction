# Audit of the recent healthy mouse–human PT story

December 21, 2026. Current COAST / v4fix, two control mouse kidneys and two cortical sections from one healthy human donor. This audit revisits F-113–F-115 and L-028 using their saved COAST fits, underlying annotations, and the independent segment profiles. The cross-species figure remains provisional.

## Story decision

The primary finding remains preferential conservation of the longitudinal organization of solute transport, especially amino acid transport, with selective redistribution of intracellular metabolic expression. Strongly favorable new evidence is the attenuation of the metabolic regulators PPARA and PPARGC1A along the human cortical PT, including in independent segment-level data. Curated HNF1 targets independently support the transport/epithelial organization side of the hypothesis. The data motivate an interpretation involving differential spatial regulation of transport and metabolism. TF RNA, target membership, and positional RNA profiles cannot establish biochemical activity, directed regulatory edges, or nutrient flux.

The proposed main row should keep the functional-class comparison and paired examples within the same nutrient pathways. A small extension showing PPARA/PPARGC1A and the HNF1 target-conservation contrast would connect these biological observations to a candidate regulatory explanation. It can occupy Extended Data if the current row is already full. Retain the continuous-coordinate prediction comparison, with explicit attention to spatial structure beyond S1–S3. PDK4 provides a focused connection to the preceding mouse IRI figure. Broad injury/healthy species equivalence has insufficient support.

## 1. F-113: scope of the transport difference and correction to shifted examples

The primary F-111 numbers reproduce. All models below use the original full covariate set (mean expression, detection, anchor amplitude, reproducibility and direction, PT enrichment and probe coverage). Stable retention is defined by at least four eligible gene-withheld reconstructions and conservation in at least 80% of them. Gene-level HC3 intervals describe uncertainty across genes within this cohort.

| Comparison (exclusive groups, mouse anchored) | Tubule retention | Tubule adjusted pp (95% interval) | PT-cell retention | PT-cell adjusted pp (95% interval) |
|---|---|---:|---|---:|
| Reactome SLC vs metabolism | 21/63 vs 24/320 | +17.3 (6.3, 28.4) | 16/57 vs 13/251 | +14.3 (2.5, 26.2) |
| Reactome AA transport vs AA metabolism | 9/13 vs 9/92 | +51.0 (20.9, 81.1) | 8/12 vs 5/80 | +55.5 (21.9, 89.1) |
| Exclude respective Reactome AA categories (F-113) | 12/51 vs 15/229 | +10.0 (−0.8, 20.8) | 8/46 vs 8/172 | +5.5 (−5.4, 16.4) |
| Exclude union of Reactome and QuickGO AA categories from both groups | 11/48 vs 12/223 | +11.6 (0.8, 22.4) | 8/43 vs 6/166 | +9.3 (−1.7, 20.2) |

The broad non-AA contrast is weaker than the amino acid contrast. The original F-113 prototype used seven adjustment covariates in its non-AA row while its legend described eleven. The row now uses the full model. The union exclusion is a sensitivity analysis and should be cited alongside the original Reactome-only definition if the manuscript stresses generality. Wide membrane-compartment and polarity intervals leave several effect sizes plausible.

The F-113 half-position counts mistakenly included `nonmito` (a normalization sensitivity using a different library denominator). Each gene has five true half-withheld fits. Half-position requires detectable, reproducibly graded, common monotone profiles in all sections.

| Gene | Median human-minus-mouse half-position | Evaluable / truly withheld | All four cross-section pair shifts ≥0.05 in same direction |
|---|---:|---:|---:|
| SLC7A7 | +0.308 | 5/5 | 5/5 |
| SLC6A18 | +0.249 | 3/5 | 3/3 evaluable |
| SLC5A2 | +0.222 | 3/5 | 3/3 evaluable |
| SLC22A8 | +0.022 | 5/5 | 0/5 |
| SLC4A4 | +0.016 | 3/5 | 1/3 evaluable |

SLC7A7 is the strongest of these timing examples. The SLC6A18 and SLC5A2 evidence is suggestive, with too few evaluable fits for the previously defined four-fit robust shift call. The comparison illustrates selective timing. The figure now excludes the normalization control and displays evaluable/total fits. Five joint-target-withheld fits for SLC7A7, PDK4, SLC22A8 and PCK1 also support additional prediction information from position (F-110). These refits are sensitivity checks on the same biological material.

## 2. F-114: upstream RNA gradients and paired transport/metabolism profiles

The PPARA/PPARGC1A result replicates across all five gene-withheld fits in both assays (mouse amplitude greater than human in 5/5 for each gene and assay).

| Gene | Tubule range mouse → human, median withheld (log2 CPM+2) | PT-cell range mouse → human, median withheld | Chen mouse median S3−S1 | Census mature mouse median S3−S1 | Lake cortical human median S3−S1 |
|---|---:|---:|---:|---:|---:|
| PPARA | 1.59 → 0.44 | 1.65 → 0.61 | −1.80 | −1.97 | −0.09 |
| PPARGC1A | 2.30 → 0.88 | 2.19 → 1.01 | −3.78 | −2.43 | −0.36 |
| PDK4 | | | +0.29 | +2.62 | −1.85 |
| GATM | | | −11.15 | −6.19 | +0.50 |
| ASS1 | | | −2.42 | −2.44 | −0.90 |
| ASL | | | −3.00 | −3.12 | +0.04 |

All six mature Census mice (three female, three male) have negative S3−S1 contrasts for both regulatory transcripts. External values summarize 3 Chen mice, 6 Census mice, and 10 Lake normal cortical donors using log2(TPM/CPM+2) end differences within each donor, reducing the influence of cross-assay expression scales. PDK4 has opposite end-contrast signs in each of the 9 mouse and 10 human donors in this cache. GATM illustrates amplitude/shape distinctions: its mouse gradient greatly exceeds the human gradient externally, while GATM still passes the binary COAST retention criterion in tubules and PT cells.

The retained tubule positional correlations for selected epithelial factors also reproduce on withheld axes (median r for TFCP2L1 +0.89, PAX8 +0.86, HNF1B +0.80). HNF1A has weak positional correlation (median r −0.09) and HNF4A has a weak longitudinal amplitude in both species despite high mean RNA. Consequently conservation of HNF1A target profiles and conservation of the HNF1A transcript profile are distinct observations.

The eight selected functional partner correlations reproduce on the reference coordinate. Examples include SLC6A19–SLC7A7 (mouse +0.960, human +0.988) and SLC5A2–SLC2A2 (+0.931, +0.768), with SLC5A2–PDK4 changing from −0.892 to +0.878 and SLC5A2–PCK1 from +0.572 to −0.889. The apparent human inverse ASL–SLC6A19 and ASL–SLC7A7 correlations vary in sign between the two sections. These are correlations of positional profiles, so the strong values can follow directly from shared gradient directions. They make the pathway examples intuitive, with limited additional evidence of regulatory coupling. The selected pairs lack a matched null and a joint-target-withholding check for all members.

The exact F-114 Mendelian transporter/metabolic gene lists were not deposited. As a transparent check, the disease examples from the existing [PanelApp review](../research/disease-genetics-along-pt.md) include fourteen nominated transport-related genes, ten eligible in mouse, eight retained (SLC2A2, SLC4A4, SLC5A2, SLC22A12, SLC3A1, SLC7A9, SLC6A19 and SLC34A3). This differs from the previous 9/11 count and lacks a frozen disease-gene universe. GATM retains, while FAH and EHHADH fail retention. LRP2, CUBN and CLCN5 all fail the tubule criterion. These interesting examples belong in supporting material until a reproducibly curated disease classification is available.

Independent Census donor metadata verified the 3F/3M groups. Restricting to genes with finite profiles across sexes and excluding genes with an absolute group-mean difference ≥1 log2(CPM+2) in any S1/S2/S3 segment retained the direction of the main contrasts. Tubules retain SLC 12/42 vs metabolism 16/227 (full-adjusted +14.1 pp, 0.2 to 27.9) and AA transport 6/8 vs metabolism 6/68 (+53.8 pp, 10.2 to 97.3). PT-cell AA retention is 6/8 vs 3/59 (+59.0 pp, 14.1 to 103.8, an unbounded LPM interval). This criterion excludes genes with localized sex differences as well as whole-PT differences. It addresses measured mouse sex differences. Human sex and other donor effects remain unresolved.

## 3. F-115: regulator target conservation, coding constraint, and injury

The CollecTRI scan uses deduplicated TF–target pairs from the local human annotation mapped through accepted one-to-one orthologs. Of 58 TFs with at least 25 eligible targets, HNF1A has the highest retention fraction (11/33, 33.3% vs 112/1768, 6.3% background). The one-sided Fisher gene-level BH q is 0.00014. HNF1B has 8/17 (47.1%) but lies below the minimum set size. The counts differ slightly from F-115 because its mapping/filtering provenance was absent. The PT-cell cache comprises a function-selected 387 eligible genes and supports targeted comparisons only.

| Exclusive HNF1A/B vs PPARA target classes | Tubule retention | Tubule adjusted pp (95% interval) | PT-cell retention | PT-cell adjusted pp (95% interval) |
|---|---|---:|---|---:|
| All | 12/33 vs 7/76 | +19.5 (3.4, 35.6) | 8/15 vs 2/37 | +26.8 (4.4, 49.2) |
| Remove SLC genes | 7/27 vs 6/73 | +16.5 (−0.1, 33.1) | 4/9 vs 1/33 | +27.0 (1.1, 52.8) |
| Remove SLC and COAST protected marker genes | 6/25 vs 6/68 | +13.1 (−5.3, 31.5) | 4/9 vs 1/29 | +25.2 (−0.7, 51.1) |
| Restrict to PT-enriched genes in both species | 9/20 vs 7/37 | +10.4 (−16.8, 37.5) | 8/13 vs 2/24 | +35.7 (1.6, 69.9) |

The target-class separation is a promising new layer, with weakly resolved independence from markers and transporter genes. These curated human target sets are tissue-agnostic and partly overlap. The analysis selects by target membership, ignores edge sign and measures conservation of target expression profiles. Direct TF activity and causation require additional evidence. HNF1A recognizes metabolic genes too. HNF1B has experimentally been shown to regulate PPARGC1A directly. Accordingly the hypothesis concerns preferential conservation of regulatory target groups within an interconnected network.

For gnomAD v4.1 MANE Select coding intolerance, 1701/1768 eligible tubule genes have finite LOEUF and missense observed/expected ratio. Correlations with binary retention are +0.052 and +0.037. Adding both to full covariates preserves SLC vs metabolic contrasts of +17.7 (6.0, 29.5) pp tubule and +14.6 (1.9, 27.2) pp PT cell. AA contrasts are +51.8 (21.8, 81.9) and +57.0 (24.3, 89.7) pp. The earlier estimates were larger than those recovered with the full covariate set. This controls an aspect of human coding-variant tolerance and is distinct from testing cross-species noncoding regulatory constraint.

The Fig. 6 screen log2 bulk expression summaries exactly reproduce the raw down/stable/up counts. Retention is 53/453 (11.7%) for downregulated genes (≤−0.5), 35/849 (4.1%) for stable genes, and 23/414 (5.6%) for upregulated genes (≥0.5). After full adjustment the down-vs-stable difference is +1.9 pp (−1.4, 5.1) in tubules and −0.5 pp (−6.3, 5.3) in PT cells. Within downregulated genes, SLC vs metabolism is 11/24 vs 18/139, adjusted +18.0 pp (−1.1, 37.1). PT cells retain 7/24 vs 9/127, adjusted +8.1 pp (−10.4, 26.7). Thus the broad association adds limited independent support for a shared mechanism. PDK4 remains a particularly good gene-level bridge with mouse IRI log2 change +2.583 and an opposing healthy cross-species longitudinal profile (r=−0.92). ASS1 −1.965, GATM −1.383, ASL −0.869 illustrate injury-sensitive metabolic genes. Healthy human metabolic expression is a species/cortical observation, and the mouse injury contrast is a separate experiment.

## 4. Literature interpretation and novelty

Cheval et al. studied orthologous expression in whole-nephron microdissections and reported extensive species divergence ([PLoS ONE, 2012](https://doi.org/10.1371/journal.pone.0046876)). Our comparison specifically asks whether functions differ in their conservation of longitudinal organization within the PT. The bounded literature check did not establish a priority claim, and the assertion in L-028 that textbooks universally describe conserved PDK4 S3 enrichment could not be substantiated. Species-specific transporter localization is also documented, for example [Breljak et al., 2016](https://doi.org/10.1152/ajprenal.00113.2016). The strongest novelty claim concerns the continuous comparative analysis and its functional-class contrast.

Müller-Dott et al. describe the CollecTRI curated network and its use for TF activity inference ([Nucleic Acids Research, 2023](https://pubmed.ncbi.nlm.nih.gov/37843125/)). Perturbation studies establish mechanistic plausibility for HNF1 in PT function, including [HNF1A control of anionic transporters](https://pubmed.ncbi.nlm.nih.gov/12367519/), [HNF1A regulation of SLC51B in human PT cells](https://www.nature.com/articles/s41419-023-05827-8), and [HNF1B regulation of mitochondrial respiration/PPARGC1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC5661272/). The last paper specifically argues against treating HNF and PPAR/PGC1 networks as biologically independent. These papers support an experimentally testable regulatory hypothesis arising from the comparative data.

## Reproduce

From the project root in the kidney-pseudospace environment:

```bash
python analysis/paper/spatial_compare/hvm_recent_story_audit.py
python analysis/paper/fig5_transport_metabolism_row.py
```

The audit writes gene-level contrasts, the CollecTRI scan, selected gene/axis and disease examples, reference pair profiles and external donor contrasts to `results/paper_figures/fig5/recent_story_audit/`. The revised prototype is in `results/paper_figures/fig5/transport_metabolism_story/`. Private data and case-level results remain local.
