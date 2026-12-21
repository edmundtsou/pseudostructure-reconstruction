# Amino acid zoom and the wider transport–metabolism comparison

The proposed alternative Fig. 5e–g retains the direction-separated amino acid pathway profiles from F-118, adds a descriptive Reactome branch-level overview, and illustrates individual member genes of those same two amino acid pathways. This is a review figure for two healthy mouse kidneys and two cortical sections from one healthy human donor.

## Pathway landscape

The cached Reactome pathway hierarchy provides direct children of SLC-mediated transport, amino acid metabolism, carbohydrate metabolism, lipid metabolism and biological oxidations. Use their locally available 2022 member annotations and accepted one-to-one ortholog mappings. For a direct child absent from the cache, use the union of nearest available descendant annotations. Intersect with the original exclusive F-111 transport/metabolism gene groups and the F-117 mouse-structured eligible universe. Each point summarizes the median within-gene withheld Pearson correlation across at least five eligible genes. Branches can overlap, and the cache/hierarchy versions differ.

The five parent families contain 7, 10, 2, 7 and 2 displayed child branches, respectively. These cover 55/63 SLC transport genes, 72/91 amino acid metabolism genes, 32/46 carbohydrate, 166/168 lipid and 38/41 biological oxidation genes eligible within the respective broad parents. At the five-gene cutoff, equally weighted pathway medians are 0.74 for seven SLC branches and 0.20 for 21 metabolic branches in tubules. The analogous PT-cell medians are 0.67 and 0.13 for six and 19 branches. There is considerable heterogeneity. Hexose, neurotransmitter, amino acid and organic-anion transport have high branch medians (0.74–0.85), while inorganic anion, vitamin/nucleoside and metal transport have lower medians (0.02–0.18). At an eight-gene cutoff the tubule branch-median contrast is no longer resolved (0.18 from five transport branches vs 0.19 from 14 metabolic branches), partly because high-correlation smaller hexose and neurotransmitter pathways are dropped. Accordingly treat the landscape as a visualization of breadth and exceptions. The stronger evidence for the broad functional-class contrast is the original gene-level result F-111/F-117, including full covariate adjustment and both assay types.

The named companion plot displays each of the 28 paths with its median gene correlation, interquartile range and eligible gene count.

## Zoom into amino acid handling

The examples below belong to the exact Reactome AA transport or metabolism groups used in F-117/F-118. Select from early or late enriched mouse genes by withheld end-contrast direction. They illustrate different outcomes and are selected examples. Each has five individually gene-withheld fits in both assays.

| Gene | Role | Mouse direction | Median withheld Pearson r, tubules | PT cells | Mouse → human median withheld range |
|---|---|---|---:|---:|---:|
| SLC7A7 | Cationic amino acid efflux | Early | 0.815 | 0.76 | 4.09 → 4.10 |
| SLC3A1 | Apical dibasic amino acid uptake (rBAT subunit) | Late | 0.938 | 0.94 | 2.00 → 1.00 |
| OAT | Ornithine aminotransferase | Early | −0.877 | −0.56 | 3.54 → 2.12 |
| HPD | Tyrosine catabolism | Late | 0.163 | 0.03 | 3.98 → 0.96 |

The transport examples preserve different longitudinal shapes, whereas OAT reverses and HPD attenuates. SLC3A1 and SLC7A7 participate in renal dibasic amino acid transport ([SLC transport physiology review](https://doi.org/10.1152/physrev.00001.2024)). [OAT](https://www.ncbi.nlm.nih.gov/gene/4942) and [HPD](https://www.ncbi.nlm.nih.gov/gene/3242) encode intracellular enzymes involved in ornithine and tyrosine metabolism. The figure shows examples within the broad functional pathways, without requiring each transporter to be paired with a particular enzyme. The individual displayed profiles are centered reference log2(CPM+2) curves.

The targeted, spatial-block prediction analysis for each example uses the five individually gene-withheld axes, not the prior joint-target-withheld set. For SLC7A7 the mean of the section-level median gains is 2.56% mouse/7.09% human tubule and 1.76% mouse/3.33% human PT cells. OAT is 1.19%/0.12% in tubules and 0.83%/−0.03% in cells. HPD is 0.85%/0.19% in tubules and 0.63%/0.04% in cells. SLC3A1 has less than 1% gain in all assay/species combinations. Therefore continuous prediction information is particularly prominent for the displaced SLC7A7 profile and is limited for the other selected genes. The prior F-109 joint-target-withheld SLC7A7 result independently supports that example.

## Reproduce

```bash
python analysis/paper/spatial_compare/hvm_functional_position.py --targets Slc7a7 Slc3a1 Oat Hpd --output-dir results/paper_figures/fig5/aa_zoom
python analysis/paper/spatial_compare/hvm_functional_position.py --targets Slc7a7 Slc3a1 Oat Hpd --pt-cells --output-dir results/paper_figures/fig5/aa_zoom_cells
python analysis/paper/fig5_aa_zoom_figure.py --draft-figures "pseudonephron_supplementary_draft2 2.pdf"
```

Output files are in `results/paper_figures/fig5/transport_metabolism_story/` (full figure set, lower row and named landscape), `results/paper_figures/fig5/aa_zoom/` and `results/paper_figures/fig5/aa_zoom_cells/`. The previous Fig. 5e–g assembly is retained as another local candidate.
