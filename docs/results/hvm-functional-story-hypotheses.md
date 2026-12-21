# Functional hypotheses for the human–mouse proximal tubule comparison

December 20–21, 2026. Exploratory Figure 5 story investigation on current COAST and v4fix fits.

## Working biological question

How closely does the mouse reproduce the longitudinal organization of individual human PT functions, including transport across the epithelium and metabolism inside the epithelial cells?

The strongest new coherent example is arginine handling. A delayed transcript gradient of the basolateral cationic amino acid transporter SLC7A7 accompanies weaker gradients of the two enzymes that synthesize arginine and the neutral amino acid transporter SLC6A19. The carbon-metabolism and lysosomal examples provide distinct alternatives. The current evidence favors selective functional differences across physiological systems.

Two healthy mouse kidneys and two cortical sections from a single healthy human donor anchor every COAST comparison. RNA profiles characterize molecular specialization on a normalized shared coordinate. Direct solute flux, enzyme activity, distances along individual nephrons and biological variability among human donors remain unresolved.

## Evidence and methods

The earlier KB results F-023, F-033, F-048, F-064, F-067, F-069, F-070, F-071, F-101, F-107 and F-108 informed the follow-up. F-064 and F-067 undermine broad polarity and paralog-order generalizations. F-101 and X-025 establish PT-wide inositol reversal and the instability of the strict human central-S2 result. F-108 supplies the symmetric 15,567-ortholog screen.

We curated 22 physiological groups from transport and metabolism literature before inspecting the new group profiles. The 180 unique proposed genes include 165 shared measured orthologs, 158 detectable in at least 70% of each section's 20 common-position bins at 2 CPM, and 104 detectably structured in at least one species. The screen uses each section's pooled log₂(CPM + 2) profile in PT position 0.10–0.90. Structure requires within-species Pearson r ≥ 0.6 and group profile range ≥ 0.5 log₂. It compares amplitude, cross-species profile correlation, and the half-position between terminal-bin means for monotone profiles. The latter requires a signed per-section rank correlation ≥ 0.65, ≥ 0.75 log₂ early–late change, and one crossing per section. The stricter positional shift criterion requires all four cross-species section pairs to shift by at least 0.05 in the same direction. Individual target omission, nonmitochondrial library normalization and a three-bin moving mean provide sensitivity analyses. Group summaries describe eligible genes individually and avoid treating correlated genes as independent species replicates.

Thirty-four nominated genes were jointly withheld from integration in six new COAST reconstructions, consisting of one full offered gene pool and five independently seeded half pools. All target genes remain available for expression measurement and the established anatomical labeling machinery. The full fit aligned with reference PT position at Spearman ρ = 0.954, with 94.6% label agreement among 11,798 shared PT units. Four half fits aligned positively (ρ = 0.830–0.922), while half 0 reversed the PT axis (ρ = −0.832) and was excluded from directional interpretation. Axis orientation was evaluated against the reference before the outcome-expression analysis.

For those five interpretable fits, continuous PT position was added to a baseline with conventional segment labels, nuclear library size, mitochondrial fraction, cross-section area, bin coverage and radial tissue depth. Whole 500-µm spatial tiles were held out in five folds. The analyses use matching reference/refit labels and positional support of 0.15–0.90. The comparison is the percent reduction in held-out squared prediction error for log(1 + counts per 10,000 nuclear reads), or the mean of those log values for a group. Tile-adjusted Spearman correlations estimate residual direction. PT-assigned cell counts from the same tissue and polygon assignment checks provide an additional composition sensitivity, with cell count included in the baseline. Centroids were checked in 411, 401, 427 and 414 respective sections, with zero pixel discrepancy. Independent references are Chen microdissection (3 mice), six mature mouse samples from Census and 13 paired normal cortical human donors from Lake. Two corticomedullary donors and one medullary donor with sufficient S1/S3 annotations provide supplementary coverage sensitivity. Rat microdissected protein and pooled same-platform Cheval SAGE expression are independent cross-checks with limitations.

## 1. Arginine handling

Classic microdissected tubule experiments establish higher arginine synthesis in proximal convoluted than straight PT in rodents. ASS1 and ASL convert citrulline to arginine. The basolateral y+LAT1 transporter (SLC7A7/4F2hc) mediates efflux of cationic amino acids, including arginine. The neutral amino acid uptake protein B0AT1 (SLC6A19) is a proposed route for luminal citrulline uptake, alongside other transport routes. This physiological sequence motivates comparing uptake, synthesis and exit together. [Levillain et al. 1993](https://doi.org/10.1152/ajprenal.1993.264.6.F1038), [renal arginine synthesis review](https://pubmed.ncbi.nlm.nih.gov/21567240/), [arginine metabolism under acidosis](https://doi.org/10.1152/physiolgenomics.00160.2007), [citrulline transport review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8398474/), [Bröer 2008](https://doi.org/10.1152/physrev.00018.2006).

| Gene | Function | Joint-full range, mouse / human (log₂) | Evidence across four half fits |
|---|---|---|---|
| Slc6a19 | Neutral amino acid uptake | 6.47 / 1.25 | All four retain pronounced attenuation. |
| Ass1 | Citrulline conversion | 3.02 / 1.18 | All four retain attenuation. |
| Asl | Arginine-producing step | 3.13 / 0.39 | All four retain attenuation. |
| Slc7a7 | Basolateral cationic amino acid efflux | 3.96 / 3.47 | All four retain the later human half-position. |

SLC7A7 provides the clearest continuous location result. The reference half-position is 0.361 versus 0.701 (mouse versus human), and the joint-full half-position is 0.365 versus 0.656. Across all five interpretable joint fits the shift ranges from +0.289 to +0.320 and agrees across all four section pairings. The independent individual-gene-omission refits give +0.285 to +0.383. Censoring mouse late S3 to the human labeled fraction (19.38%) leaves shifts of +0.32 on the fixed axis and +0.26 on the reranked axis. Restricting both groups to 0.10–0.72 retains strong attenuation of the uptake and synthesis genes. The same-tissue PT-cell profiles retain a later SLC7A7 half-position in each of three interpretable strictly monotone fits. Two cell profiles fail the single-crossing/monotonicity criterion. The conditional expression gain remains positive in all five joint fits in all four sections.

| Endpoint | Mouse 1 | Mouse 2 | Human 1 | Human 2 |
|---|---:|---:|---:|---:|
| SLC7A7 tubule held-out gain (%) | 1.60 | 2.21 | 5.31 | 10.44 |
| SLC7A7 PT-cell held-out gain (%) | 1.48 | 1.62 | 3.35 | 5.35 |
| ASS1/ASL score, tubules (%) | 7.77 | 9.84 | 0.53 | 0.23 |
| ASS1/ASL score, PT cells (%) | 4.01 | 5.72 | −0.02 | −0.03 |

Values are median gains across five correctly oriented joint fits. The two-enzyme score provides strong position information in mouse. The human PT-cell synthesis score contributes little after labels and covariates. A four-gene handling score retains weaker but positive median gains in human (3.62/6.96% tubules and 1.78/3.47% PT cells), with some negative individual fits.

The external donor-level mean S3–S1 log₂ contrast across the four genes has median −4.72 in Chen, −3.88 in Census and −0.94 in normal cortical Lake donors. Every human cortical donor has a less negative contrast than every mouse donor in both references. Two additional corticomedullary donors have mean contrasts −1.65 and −0.97, and the single evaluable medullary donor has −1.72. ASS1 and ASL protein is higher in rat S1 than S3. Cheval pooled SAGE ASS1 alone has a stronger human S3–S1 drop, a conflicting result in a different same-platform assay. Human SLC7A7 itself falls more sharply in the supplementary corticomedullary/medullary profiles than in the 13 cortical donors. Therefore, distinguish the cortical continuous shift from a general claim about the full-length human PT.

**Interpretation.** The expression profiles indicate weaker longitudinal zonation and a later relative decline of arginine-handling machinery in the human cortical PT. The synthesis component is much less positionally restricted, while SLC7A7 declines later. This is a cohesive transport-and-metabolism example with independent segment-level support and continuous predictive evidence. The specific contribution of each uptake/exit route and any change in arginine production require functional measurements.

## 2. Selective rearrangement of carbon metabolism

The metabolic literature establishes distinct PT uses of fatty acids, lactate, glutamine, ketones and glucose precursors. Pyruvate carboxylase (PCX) and PCK1 participate in gluconeogenesis, MPC1/2 mediate mitochondrial pyruvate entry, and PDK4 regulates pyruvate dehydrogenase. PCK1 perturbations in mouse show broader effects on mitochondrial and organic acid homeostasis. These relationships motivate inspecting carbon-metabolism regulators together while retaining enzyme-specific interpretation. [Renal metabolism and hypertension](https://doi.org/10.1038/s41467-021-21301-5), [mouse axial metabolic imaging](https://pmc.ncbi.nlm.nih.gov/articles/PMC6336998/), [renal gluconeogenesis review](https://academic.oup.com/ckj/article/16/8/1249/7077560), [PCK1 perturbation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10202477/), [tubular MPC disruption](https://www.sciencedirect.com/science/article/pii/S2212877823001837).

- PCK1 and PCX have opposite early–late directions in all five joint tubule fits. PCK1 retains the same interaction after PT-cell restriction, while PCX loses its opposite human direction in two cell fits. The two-gene score predicts expression beyond labels with median gains of 1.70/2.64% in human tubules and 1.54/1.54% in PT cells. Mouse PCK1 peaks in early/middle PT and its net S1–S3 direction varies in external mouse references. Human PCK1 increases in all 13 cortical donors.
- PDK4 has reversed whole-profile correlations of −0.76 to −0.85 across the joint tubule fits and −0.70 to −0.83 in PT cells. All 3 Chen and all 6 Census mice show positive S3–S1 PDK4 contrasts and all 13 Lake cortical human donors show negative contrasts. The two corticomedullary and one medullary donors also show negative contrasts. Median conditional gains in human are 11.95/9.18% tubule and 7.21/6.84% cell (5/5 positive in every human case). Mouse conditional gains are near zero. F-048 identifies dietary, ischemic and hormonal sensitivity of PDK4, which remains a potential source of the observed difference.
- MPC1 has stronger human gradients in all five joint tubule and cell fits. In the joint-full tubule fit its ranges are 0.49 versus 2.00 log₂, with mean donor segment contrasts near zero in mouse and +0.98 in human. Gains in human PT cells are 0.13/1.15%, with one failed gain in the first section. MPC2 lacks this strong effect.
- OXCT1 has a stronger late human profile in all five tubule fits, yet prediction gain beyond labels is generally absent in the human sections. This is segment-associated supporting evidence.

**Interpretation.** These data support selective differences in the longitudinal patterns of enzymes that regulate mitochondrial carbon handling. PDK4 provides the strongest individual result and PCK1/MPC1 offer related examples. Gene expression has multiple biochemical interpretations because gluconeogenic and oxidative routes share substrates, PDK4 activity is regulated and only one subunit of MPC changes strongly. These data leave the relative pathway flux unresolved.

## 3. Lysosomal protein and lipid processing

Mouse functional intravital studies distinguish protein uptake and processing in early PT from distinct lysosomal lipid handling in S2. The 2026 study shows lysosomal compartment-specific functions and higher lysosomal acid lipase protein in OAT1-positive S2 cells. This suggested a contrast between the LIPA and cathepsin B transcript profiles. [Endocytosis imaging](https://pmc.ncbi.nlm.nih.gov/articles/PMC6218873/), [protein processing](https://doi.org/10.1038/s41467-022-33469-5), [lysosomal dynamics](https://doi.org/10.1038/s41467-026-70306-5).

LIPA has a strong early-to-late decline in the mouse tubule RNA data and a much weaker human gradient, surviving late-position censoring and all five joint-fit terminal contrasts. CTSB declines in both species, with median human position gains of 3.14/9.50% tubule and 2.31/5.31% PT-cell. The signed difference of the two log-transcript values has opposing adjusted directions in mouse and human and median human gains of 1.07/6.18% tubule and 0.99/3.61% PT-cell (5/5 positive in both human sections). In all Chen and Census mouse samples the difference in the S3–S1 log₂ contrast of LIPA and CTSB is negative, with medians −6.22 and −5.18. The Lake cortical median is +0.64 and both mouse references' donor-pair interaction directions agree for all 13 human donors. The human C-M/M values remain substantially higher than mouse. CTSB's S3–S1 contrast in the external cortical human donors is individually weaker than in mouse, tempering the claim of a stronger human CTSB gradient. The joint LIPA–CTSB contrast is externally supported. The endocytic receptor set and most endosome/acidification genes show little coherent positional change. The published S2 lysosomal protein localization and our cross-species RNA measurement concern different molecular readouts. A functional protein-to-lipid degradation switch remains unestablished in humans.

**Interpretation.** Lysosomal processing is an interesting second biological system, especially given the recent axial imaging study. The result is centered on two genes, and the protein-level evidence concerns mouse lysosomal behavior. It is a supporting candidate at present.

## 4. Broader hypotheses that require qualification

- The 10 detectable curated sodium-dependent nutrient uptake genes show median across-species profile r = 0.79. Five retain conserved shape by the strict gene-omission check. The corresponding basolateral nutrient gene set has median r = 0.89 and five of six structured genes retain conserved shape. Only SLC7A7 satisfies the stringent single-gene half-position shift criterion across the tested role classes, although the pre-existing SGLT2/SGLT1 crossover remains sound (F-070). The data support selective systems and preserved patterns. The proposed class-wide distal displacement of all apical nutrient carriers remains unsupported by the strict symmetric test.
- Peroxisomal FAO has a median human/mouse range of 0.46 over seven structured detected candidates (0.37 using the moving average). ACOX2, EHHADH and ACAA1A retain strong attenuation in the gene-omission check. The targeted three-gene score improves held-out prediction in both mice, while human PT-cell gains cluster near zero. For mitochondrial FAO the corresponding raw range ratio is 1.21 and the smoothed ratio is 0.75 among 13 structured genes. F-069's 25 strongly flattened FAO members came from a mouse-amplitude-filtered fitting universe. The current unfiltered biochemical sets give heterogeneous amplitude results and external support for specific enzymes. EHHADH also has sex-dependent expression/function in mice and pathogenic mistargeting in human Fanconi syndrome. [EHHADH study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8513500/), [human Fanconi syndrome](https://doi.org/10.1056/NEJMoa1307581).
- PAT2/B0AT3 remains a strong distinct literature-led transporter usage result (F-099 and the prior literature-hypothesis report), with clear continuous human information and direct physiological precedent. Its RNA fraction reflects transporter expression. Differences in protein functionality and assay detection complicate inference about activity. It fits an amino acid handling narrative alongside the arginine example.
- The inositol score again retains opposite full-PT gradients and 5/5 positive gains in all sections after joint withholding. The strict S2 placement remains unstable. A small positive gradient in human S1 is reproducible on these five fits (median 1.10/0.41% gain tubules, 0.44/0.32% PT cells). A prior joint-target pool gives some negative gains in the same section, so this is a modest supporting observation.

## Working manuscript direction

The strongest coherent working direction is conserved longitudinal PT organization with selective differences in the deployment of nutrient-handling systems. Retain the global shape and amplitude evidence and the established glucose switch. Investigate the arginine uptake–synthesis–exit sequence as the leading candidate for a deeper mechanistic example. The carbon-metabolism and lysosomal contrasts can support the wider result as alternative or Extended Data candidates. A dedicated transporter-balance example remains an equally defensible alternative for the final main row if the user prioritizes established human–mouse transporter physiology. The figure and Results story remain open.

## Reproduction

Run the following from the repository using the kidney-pseudospace environment. Outputs remain under the ignored results tree.

```bash
python analysis/paper/spatial_compare/hvm_functional_hypotheses.py
python analysis/paper/spatial_compare/hvm_functional_position.py
python analysis/paper/spatial_compare/hvm_functional_position.py --pt-cells
python analysis/paper/spatial_compare/hvm_functional_position.py --fit joint_full
for seed in 0 1 2 3 4; do
  python analysis/paper/spatial_compare/hvm_functional_position.py --fit joint_half_$seed
done
python analysis/paper/spatial_compare/hvm_functional_position.py --joint
python analysis/paper/spatial_compare/hvm_functional_position.py --joint --pt-cells
```

Primary evidence is in `results/paper_figures/fig5/functional_hypotheses/`, including module and gene summaries, coverage sensitivity, joint-axis quality, target-position audits and PT-cell audits, and independent donor-level contrasts. The diagnostic candidate profile grid uses the primary reference profiles, centered separately within each section.
