# Human–mouse PT inositol-associated programme

**Exploratory candidate for Fig. 5** (2026-12-18). The 61-gene reversal row identifies broad axial changes that segment labels could also recover. This analysis asks whether a biologically related set of reversals persists *inside* a comparable fine segment. Four genes were nominated from the existing reversal screen, so the discovery is post hoc. The new evidence is the matched S2 interior, a current target-withheld COAST refit, and independently paired mouse and human external samples.

## Result

The four-gene expression programme comprises *Slc5a11* (SMIT2, sodium-coupled myo-inositol uptake), *Miox* (myo-inositol oxidation), *Dcxr* (L-xylulose reductase) and *Aldh3b1* (aldehyde metabolism). The first two genes motivate the inositol interpretation. DCXR participates in downstream glucuronate/xylulose metabolism, and ALDH3B1 is a broader metabolic associate. These RNA measurements cannot establish transport, substrate concentrations, metabolic flux, or a causal tonicity mechanism. See [SMIT2 transport mechanism](https://doi.org/10.1152/ajpcell.00054.2014), [DCXR enzymatic role](https://www.uniprot.org/uniprotkb/Q7Z4W1) and [MIOX enzymatic activity and regulation](https://pubmed.ncbi.nlm.nih.gov/15778219/).

The 2026-12-14 COAST HVM QC units were matched to the new reconstruction excluding 73 genes (all 61 audited reversals plus available prespecified controls) from both integration feature pools. Segment calls and orientation use the existing COAST rules. This is a feature-withholding sensitivity test, conditional on that pipeline. Both fits have the correct segment order, with section-specific rank correlations 0.938–0.990 on the 11,657 shared PT units. Recomputed centroids of 1,653 QC polygons have a maximum deviation of zero pixels from the four expected source segmentations, including mouse v4fix. Both human sections are healthy cortex from one donor.

Equal-width bins in common mouse-reference quantile space [0.15, 0.90] contain at least 54 units per section on the reference and 64 on the withheld axis. Each gene rate is log2(nuclear CPM + 0.5), and the module profile is the arithmetic mean of the four gene log-rates, centered within each section across the bins. All four gene slopes decrease in both mice and increase in both human sections on both fits. The mean module slopes (log2 units per full quantile span) are:

| COAST fit | Mouse 1 | Mouse 2 | Human section 1 | Human section 2 |
|---|---:|---:|---:|---:|
| Reference | -2.78 | -3.29 | 2.35 | 2.41 |
| 73 genes excluded | -2.83 | -3.27 | 2.62 | 2.36 |

The human direction also persists in the lower-mitochondrial-half profiles, with all ten bins represented. Low-mitochondrial mouse profiles lack one supported bin and are not assigned full-window slopes. Nuclear-library normalization is used throughout.

## Continuous information within S2

Require the same COAST PT-S2 label on the reference and withheld fits, and require **both** coordinates to be in [0.38, 0.64]. This interval lies within the central overlapping label support of both species. There are 599 and 667 mouse, and 99 and 55 human S2 tubules (67, 65, 56 and 41 spatial tiles of 1,000 pixels, respectively). Each fit uses exactly these identities. Coordinates are mouse-PT quantiles on shared PT units. Covariates are nuclear library size, mitochondrial fraction, polygon area, bin coverage and a cubic distance-from-outer-hull depth proxy. The per-unit programme score is the mean of log1p(nuclear CP10k) of the four genes. Rank correlations are computed after residualization of position and score on those covariates. Whole spatial tiles are assigned to five folds. The fraction of held-out squared error removed by adding linear position measures the incremental predictive value over the same covariate (and fixed S2 label) baseline.

| Fit | Quantity | Mouse 1 | Mouse 2 | Human section 1 | Human section 2 |
|---|---|---:|---:|---:|---:|
| Reference | Adjusted rho | -0.249 | -0.261 | 0.283 | 0.187 |
| Withheld | Adjusted rho | -0.226 | -0.231 | 0.236 | 0.293 |
| Reference | Held-out error reduction | 6.1% | 5.6% | 8.1% | 5.0% |
| Withheld | Held-out error reduction | 5.4% | 4.3% | 5.9% | 17.5% |

The gain is within-section and conditional on the reconstructed coordinates, which used the QC units together. It is neither an independent-donor prediction test nor a generalization estimate for an unseen tissue. A coarse S2 label provides no variation inside this set. The corresponding S1 and S3 matched-range analyses are weaker and do not yield the same reproducible four-section interaction on both fits. Thus the continuous evidence is localized to S2.

Individual contributions differ. In S2, mouse *Miox* has the largest negative association. Removing *Miox* leaves the mouse programme gradient negative but much weaker (reference -0.09/-0.07, withheld -0.08/-0.06). Removing *Dcxr* gives one small negative human reference gradient. The four-gene aggregate is the most consistent summary, and it is inappropriate to claim that every member has a strong independently replicated within-S2 gradient. The full PT result is supported individually by all four.

## Direct comparison with discrete clustering and alternative programmes

All 61 audited reversal genes have opposing S3-minus-S1 pseudobulk signs in both mice and both human sections when only the fine segment labels are used (48 also exceed 0.5 log2 and 11 exceed 1 log2 in every section). Thus the direction reversal count alone is fully recoverable with discrete segment calls. Across PT [0.15, 0.90], after fine-label and technical adjustment, eight genes retain opposite partial correlations of at least 0.05 in every section and on both fits, with positive spatial-tile-held-out prediction gain in all eight section/fit combinations (*Ugt3a1, Mme, Slc17a3, Fuca2, Acmsd, Miox, Dcxr, Kif12*). At 0.10 only *Mme* and *Miox* remain, and at 0.15 only *Mme* remains. No individual reversal gene meets the 0.05-plus-positive-gain criteria inside the identical S2 subset. The inositol-associated aggregate meets the more stringent criterion of |rho| >= 0.18 in every section and fit. Its raw-count early-to-late contrast (windows [0.38, 0.50) and [0.52, 0.64)) has the expected signs in all four sections: reference -0.18/-0.26/+0.49/+0.29 log2, withheld -0.11/-0.25/+0.24/+0.51 log2.

To put the post-hoc module in context, enumerate every four-gene subset of the 28 mouse-down/human-up reversal genes. All 20,475 sets use the same matched S2 units, target-withheld axis, covariates and scoring. Rank by the weakest direction-adjusted partial rho across the four sections and two axes. The inositol-associated group ranks **9th of 20,475** (minimum signed rho 0.187; minimum held-out gain 4.3%). Only 218 combinations preserve the expected direction and positive held-out gain in every section/fit. Most of the top combinations share *Miox* and *Dcxr*, so this is context for the chosen biological group, with dependent subsets and post-hoc selection. It is not a calibrated enrichment p-value.

Alternative S2 discovery searches use the same 1,420 tubules. A count-screen across single genes and ratios in the pre-existing transporter family catalog required at least 25 raw reads and 15% detection in each early and late window of all four sections, an interaction of at least 1 log2 in each of the four cross-species comparisons and a bulk difference of at most 0.5 log2. The reference/withheld screens admitted 235/205 individual genes and 13/11 family ratios; zero passed the joint hidden-interaction criterion. The small human S2 sample limits sensitivity. A curated pathway-score screen using 4,269 measured genes (>=10% detection in each section), 1,156 covered sets of 5–100 eligible genes, and equal-weight within-section standardized member scores found no set with minimum opposite rho >=0.10 and positive held-out gain on both fits. KEGG inositol phosphate metabolism ranked first by the weakest opposite rho (0.078) but had negative minimum prediction gain. These tests do not nominate a stronger alternative on the current common S2 support.

## External directional validation

Raw nuclear-count pseudobulks in the normal, cortex-only subset of Lake et al. (2023) are contrasted S3 minus S1 within each donor, requiring at least 30 nuclei of each label. Of 13 donors, S3 expression exceeds S1 in 13/13 *SLC5A11*, 12/13 *MIOX*, 12/13 *DCXR* and 11/13 *ALDH3B1*. Three are normal tissue from tumor-nephrectomy donors, and excluding them leaves 10/10, 9/10, 9/10 and 8/10 positive contrasts, respectively. The mean of the four gene contrasts is positive in all 13 donors. Source: [Lake et al., Nature (2023)](https://doi.org/10.1038/s41586-023-05769-3).

In independent male mouse microdissections, technical subsamples were averaged within each animal and contrasts computed on log2(TPM + 0.5). All four genes decrease from S1 to S3 in each of three mice. Independent sex-specific mean TPM tabulations also have all four directions negative in male and female mouse PT. Sources: [Chen et al. 2021, GSE150338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150338), [Chen et al. 2023, GSE212213](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212213). These discrete external labels validate the full-PT direction; the external assays do not resolve the within-S2 continuous effect. The prior rat microdissection disagreement prevents a general rodent-versus-human statement.

Other tonicity-associated orthologs are present in the QC matrix: *Slc5a3*, *Slc6a12*, *Nfat5*, *Slc14a1*, *Slc14a2*. *Akr1b1* and *Akr1b3* are absent. *Slc5a3*, *Slc6a12*, *Nfat5* have predominantly positive slopes in both species (with mouse *Slc6a12* detected in <1% of units). Urea-transporter genes have low detection in at least one species and their apparent reversals are unstable to axis withholding. These checks do not support a broad osmotic-response reversal. *Slc5a2*, *Slc5a12*, *Slc6a6* and *Impa1* provide additional specificity checks in the exported tables.

## Independent within-S2 molecular proxy

A separate validation uses the public Lake human nuclei and the adult mouse nuclei from Chen et al. (2025), accessed through the Census subset used by notebook 45. For each species separately, leave out one donor/animal at a time. Among other donors with at least 30 S1 and 30 S3 nuclei, select 50 early and 50 late genes from the shared ortholog space using donor-balanced mean log-expression differences and at least 75% sign agreement, excluding all 73 targets withheld from COAST. Fit a regularized logistic S1/S3 classifier with equal donor-by-label weight. Its continuous decision score is applied to the held-out donor's S2 nuclei (minimum 50), which were never used to train the classifier. Nuclear-library size and mitochondrial fraction are adjusted in the held-out correlation of score with the four-gene expression programme. Mouse normalization is over the available shared-ortholog count panel. The score is an independently learned molecular proxy for early-to-late identity; the source labels and reference markers may carry that identity, and physical tubule position was not measured in these nuclei.

The classifier distinguishes held-out S1 and S3 nuclei with AUC 0.982–1.000. All six mature mice (three male and three female, 330–791 S2 nuclei per mouse) have negative adjusted correlations (-0.212 to -0.027), while all eight eligible human donors (59–780 S2 nuclei) have positive correlations (0.005 to 0.422). The mean log2 CPM contrast across the four genes between the latest and earliest score thirds is negative in six of six mice and positive in seven of eight human donors. The human donor set includes three tumor-nephrectomy normal-tissue donors; excluding them preserves the correlation direction in all five remaining donors, with four of five positive raw count contrasts. These concordances are an independent molecular-assay check of within-label covariation, with some near-zero effects. The one-donor spatial cohort remains the direct source of continuous reconstructed spatial evidence. Source: [Chen et al., Nature Genetics (2025)](https://doi.org/10.1038/s41588-025-02161-x) and the Lake atlas above.

## Reproduction and figures

Run from the repository with the analysis environment active.

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python analysis/paper/fig5_hvm_inositol_audit.py
python analysis/paper/fig5_hvm_inositol_external.py
python analysis/paper/fig5_hvm_external_position.py
python analysis/paper/fig5_hvm_ratio_screen.py
python analysis/paper/fig5_hvm_pathway_screen.py
python analysis/paper/fig5_hvm_module_specificity.py
python analysis/paper/fig5_hvm_inositol_candidate.py
python analysis/paper/fig5_hvm_discrete_audit_figure.py
```

The refit is fingerprinted against the reference and QC input files and the reversal list. All scripts accept `--results-root`; the first two and the external-position script accept `--data-root`. The figure source accepts `--audit-layout` when the layout auditor is on `PYTHONPATH`. Files are written to `results/paper_figures/fig5/inositol_candidate/`; the ratio and pathway searches write to `results/paper_figures/fig5/hvm_alternatives/`.

- `fig5_hvm_inositol_candidate.pdf` provides module trajectories, exact matched-S2 robustness and independent within-S2 molecular proxy correlations. Dashed lines are the second section or mouse in each species; shaded area is the common S2 interior. The external panel shows individual biological correlations and species medians.
- `fig5_hvm_inositol_members.pdf` provides all four individual target-withheld gene profiles.
- `fig5_hvm_inositol_external.pdf` shows independent labelled-segment contrasts for each member and the matched-S2 marker-score third contrasts.
- `fig5_hvm_discrete_audit.pdf` compares label-only and continuous calls, held-out position gain for the module, and the exhaustive four-gene selection context.
- `profiles.csv`, `slopes.csv`, `conditional_gradients.csv`, `matched_windows.csv`, `detection.csv`, `audit_summary.json` and the external contrast CSVs are the underlying measurements. The module and leave-one-gene-out results are in `conditional_gradients.csv`.

This is a candidate interpretation of the human–mouse results. The primary spatial cohort has only two mice and one human donor. The external studies support directional zonation across labeled segments and molecular variation within S2; the spatial sections support a continuous within-S2 effect on the reconstructed axis. These are descriptive cross-species findings. All files containing private data are generated locally outside the Git index.
