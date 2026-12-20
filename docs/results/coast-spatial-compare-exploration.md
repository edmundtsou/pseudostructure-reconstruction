# COAST with multiscale neighborhood and spatial pattern comparisons

2026-12-20, current v4fix mouse segmentation and COAST fits. Exploratory comparison of two control and two IR mice and two healthy human cortex slices from one donor. Specimens are the biological replication units. Results are descriptive.

The analysis extends the Round 21 pilots audited in F-104, using the statistics and biological applications described by [dos Santos Peixoto et al., Nature Communications (2025)](https://doi.org/10.1038/s41467-024-55700-1) and [Clifton et al., Bioinformatics (2026)](https://doi.org/10.1093/bioinformatics/btag644).

## 1. Multiscale anatomy

We evaluated directed CRAWDAD-style neighborhood relationships for unique units within 50, 100 or 150 µm of another reference unit. Given the fixed reference neighborhood, query counts were sampled from exact marginal within-tile label-shuffle distributions over five tile offsets and eight draws per offset, at scales from 150 to 1,500 µm. The resulting means of the pooled two-proportion Z statistic describe within-section relationships. Signed trend AUC, first Bonferroni threshold crossing, and observed-to-expected counts are saved for each specimen. This implements the published statistic through marginal hypergeometric sampling; it has not been cross-checked against the R package.

Using fixed control-referenced S2 boundaries on the injury-blind COAST axis (0.480 and 0.601), the 100 µm neighborhood / 500 µm shuffle scale gives:

| Reference near S3 | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 |
|---|---:|---:|---:|---:|
| Unsplit PT-S2 | 0.75 | 0.74 | 1.04 | 1.04 |
| Early S2 | 0.32 | 0.36 | 0.72 | 0.80 |
| Middle S2 | 0.55 | 0.56 | 0.97 | 0.99 |
| Late S2 | 0.79 | 0.76 | 1.22 | 1.18 |

These are observed/expected ratios. Late S2 retains the direction change across the evaluated shuffle scales. Within S2, COAST identifies where the separation disappears and the late stratum becomes enriched. The unsplit label also exhibits a condition difference. Early S2 retains a lower observed/expected ratio in all four mice. This is consistent with the earlier medullary-ray positioning finding (F-075), and could also reflect injury-related changes in molecular segment assignment or S3 identity (F-077). It is an anatomical association, not evidence of a physical relocation of tubules.

The human–mouse analysis uses healthy cortex-only coverage within 500 µm of a glomerular centroid and excludes mTAL and IMCD. The human early/late S2 neighborhood gradients appeared weaker than mouse, but cell densities, label support and sampling differ; for example, some CD comparisons were unavailable. The two human sections are from one donor.

## 2. Injury niches conditional on COAST and local geography

PT RNA was aggregated only from bin2cell cells annotated PT and assigned inside a v4fix tubule, with at least 500 assigned UMIs. The two AKI S2 programme-PC1 loadings agreed at r=0.995. The other AKI kidney's loadings were used to define the high and low score groups in each AKI kidney, and their average in controls. Scores were adjusted for library, COAST position and anatomical depth separately inside each segment. Control tertiles are relative score groups. Outside-tubule cells were annotated using prespecified marker detection proxies (myofibroblast and macrophage) and existing vascular labels (SMC and PLVAP endothelium).

State labels were shuffled inside the physical grid and within 0.08-wide axial position and 200 µm depth strata. All outside-cell identities and positions stayed fixed. The primary effect is the difference in mean neighborhood composition of high-score and low-score tubules, minus its conditional permutation expectation. Multiple radii (30–150 µm), tile scales (250–1,500 µm), all three PT segments and a state-to-state unique-neighbor analysis were evaluated.

- At 100 µm radius and 500 µm tile size, the raw S2 cycling-minus-secretory difference in myofibroblast-proxy fraction was −8.8 and −4.2 percentage points in AKI. Conditional excess was −1.22 and −0.75 points, versus −0.00 and −0.29 in controls.
- At 60 µm radius and the same tile size, the conditional PLVAP endothelial excess was +5.23 and +1.11 points in AKI, versus +2.57 and +2.23 in controls. PLVAP association therefore has a large shared anatomical component and inconsistent injury-specific excess.
- The secretory-to-cycling union-neighborhood Z at 100 µm / 500 µm was −0.66 and −0.84 in AKI before conditioning and +0.15 and −0.14 after conditioning. The previous edge-count separation was much larger. The unique-neighbor statistic can saturate across dense reference populations, and conditional permutation reduces the residual signal further.
- Predicting S2 injury score using adjusted outside-cell composition in the other AKI kidney yielded Spearman rho 0.170 and 0.185. Comparable control predictions ranged 0.029–0.151. Local subsetting based on enrichment relative to the section population gave modest results after local conditioning.
- For candidates from axial comparison that survived target exclusion and PT-cell validation, tiled, position/depth/library-adjusted associations with local cell fractions did not reach |r| ≥ 0.10 consistently in both AKI sections at either 60 or 100 µm. Gpx3 and Pck1 instead associated inversely with the cross-trained injury-state score (roughly −0.33 to −0.35 and −0.20 to −0.23 in AKI, near zero in controls).

Most microenvironment composition differences are geographically structured. The residual fibroblast-proxy tilt is small and directionally consistent; the data provide limited evidence for a distinct local cell-type-defined injury niche at identical anatomical position.

## 3. STcompare on the linear COAST grid

We formed 20 matched whole-PT bins (0.10–0.90 reference quantile) and up to ten bins within each matched PT segment (intersection of per-section interior 10th–90th percentile coverage, minimum ten units per bin in every section). Rates are summed count / summed full-library exposure × 1 million, separately for each specimen, then averaged within group. Similarity uses actual log2 rate ratios and an expression/coverage filter. Both linear Pearson and log-rate profile correlations are recorded.

The stringent exploratory screens were:

- **Crossover**: all four cross-group comparisons show an opposite early and late direction with absolute log2 fold change at least 0.5 at both ends, adequate abundance, and maximum absolute complete-scope pseudobulk log2 fold change ≤0.5.
- **Hidden interaction**: all four early-to-late differential interactions agree and exceed 1 log2, with the same stable pseudobulk and abundance constraints. Includes crossovers.
- **Reversal**: reproducible structure in both groups (within-pair log-profile r ≥0.6, range ≥0.5 in log-rate units, sufficient detection), pooled linear r ≤−0.5, and every cross-pair linear and log correlation ≤−0.3.

Both mixed-specimen swaps use the identical filters. Candidate stability requires matched criteria and direction on at least four target-withheld fits (at least 80% of available fits), and preservation with non-mitochondrial library exposure on the primary axis. The five complementary gene-half partitions are reconstructed from the actual Fig. 3 integration pools and checked against refit metadata. The full segment/whole-PT level is measured among units with valid position, which excludes some AKI S3 tubules.

| Scope | Crossover initial | Swaps | Stable | Hidden interaction initial / stable | Reversal initial / stable |
|---|---:|---:|---:|---:|---:|
| AKI whole PT | 11 | 0 / 0 | 6 | 53 / 27 | 48 / 24 |
| AKI S2 | 0 | 0 / 1 | 0 | 5 / 0 | 1 / 0 |
| Human–mouse whole PT | 31 | 0 / 0 | 13 | 109 / 40 | 70 / 27 |
| Human–mouse S2 | 0 | 2 / 0 | 0 | 22 / 0 | 4 / 0 |

No within-segment call under the strict genome-wide screens survived the full stability filter in S1, S2 or S3. This includes an AKI S2 Cyp4a14 reversal. The existing targeted programme and transporter-ratio analyses use different statistics and remain relevant. The result limits a genome-wide continuous-over-discrete discovery claim based on these specific thresholds.

A nonperiodic, rank-remapped, Gaussian-smoothed surrogate diagnostic matches short-lag variograms and tests association in both directions. BH correction was applied to all both-structured genes within each scope. No negative profile association reached adjusted p<0.05. In 100 independent AR(1) simulations per bin-count/autocorrelation combination (10 or 20 bins, AR coefficients 0.4 or 0.85, 199 null draws), nominal p≤0.05 occurred in 1–4% of independent pairs and 98–100% of strongly opposing simulated profiles. This small benchmark supports its use as a conservative diagnostic; it is an adaptation to 1D geometry rather than a complete reproduction of STcompare. Neither this null nor the specimen swaps establish population-level condition significance.

## 4. Candidate validation and biology

Five of the six stable AKI crossovers also satisfied the initial strict criteria in PT-assigned-cell RNA. The 24 h Gharaie Visium cohort (the original STcompare kidney dataset) supports the interaction sign in all four cross-comparisons for all six. All external early and late cross-comparisons have opposite signs for Slc38a3, Cyp4a31 and Aqp7, without requiring the discovery fold-change or bulk-level thresholds. In the independent Cheung day-1 cohort, Selenbp1 and Vasn reproduce the interaction direction in all nine comparisons, but do not retain opposite signs in every cross-comparison there. These external analyses use the earlier frozen PT-enriched spot-position proxy (top 40%, 25% sensitivity), excluding target genes used as positional markers. Visium 55 µm spots mix cell types.

| Gene | AKI early log2 FC | Late log2 FC | Whole PT log2 FC | Target-withheld crossover | PT cell crossover |
|---|---:|---:|---:|---:|---|
| Slc38a3 | +1.82 | −1.55 | −0.21 | 5/5 | Yes |
| Cyp4a31 | +0.79 | −1.18 | −0.15 | 5/5 | Yes |
| Aqp7 | +0.81 | −1.22 | −0.08 | 5/5 | Yes |
| Selenbp1 | −0.63 | +1.19 | +0.30 | 4/5 | Yes |
| Slc26a1 | −0.69 | +0.71 | −0.40 | 5/5 | Yes |
| Vasn | −0.89 | +1.10 | −0.10 | 4/5 | No |

**Slc38a3/Pck1** provides an independent physiological hypothesis. Experimental metabolic acidosis is known to extend renal SNAT3 expression from S3 into earlier PT and induce PEPCK ([renal amino acid transporter study](https://doi.org/10.1152/ajprenal.00113.2006), [SNAT3 diet and acidosis study](https://doi.org/10.1152/ajprenal.90318.2008)). Our Slc38a3 gain early and loss late is directionally consistent with early redistribution. Pck1 also gains early (+0.62) and declines late (−1.61); the interaction survives 5/5 target-withheld fits (though the stringent crossover does not), PT-assigned RNA and both external AKI cohorts. The individual interactions remain aligned in all three existing jointly withheld fits. Gls and Glud1 increase more broadly, while G6pc and Fbp1 decline more strongly late. Slc4a4 remains comparatively stable. This motivates a selective metabolic remodeling hypothesis rather than a flux claim; the data contain no direct acid-base or ammoniagenesis measurements.

**Cyp4a31** has an interesting within-S2 effect despite a whole-S2 bulk difference of +0.03 log2. Its early/late S2 change is +0.46/−0.25 log2 on the primary axis; the means retain opposing directions across all five target-withheld fits and PT-assigned RNA (+0.46/−0.15). The minimum four-comparison interaction varies 0.24–0.82 log2 across withheld fits, so the effect misses the predeclared 1 log2 screen. This is the better continuous-specific candidate for a targeted follow-up. A recent kidney injury study implicates PT CYP4A enzymes in fatty-acid hydroxylation and 20-HETE production ([Nature Communications 2026](https://doi.org/10.1038/s41467-026-73237-3)); our observations are transcriptional.

**Selenbp1** is a particularly consistent candidate for acquisition of a late-position injury gradient, including both external cohorts and PT-assigned RNA. A recent report links SELENBP1 to chronic kidney fibrosis ([PMID 40864235](https://pubmed.ncbi.nlm.nih.gov/40864235/)). The different disease models and timepoints limit mechanistic interpretation.

### Predictive comparison against discrete labels

Held-out 500 µm tile Poisson deviance compares a segment-label-only model against splitting each segment into three training-quantile bins of either COAST position or anatomical depth. The main coordinate is target-included for this CV comparison, so the gain is a predictive diagnostic rather than independent target-withheld validation.

| Gene | Whole-PT COAST gain range across mice | Within-S2 COAST gain (Ctrl1A2, Ctrl1A4, IR2A2, IR2A4) |
|---|---:|---:|
| Pck1 | 17.2–23.2% | 22.2%, 20.6%, 44.2%, 35.2% |
| Cyp4a31 | 0.5–5.6% | 5.9%, 11.5%, 0.2%, 0.2% |
| Selenbp1 | 0.8–3.4% | −0.3%, −0.6%, 7.8%, 9.2% |
| Slc38a3 | 1.3–3.8% | 3.4%, 7.6%, 0.2%, −0.2% |

The continuous profiles indicate that positional structure for Cyp4a31 and Slc38a3 weakens in S2, while Selenbp1 gains axial structure in injured S2. These are promising ways to express the geography of remodeling. The stronger whole-PT Slc38a3 effect is substantially visible at segment resolution. The comparison above uses 2D anatomical depth as a coarse proxy and does not reproduce the published STalign registration analysis.

### Human–mouse external validation

Independent segment pseudobulks were constructed from Chen mouse microdissection, mature mouse Census PT cells, and Lake healthy cortical PT nuclei using the accepted ortholog map and donor-matched S1/S3 contrasts. For eight of eleven evaluable stable whole-PT crossovers, and seventeen of twenty-six evaluable stable reversal candidates, the species difference in S3/S1 contrast agrees in all donor cross-pairs for both mouse references versus Lake. DCXR is among these, reiterating the known inositol story. ASPG also has a large reproducible cross-species difference in S3/S1 expression, while several such candidates have little incremental within-segment prediction. CYP24A1 has a strong whole-PT crossover and 5/5 target-withheld replication but lacks adequate independent S1/S3 support in the tested atlases. Human-specific conclusions remain limited to one discovery donor.

## 5. Reproduction and outputs

From the repository root in the analysis environment, run the scripts in this order (all accept root options or the corresponding environment variables):

```bash
python analysis/paper/spatial_compare/crawdad_anatomy.py
python analysis/paper/spatial_compare/crawdad_niche.py
python analysis/paper/spatial_compare/stcompare_axis.py
python analysis/paper/spatial_compare/candidate_audit.py
python analysis/paper/spatial_compare/pt_cell_audit.py
python analysis/paper/spatial_compare/label_baseline.py
python analysis/paper/spatial_compare/summarize.py
python analysis/paper/spatial_compare/joint_niche.py
python analysis/paper/spatial_compare/hvm_public.py
```

Outputs are in the ignored results tree at `results/paper_figures/spatial_compare_exploration/`. Key files:

- `anatomy/directional_trends.csv`, `anatomy/trend_summary.csv`, `anatomy/continuous_proximity.csv`
- `niche/conditional_microenvironment.csv`, `niche/state_trends.csv`, `niche/local_subsets.csv`, `joint_niche_associations.csv`
- `screen_summary.csv`, `candidate_summary.csv`, `stcompare/*_screen.csv`, `target_withheld.csv`, `pt_cell_audit.csv`
- `external_support.csv`, `hvm_public_segment_validation.csv`, `label_baseline.csv`, `ammoniagenesis_context.csv`
- `anatomy_and_niches.png`, `aki_crossover_profiles.png`

The strongest validated directions are the injury-associated loss of S2/S3 anatomical separation, selective metabolic redistribution along PT (particularly Slc38a3/Pck1), and targeted tests of injury-associated gain or attenuation of continuous S2 gradients. The large initial counts of within-segment rewiring and claims of strong position-independent cell-type niche segregation require more evidence before use in the manuscript.
