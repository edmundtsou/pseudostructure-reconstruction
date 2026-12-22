# Expanded Fig. 5 candidate: the downstream tryptophan catabolic branch

## Finding

The HAAO–ACMSD example extends to a recently characterized downstream enzyme, **ASPDH**. A 2018 study established human ALDH8A1 as the enzyme oxidizing aminomuconate semialdehyde to 2-aminomuconate (2-AM). A June 2026 preprint reports that human ASPDH reduces 2-AM to L-2-aminohex-3-enedioic acid. The latter enzyme assignment is provisional pending peer review. This biochemical sequence motivates examining the downstream expression profiles together with HAAO and ACMSD. [ALDH8A1 study, 2018](https://pubmed.ncbi.nlm.nih.gov/29703752/) and [Sassi et al., 2026 preprint](https://doi.org/10.64898/2026.06.05.730449).

In the current COAST human–mouse PT reconstructions, ASPDH is expressed robustly in both species (mean pooled-bin expression approximately 150 and 162 CPM). It is strongly PT-enriched in both. Human ASPDH is late-weighted, while mouse ASPDH is broadly expressed with a shallow middle-to-late decline. ALDH8A1 is expressed across the PT in both species, with considerably weaker directional variation in the human sections. Consequently the expanded view includes the upstream, branch-point and downstream enzymes, with ACMSD remaining the clearest reversal.

### Checks on ASPDH

The standard 20-bin smoothed CPM profiles support the following terminal contrasts. Values are descriptive log₂ differences between last-five-bin and first-five-bin mean CPM using +5 CPM for stability. All four displayed tissue sections are from the primary cohort.

| Assay or restriction | Mouse 1 | Mouse 2 | Human section 1 | Human section 2 |
|---|---:|---:|---:|---:|
| Whole PT tubules | −0.18 | −0.24 | +0.78 | +0.60 |
| Cleanest half per position bin | −0.19 | −0.12 | +0.66 | +0.55 |
| Late tubules with ≤10% early-PT neighbors | −0.24 | −0.22 | +0.99 | +0.53 |
| PT-assigned cells, reference axis | −0.13 | −0.13 | +0.66 | +0.34 |
| PT-assigned cells, median over five gene-withheld axes | −0.29 | −0.22 | +0.39 | +0.48 |

The PT-cell endpoint directions hold for every individual section in all five gene-withheld refits. The median human–mouse profile correlation is −0.55 in tubules and −0.75 in this targeted PT-cell profile analysis. The human replicate profile correlations vary substantially across withheld axes (including one negative value), so the strongest reproducible observation is the difference in early-to-late expression direction. ASPDH has a weaker mouse gradient than ACMSD and misses the strict reference shape-screen criterion for two structured species.

Segment-level pseudobulk CPM for ASPDH shows 146→159→123 and 149→161→121 in the two mice (S1→S2→S3), versus 136→161→208 and 142→132→198 in the two human sections. The difference is therefore detectable with discrete segment annotations as well. A separate fine-label-adjusted analysis found weak continuous residual correlations and failed to show consistent spatially held-out prediction improvement. The main figure should describe the relative expression deployment along COAST without attributing the ASPDH effect uniquely to continuous resolution.

### Other pathway genes and injury context

The broader expression screen supports early SLC6A19 and SLC7A8 uptake profiles in both species. OAT3 (SLC22A8), which transports tryptophan metabolites, also maintains an early profile (gene-withheld r = 0.95). KMO is broadly middle-weighted, while KYNU is low in mouse and its human fine-scale shape varies across sections. Neither provides a clearer species-dependent positional result than ACMSD. ALDH8A1 and QPRT provide immediate branch context in the expanded figure. The broader salvage pathway lacks a coherent shared species reversal in these measurements.

The project's separate mouse AKI comparison shows that ASPDH expression in labeled PT-S3 falls from 102 and 100 CPM in control kidneys to 7 and 12 CPM in AKI kidneys. HAAO falls from 537 and 581 CPM to 78 and 109 CPM. ALDH8A1 also decreases from 533 and 580 CPM to 193 and 287 CPM. ACMSD remains early-weighted on the injury-blind reconstructed PT axis. These data give a descriptive injury-sensitive late-PT context for the branch and may support a Discussion sentence. Prior work already identified lower Aspdh and Haao expression after mouse IRI. [Liu et al., 2017](https://insight.jci.org/articles/view/94716). The comparison has two mice per condition.

## Proposed expanded Results paragraph

We next examined the relative expression of enzymes acting at the quinolinate branch of the kynurenine pathway (Fig. 5e). HAAO generates ACMS, which may cyclize spontaneously to quinolinate or be diverted by ACMSD to aminomuconate semialdehyde. SLC6A19 was early-weighted in both species (profile r = 0.87), and QPRT and ALDH8A1 were broadly expressed along the PT (Fig. 5f). HAAO remained late-weighted in mouse and human (r = 0.64), whereas ACMSD decreased in both mouse kidneys and increased in both human cortical sections (r = −0.86, Fig. 5g). We also examined ASPDH, recently assigned a role downstream of ACMSD and ALDH8A1 in human tryptophan catabolism (Sassi et al., 2026, preprint). ASPDH was broadly expressed in mouse and increased toward the late PT in both human sections (r = −0.53). The species difference in early-to-late expression direction for both ACMSD and ASPDH persisted in PT-assigned cell RNA. Together, these findings suggest that differences in the spatial organization of tryptophan catabolism extend beyond the branch-point enzyme to a downstream candidate, while other pathway components occupy broader domains.

## Expanded legend (e–g)

**e,** Tryptophan catabolism at the quinolinate branch. 3-HAA, 3-hydroxyanthranilate. ACMS, aminocarboxymuconate semialdehyde. AMS, aminomuconate semialdehyde. 2-AM, 2-aminomuconate. NaMN, nicotinic acid mononucleotide. The ASPDH reaction follows the human biochemical assignment reported by Sassi et al. (2026, preprint). **f,** SLC6A19, QPRT and ALDH8A1 expression profiles. **g,** HAAO, ACMSD and ASPDH expression profiles. All curves show smoothed pooled CPM in twenty bins across the PT interval 0.1–0.9, divided by each gene's peak in each section. Profile correlations are Pearson r between species-mean log₂(CPM + 2) profiles across unsmoothed bins containing at least ten PT cross-sections in every section. Blue, two control mouse kidneys. Red, two healthy cortex sections from one human donor. Comparisons are descriptive.

## Novelty and limits

The previously audited ACMSD endpoint direction has a 2012 microdissection precedent. ASPDH's association with the same broad tissue-level expression programme is also known. A 2017 comparison of opossum kidney cells, rat segment RNA and human PT-associated genes includes ASPDH and ALDH8A1. The 2026 preprint establishes a candidate biochemical downstream branch. I found no explicit report of the joint continuous human–mouse PT expression comparison of HAAO, ACMSD, ALDH8A1 and ASPDH during the focused follow-up search. The expanded candidate therefore adds a pathway-informed spatial RNA hypothesis about the downstream branch. These data measure transcripts in one human donor and do not establish enzymatic activity, metabolite production or flux. [Eshbach et al., 2017](https://doi.org/10.1152/ajprenal.00228.2017), [previous novelty audit](../results/haao-acmsd-novelty-audit.md).

## Reproduction and figure

The expanded candidate uses `analysis/paper/fig5_nad_acmsd_story.py --expanded --audit-layout --draft-figures <figure-pdf>` and is written to `results/paper_figures/fig5/nad_acmsd_expansion/`, including `fig5_nad_complete.pdf`, the vector row and `profiles.csv`. The original four-gene selected variant is also available through the same script's default invocation. The targeted tubule and PT-cell checks are reproduced with `analysis/paper/fig5_nad_branch_audit.py`. The broader exploratory gene screen, gene-withheld cell profiles, endpoint data and AKI segment pseudobulks are in the local expansion output directory. For the AKI check, `common.load_run(results, "aki", counts=True)` reads the injury-blind coordinate and aggregate counts. Within each sample and PT segment, divide the gene's summed counts by the summed total library and multiply by one million.

## Figure-design follow-up

The focused review of published figures covered kidney gene-expression, proximal tubular metabolism, NAD and spatial metabolic zonation studies. The closest precedent for showing the expression of sequential pathway components is Halpern et al. (2017), whose Fig. 4b places individual RNA profiles beneath the enzymes of the bile-acid synthesis pathway. Polesel et al. (2022) Fig. 3 uses separate TPM profiles for genes involved in protein processing in the PT, complemented by a proposed spatial organization of the process. Chen et al. (2021) Fig. 1 and McEvoy et al. (2022) Fig. 1c establish the utility of a compact nephron drawing for orienting transcriptomic measurements. Wang et al. (2023) Fig. 1 and Poyan Mehr et al. (2018) Fig. 1a pair NAD pathway schematics with experimental evidence. An anatomical rendering of the main reversal provides a visual bridge between these conventions and the COAST profiles.

- [Halpern et al., Nature 2017, Fig. 4](https://doi.org/10.1038/nature21065)
- [Polesel et al., Nature Communications 2022, Fig. 3](https://doi.org/10.1038/s41467-022-33469-5)
- [Chen et al., JASN 2021, Fig. 1](https://doi.org/10.1681/ASN.2020101406)
- [McEvoy et al., Nature Communications 2022, Fig. 1](https://doi.org/10.1038/s41467-022-35297-z)
- [Wang et al., Clinical Kidney Journal 2023, Fig. 1](https://doi.org/10.1093/ckj/sfac262)
- [Poyan Mehr et al., Nature Medicine 2018, Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129212/)

The alternate Fig. 5e adds paired nephron cartoons showing the average of the two section-normalized ACMSD profiles per species along a schematic PT arc. The same geometry and 0–1 fraction-of-peak color scale are used for both species. The drawing conveys relative RNA geography on reconstructed pseudospace, with schematic length and anatomy. The pathway diagram and six individual-section profiles retain their previous roles. In the legend for e, add: “Nephron schematics show mean section-normalized ACMSD RNA in the PT, mapped along the drawn PT arc.” Tissue-level validation, such as a representative ACMSD RNA map or the existing PT-assigned cell sensitivity, is suited to supplementary material. The new layout is an alternative for review.

Add `--nephron` to the expanded figure command to generate the complete alternate in `results/paper_figures/fig5/nad_acmsd_nephron/`. Alignment, rendered PDF collision and 5-pt text checks passed. The six-profile source CSV is identical to the expanded candidate.
