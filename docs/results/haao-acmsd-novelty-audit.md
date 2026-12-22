# HAAO–ACMSD proximal-tubule novelty audit

21 December 2026. Scope is the current COAST/v4fix Fig. 5e–g NAD⁺ candidate (F-132, F-155), using two control mouse kidneys and two healthy cortical sections from one human donor.

## Verdict

The potentially new observation is the **continuous, species-associated change in the relative RNA geography of ACMSD and HAAO**. ACMSD falls strongly along the mouse PT and rises across the human cortical PT, while HAAO remains late-weighted. The ACMSD endpoint reversal is already visible in Cheval et al.'s 2012 human–mouse supplementary microdissection table. Separate published experiments establish renal PT expression, regulation of NAD⁺ synthesis by ACMSD, species differences in tryptophan metabolism and the pathway's relevance to kidney injury. The novelty is consequently narrower than a new species difference in NAD⁺ metabolism or a newly discovered PT enzyme.

I found no study explicitly reporting continuous human–mouse PT profiles of the HAAO/ACMSD branch or interpreting their different relative spatial deployment. The search was a focused novelty audit, including indexed full text, historical nomenclature, public supplementary tables, reference atlases and preprints. Some abstracts and supplementary resources were the only available evidence. An absolute priority claim would exceed the coverage of this search.

## Pass 1. Published spatial and segment-level evidence

The strongest prior-art collision is [Cheval et al., PLOS ONE 2012](https://doi.org/10.1371/journal.pone.0046876), which directly compared microdissected human and mouse nephron segments. I downloaded the publisher's [original Table S1 XLS](https://doi.org/10.1371/journal.pone.0046876.s003), converted it to XLSX and verified cells D, E, M and N in rows 51 and 1626 against the local ESBL-derived CSV. Each structure was one SAGE library pooled from eight mice or nine humans, normalized to 10,000 sequenced tags. There is no S2 observation.

| Gene | Mouse S1 | Mouse S3 | Human S1 | Human S3 |
|---|---:|---:|---:|---:|
| ACMSD | 2.03 | 1.33 | 0.23 | 0.44 |
| HAAO | 7.99 | 4.51 | 0.69 | 0.87 |

Thus ACMSD already declines toward S3 in mouse (0.66×) and increases in human (1.91×). The human estimates represent only a few SAGE tags per library. HAAO is discordant with the modern mouse data below. The old table therefore anticipates the ACMSD endpoint direction, while its ACMSD/HAAO ratios rise in both species (mouse 0.25→0.29 and human 0.33→0.51). The main text describes broad cross-species nephron divergence without naming ACMSD. The underlying SAGE datasets were originally published in [Chabardès-Garonne et al. 2003](https://doi.org/10.1073/pnas.2234604100) and [Cheval et al. 2011](https://doi.org/10.1152/physiolgenomics.00093.2010).

More recent measurements provide substantially clearer evidence:

| Published source and scale | ACMSD S1 / S2 / S3 | HAAO S1 / S2 / S3 | QPRT S1 / S2 / S3 |
|---|---|---|---|
| Chen et al. 2023 mouse, male mean TPM | 223.3 / 38.4 / 2.4 | 186 / 651.7 / 718.6 | 104.6 / 147.6 / 101.6 |
| Chen et al. 2023 mouse, female mean TPM | 223.1 / 44.2 / 4.7 | 150.5 / 393.5 / 339.7 | 87.7 / 105.6 / 128 |
| Limbutara et al. 2020 rat, geometric mean protein copies/cell | 254,118 / 771,073 / 111,350 | 807,259 / 3,320,229 / 5,508,379 | 156,856 / 1,166,637 / 337,212 |

Sources are [Chen et al. 2023, Multiomics Analyses Reveal Sex Differences in Mouse Renal Proximal Subsegments, GSE212213](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212213), [Limbutara et al. 2020](https://doi.org/10.1681/ASN.2020010071) and the [Kidney Tubule Expression Atlas](https://esbl.nhlbi.nih.gov/KTEA/). I also inspected the earlier mouse replicate table from [Chen et al. 2021, GSE150338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150338). All three animals show sharply decreasing Acmsd and increasing Haao from S1 to S3. The mouse ACMSD contrast persists in both sexes, and late HAAO in female mice peaks in S2. Rat protein supports a late rise in HAAO and an ACMSD/HAAO ratio that falls toward S3, with ACMSD protein itself peaking in S2. QPRT protein in rat has a marked S2 peak, so the relatively flat COAST QPRT RNA profile must be qualified by assay and species.

The human [HuBMAP Azimuth kidney reference](https://azimuth.hubmapconsortium.org/references/human_kidney/) explicitly includes ACMSD among its S1 and S3 annotation markers. HAAO is absent from the displayed top PT marker lists. The marker lists establish existing segment-level knowledge without specifying the relative S1/S3 abundance. The [Human Protein Atlas HAAO resource](https://www.proteinatlas.org/ENSG00000162882-HAAO/single+cell/kidney) distinguishes S1/2 and S3 RNA clusters and measures proximal-tubule protein collectively. These resources warrant citation for prior localization.

I re-extracted Lake et al.'s public adult human kidney nuclei using author PT-S1, PT-S2 and PT-S3 labels, normal disease category, cortex only, donor-level raw nuclear pseudobulk with at least 30 nuclei per segment, summed counts per million nonmitochondrial transcripts.

| Gene | S3/S1 direction, all endpoint-eligible donors | Median log₂ S3/S1 | Range | Female positive | Male positive |
|---|---:|---:|---:|---:|---:|
| ACMSD | 11/13 positive | +0.373 | −0.160 to +0.944 | 6/6 | 5/7 |
| HAAO | 13/13 positive | +0.805 | +0.039 to +1.691 | 6/6 | 7/7 |
| QPRT | 7/13 positive | +0.014 | −0.804 to +1.666 | 1/6 | 6/7 |

QPRT's overall direction is heterogeneous. Restricting to donors with at least 30 nuclei in **all three segments** reproduces the earlier 10/10 directional ACMSD and HAAO findings. The endpoint-only eligibility rule is more inclusive and shows that ACMSD's later weighting is common across sexes but has exceptions. Reference labels are molecular annotations. [Lake et al. 2023, Nature](https://doi.org/10.1038/s41586-023-05769-3), [CELLxGENE dataset](https://cellxgene.cziscience.com/collections/bcb61471-2a44-4d00-a0af-ff085512674c).

Additional comparisons screened include [Raghubar et al. 2022](https://doi.org/10.3389/fmed.2022.873923), a Visium cross-species cortex comparison; [Klötzer et al. 2025 SISKA](https://doi.org/10.1038/s41588-025-02285-0), a human/mouse/rat segment-annotated atlas (local Supplementary Table 4 top species DE genes contains none of ACMSD, HAAO or QPRT); [the 2024 regional human kidney multiomic atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11081846/); [the 2026 DKD spatial atlas](https://doi.org/10.1038/s41586-026-10363-4); and the [2026 integrated human kidney atlas preprint](https://doi.org/10.64898/2026.08.12.744548). Their accessible descriptions and examined tables did not identify the specific continuous cross-species HAAO–ACMSD relationship. Full gene matrices and every supplement of these atlases were beyond the source-level screen. Raw public atlases are prior data that can be interrogated for the same direction.

## Pass 2. Pathway, physiology and disease literature

| Prior work | Relevant evidence and scope |
|---|---|
| [Ikeda et al. 1965](https://pubmed.ncbi.nlm.nih.gov/14284754/), [Ogasawara et al. 1966](https://pubmed.ncbi.nlm.nih.gov/5908127/) | Historical biochemistry of picolinic carboxylase (ACMSD) and HAAO, including purification of HAAO from bovine kidney. The historical records and subsequent reviews establish the branch well before this study. |
| [Allegri et al. 2003](https://pubmed.ncbi.nlm.nih.gov/15206767/), [Badawy 2022](https://doi.org/10.1177/11786469221122511) | Mouse liver and kidney enzyme assays and comprehensive comparative review. Species-dependent activity of kynurenine enzymes, including ACMSD and HAAO, is longstanding knowledge at tissue scale. |
| [Pucci et al. 2007](https://doi.org/10.1111/j.1742-4658.2007.05635.x) | Human ACMSD transcripts highest in kidney compared with liver and brain. Recombinant human ACMSD specific activity about sixfold below reported rat activity, emphasizing the distinction between RNA and enzyme kinetics. |
| [Ghafoorunissa and Narasinga Rao 1973](https://pubmed.ncbi.nlm.nih.gov/16742801/), [Fukuwatari 2010](https://doi.org/10.4327/jsnfs.63.135) | Dietary regulation of tryptophan–niacin pathway enzymes. Rat nutrition studies attribute systemic niacin production primarily to liver. |
| [Tran et al. 2016, Nature](https://doi.org/10.1038/nature17184) | PGC1α regulates kidney de novo NAD biosynthesis and recovery from injury, establishing the pathway's role in renal protection. |
| [Shi et al. 2017](https://pubmed.ncbi.nlm.nih.gov/28792876/) | Human HAAO/KYNU loss-of-function variants and mouse models implicate NAD deficiency in congenital anomalies, including renal defects. |
| [Katsyuba et al. 2018, Nature](https://doi.org/10.1038/s41586-018-0645-6) | Genetic and drug inhibition of ACMSD raises NAD⁺ and protects in mouse AKI models. Functional importance and therapeutic targeting are established. |
| [Palzer et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC9805792/) | Inducible human ACMSD in mice alters niacin requirements and NAD⁺, including kidney NAD⁺ under dietary restriction. The hypothesis of species differences in ACMSD control was explicit. |
| [Liu et al. 2018, Cell Metabolism](https://doi.org/10.1016/j.cmet.2018.03.018) | In vivo isotope tracing identifies liver as the dominant source of tryptophan-derived NAD-related precursors. Tissue enzyme expression alone cannot estimate local synthetic flux or its systemic contribution. |
| [Poyan Mehr et al. 2018, Nature Medicine](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129212/) | QPRT suppression, urine quinolinate/tryptophan and NAD deficiency in mouse and human AKI. Strong existing evidence for pathway perturbation in injury. |
| [Wang and Hao 2020 abstract](https://www.asn-online.org/education/kidneyweek/2020/program-abstract.aspx?controlId=3444655), [Wang et al. 2023, Clinical Kidney Journal](https://doi.org/10.1093/ckj/sfac262) | Closest biological precedent. Human IHC/IF and single-cell RNA show both HAAO and ACMSD, plus KMO, KYNU and QPRT, in proximal tubules (broad LTL-positive PT, one nephrectomy scRNA sample). Urinary QA/3-HAA predicts AKI and HAAO falls in diabetic kidneys. Fig. 1 localizes the enzymes at the broad PT level. |
| [KMO renal IRI study 2019](https://doi.org/10.1038/s12276-019-0210-x), [sepsis-associated AKI 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8424559/), [Bignon et al. 2022, cell stress](https://pmc.ncbi.nlm.nih.gov/articles/PMC8765040/) | Prior studies connect reduced renal de novo pathway expression with injury or stress, including reduced Haao in IRI and reduced Acmsd in septic kidney. |
| [Späth et al. 2023, JASN](https://doi.org/10.1681/ASN.0000000000000087) | Fig. 1C already diagrams segmental KYNU expression from mouse RNA and rat proteomic references, with additional human PT staining. Caloric restriction uses KYNU-dependent NAD synthesis for nephroprotection and changes HAAO protein. The diagram addresses a neighboring enzyme. |
| [KMO limits de novo NAD⁺ synthesis in renal PT models, 2024](https://doi.org/10.1152/ajpcell.00445.2023) | Cell models and pathway biochemistry demonstrate regulation beyond ACMSD, including the major contribution of salvage. |
| [Yang et al. 2024](https://doi.org/10.3389/fendo.2024.1384953) | Fig. 4 shows mouse PT localization of KMO, HAAO and QPRT proteins using nephron markers. Tests diabetic models and human expression databases. |
| [TSPYL2 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11043847/), [SIRT6 2025](https://pubmed.ncbi.nlm.nih.gov/40120964/), [siACMSD delivery 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12680598/) | Existing mechanistic AKI studies regulate ACMSD through TSPYL2 or SIRT6 or target ACMSD directly. The 2026 supplementary single-cell plots compare broad renal cell populations. |
| [Multimodal spatial characterization of mouse kidney injury and repair, 2025](https://doi.org/10.1038/s41467-025-62599-9) | Fig. 3 reports Haao and Kynu enriched in recovering versus maladaptive injured PT trajectories. Spatial HAAO injury biology is already known. |
| [Gong et al. 2026, JASN](https://pubmed.ncbi.nlm.nih.gov/42307263/) | Sex dimorphism of NAD de novo biosynthesis and IRI susceptibility, including downregulation of KYNU in male kidneys. Reviewed abstract; full XML unavailable. Sex and physiological state remain relevant covariates even with consistent ACMSD segment directions. |
| [Quinolinic acid contributes to maladaptive kidney injury, 2026](https://pubmed.ncbi.nlm.nih.gov/42873891/) | HAAO- and KMO-deficient mice show improved outcomes after folic acid or cisplatin injury. The [2025 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC12632480/) also maps QA accumulation to inflammatory regions in human AKI. This qualifies any interpretation that increased production of QA or NAD from HAAO is universally beneficial. Reviewed published abstract and preprint text. |

HAAO converts 3-hydroxyanthranilate to ACMS. ACMS then cyclizes spontaneously to quinolinate or is decarboxylated by ACMSD to aminomuconate semialdehyde, which can enter further catabolic routes or yield picolinate. QPRT acts on quinolinate to generate nicotinic acid mononucleotide, followed by NMNAT and NADSYN reactions. A biochemical diagram should include the spontaneous cyclization and quinolinate intermediate. RNA measurements support potential relative enzymatic deployment; enzyme activities, metabolite concentrations, NAD⁺/NADH, net flux and drug responses require separate measurements.

## Pass 3. Current COAST data and what the figure adds

The existing audit table `results/paper_figures/fig5/audit_2026-12-21/deep_story_audit/storyB_nad_pathway.csv` reports HAAO non-reference profile r=+0.598 and ACMSD r=−0.746 (clean-tubule r=−0.873, PT-cell reference r=−0.825). When preparing the selected figure, I found that this median included the nonmitochondrial sensitivity axis. Restricting to the five actual gene-withheld refits gives HAAO r=+0.587 and ACMSD r=−0.735, with PT-cell withheld ACMSD r=−0.707. ACMSD early-to-late log₂ contrasts are −3.06/−3.87 in the two mice and +0.69/+0.95 in the two human sections. Corresponding HAAO contrasts are +0.67/+0.80 and +1.09/+1.06. QPRT is comparatively flat on the COAST profile. These are continuous transcript measurements in the one-human-donor primary cohort. The independently reconstructed PT-cell results support epithelial origin.

The earlier discrete-label audit `results/paper_figures/fig5/inositol_candidate/reversal_discrete_audit.csv` already flags Acmsd as an opposing segment-level direction. In its `conditional_gradients.csv`, after adjustment for labels and technical covariates, Acmsd retains opposing conditional correlations and positive spatial-tile-held-out prediction gains on both reference and target-withheld COAST fits across all four sections (|rho| 0.086–0.147, SSE gain 0.0067–0.0213). This is incremental continuous evidence. ACMSD fails the identical-S2 stringent criterion, and a claim that segment averages entirely miss the reversal is unsupported.

### Audit of Fig. 5g co-detection

I independently reproduced the figure's raw conditional detection calculation using `load_run` on current COAST counts, PT units with at least 3,000 counts, and 100 independent binomial-thinning replicates to expected 3,000 counts per unit (seed 42). I additionally measured unconditional ACMSD detection and detection in HAAO-low units using the very same draws.

| Section | n | P(ACMSD>0) | P(HAAO≥2) | P(ACMSD>0 given HAAO≥2) | P(ACMSD>0 given HAAO<2) | Conditional / marginal |
|---|---:|---:|---:|---:|---:|---:|
| Mouse 1 | 2314 | 0.216 | 0.493 | 0.193 | 0.238 | 0.894 |
| Mouse 2 | 2511 | 0.225 | 0.510 | 0.204 | 0.247 | 0.906 |
| Human section 1 | 2383 | 0.749 | 0.059 | 0.768 | 0.747 | 1.026 |
| Human section 2 | 2293 | 0.742 | 0.062 | 0.782 | 0.739 | 1.055 |

The fourfold difference in conditional detection largely reflects a species difference in marginal ACMSD detection. On depth-matched tubules, normalized co-detection shows modest depletion in mouse and slight enrichment in human. Continuous-count Spearman correlations (CPM, units with ≥3,000 counts) are −0.101/−0.116 and +0.052/+0.064. Thus the axis-free result has directional support but weak association. The ratio of ACMSD RNA to HAAO RNA along the reconstructed axis is a transcript ratio, and a conditional detection bar chart should show the marginal baseline if interpreted as preferential co-occurrence. The wording “brake OFF” and complete separation/co-localization overstate these observations. HAAO-high human tubules are also rare at the thinned depth.

## Manuscript wording

> Along reconstructed proximal-tubule pseudospace, HAAO was late-weighted in both species, whereas ACMSD decreased in mouse and increased across the human cortical PT. This reversal altered the relative longitudinal expression of enzymes acting at the quinolinate branch of de novo NAD⁺ biosynthesis. The ACMSD endpoint direction has precedent in published microdissected segment data, and our continuous PT profiles further resolved its relationship to HAAO.

For a methods-focused manuscript, the outcome is a strong example of a spatially resolved expression hypothesis supported by public segment references. The original segment direction makes the claim that COAST uniquely discovers ACMSD divergence unsuitable. The strongest novelty is the quantitative continuous comparison of the two enzymes' relative deployment, with the label-adjusted increment specified above. Functional implications should remain hypotheses.

## Search record

Search date 21 December 2026 (local time). No publication-year limit. Inclusion was any historical or contemporary work reporting renal HAAO/ACMSD expression, activity, localization, segment comparisons, species differences, pathway flux or renal injury, plus potentially overlapping spatial atlases. Exclusion was unrelated tissue-only disease, microbial enzymes, and generic computational signatures without kidney/pathway relevance. Gene aliases included 3-HAO, 3-HAAO, HAD, hydroxyanthranilic acid oxygenase, 3-hydroxyanthranilate 3,4-dioxygenase, aminocarboxymuconate semialdehyde decarboxylase, picolinic/picolinate carboxylase, and kynurenine/quinolinate/de novo NAD.

Europe PMC REST search, resultType=core, full retrieval by cursor, with the following queries and returned hit counts. There were 313 unique identifiers after DOI/PMID/record ID deduplication across queries. Counts are retrieval counts, including irrelevant hits, rather than a formal PRISMA full-text-screen count.

| Query | Hits |
|---|---:|
| `(TITLE_ABS:ACMSD OR TITLE_ABS:"aminocarboxymuconate semialdehyde decarboxylase" OR TITLE_ABS:"picolinate carboxylase") AND (kidney OR renal OR nephron)` | 58 |
| `(TITLE_ABS:HAAO OR TITLE_ABS:"hydroxyanthranilate oxygenase" OR TITLE_ABS:"hydroxyanthranilic acid oxygenase" OR TITLE_ABS:"hydroxyanthranilate dioxygenase" OR TITLE_ABS:"3-hydroxyanthranilate 3,4-dioxygenase") AND (kidney OR renal OR nephron)` | 54 |
| `(ACMSD OR "picolinate carboxylase") AND (HAAO OR "hydroxyanthranilate oxygenase") AND (kidney OR renal)` | 88 |
| `(ACMSD OR HAAO OR "picolinate carboxylase") AND ("proximal tubule" OR "proximal tubular" OR nephron) AND (zonation OR "segment" OR "microdissection" OR spatial OR "single cell" OR "single-cell")` | 37 |
| `("picolinate carboxylase" OR "hydroxyanthranilate oxygenase" OR "hydroxyanthranilic acid oxygenase") AND (kidney OR renal)` | 82 |
| `(ACMSD OR HAAO OR "de novo NAD") AND (kidney OR renal OR nephron) AND SRC:PPR` | 6 |
| `(TITLE_ABS:"kynurenine pathway" OR TITLE_ABS:"de novo NAD" OR TITLE_ABS:"tryptophan metabolism") AND (TITLE_ABS:kidney OR TITLE_ABS:renal OR TITLE_ABS:nephron) AND (segment OR spatial OR zonation OR "proximal tubule")` | 54 |

Independent PubMed ESearch query `(ACMSD OR HAAO OR "picolinate carboxylase" OR "hydroxyanthranilate oxygenase") AND (kidney OR renal OR nephron)` returned 37 PubMed records, all within the Europe PMC union. OpenAlex works search `ACMSD HAAO kidney proximal tubule` returned 23 records, including the 2020 ASN abstract and the 2026 sex-dimorphism study. Companion scholarly web queries combined gene symbols and aliases with human/mouse/rat, S1/S2/S3, microdissection, cortex/medulla, spatial transcriptomics, reference atlases, protein localization, species comparisons, preprint servers and AKI. I also inspected cited primary work from the pathway reviews and the public Cheval, Chen, KTEA and Lake source data. Europe PMC fullTextXML requests timed out or returned HTTP 500; accessible publisher/PMC text and original supplement downloads supplied the detailed evidence above. The Parallel CLI was unavailable. This is a targeted novelty review with selective full-text and source-data checks, rather than a registered systematic review.

The abbreviation HAO also refers to the distinct hydroxyacid oxidase family. If the intended gene is HAO2, the project's older reversal was sensitive to cell identity (archive/pt-hypothesis-round2.md), and [Xiong et al. 2023](https://doi.org/10.1016/j.devcel.2023.08.010) directly validated strong sex and androgen receptor effects in mouse PT-S2/S3 by RNAscope.
