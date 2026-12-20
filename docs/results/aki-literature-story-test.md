# Testing alternative AKI Results stories for Draft 2

December 19, 2026 | Current v4fix COAST fit | Figure 4

## Decision

The preferred story is **continuous positional remodeling of the epithelial injury response, with a second contribution from local tissue geography**. The main result is the opposing fibrinogen-rich and KIM-1/dedifferentiation-associated expression gradients within S2. The new tests connect the latter to independent markers of the reversible scattered tubular cell (STC) phenotype described by Buse and colleagues. They also show that the central-S2 injury contrast retains its positional predictive value after accounting for a signature trained on an independent injury time course.

The metabolic changes in Fig. 4b–d establish biological context. The continuous S2 response and its local tissue variation in Fig. 4e–h give the method-specific advance. The published evidence for a CYP7B1-dependent oxysterol mechanism, an evolving injury front and patchy reperfusion motivates the Discussion and experimental hypotheses. The present results restrict the degree to which each of these mechanisms can explain our observations.

The actual reperfusion time and IRI protocol remain unspecified in the current manuscript. All disease comparisons are descriptive (two kidneys per condition). The existing Fig. 4e–h layout is user-confirmed (D-008).

## Prospective tests and interpretation

| Proposed narrative | Prediction | Current result | Manuscript role |
|---|---|---|---|
| Positional epithelial remodeling | Independent STC markers rise within S2 and track the injury contrast at fixed position. The contrast retains predictive value when healthy PT identity and an external temporal signature are considered. | Supported in both injured kidneys, including PT-assigned cells. | Lead Results story. |
| Metabolic susceptibility and oxysterol stress | Within-S2 CYP7B1/oxysterol deficits covary with the stress/repair-associated response beyond position and PT differentiation. | Marked CYP7B1 loss and a very sparse remaining central-S2 signal. No consistent conditional coupling with heme/oxidative-stress targets. | Interpret existing metabolic panel d with external causal precedent. A causal mechanism for the S2 response remains unresolved. |
| A moving injury front or staggered repair | Independent day-2-vs-early injury signatures order the two responses along S2 and explain their axial contrast. | Weak, inconsistent central-S2 stage gradients. A stage signature adds little to explanation of the opposing gradients. External transfer to intermediate day 1 is variable. | Discuss as a biological alternative and motivation for longitudinal sampling. |
| Regional coagulation/reperfusion mechanism | Fibrinogen/SPP1-rich PT residual expression tracks a predefined nearby endothelial coagulation/activation transcriptional signature. | No consistent relationship in matched central S2, despite detection of source-cell markers. Stromal/immune sampling is sparse. | Retain the measured regional clustering in panel h. Discuss candidate microenvironmental mechanisms with appropriate qualification. |
| Axial mitotic competence | The relative abundance of G2/M to S-phase transcripts shows an additional continuous-position interaction with the injury contrast beyond segment interactions. | Very small held-out gain, comparable to a control. Phase-marker abundance remains informative about cycling expression. | Retain E2F/cycling as a descriptive programme. A sharp mitotic gate is unsupported. |

### 1. Independent markers of the injured epithelial programme

Buse et al.'s STC markers overlap the keratin and KIM-1 programme. We selected the available additional markers that were outside the locked injury score and other prior contrast inputs and excluded from COAST integration. These were *Krt18, Lgals3, S100a6* and *Sfn*. These markers were chosen from the publication and eligibility, before measuring their gradients on the current fit. *Cryab* and *Rbp4* were outside the joint measured-and-withheld set. This is an independently specified marker set, tested in the same tissue assay and two biological replicates. [Buse et al., iScience 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10914483/).

| Central S2 target | Control 1/2 tile-adjusted ρ | AKI 1/2 tile-adjusted ρ | AKI held-out SSE reduction |
|---|---|---|---|
| Fibrinogen, tubule RNA | +0.013/+0.035 | −0.304/−0.264 | 4.0%/4.8% |
| KIM-1/dedifferentiation, tubule RNA | +0.095/+0.059 | +0.327/+0.270 | 4.7%/6.5% |
| KIM-1/dedifferentiation minus fibrinogen, tubule RNA | +0.078/+0.025 | +0.381/+0.314 | 6.5%/8.0% |
| Same contrast, PT-cell RNA | +0.072/−0.044 | +0.343/+0.265 | 5.2%/5.7% |
| Four independent Buse STC markers, tubule RNA | +0.018/+0.009 | +0.233/+0.123 | 5.1%/1.7% |
| Same four markers, PT-cell RNA | −0.002/+0.029 | +0.116/+0.103 | 1.6%/0.9% |

The four-gene score remains positively associated with the KIM-1/dedifferentiation–fibrinogen contrast after conditioning on continuous position, anatomy, library and an eight-gene healthy PT identity panel (tubule ρ +0.271/+0.160, PT-cell ρ +0.209/+0.089). Leaving out each marker in turn preserves the direction in all four AKI assay/specimen combinations. In PT-cell RNA, omitting *S100a6* gives +0.100/+0.087 and omitting *Lgals3* gives +0.036/+0.073. The small latter effects show that *Lgals3* contributes substantially. The individual marker gradients are heterogeneous. At least one of the four markers is detected in 80%/72% of injured central-S2 PT-cell aggregates (12%/11% of controls).

The Lake human atlas subsets (*Clu/Igfbp7* and *Cdh6/Dcdc2a/Vcam1*, after removing *Spp1* and *Havcr1*) do not show reproducible strong opposing gradients, and *Sox9* shows little PT-cell central-S2 position dependence. We should use the marker-based injury names from Fig. 4 and describe the STC marker overlap as supportive evidence. The data do not assign a definitive adaptive, degenerative, cycling or failed-repair cell-state label to either end. [Lake et al., Nature 2023](https://doi.org/10.1038/s41586-023-05769-3).

### 2. Could this be an injury-timing gradient?

We trained two balanced signatures of the day-2 versus 4/12-hour expression contrast using Kirita's external per-animal PT pseudobulk counts (all PT including injured clusters, and PTS2 alone). Candidate genes had to be measured in both assay types in our experiment and withheld from COAST integration, with the tested programmes, metabolic and cycling targets, and published-state targets removed. For each leave-one-replicate-number-out fold, 80 genes increasing and 80 decreasing between early and day 2 were chosen using the remaining two animals per timepoint. The held-out day-2 minus mean-early contrast was positive for all three replicated folds (whole PT +4.27/+4.96/+5.56, PTS2 +3.78/+4.24/+5.05 on the log₂-normalized marker-score scale).

The frozen signatures were also transferred to the independent Cheung 55-µm Visium series, using the prior PT-enriched spot selection. All three 12-hour kidneys had a lower whole-PT score than quiescent kidneys (−3.06 to −2.86 versus −0.55 to −0.51). Day 1 showed a variable rebound (−1.53, −2.98, −2.48). Thus the signature transfers as an early-injury expression contrast, but the independent dataset lacks day 2 and cannot establish a general quantitative injury clock. Reference: [Kirita et al., PNAS 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7355049/) and [external spatial datasets](../research/external-spatial-aki-datasets.md).

On our matched central-S2 cross-sections, each gene was scaled using controls and the healthy expected value at the same position was removed (cross-fitted for control sections). The day-2 relative score had weak or inconsistent axial correlations.

| Score | Control 1/2 | AKI 1/2, tile-adjusted ρ | AKI 1/2 held-out SSE reduction |
|---|---|---|---|
| Whole-PT temporal score, tubule RNA | +0.127/+0.061 | −0.045/+0.034 | −0.4%/+0.4% |
| PTS2 temporal score, tubule RNA | +0.025/+0.054 | −0.080/+0.001 | approximately 0%/−0.1% |
| Whole-PT temporal score, PT-cell RNA | +0.119/+0.019 | −0.032/+0.063 | −0.1%/+0.5% |
| PTS2 temporal score, PT-cell RNA | +0.041/+0.005 | −0.054/+0.022 | −0.4%/−0.3% |

After adding the whole-PT temporal score to the nuisance model, held-out position prediction of the opposing-expression contrast remains +6.6%/+8.2% in tubule RNA and +5.3%/+5.9% in PT-cell RNA. The analogous PTS2-conditioned gains are +6.4%/+8.0% and +5.3%/+5.7%. With both the temporal score and healthy PT identity included, the gains span +6.4–6.8%/+7.9–8.2% in tubule RNA and +4.9–5.3%/+5.8–5.9% in PT-cell RNA across the four score definitions (whole PT or PTS2, with or without healthy-position subtraction). Controls have no positive material gain. The temporal signatures therefore give little explanation of the contrast's spatial organization at this timepoint. The result is conditional on an external expression proxy with imperfect transferability, rather than a direct measurement of local injury timing. It is appropriate as sensitivity analysis and strengthens the case for a position-associated expression response.

### 3. CYP7B1 and oxysterol metabolism

The externally defined Reactome 27-hydroxycholesterol synthesis/processing pathway contained five measured, integration-withheld genes (*Akr1c18, Akr1d1, Cyp27a1, Cyp7b1, Hsd3b7*). At COAST 0.8–0.9, pooled *Cyp7b1* counts per 10,000 transcripts were 20.34/23.01 in control PT-cell RNA and 0.935/0.222 in injured PT-cell RNA. The major rise in healthy expression begins past 0.7. This agrees with the known medullary S3 localization and marked loss in IRI (Zhang et al.).

However, central S2 has only 0.9%/0.2% detectable *Cyp7b1* PT-cell aggregates after IRI, versus 12.2%/8.1% in controls. The raw *Cyp7b1* position correlations are +0.072/+0.030 (PT-cell) with negative held-out gain. A control-subtracted deficit can show a strong negative position slope because it incorporates the control baseline function by construction. The five-gene pathway's actual expression correlations are −0.046/+0.012 and held-out gains −0.2%/−0.1%. At fixed position, anatomy and identity, correlations of the *Cyp7b1* deficit with *Hmox1* are +0.008/+0.023, while correlations of the pathway deficit with the injury contrast are +0.073/−0.009. *Acsl4* is induced broadly, but its association with deficit is weak and inconsistent. *Atf3, Chac1* and *Slc7a11* have sparse capture and *Gpx4* is absent from the common measured set. Thus we have positional oxysterol-pathway loss with limited support for the specific proposed coupling within S2. [Zhang et al., JASN 2026](https://doi.org/10.1681/ASN.0000000857).

The manuscript can cite this causal study when discussing why loss of late PT metabolic specialization could matter. Measuring 27-hydroxycholesterol, lipid peroxidation, and ferroptosis-defense proteins would be required to test the specific mechanism in our tissue.

### 4. Regional vascular and stromal expression

The previously measured fibrinogen/SPP1 tissue clustering is robust. We tested whether it tracks a predefined capillary endothelial expression panel (*F3, Serpine1, Icam1, Sele, Vcam1*) in distinct annotated capillary cells located in 75–150 or 75–300 µm annuli around the central-S2 target tubule. Analyzed PT outcomes used counts from PT-assigned nuclei. Models accounted for t, depth, ray and glomerular proxies, tubule morphology, target and source library, source-cell abundance, and neighborhood composition. The source metadata matched the h5ad nucleus coordinates and recorded original library totals. Actual retained count libraries were used for normalization.

At 150 µm, at least one capillary marker was detected around 96%/95% of injured targets, with 676/1,134 target cross-sections having at least five annotated capillary source cells. The capillary transcript score correlated with fibrinogen at +0.038/+0.018 after 500-µm tile adjustment. Held-out gains were −0.2%/−0.7%. At 300 µm the corresponding correlations were −0.083/+0.015 and gains −0.7%/−0.1%. Individual markers and *Spp1* did not consistently improve prediction across kidneys. Fibroblast and neutrophil source-cell support was sparse, so the small available subsets cannot adjudicate their role. This is evidence against a practically predictive association with the measured vascular transcriptional signature, conditional on the stated models. Blood flow, clot formation and vascular function were not assayed.

Thus the regional patch result in Fig. 4h should describe tissue-associated variation after position adjustment. Prior intravital research provides physiological mechanisms to test ([Dominguez 2022](https://doi.org/10.1152/ajprenal.00162.2022), [Bordoni 2023](https://doi.org/10.1038/s41467-023-40037-y)).

### 5. Does the late PT specifically gain mitotic competence?

We used independent, integration-withheld S-phase and G2/M marker reads in PT-cell aggregates, conditional on a tubule having at least one phase-marker read. This gave 1,919/2,712 injured tubules and 7,050/8,116 marker reads. A binomial count model contrasts G2/M versus S-phase transcript reads, with library, anatomy, segment and segment-by-injury-balance terms in the baseline. Addition of continuous-position main and interaction terms improved held-out binomial log loss by −0.022%/+0.039%. The interaction alone added 0.028%/0.033%, approximately the same as the second control (+0.034%). The direction of the fitted coefficient was positive in both injured kidneys, but the incremental prediction was negligible. This agrees with F-092's additive-scale concern. The observed increase in E2F and other cell-cycle markers supports cycling-associated RNA without demonstrating increased mitotic completion.

## Candidate writing approaches

### A. Preferred — continuous positional remodeling of the injury response

**Proposed section title:** COAST resolves distinct injury-associated programmes within the proximal tubule

This approach joins the existing loss of normal PT molecular functions (a–d) to the continuous reorganization of an injured epithelial programme (e–g) and local tissue geography (h). It has the strongest direct positional test and substantial independent biological precedent. The Buse markers support the biological interpretation without requiring a new panel in the locked figure. The external temporal score and cell-restricted validation belong in Extended Data.

**Results (insert after the existing paragraph on Fig. 4d)**

We next asked how the expression of injury-associated programmes differs within individual PT segments. Fibrinogen and *Spp1* were most strongly induced toward the beginning of S2, whereas KIM-1 and markers of dedifferentiation increased further along the PT (Fig. 4e). Among 31 genes with replicated injury-associated gradients within S2, 17 declined with position, including *Igfbp7*, *Spink1* and *Spp1*, and 14 increased, including *Havcr1*, *Hmox1* and *Anxa3* (Fig. 4f,g). The gradients persisted in the central portion of S2 among cross-sections assigned to S2 in both the original COAST fit and a fit excluding injury-responsive and target genes from integration. After accounting for physical tissue location and additional anatomical covariates, adding continuous position reduced held-out prediction error for the contrast between the two programmes by 6.5% and 8.0% in the two injured kidneys. Corresponding gains in counts assigned to PT cells were 5.2% and 5.7%, and the gradients persisted when accounting for a signature of early versus repairing PT derived from an independent IRI time course (Extended Data Fig. X).

The later S2 response also included four additional markers of the reversible injured epithelial phenotype described in lineage-tracing studies (*Krt18*, *Lgals3*, *S100a6* and *Sfn*). Their combined expression increased along central S2 in both injured kidneys, including in PT-assigned cells, and the trend persisted when each marker was omitted in turn (Extended Data Fig. X, Buse et al. 2024). Together with the rising E2F-target expression, this indicates that the extent of dedifferentiation- and cycling-associated expression varies within the S2 annotation.

To determine the relationship between this pattern and local tissue geography, we measured spatial clustering after accounting for axial position. Fibrinogen and *Spp1* remained clustered in the tissue, whereas much of the clustering of KIM-1, *Krt20* and cell-cycle genes was accounted for by segment and axial variation (Fig. 4h). Thus, ischemic injury altered both the expression programmes encountered along the PT and their distribution across neighboring tubules. The patterns were observed in both injured kidneys relative to two controls at a single sampling time.

### B. Metabolic-remodeling approach

**Possible lead:** The PT loses late-segment metabolic specialization and gains a graded epithelial injury response.

This is an effective bridge from the established role of late-PT metabolism into e–g. Retain CYP7B1 as a late-metabolism example and HMOX1 as a subsegment injury marker, with the mechanistic connection attributed to published experiments. The lack of matched-position coupling makes a CYP7B1-driven S2 mechanism premature.

### C. Injury progression or repair-state approach

**Possible lead:** The response to ischemic injury differs continuously between early and late S2, with later S2 expressing a dedifferentiation-associated programme.

Use the external temporal signature as a sensitivity and retain the reversible STC marker overlap. The exact sample time is unknown, the temporal scores do not resolve an axial injury front, and phase-specific expression cannot establish lineage fate. A longitudinal mechanism-centered version will require independent timepoint data.

### D. Regional-tissue response approach

**Possible lead:** The injured PT is organized by axial molecular variation and regional tissue-associated injury expression.

This framing is best for the final paragraph and Discussion. Fibrinogen/SPP1 patches persist after positional adjustment, while the continuous S2 gradients are the primary evidence that segment averages lose information. The measured capillary transcript panel gives little explanatory power and the candidate physiological origin of regional fields remains open.

**Discussion prose accompanying the preferred Results**

Following IRI, proximal tubular responses vary by segment, local environment and stage of repair. Single-cell studies previously described fibrinogen-rich cortical and KIM-1-rich outer-stripe PT populations, while lineage tracing demonstrated that surviving PT epithelium can transiently acquire an injured dedifferentiated phenotype. Our continuous reconstruction adds the ability to locate changes in the relative expression of these programmes within S2. Differences in ATP recovery across the PT and a relationship between loss of oxysterol metabolism and ferroptotic susceptibility in injured proximal straight tubules provide biological context for the spatial loss of metabolic specialization. The persistence of localized fibrinogen/SPP1 expression after accounting for PT position further suggests that regional injury environments contribute to the heterogeneous epithelial response. Measuring longitudinal changes at matched anatomical positions will help determine how positional susceptibility, local injury timing and tissue conditions shape recovery.

## Reproduction

Run in the analysis environment with the current v4fix COAST fit, its fingerprinted injury-gene-withheld coordinate, validated PT-cell assignment, and the public external reference tables from notebooks 94 and 105.

```bash
python analysis/paper/aki_literature_story_test.py
python analysis/paper/aki_literature_external_time.py
python analysis/paper/aki_literature_region.py
pytest tests/test_aki_literature_story.py tests/test_aki_last_row.py
```

Outputs are under `results/paper_figures/fig5_aki/literature_story_test/`. `manifest.json` records exact measured gene lists, withheld membership, and matched central-S2 counts (676/786 control and 717/1,196 AKI tubule profiles, 646/767 control and 693/1,170 AKI PT-cell aggregates). Both cell-validation and withheld-coordinate fingerprint guards were exercised. Continuous prediction adds position to label-restricted, anatomically adjusted models and holds out full 500-µm tiles conditional on the reconstructed coordinate. The external signature uses public replicate-level pseudobulks, with independent Cheung transfer at 12 and 24 hours only. No new disease-level significance claim is made.
