# Spatial Separation of Glucose Reabsorption and Gluconeogenic Entry in the Human Cortical Proximal Tubule (`F-136`)

December 21, 2026 | Proposed Extended Data figure and Results/Discussion text built on current COAST (`v4fix`) and external Chen/Census/Lake donor references.

## Draft Results / Discussion Text

> **Human cortical PT separates glucose reabsorption from gluconeogenic entry and alternative-sugar catabolism.**
> Because the solute-transport block preserves its relative longitudinal arrangement across species (**Fig. 5e–g**; `F-134`), we asked whether intracellular metabolic pathways that co-localize with bulk glucose uptake (*SLC5A2*/SGLT2) in the mouse early PT remain coupled to it in human cortex. Across all PT-enriched orthologs (`PT enrichment > 0.5` in both species) co-localized with *SLC5A2* in mouse (`r > 0.5`, `n = 230`; `n = 171` restricted to mouse-structured genes), solute-carrier transporters stayed tightly coupled to *SLC5A2* in human (`n = 23`, median `r = +0.76`; `n = 20`, `+0.77` among mouse-structured genes), including basolateral glucose exit *SLC2A2*/GLUT2 (`r = +0.93` mouse to `+0.77` human; **Extended Data Fig. X a–b**). By contrast, metabolic enzymes (`n = 64`, median `r = +0.27`; `n = 50`, `+0.45` among mouse-structured genes) and other PT-enriched genes (`n = 143`, `+0.21`) frequently detached.
>
> The clearest metabolic detachment was the entry route of renal gluconeogenesis from pyruvate: mitochondrial pyruvate carboxylase (*PCX*, correlation with *SLC5A2* `+0.80` in mouse versus `−0.90` in human; expression-weighted center `0.41 → 0.62`), the mitochondrial dicarboxylate/malate carrier that feeds cytosolic PEPCK (*SLC25A10*, `+0.79 → −0.67`, center `0.41 → 0.57`), and cytosolic phosphoenolpyruvate carboxykinase (*PCK1*, `+0.57 → −0.89`, center `0.43 → 0.66`), together with *PKLR* (`+0.85 → −0.57`) and glucose-6-phosphate translocase *SLC37A4* (`−0.63`; **Extended Data Fig. X b**). In parallel, PT-enriched enzymes of alternative-sugar and polyol catabolism—sorbitol dehydrogenase (*SORD*, `+0.89 → −0.51`), *DCXR* (`+0.95 → −0.93`), and *MIOX* (`+0.90 → −0.71`)—and the *de novo* NAD⁺ gatekeeper *ACMSD* (`+0.85 → −0.86`) detached from early *SLC5A2* toward the late human PT. Independent segment-level donor profiles (Chen microdissection, 3 mice; Census, 6 mice; Lake normal human cortex, 10 donors) replicated this separation directionally: *SLC5A2* (0/10 Lake donors positive) and *SLC2A2* (3/10) remained early-enriched in both species, whereas *PCX* (9/10 Lake positive vs. 0/9 mice), *SLC25A10* (7/10), *PCK1* (10/10), *PKLR* (8/10 vs. 0/9 mice), *SORD* (9/10 vs. 0/9 mice), *DCXR* (9/10 vs. 0/9 mice), and *ACMSD* (10/10 vs. 0/9 mice) shifted to late-PT enrichment in human cortex (**Extended Data Fig. X c**).
>
> These transcript-level profiles nominate a concrete physiological hypothesis: whereas mouse PT co-locates bulk glucose uptake with gluconeogenic entry and alternative-sugar processing in the early tubule, human cortical PT keeps the transepithelial glucose-transport module early while spatially displacing gluconeogenic entry and polyol catabolism downstream. Because our COAST human data derive from two cortical sections of a single healthy donor and measure steady-state mRNA rather than metabolic flux—and several detached enzymes (*SLC25A10*, *PKLR*, *SORD*) have modest gradient amplitudes (0.6–1.7 log₂)—direct flux and protein measurements across multiple donors will be needed to test whether this transcript separation reflects functional partitioning of glucose reabsorption and synthesis.

---

## Draft Extended Data Figure Legend

- **a**, Human longitudinal profile correlation with *SLC5A2* (SGLT2) for all PT-enriched orthologs (`PT enrichment > 0.5` in both species) that co-localize with *SLC5A2* in mouse (`r > 0.5`), grouped into Reactome SLC transporters (`n = 23`, median `r = +0.76`), Reactome metabolic enzymes (`n = 64`, `+0.27`), and other PT-enriched genes (`n = 143`, `+0.21`). Circles and vertical bars denote medians and interquartile ranges; dashed line marks `r = 0`. Highlighted points show conserved basolateral glucose transport (*SLC2A2*, blue) versus detached gluconeogenic-entry (*PCX*, *SLC25A10*, *PCK1*), polyol/alternative-sugar (*SORD*, *DCXR*), and NAD⁺-gatekeeper (*ACMSD*) enzymes (red).
- **b**, Continuous 20-bin COAST expression profiles (section-centered log₂[CPM + 2] on normalized PT position `0.10–0.90`; thin lines, individual sections; bold lines, species means; blue, 2 healthy mouse kidneys; red, 2 healthy human cortical sections from 1 donor; pastel shading marks S1, S2, and S3 zones) for glucose uptake (*SLC5A2*, *SLC2A2*) versus gluconeogenic entry (*PCX*, *SLC25A10*, *PCK1*) and polyol catabolism (*SORD*). Subtitles report mouse → human profile correlations with *SLC5A2*.
- **c**, Independent segment-level replication (`S3 − S1` log₂ expression contrast) across Chen microdissected mice (`n = 3`, dark blue triangles), mature Census mice (`n = 6`, light blue circles), and Lake normal human cortical donors (`n = 10`, red circles; outlined red circle, Lake median). Right column reports the fraction of Lake human donors with `S3 > S1` (`> 0`).

---

## Reproducibility

```bash
conda run -n kidney-pseudospace python analysis/paper/fig5_sglt2_gluconeogenesis_separation.py
```

Outputs: `results/paper_figures/fig5/transport_metabolism_story/fig5_sglt2_gluconeogenesis_separation.{png,pdf}`.
