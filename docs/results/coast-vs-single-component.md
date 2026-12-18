# COAST against a single principal component (2026-12-18)

The other-organ results (F-006 testis, F-014 liver, F-015 cortex) were judged mainly against shuffled truth. Any axis that
follows the tissue beats a shuffle. F-014 and F-015 list PC1 and PC2 scores too, but draw no conclusion from them. This check scores COAST against the simplest real alternative on the same data: one
principal component, or for a cycle the angle in the plane of the first two. Script:
`analysis/other_tissues/pc_baselines.py`.

| Tissue | Truth | COAST | Simple alternative |
|---|---|---|---|
| Kidney, whole nephron (8 sections) | segment order | 0.94–0.98 | PC1 0.78–0.86; angle 0.78–0.93 |
| Kidney, within the PT | S1–S3 order | 0.72–0.93 | PC5 0.71–0.93 |
| Testis (324 tubules, 2 mice) | published stage angle | 0.96 (0.98 when cut freely) | angle 0.995 |
| | germ-cell stage class | 0.92 (0.95 when cut freely) | angle 0.95 |
| Cortex (844 neurons) | layer rank of the cell type | 0.749 | PC1 0.721 |
| | layer rank of the 20 nearest neurons | 0.911 | PC1 0.903 |
| Liver (26,615 hepatocytes) | portal–central distance ratio | 0.690 | PC2 0.806 |

Values are absolute Spearman correlations. An angle has no natural start, so it is cut where it fits best; "cut freely" gives COAST the
same freedom.

## Reading

**The whole nephron needs the curve.** No single component orders the segments from PT to collecting duct. COAST does, in all
eight sections.

**The other organs do not.** In the liver, PC2 alone beats COAST (95% interval of the difference −0.12 to −0.11). Liver is therefore weak support for COAST: cleanly
segmented hepatocytes do carry the zonation, but one component reads it better. In the cortex the two are equal
within 0.03, and the interval for the neighbour-based truth includes zero (−0.005 to 0.022). The cortex layer ranks are
expression-derived cell types, so they are not an independent truth.

**Within the PT, one component does as well on S1–S3 order.** Component 5 matches COAST in both fits. Nobody could pick it
without the labels, and three ordered labels are a coarse test, so this does not show that the two give equal positions.

**In the testis, the partial-coverage gain comes from joint integration.** F-006 reports that COAST places tubules with
10–16° error when an arc of stages is missing from one mouse, against 20–38° for scPrisma. The plain angle, on the same
Harmony embedding, does about as well:

| Stages deleted from mouse 0305 | COAST | Angle of components 1–2 |
|---|---|---|
| none | 10.0° | 9.5° |
| 0–120° | 10.4° | 11.8° |
| 120–240° | 13.3° | 14.3° |
| 240–360° | 16.0° | 17.1° |
| 60–240° | 11.9° | 14.3° |

COAST is 1 to 2.4° better with an arc missing. Most of the difference from scPrisma is already there before any curve is fitted. The scPrisma
run used ComBat-corrected data, so that comparison tests the two pipelines, and the curve is only one part of it.

## Consequence for the paper

The testis supplement should include the angle as a baseline, or describe the result as joint integration plus a curve. The
claim that COAST spaces tubules by expression distance is separate and was not tested here. A stronger generality test needs
a tissue whose order runs through several components, as the nephron does.

## Reproduce

```bash
python analysis/other_tissues/pc_baselines.py --testis-dir <testis data folder>
```

Outputs are in `results/other_tissues/pc_baselines/`. The kidney rows read the stored fits; the other rows refit COAST.
