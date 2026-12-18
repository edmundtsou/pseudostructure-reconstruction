# Fan-lab (JEFworks) Discussion sections: format and content (read in full, 2026-12-18)

Sources (PMC OAI full text): STdeconvolve (Nat Commun 2022, PMC9055051), MERINGUE (Genome Res 2021, PMC8494224),
STalign (Nat Commun 2023, PMC10709594), CRAWDAD (Nat Commun 2025, PMC11699133), SEraster (Bioinformatics 2024,
PMC11226864), STcompare (Bioinformatics 2026, PMC13577157).

## Format

| Paper | Paragraphs | Words |
|---|---|---|
| MERINGUE | 3 | 465 |
| STdeconvolve | 3 | 762 |
| CRAWDAD | 6 | 1,074 |
| STalign | 7 | 1,181 |
| SEraster | 9 | ~1,100 |
| STcompare | 6 | 1,412 |

- One untitled section, no subheadings, no bullets, no new results or figures. Supplementary figures are cited to
  back limitation claims (e.g. STdeconvolve Fig. S19-S20, STcompare Fig. S12-S13).
- Long paragraphs (often 150-300 words). Connectives: "Still,", "Likewise,", "Further,", "As such,", "In this manner,",
  "Notably,", "Though we have shown ..., ...". Enumerated limitations in CRAWDAD: "First, ... Second, ... Third, ...
  Finally, ...".
- Hedged throughout: "may", "potentially", "we anticipate", "we caution", "we recommend".

## Order (same in all six)

1. **Recap paragraph.** Need sentence, then "Here, we presented X, which ...", then one sentence per Results section in
   order ("We have shown/demonstrated/validated ..."), with the comparison stated plainly (STalign "outperforms affine
   transformations alone"; STdeconvolve "competitive performance to reference-based deconvolution approaches when an
   ideal single-cell transcriptomics reference is available and potentially better performance in more realistic
   circumstances"). Biology appears only as one recap sentence (MERINGUE: Tacr1 dimorphism).
2. **Limitations, framed as assumptions** (roughly half the section). Template (STdeconvolve): "Though we have shown
   that X can effectively ..., its use of Y relies on several underlying assumptions, which may present limitations when
   these assumptions are not satisfied." Each limitation: mechanism -> when it fails -> what the user sees or should do
   (STdeconvolve: "Still, when such failures happen, STdeconvolve will indicate to users ..."; CRAWDAD: "we recommend
   choosing d based on the biological constraints of the analysis"). Parameters are discussed with a worked example
   (CRAWDAD 10 / 50 / 100 um). Inherited limits of the core algorithm are named (STalign: "as STalign is based on an
   LDDMM transformation model for alignment, it inherits the same limitations").
3. **Scope and technology trends.** Resolution and scale (STdeconvolve: sub-cellular platforms; STalign/SEraster:
   runtime scaling, rasterization). "amenable to any SRO technology for which ..." (CRAWDAD), with a caution for
   spot-based data.
4. **Complementarity, not competition.** "we find MERINGUE to be complementary to ...", "STalign complements
   gene-expression-based approaches ...", "STcompare may be integrated with other complementary spatial analysis
   methods".
5. **Closing sentence or paragraph.** "Overall, we anticipate X will ... to reveal ... across various physiological
   axes" (STalign); "across axes of interest such as health and disease or development" (CRAWDAD); "To conclude, ..."
   (SEraster).

## Mapping to the COAST Discussion (proposal)

1. Recap: need -> "Here, we presented COAST, which ..." -> one sentence per Results section (validation, continuous vs
   discrete, mouse-human, AKI), each with its comparator.
2. Assumptions: identical repeated units with one shared axis; each unit a cross-section at one position; pure units of
   one cell type. Failures with evidence: intestine villi (second axis, V-shape), liver tiles (mixed units); the
   marker-score fold flag as the user-facing check.
3. What the coordinate means: expression distance, not physical length or time (testis: COAST spacing follows
   expression change, r = 0.92; even spacing estimates time when sampling is uniform). Inherits principal-curve limits
   (ElPiGraph: local minima, multiple starts).
4. Scope: other repeated structures (testis cycle; partial coverage); spot-based data needs care (SpaceFold contrast).
5. Complementary to cell-level pseudotime and to spatial-domain methods; close with "across axes of interest such as
   health and disease".
