# Injury flattens positional identity from the S2 segment onward (Fig. 6 story draft)

Draft arc for Fig. 6, broad to specific, built to parallel the Fig. 5 story (switch waves → intermediate state →
pathways → genes). Numbers come from the single-axis outputs of 2026-11-18 (`results/paper_figures/fig6/screen`,
`fig6/shape_clusters`, `fig6/placement`). The switch and tubule-state numbers were computed in a scratch analysis and
are not yet in a tracked script. Two control and two ischaemia–reperfusion kidneys: descriptive, not confirmatory.

## Arc

1. **Order is kept.** Injured tubules keep their order along the PT, also on an axis rebuilt without 3,635
   injury-responsive genes (placement check, passes). Everything below therefore reads position, not a scrambled
   axis.
2. **Broad shift: the late transition moves earlier and flattens.** Of 255 genes graded at least twofold between S1
   and S3 in both controls, control switches fall in two waves, near 0.35 and 0.66. These are the same two waves as
   the mouse of Fig. 5. After injury, the early wave stays put (median 0.355 → 0.348). The late wave moves earlier
   (0.66 → 0.56; 54 of 174 late genes earlier by ≥ 0.1 in both injured kidneys, 9 later). The S1–S3 contrast shrinks
   to 0.41× (0.29× for genes rising toward S3).
3. **Intermediate / tubule state: tubules fall below control levels of every segment program from S2 on.** We scored each tubule on the S1,
   S2 and S3 programs defined by the control switches (z-scored on control tubules, same probe panel). In control
   kidneys, nearly every tubule carries one program: S1, then S2 between the waves, then S3. Only 0–4 % carry none
   (11 % at the far end of Ctrl1A2). In injured kidneys, tubules carrying none rise along the PT: 5–9 % early,
   41–48 % at mid-PT, 83–86 % at 0.6–0.8 and 92–98 % at the end. On the injury-blind axis the values are 49/47 %,
   87/84 % and 98/96 %. The S2 state is gone throughout the injured PT. Over the same positions the injury program
   (18 markers) climbs from about 2.4 to 6.5 control s.d. and cell-cycle genes peak late. Injury load and loss of
   identity thus share one geography: from mid-PT to the end.
4. **Genes: two opposite shape classes.**
   - 424 changed genes (clusters 3 and 4) rise toward S3 in control but peak in S2 and fall through S3 after injury.
     They include the S3 transporters *Slc6a13*, *Slc22a2* (OCT2), *Slc5a8*, *Slc23a1* and *Slc10a5*, and the PT
     identity factors *Hnf1a* and *Hnf4a*.
   - 217 genes (clusters 1 and 2) rise into S3 after injury: *Hmox1*, *E2f1*, *Tk1*, *Smc4*, *Tnfrsf12a*, *Odc1*.
5. **Pathways: differentiated metabolism exchanged for growth.**
   - Lost from S3: the sets of clusters 3/4, namely oxidative phosphorylation, TCA cycle and respiratory electron
     transport, mitochondrial fatty-acid β-oxidation, peroxisome and lysosome.
   - Gained in S3: the sets of clusters 1/2, namely E2F, G2-M, mitotic spindle, Myc targets, splicing and rRNA
     processing.

   58 sets in all (0 in either mixed split).
6. **Specific genes: regulator, repair state and transport consequence.**
   - *Hnf4a*, the PT master regulator, is flat in control. After injury it falls only in the late PT, from about
     3.0 to 2.0–2.5 log2 by the end.
   - *Sox9*, the injury-repair progenitor marker, and *Mki67* / *Top2a* rise along the injured PT and peak at its end.
   - The cost to transport: late transporters fall at the end of the injured PT and handoffs move or disappear. The
     cystine partner *Slc7a13* is about 4 log2 lower; also *Slc5a8* (SMCT1), *Slc6a13* (GAT2) and *Slc22a12* (URAT1).
     On the single axis, 8 of 44 eligible handoffs shift and 5 are lost.

One sentence: injury leaves the S1 program intact but flattens positional identity from S2 onward (gradients persist at about 0.4x; the S2 and S3 programs fall below control levels). The loss deepens
toward the end of the PT in step with injury load, and replaces oxidative and transport programs with proliferation
and repair.

## Panel mapping (proposal)

| Panel | Content | Source |
|---|---|---|
| a | Maps + placement (order kept) | existing f6_maps, f6_placement |
| b | Switch positions, control vs IR (mirrored, as Fig. 5b) | new |
| c | Fraction of tubules per program state along x (S1 / S2 / S3 / none), plus the injury score | new |
| d | Shape-cluster heatmap (641 genes, 4 classes) | existing |
| e | Pathway profiles: OxPhos / FAO / lysosome falling vs E2F / G2-M rising | existing f6_pathways_main |
| f | *Hnf4a*, *Sox9*, *Mki67* curves | new examples |
| g | Handoffs / late transporters (cystine) | existing f6_handoff_* |

*Havcr1* (old panels b, c) folds into c as part of the injury score, or goes to Extended Data.

## Open items

- Category A (within-segment calls) fails its decoy rule on the single axis (false share 0.14 > 0.10). The old
  within-S2 panel (*Cyp4a14*, *Agt*, *Cyp24a1*) should move to Extended Data or be dropped. *Agt* is no longer a
  shape change.
- The handoff numbers in `results_fig5_fig6.md` (lactate 0.33 → 0.40, glucose, neutral amino acid) predate the
  single axis. The current shifted pairs are Slc6a19/Slc6a13, Slc6a8/Slc6a13, Slc5a9/Slc5a3, Slc16a10/Slc16a4,
  Slc16a10/Slc16a9, Slc22a6/Slc22a2, Slc22a8/Slc22a13 and Slc39a5/Slc39a8. Recheck before quoting.
- The programs are defined on control switches, so the "none" state measures loss of control identity by design.
  The control rate (≤ 4 %) is the reference, and the IR rise is the observation. Two further checks would back it:
  the same readout against capsule depth instead of COAST x, and with programs defined on one control and tested on
  the other.
- Move the switch and tubule-state analysis into a tracked script (`fig6_states.py`) before the figure is built.
- **How tubules without a segment program are still ordered.** "None" means every program score is below the control
  mean, not that the gradients are gone. 89 % of graded genes keep their sign in both injured kidneys, at 0.41x the
  contrast, and the axis uses the whole gene space, not the 255 program genes. In the late half, these tubules still
  track capsule depth (Spearman 0.54 and 0.37, against 0.56 and 0.61 for all late control tubules). The axis
  rebuilt without injury-responsive genes agrees (0.91, 0.92). Across the whole PT, depth order is weaker in the
  injured sections (0.43 and 0.29, against 0.57 and 0.64), so placement there is less precise. Report it as a
  caveat.

## Alternative stories tested (2026-11-28, scratch analyses)

1. **Transport tasks lost by position (holds, strongest functional candidate).**
   - Setup: 80 PT transporters expressed in control. Each is placed at its control peak, and its change after injury
     is measured at that peak.
   - S3 transporters fall most: mean −1.31 log2, 51 % at least twofold lower in both injured kidneys. S1: −0.48 and
     15 %. S2: −0.34 and 6 %, so S2 is relatively spared.
   - S3 losses: *Slc7a13* −3.7, *Slc22a7* −3.7, *Slc5a8* −2.8, *Slc22a13*, *Slc23a1*, *Slc16a4/9*, *Slc6a13*,
     *Slc22a2*.
   - In S1 the loss is selective: phosphate (*Slc34a1* −1.5, *Slc34a3* −2.2), *Slc22a8* (OAT3), *Slc6a19* (B0AT1) and
     *Slc5a2* (SGLT2, −1.1). *Slc2a2* and *Slc13a2* are unchanged.
   - Fits the existing handoff panel and the clinical picture of tubular wasting after AKI, and links to SGLT2.
2. **Two injury responses along the PT (holds).**
   - Of the 300 most induced genes, the 236 with agreeing peaks in both injured kidneys split by position. 163 peak in
     the last fifth: *Havcr1*, *Gdf15*, *C3*, *Tnfrsf12a*, *Trp53*, *Lgals1*, *Nqo1*, *Plin2*.
   - 41 peak early: *Cyp24a1*, *Cyp4a14*, *Lgmn*, *Ctsb*, *Ctsz*, *Cxcl16*, *Slc13a1*. This is a lysosomal and
     metabolic response rather than damage.
   - Hallmark levels: mTORC1, apoptosis, p53 and IFN-γ rise most toward the end. TNF-α/NF-κB and EMT are raised
     evenly along the PT.
3. **Uniform shift, not a mosaic (holds; supporting result).**
   - Late PT (x ≥ 0.68): no injured tubule reaches the 10th percentile of the control S3 score. The injured
     distribution is unimodal-ish (two close components), and neighbour similarity matches controls (0.22–0.23
     against 0.08–0.19).
   - The late change is therefore a population-wide shift, not intact tubules mixed with lost ones. This is a
     tubule-level result that segment means cannot give. In this injury model at this time point it may reflect
     severity.
4. **Positional regression, injured late PT resembling earlier PT (rejected).**
   - After centring, each injured position best matches the same control position: 0.1→0.06, 0.5→0.56, 0.7→0.67
     (r 0.65–0.91).
   - Relative order is kept and only amplitude is lost, which also answers why injured tubules can still be ordered.

## Full exploration of the 5,496 screened genes (2026-11-28, scratch: session scratchpad `aki_story/c1–c9.py`)

Nulls: the two mixed splits (one control and one injured kidney per side) for curve statistics, and the control
kidneys for tubule-level statistics. Prior AKI work on the retired package pseudostructure (notebooks 91–114) is cited
where a result repeats it.

**Gene-level decomposition (c1)**
- **Level:** 185 genes shift ≥ 2-fold in mean level (81 up, 104 down). The mixed splits give 0 and 0.
- **The effect grows along the PT.** Genes ≥ 2-fold changed at a position, in all four control–injured pairs:
  94 at x = 0.1, 118 at 0.3, 150 at 0.5, 249 at 0.7, 342 at 0.9. The mixed splits give 0 at every position.
- **Gradients flatten but keep their shape** (484 genes graded ≥ 2-fold in control).
  - The median amplitude ratio is 0.46 (mixed splits 0.97 and 1.15), and the shape correlation stays at 0.91.
  - By control peak: S1-peaking genes 0.59, S2 0.47, S3 0.26 (repeats notebook 91's gradient survival).
- **Shape classes:**
  - 170 flattened, 106 preserved, 35 reversed, 144 with a gradient only after injury, 7 amplified.
  - Preserved gradients include *Slc5a2* (SGLT2), *Slc5a12*, *Slc2a2*, *Miox*, *Kap*, *G6pc* and *Slc6a18*. Their
    gradient is kept while the level falls.
  - Gradients new after injury include *Havcr1*, *Gdf15*, *Hmox1*, *Itgb6*, *Cldn1* and *Fga/Fgb/Fgg*.

**Metabolism and regulators (c7)**
- Gluconeogenesis holds in the early injured PT and falls toward the end: *Pck1* 5.0 → 2.3/3.6 log2 at x = 0.9, with
  *Fbp1*, *G6pc* and *Aldob* the same. This fits the reported loss of PT gluconeogenesis after AKI (Legouis 2020;
  verify before citing).
- Late-PT-only falls: *Hnf4a* (3.0 → 2.2/2.6), *Hnf1b* (gradient 0.9→2.0 lost), *Ar* and *Esr1* (S3 rise lost).
  The *Ar* part repeats notebook 111's androgen S3 result.
- Most TFs (*Sox9*, *Atf3*, *Klf6*, *Stat3*, *Myc*) are not in the screened 5,496.

**Morphology from the segmentation (c2):** an independent modality, not used to build the axis.
- At the end of the injured PT, cross-sections are about half the control area (726 / 1,093 against
  1,520–1,583 µm²), less elongated (aspect ratio 1.5 against 2.1) and denser in counts per bin (12.9–14.4 against
  8.8–9.2).
- Earlier positions are close to control.

**Tubule-level programs (c3, c5, c8)**
- **Two injury programs with opposite geography.**
  - Acute-phase/coagulation program (*Fga*, *Fgb*, *Fgg*, *Serpina1a/d/f*, *Serpina10*, *Lrg1*, *C3*, *Apoa4*):
    +1.9–2.0 control s.d. from x = 0.1 to 0.5, falling to +0.5/+0.8 at the end. Both kidneys agree.
  - KIM-1 injury program: +1.5–1.8 early, rising to +2.7–3.0 at the end.
  - At a given position the two are uncorrelated (residual ρ 0.00).
  - The acute-phase program forms strong tissue patches: neighbour ρ 0.36–0.39 against 0.06–0.12 in control. It is
    not tied to glomeruli (ρ ≈ 0) or depth (≤ 0.15).
  - Published counterpart: Dixon 2022's injured-PTS1–2 program (holding *Fga*/*Fgb*/*Fgg*) is the only published AKI
    program that peaks early on our axis (x ≈ 0.35; +1.3 against mixed-split maximum 0.31).
  - Kirita's injured-S1/2 and injured-S3 programs both peak late (0.85). On a continuous axis they differ in
    intensity, not location.
- **Within-position axes in the injured kidneys (residual PCA):**
  - PC1 is library size and area, and is the same in control.
  - PC2: KIM-1, Myc and E2F against gluconeogenic and differentiated genes.
  - PC3: NRF2 stress against *G6pc*/fibrinogen.
  - PC4–5: acute phase/complement.
- **Injury raises spatial clustering of almost every program** (proliferation, NRF2, IFN, mTORC1, OxPhos: neighbour ρ
  0.2–0.4 against 0.1–0.2). This repeats notebooks 107 and 110's patchy proliferation and transport loss.
- Residual co-expression modules gene by gene were noise (mean |r| 0.02); not usable at single-tubule depth.

**Ruled out**
- **Positional regression:** each injured position best matches the same control position (r 0.65–0.91).
- **A mosaic of intact and lost late tubules:** no injured late tubule reaches the control S3 10th percentile.
- **Human PT as "injury-like":** per gene, AKI flattening does not predict human/mouse attenuation (ρ 0.04, 308
  genes).

## Candidate stories from the exploration

A. **Two injuries along one tubule (new; recommended lead).**
   - Injury along the PT is not one response growing in strength. An acute-phase/coagulation program occupies the
     early PT and a KIM-1 damage/proliferation program the late PT.
   - The two are independent within tubules, and each forms its own tissue patches.
   - Late PT adds identity flattening, gluconeogenesis and transport loss, and smaller, rounder cross-sections on
     H&E.
   - Published segment programs (Dixon) agree. Kirita's do not separate, which shows what the continuous axis adds.
B. **Injury effect grows continuously along the PT** (94 → 342 changed genes; gradients flatten most where they
   normally peak latest). A clean, broad, fully null-controlled opener for A or C.
C. **Function lost by position:** S3 transport and gluconeogenesis lost; S1 loses phosphate, SGLT2 level and
   amino-acid uptake but keeps its gradients. The SGLT2 gradient survives injury.
D. **Identity flattening** (the earlier draft above): order kept, amplitudes 0.46×, S2/S3 programs below control.

Suggested arc: B (broad) → A (two programs, geography + tubule independence + patches) → C (what each region loses)
→ morphology as the independent check.

## Exploration round 2 (2026-11-28, scratch `aki_story/d1–d5.py`)

**Fibrinogen program: source and rescoring.**
- *Fga*/*Fgb*/*Fgg* are highest in injured PT units (*Fga* 3.4 CP10k against DCT 1.4, AL 0.4, CNT/CD 0.35). It is
  PT's own signal, not spillover.
- *Serpina1a* and *Apoa4* fall after injury and are dropped. The program is rescored as FIB = *Fga*, *Fgb*, *Fgg*,
  *Lrg1*, *C3*.
- *Lcn2* is distal (AL/CD 13 CP10k against PT 1.9), as known. Neutrophil *S100a8/9* sit in AL, not PT.

**Clock confound.** *Dbp*, *Nr1d1*, *Per3* and *Tef* are 1.5–2.5× lower in the injured kidneys in every structure.
That points to a harvest-time difference, or injury resetting the clock (as notebook 91 flagged). A clock effect would
act on level along the whole PT. The late-only falls (*Pck1*, *G6pc*) are positional, so they are not explained by it,
but whole-PT level shifts of clock-controlled genes should carry this caveat.

**External replication of the geography (Kirita 2020, 18 mice, notebook 94's table).**
- Genes induced only in our late PT are S3-weighted in Kirita's injured mice: S3−S1 +0.95 / +1.20 / +1.15 at
  4 h / 12 h / 2 d, against −0.05 for the background, n = 41.
- Genes induced only early are S1-weighted: −0.11 / −2.58 / −0.91, n = 8.
- Both groups are acute (level about 1.1–1.6 at 4–12 h, fading by 14 d). Position separates two responses, not two
  phases.
- Most induced genes (178) rise along the whole PT. Only 8 are early-only and 43 late-only.

**Two injured states with different behaviour per tubule (d3–d5).**
- **FIB is switch-like.**
  - Bimodal per tubule (ΔBIC 868 / 1,267; modes about 5.7 and 1.2 control s.d.).
  - On in 80–85 % of tubules early, 58–65 % at x 0.7, 22–37 % at the end.
  - Patches a few tubules wide: correlation 0.18–0.24 at < 300 px, 0.05–0.09 at 300–1,000 px.
- **KIM is graded and near-universal**: on in 93–100 % of tubules from mid-PT on.
- **Within-position, genome-wide partners (9,562 genes detected in ≥ 5 % of injured PT tubules).**
  - FIB goes with *Cebpd* (C/EBPδ, acute-phase TF), *Xbp1*, *Bhlhe40*, complement *Cfb*/*Cfh*, *Cxcl1*/*Cxcl14*.
    It also goes with differentiated S1/S2 genes (*Slc13a1*, *Slc34a2*, *Cyp4a14*, *Cd36*), and against
    proliferation (*Mki67*, *Top2a*, *Tk1*). Stromal *Col1a1*/*Col3a1*/*Mgp* also co-vary, which suggests an
    interstitial niche or unit contamination; check.
  - KIM goes with *Plau*, *Krt20*, *Krt8*, *Anxa2/3*, *Lgals3*, *Myc*, *Ccnd1*, *Trp53*, *Hmox1*, and against *Pck1*,
    *G6pc*, *Aldob*, *Miox*, *Spp1* and mitochondrial transcripts.
- **State composition along the PT** (FIB on / KIM above median):

  | Region | FIB only | both | KIM only | neither |
  |---|---|---|---|---|
  | early | 0.64 | 0.19 | 0.05 | 0.13 |
  | mid | 0.28 | 0.43 | 0.17 | 0.11 |
  | late | 0.04 | 0.37 | 0.48 | 0.11 |

  - FIB-only tubules stay more differentiated than KIM-only tubules at the same position (early −0.18 against
    −0.74; late −0.94 against −1.47).
  - Late "neither" tubules (11 %) have lost almost everything: differentiation −2.38, area 596 µm², no
    proliferation. These may be the most severely injured or necrotic profiles; check on H&E.

**Revised candidate A, "two injured states along one tubule":**
- The early PT answers injury with a switch-like, patchy, secretory acute-phase state: fibrinogen, complement, C/EBPδ.
  These tubules keep differentiation and do not proliferate.
- The late PT answers with a graded, near-universal dedifferentiated KIM-1/Krt20 state that proliferates and loses
  gluconeogenesis and transport.
- Mid-PT holds both. A late minority has lost all programs.
- The geography replicates in Kirita's 18 mice. Morphology from H&E agrees (late cross-sections half the area).

**To check before claiming:**
- the stromal co-variation of FIB (neighbour bins vs real niche);
- the "neither" tubules on H&E;
- whether FIB patches align with vascular territories;
- the literature on fibrinogen/C/EBPδ in injured PT (full-text reads).

## Curve-only story (2026-11-28, scratch `aki_story/e1–e6.py`)

The user's rule: evidence comes from COAST and the per-section GAM curves alone. External atlases, tissue
coordinates (patches, depth, H&E morphology) and tubule-level statistics do not count. Under that rule the round-2
lead (a switch-like early fibrinogen state) drops out. It was visible only at the tubule level. On the curves, only
4 genes have their largest induction in S1 and fall by ≥1 log2 toward S3 (Fgb, Cyp4a10, Apob, Oplah). Every number
below comes from the curves, and the nulls are the two mixed splits.

**Arc (broad → specific):**

1. **The injury change sits in S3.** A gene is counted if all four IR/control section pairs agree and the change is
   ≥2-fold somewhere along the PT. That holds for 292 genes going up and 350 going down; the mixed splits give 0/0
   and 1/1. Where each gene's change is largest:

   | | S1 third | S2 third | S3 third |
   |---|---|---|---|
   | up genes | 18 | 32 | 242 |
   | down genes | 41 | 40 | 269 |

2. **Healthy gradients flatten and the late switch moves earlier.** This repeats the earlier curve results.
   Median gradient amplitude falls to 0.46 (S3-peaked genes 0.26). The early switch wave holds at 0.35, while the
   late one moves from 0.66 to 0.56 with 0.41× the contrast.

3. **Injury builds new gradients, not only offsets.** For each Hallmark set the test is the change in its
   S3 − S1 gradient (log2, mean over the set's genes). This is a positional statistic, unlike the offset screens
   that fail relabeling in this cohort. Values below are control → IR; all four pairs agree and the mixed-split
   |Δ| is ≤0.02 unless stated:

   | Program | Control gradient | Δ gradient |
   |---|---|---|
   | E2F | −0.02 | +0.44 |
   | G2-M | 0.00 | +0.30 |
   | Myc V1 | 0.02 | +0.28 |
   | IL-6/JAK/STAT3 | 0.10 | +0.25 |
   | Apoptosis | −0.10 | +0.19 |
   | injury genes (Havcr1, Gdf15, Hmox1, Ccn1, Tnfrsf12a, Msn) | −0.14 | +1.45 |
   | gluconeogenesis (Pck1, G6pc, Fbp1, Aldob, Pcx) | −1.16 | −0.84 (null 0.28) |
   | cholesterol homeostasis | +0.27 | −0.37 (gradient reversed) |

   Proliferation programs that are flat along the healthy PT become S3-high after injury.

4. **The four shape clusters of the difference curves are two gains and two losses, all in S3:**
   - cluster 1 (130 genes), up: cell cycle and checkpoints;
   - cluster 2 (87), up: Myc targets, G1/S, mRNA splicing;
   - cluster 3 (175), down: lysosome, OXPHOS;
   - cluster 4 (249), down: TCA, mitochondrial β-oxidation, peroxisome.

5. **Gain and loss begin at different positions.** The measure is the first x where a gene's IR − control
   difference reaches half its maximum, with no baseline (95% CIs are gene bootstraps):
   - cell-cycle gain starts at 0.54 / 0.59 (one value per IR section);
   - Slc transporter loss starts at 0.66 / 0.66, at the healthy S2→S3 switch;
   - cell cycle leads by 0.12 (CI 0.08–0.16) and 0.08 (CI 0.01–0.15);
   - the injury genes are already induced in S1 (half-max at 0.06 / 0.16; Havcr1 +3.6 log2 in S1, +6.5 in S3).

   So the curves separate three ranges: injury markers along the whole PT, proliferation from mid-PT, and loss of
   transport and metabolism only in S3. This is the outline's "segment-dependent decoupling of transport and
   cell-cycle activation", measured on the curves.

6. **Genes:**
   - injury: Havcr1, Hmox1, Gdf15;
   - cell cycle: Pcna, Tk1, Mcm6, Cdt1;
   - metabolism: Pck1, G6pc;
   - transport: the S3 Slc transporters.

**Caveats:**
- Whole-PT offsets include the clock genes (Dbp is in cluster 1's falling tail), so level claims stay out of the
  story. Steps 3–5 use gradients and positions only.
- The onset lead is small next to the gene spread (IQRs about 0.2 wide). It is one statistic, not yet a screen.
  It needs the same test on the injury-blind axis before it goes in a figure.
- Hallmark sets overlap (E2F, G2-M); count them as one proliferation program.

**Panels this suggests:**
- a: genes changed per position;
- b: gradient flattening and the late switch;
- c: Δ gradient by program;
- d: the four shape clusters;
- e: onset curves (injury vs cell cycle vs transport);
- f: example genes.

### Loop iteration 1: position matching on the curves (scratch `f1.py`, `f2.py`)

For each position x of each section, I looked for the position of one control section whose expression profile
correlates best with it.
- **Gene set:** 162 genes that vary ≥2-fold along the PT in both controls. Injury-responsive genes are removed.
- **Shape only:** each section is centred on its own gene means, so level offsets cannot drive the match.
- **Reference:** a single control, never the section itself.

Control against control gives r 0.98–1.00 at every position, and each position matches itself.

| x | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|
| IR2A2 → control x | 0.06–0.11 | 0.16–0.18 | 0.26 | 0.41–0.42 | 0.55–0.56 | 0.62 | 0.68 | 0.80–0.83 | 0.89–0.92 |
| IR2A4 → control x | 0.06 | 0.12–0.15 | 0.24 | 0.38–0.39 | 0.58 | 0.64 | 0.68 | 0.70 | 0.72–0.74 |
| r with the same control x | 0.92–0.94 | 0.88–0.91 | 0.76–0.77 | 0.62–0.64 | 0.61–0.70 | 0.74–0.80 | 0.80–0.84 | 0.74–0.77 | 0.70–0.75 |

**Reading:**
- **Order is kept.** Every injured position matches a control position near its own, so the axis is not scrambled.
- **The S2 core is the least conserved stretch.** The match falls from 0.93 in early S1 to 0.62 at x ≈ 0.4–0.5,
  then partly recovers. This holds even though the injury-responsive genes are excluded.
- **The S1→S2 stretch looks shorter.** Injured 0.3 looks like control 0.25; injured 0.5 looks like control 0.57.
- **IR2A4 never reaches late S3.** Its positions from 0.8 onward match control 0.70–0.74. IR2A2 does reach the end,
  so this is one section of two.

**Status:** a supporting view of step 2 (flattening and the earlier late switch). It is not a new lead by itself.

### Loop iteration 2: transporter handoffs by zone (screen `handoffs.csv`)

There are 44 eligible transporter pairs. Each handoff is where the two transporters' curves cross; the position used
is the crossing of the amplitude-free curves, averaged over the two sections of each condition.

| Control handoff position | n | Median \|shift\| | Called shifted | Lost |
|---|---|---|---|---|
| < 0.45 (S1/S2 boundary) | 17 | 0.025 | 3 | 0 |
| ≥ 0.45 (S2→S3 zone) | 27 | 0.149 | 5 | 5 |

\|Shift\| grows with the control position (Spearman ρ 0.41, p = 0.006).

**Early handoffs hold to about 0.02.** Examples (control → IR):
- Slc5a2/Slc5a10: 0.33 → 0.31
- Slc5a12/Slc5a8: 0.35 → 0.36
- Slc5a2/Slc5a1: 0.38 → 0.37
- Slc22a23/Slc22a12: 0.32 → 0.31
- Slc7a8/Slc7a13: 0.40 → 0.42

**Late handoffs move in both directions or disappear:**
- Moving proximally:
  - Slc6a19/Slc6a13 and Slc6a8/Slc6a13: about −0.28;
  - Slc16a1 and Slc16a12 handing off to Slc16a4 and Slc16a9: −0.35 to −0.46. These four pairs are not called shifted.
- Moving distally:
  - Slc5a9/Slc5a3: +0.28;
  - Slc39a5 handing off to Slc39a8 and Slc39a14: about +0.18.
- Lost: the Slc9a3, Slc30a2 and Abcc4 pairs.

**Reading:** the transporter view of the two switch waves. The S1/S2 boundary is kept to within 0.02, while the
S2→S3 transport boundary dissolves. It fits a "the proximal boundary survives, the distal boundary does not" arc.
It uses only curves already in the screen.

**Caveat:** a few of the large late shifts are not called shifted by the screen's relabeling rule. Quote the called
ones (8 shifted, 5 lost) and present the zone split as description.

### Loop iteration 3: the positional part of the injury response is a single step at the S2/S3 boundary (scratch `f3.py`)

**Method.** I took the IR − control difference curves of the 635 genes that change ≥2-fold somewhere along the PT,
removed each gene's mean offset (82% of the sum of squares is per-gene offset), and ran an SVD.

**Result: one component.**
- PC1 explains 85% of the remaining, positional variance (PC2 9%, PC3 3%).
- Its profile is flat across S1 and S2 (−0.53 to −0.15), then steps up between x = 0.6 and 0.8 (0.49 at 0.7, 0.97 at
  0.8).
- Each IR section alone gives the same PC1 (r 0.999 and 1.000 with the pooled one).
- The step's midpoint is at x = 0.665 (IR2A2) and 0.675 (IR2A4). The control S2/S3 boundary is at 0.679, and the
  control late switch wave at 0.66.
- The mixed splits have 66–74× less total variance, and their components are noise.

**What the loading means.** Per gene, the loading tracks the reverse of the healthy S3 − S1 gradient (Spearman
ρ −0.71):

| Gene group (control gradient) | n | Behaviour beyond the step |
|---|---|---|
| S3-high (>1 log2) | 117 | 97% fall |
| S1-high (<−1) | 80 | 92% rise |
| flat in control | 230 | gain new S3-specific values |

Flat-in-control genes gaining S3 values (positive loading): Havcr1, Hmox1, Gdf15, Itgb6, Pcna, Gtse1, Pold4, Cldn1,
Plin2. Flat-in-control genes losing them (negative loading): Fgb, Fgg, Id1, Pdzk1, Khk, Selenop.

**Candidate one-sentence story.** Injury changes the PT's position-dependent expression in one way, located at the
healthy S2→S3 boundary:
- distal to it, S3 identity collapses toward S1/S2 values;
- the injury and proliferation genes switch on there;
- proximal to it, what changes is mostly a uniform offset.

This unifies the earlier steps:
- S3-weighted change (step 1);
- gradient flattening, which is strongest for S3 genes (step 2);
- the new proliferation gradients (step 3);
- the four shape clusters, as the + and − loadings (step 4);
- the late-handoff dissolution (loop 2).

The same SVD panel (PC1 profile per section, loading vs control gradient) could open Fig. 6 as the broad view.

**Caveats:**
- PC1 summarises 85% of the variance after offsets are removed. The offsets themselves, which include the clock genes,
  are left out of the story.
- The step position is close to the S2/S3 boundary on the shared axis. The injury-blind axis check is still needed to
  rule out the IR placement pulling the step to that boundary.

### Loop iteration 4: the step holds on the injury-blind axis (scratch `f4.py`, `f5.py`)

**Method.** I refitted the COAST GAM curves of the same 635 genes on the same 13,569 PT units with the same library
size (non-mitochondrial counts). Fits were made twice, on the shared axis and on the injury-blind axis (fig6
placement), and the iteration-3 SVD was repeated on each.

| Axis | PC1 share of positional variance | Step midpoint (IR2A2 / IR2A4) | Control S2/S3 boundary on that axis |
|---|---|---|---|
| shared | 0.849 | 0.66 / 0.67 | 0.68 |
| injury-blind | 0.859 | 0.705 / 0.715 | 0.71 |

On the injury-blind axis the boundary is found as the best label split of control units; there the S1/S2 boundary is
0.39.

**Reading:**
- The single-step structure survives when the axis is built without the injury-responsive genes.
- The step moves with the S2/S3 boundary from one axis to the other. It stays at that boundary, so the IR placement
  does not create it.

This clears the main caveat of iteration 3. The "one switch at the S2→S3 boundary" story is now the strongest
curve-only candidate.

### Loop iteration 5: three kinds of change (scratch `f6.py`)

**Method.** Each of the 635 genes is split into two numbers:
- its offset: the mean IR − control change along the PT;
- its step size: the iteration-3 PC1 loading, in log2 between the flat part and the S3 plateau.

A gene counts as "uniform" when its offset is at least twice its step, "step" when the step is at least twice the
offset, and "both" otherwise.

| Kind | n | Up | Genes |
|---|---|---|---|
| uniform (whole PT) | 141 | 81 | up: Fgg, C3, S100a10, Tnfrsf12a, Msn, Tagln2, Tgm2, Lmna, Cfl1, Cstb, Txnrd1, Pgd; down: Acsm3/5, Eci3, Amacr, Pecr, Acox3, Acat1, Ivd, Aldh6a1, Kap |
| step (S3 only) | 125 | 44 | up: S1/S2 genes Slc22a6, Slc22a8, Slc34a1, Slc13a3, Slc26a1, Gpx3, Selenbp1, Cyp4b1, Gatm; down: S3 genes Slc22a7, Slc22a13, Slc22a19, Slc23a1, Slc38a3, Slc15a2, Pck1, Hsd11b1, Akr1c18 |
| both | 369 | 190 | up: Havcr1, Hmox1, Gdf15, Pcna, Tk1, Timd2, Steap2, Pold4; down: Mep1b, Akr1c14, Acadm, Aqp1, Slc7a13, Ehhadh, Khk |

Exploratory Hallmark overlaps (small counts):
- uniform-up: xenobiotic metabolism, complement, ROS, EMT, apoptosis;
- uniform-down: bile acid, xenobiotic, fatty acid metabolism.

**A three-part reading:**
1. **Along the whole PT**, a stress and cytoskeletal response (complement, Tnfrsf12a, S100a10, Msn, Tagln2) goes up,
   and peroxisomal and fatty-acid catabolism goes down.
2. **In S3 only**, segment identity collapses: S3 transporters fall, and the S1/S2 transporters rise there. The S3
   end takes up an S1/S2-like transporter set.
3. **Everywhere but strongest in S3**, the injury and proliferation genes (Havcr1, Gdf15, Hmox1, Pcna, Tk1).

**Caveats:**
- Part 1 rests on offsets, which include the clock genes. Offset-type statistics are not specific at the set level in
  this cohort, although per gene the mixed splits give about 0 genes at ≥2-fold.
- Parts 2 and 3 are positional and hold on the injury-blind axis (iteration 4).
- The kind thresholds (2×) are arbitrary. Only the step group is the clean one.

### Loop iteration 6: how far injured S3 moves toward S2 (scratch `f7.py`)

**Method.** For each gene, I took the fraction of its control S3 − S2 gap that injured late S3 closes. Late S3 means
x ≥ 0.8, S2 is the core between the boundaries, and the median is over genes. The test uses an unselected gene set:
all 199 genes that differ by ≥1 log2 between control S2 and control late S3, whether or not they respond to injury.

| Section | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 |
|---|---|---|---|---|
| fraction of gap closed | 0.01 | −0.01 | 0.27 | 0.64 |

The step genes give 0.75 and 1.01, but they were selected for change, so that is an upper bound.

**Reading:**
- Late S3 moves part of the way toward S2. In IR2A4 it moves almost two thirds of the way, matching iteration 1,
  where IR2A4's late positions matched control 0.70–0.74. IR2A2 moves about a quarter of the way.
- "S3 converts to S2" is too strong. Say "S3 identity shifts toward S2" and give the range 0.27–0.64.
- The two injured mice differ in degree, not in kind; both move in the same direction.

### Loop iteration 7: contrast retained at each boundary (scratch `f8.py`)

**Method.** Genes are chosen on one control: those differing by ≥1 log2 between adjacent segment cores, with 0.05
removed either side of each boundary. They are then scored on the other control and on both IR sections, as the
median fraction of the control contrast that each section keeps. Choosing on one control and scoring on the other
gives each control a fair reference that includes regression to the mean.

| Boundary | Chosen on | Other control | IR2A2 | IR2A4 | IR ÷ other control |
|---|---|---|---|---|---|
| S1–S2 | Ctrl1A2 (84 genes) | 1.21 | 0.77 | 0.76 | 0.63 / 0.63 |
| S1–S2 | Ctrl1A4 (124) | 0.81 | 0.59 | 0.58 | 0.73 / 0.72 |
| S2–S3 | Ctrl1A2 (185) | 1.06 | 0.47 | 0.25 | 0.44 / 0.24 |
| S2–S3 | Ctrl1A4 (203) | 0.94 | 0.45 | 0.21 | 0.48 / 0.22 |

**Reading:**
- **S1–S2:** about two thirds of the contrast is kept (0.63–0.73), and the same in both mice.
- **S2–S3:** only 0.22–0.48 is kept, with IR2A4 the more affected mouse, as in iteration 6.
- **Wording correction:** the early boundary keeps its position (handoffs to within 0.02, early switch wave
  unchanged), but it is not untouched, since its amplitude falls by about a third. Say "the proximal boundary keeps
  its place and most of its contrast; the distal boundary loses most of its contrast and moves", rather than
  "survives intact".

### Loop iteration 8: gluconeogenesis is the exception to S3 converging (gene classes, curves)

**Method.** I looked at the 7 genes in the gene decomposition (c1) whose healthy gradient becomes steeper after injury:
Pck1, Aldob, Gpd1, Slc25a10, Fmo1, Akr1c21 and Cpn1. Four of them are gluconeogenic:
- Pck1, Aldob: core enzymes;
- Gpd1: glycerol entry;
- Slc25a10: mitochondrial malate export.

Per-section S3 − S1 gradient (log2), alongside the IR − control change in each end segment:

| Gene | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 | S1 IR−ctrl | S3 IR−ctrl |
|---|---|---|---|---|---|---|
| Pck1 | −0.66 | −0.64 | −3.41 | −2.42 | +0.59 | −1.67 |
| Fbp1 | −0.53 | −0.66 | −2.26 | −1.78 | −0.71 | −2.13 |
| Aldob | −0.79 | −0.88 | −2.26 | −1.78 | −0.21 | −1.40 |
| Gpd1 | −0.76 | −0.81 | −1.54 | −1.04 | +0.09 | −0.42 |
| Slc25a10 | −0.62 | −0.68 | −1.58 | −1.09 | +0.10 | −0.58 |
| G6pc | −2.17 | −2.43 | −2.21 | −2.27 | −0.30 | −0.24 |
| Slc5a2 (control) | −4.72 | −5.20 | −3.96 | −4.00 | −0.86 | +0.11 |

**Reading:**
- **Amplified 2–5×:** the gluconeogenic gradient (S1 > S3) becomes steeper in both mice. S1 keeps its level (Pck1 is
  even slightly up), while S3 loses it.
- **Unchanged:** G6pc falls a little along the whole PT and keeps its gradient.
- **Exception:** for most genes injured S3 moves toward S2 values (iterations 3 and 6), but for gluconeogenesis it
  moves away, below S2.
- **Implication:** loss of gluconeogenesis in S3 is a specific distal loss rather than part of the identity
  convergence. It is the clearest single pathway example for the "loss" arm of the S3 step.

**Caveat:** 4–5 genes, so present it as a curated pathway example, not a screen call. Fbp1 is not in the c1 amplified
list.

### Loop iteration 9: pathway gradient retention screen (scratch `f9.py`), mostly null

**Method.** For every gene set with ≥10 genes, I took the set-mean S3 − S1 gradient and divided each IR section's
value by the control value. Only the 46 sets with a consistent control gradient of at least 0.3 log2 were kept.

**Result: weak at set level.**
- The median retention ratio is 0.58.
- The mixed splits move ratios by a median of 0.25, so most sets cannot be called.
- With the null deviation held below 0.15, three outcomes appear:
  - **amplified:** protein digestion and absorption (S1-high, 1.6×);
  - **retained:** one set;
  - **lost:** the sterol and mevalonate programs (terpenoid backbone 0.30 → −0.14/−0.23; SREBF-activated genes
    0.42 → 0.14/0.06), nicotinate metabolism and renin secretion.

The sterol result matches the earlier reversal of the cholesterol-homeostasis gradient (Δ −0.37, null 0.01) and Hmgcs1
in the reversed class. Read together: the S3-high sterol synthesis program is lost.

**Use:** set-level gradients are too weak in this cohort to carry the story. Keep the gene-level step (iterations
3–5) as the backbone. Sterol loss and gluconeogenesis amplification (iteration 8) are named examples, not screen
calls.

### Loop iteration 10: the early-S3 zone program is the most lost (scratch `f10.py`)

**Interior-peaked responses.** These are genes whose IR − control change peaks inside the PT (0.4–0.8) and falls by
≥0.5 log2 toward both ends, required for all four pairs. There are 35 such genes (9 up, 26 down); the mixed splits
give 0 and 0.
- **Down:** most peak at x 0.72–0.76, the start of S3. Examples: Serpina1d/f/a, Cyp51, Scd1, Apoa4, Apoc3, Car5a,
  Cyp2d9.
- **Up:** fibrinogens at 0.40 (Fgg, Fga, Id1) and Cyp24a1 at 0.65.

**Genes that peak there in control.** 72 genes peak in control at 0.68–0.82 with a range of at least 2-fold. They
include:
- lipid synthesis and oxidation: Scd1, Cyp51, Idi1, Me1, Acadl, Acadm, Ehhadh, Cd36, Slc27a2, Mogat1;
- lipoproteins: Apoa4, Apoc3;
- serpins: Serpina1a, Serpina1d;
- S3 transporters: Slc22a7, Slc22a2, Slc7a13, Slc38a3, Slc5a8, Slc16a9;
- hormone receptors: Esr1, Ghr, Adrb2;
- Cebpb and Kap.

After injury they fall by a median of −1.13 log2 in that zone, and 79% fall ≥0.5. Genes that peak in the S2 core
(0.40–0.55, n = 47) fall only −0.54 in their own zone. Where these genes keep a peak, it moves toward the end:
Serpina1d 0.80 → 0.90, Cyp51 0.78 → 0.90, Scd1 0.78 → 0.90, Apoa4 0.79 → 0.90. Their range also collapses, for
example Cyp51 from 2.97 to 0.59 log2.

**Reading.** The stretch hit hardest is the start of S3, just distal to the S2/S3 boundary, where healthy S3 builds
its lipid, lipoprotein and hormone-receptor program. That program is where the iteration-3 step lands. A tighter
version of the story would be "injury removes the early-S3 program" rather than "injury affects S3".

**Caveats:**
- The peak-shift numbers use argmax, which is unstable on flattened curves. Use them as description only.
- The zone comparison is not matched for expression level.

### Loop iteration 11: loss at each gene's healthy peak, level-matched (scratch `f11.py`)

**Method.** For each gene whose control curve peaks inside the PT (range ≥1 log2, edge peaks excluded, n = 385), I took
the IR − control change in a ±4-grid-point window around that peak. Genes are binned by peak position and split into
tertiles of mean expression level.

Median change (log2):

| Healthy peak at | n | Low level | Mid | High | Mixed splits (range) |
|---|---|---|---|---|---|
| 0.06–0.25 | 75 | −0.25 | −0.36 | −0.69 | −0.15 to +0.10 |
| 0.25–0.40 | 41 | −0.56 | −0.35 | −0.59 | −0.08 to +0.06 |
| 0.40–0.55 | 46 | −0.32 | −0.64 | −1.09 | −0.06 to +0.06 |
| 0.55–0.68 | 39 | −1.19 | −0.73 | −1.20 | −0.09 to +0.04 |
| 0.68–0.82 | 71 | −1.09 | −1.61 | −1.55 | −0.16 to +0.09 |
| 0.82–0.95 | 113 | −1.49 | −1.51 | −1.39 | −0.07 to +0.15 |

**Reading:**
- A gene's loss at its own healthy peak grows with how distal that peak is, in every level tertile.
  - S1-peaked genes lose about 0.3–0.7 log2.
  - S3-peaked genes lose about 1.1–1.6.
- The mixed splits stay within ±0.16 in every bin.
- **Correction to iteration 10:** once level is matched, early S3 (0.68–0.82) is lost about as much as late S3
  (0.82–0.95). The extra loss in iteration 10 was relative to S2-core genes. So the vulnerable part is all of S3,
  starting at the boundary, not one early-S3 sub-zone.
- This is a clean single panel: x = where a gene peaks in health, y = how much of that peak is lost, with the
  mixed-split band underneath. It states the vulnerability gradient without choosing genes or sets.

## Current best curve-only arc (synthesis of loop iterations 1–11)

Every claim below comes from the COAST per-section GAM curves, with the two mixed splits as the null. The positional
claims hold on the injury-blind axis.

**One-line story.** Ischaemic injury keeps the order of the PT but erases its distal half's specialisation:
- one positional change, a step located at the healthy S2→S3 boundary, explains 85% of the position-dependent
  response;
- beyond the step, S3 identity converges toward S2, and the injury and proliferation genes switch on;
- proximally, the S1/S2 boundary keeps its place and most of its contrast.

**Panels, broad → specific:**

**a. Where injury acts.**
- Genes changed ≥2-fold, counted per position: 94 → 342 from S1 to S3; the mixed splits give 0.
- Each gene's loss at its own healthy peak grows with how distal that peak is (iteration 11): S1 about −0.3 to −0.7,
  S3 about −1.1 to −1.6 log2. The mixed splits stay within ±0.16.

**b. One step.**
- An SVD of the offset-removed difference curves gives PC1 at 85% of the variance, the same in both mice (r ≥ 0.999). The null has a weaker step-shaped PC1 too (iteration 17), so the evidence is the variance along it (14–19× the mixed splits) and its location.
- The step midpoint is 0.665/0.675 on the shared axis and 0.705/0.715 on the injury-blind axis, each matching that
  axis's S2/S3 boundary (0.68 / 0.71).
- Each gene's loading runs opposite to its healthy S3 − S1 gradient (ρ −0.71).

**c. Two boundaries behave differently.**
- Contrast retained: S1–S2 0.63–0.73; S2–S3 0.22–0.48.
- Transporter handoffs: those below 0.45 move a median 0.025; those above move 0.15, and all 5 lost pairs are here.
- The early switch wave holds; the late wave moves 0.66 → 0.56.

**d. What happens beyond the step.**
- S3 moves 27–64% of the way to S2 on unselected genes.
- The S3 transporters fall: Slc22a7, Slc22a13, Slc22a19, Slc23a1, Slc38a3.
- The S1/S2 transporters rise there: Slc22a6, Slc22a8, Slc34a1, Slc13a3.

**e. What switches on.**
- Proliferation programs that are flat in health gain an S3-high gradient (gradient Δ, with mixed splits ≤0.02):
  - E2F +0.44;
  - G2-M +0.30;
  - Myc +0.28.
- The injury genes Havcr1, Gdf15 and Hmox1 gain +1.45. They are up along the whole PT and most in S3.
- Cell-cycle gain starts at about 0.55, transporter loss at about 0.66. The direction holds in both mice and on both axes, but it is significant only in IR2A2 (iteration 12), so it stays descriptive.

**f. Named pathway examples:**
- gluconeogenesis (Pck1, Fbp1, Aldob, Gpd1, Slc25a10): the S1 level is kept, S3 is lost, and the gradient becomes
  2–5× steeper; this goes against the convergence;
- sterol synthesis: the S3-high gradient is lost;
- example curves: Havcr1, Pcna, Pck1, Slc22a7, Slc22a6.

**Not in the story:**
- whole-PT offsets (clock genes, harvest time);
- set-level gradient screens (too weak, iteration 9);
- the early fibrinogen "state" (seen only at tubule level);
- external atlases, tissue coordinates and morphology (user rule, 2026-11-28).

**Open before figures:**
- Rebuild the step SVD and the peak-loss panel inside `fig6_screen.py`/`fig6_interpret.py`, so the numbers come from
  tracked code.
- ~~Test the onset lead on the injury-blind refit~~ done (iteration 12): weak.
- The step calls are the same size in both mice (iteration 18). Only the S3-end identity metrics differ between sections, so report both sections, never only their pooled mean.

### Loop iteration 12: onset lead on the injury-blind refit (scratch `f12.py`)

**Method.** Same half-maximum onset as e6, computed on the f4 refits (the 635-gene subset): cell-cycle genes up > 0.5
log2 late (n = 24–25) against Slc genes down < −0.5 late (n = 32). The CIs are gene bootstraps.

| Axis | Section | Cell cycle | Slc | Lead | 95% CI |
|---|---|---|---|---|---|
| shared | IR2A2 | 0.54 | 0.64 | −0.10 | −0.20 to −0.03 |
| shared | IR2A4 | 0.55 | 0.62 | −0.07 | −0.18 to +0.27 |
| blind | IR2A2 | 0.47 | 0.68 | −0.20 | −0.31 to −0.10 |
| blind | IR2A4 | 0.59 | 0.66 | −0.07 | −0.22 to +0.16 |

**Reading:**
- The direction (proliferation before transport loss) holds in all four.
- The CI excludes 0 only in IR2A2. The lead is too weak to be a headline, so panel e should keep it as description
  ("cell-cycle genes rise from mid-PT; transport falls from the S2/S3 boundary"), not as a tested claim.
- Synthesis panel e is updated accordingly.

### Loop iteration 13: genome-wide step screen and the transcription factors on the step (scratch `f13.py`)

**Method.** I projected every screened gene's offset-removed difference curve onto the PC1 step profile, giving its
step size in log2. The same was done for each mixed split and for each of the four IR/control pairs.
- **Threshold:** the 99.9th percentile of |mixed-split step|, which is 0.76 log2.
- **Calls:** 390 genes exceed it with all four pairs agreeing in sign.
- **Null:** mix1 puts 1 gene beyond the threshold and mix2 puts 10, so the false share is about 3% at most.
- **Use:** this is a tracked-code candidate for the gene-level call list of panel b.

**Transcription factors that pass.** Curves are log2 CP10k at x = 0.1 / 0.3 / 0.5 / 0.7 / 0.9; the two controls are
alike, and the two IR sections are alike.

| TF | Step | Control | IR | Reading |
|---|---|---|---|---|
| Irx3 | +1.36 | −0.1, 0.4, 1.2, 0.5, 0.2 | −0.3, 0.0, 1.1, 1.2, 1.0 | S2-peaked TF that now stays high through S3 |
| Maf | +1.01 | 3.9 → 0.3 | 3.5 → 0.4 (IR2A2), 1.4 (IR2A4) | S1-high, distal tail kept in IR2A4 |
| Trp53 | +0.81 | about 0.2 flat | 1.1 → 2.0 | rises, most in S3 |
| Esr1 | −0.91 | −0.7 → +0.6 (S3-high) | −0.9 → −0.3 | S3 rise lost |
| Hnf1b | −0.89 | 0.9 → 2.0 (rises to S3) | about 0.8–1.0 flat | S3 rise lost |
| Hlf | −0.77 | 1.2 → 0.7 | 0.8 → −0.6 | falls in S3 (PAR bZIP; clock-linked, caveat) |
| Id1 | −1.25 | about 0.3 flat | 1.5–2.1 → 0.9–1.0 | mostly a whole-PT rise that tapers |

Hnf4a falls late (3.0 → 2.2–2.6) but stays below the threshold.

**Reading.** The regulators repeat the convergence picture:
- S3's own rising TFs (Hnf1b, Esr1) lose their S3 rise;
- an S2 TF (Irx3) extends into S3;
- an S1-high TF (Maf) keeps a distal tail in the more affected mouse.

At the TF layer, injured S3 stops being distinct from S2. This is a candidate panel-d companion ("regulators of S3
identity flatten, S2 regulators extend").

### Loop iteration 14: pathways of the step calls (scratch `f14.py`)

**Method.** Over-representation analysis (Fisher, BH across both groups and all sets of 10–300 genes) of the 390 step
calls (iteration 13), against the 5,496 screened genes.

**S3 gain (161 genes):**
- E2F targets (q 2e-5), G2-M, DNA replication, cell cycle: Pcna, Mcm6/7, Tk1, Mad2l1, Rpa2, Pold4, Ccne2, Trp53.
- SLC-mediated transport (q 4e-4): the S1/S2 transporters Slc22a6, Slc22a8, Slc34a1, Slc34a3, Slc5a2, Slc6a19,
  Slc4a4, Slc13a3, Slc26a1.
- Hypoxia: Hmox1, Ccn1, Plin2, Ndrg1, Errfi1.
- Arginine/polyamine: Arg2, Odc1, Gatm, Sms.

**S3 loss (229 genes):**
- PPAR signaling (q 1e-6): Acadl, Acadm, Acox2, Ehhadh, Cd36, Cyp4a31, Lpl, Pck1, Scp2.
- Cholesterol homeostasis and synthesis (q 2e-5): Hmgcr, Hmgcs1, Sqle, Cyp51, Stard4.
- Peroxisome, fatty-acid metabolism, butanoate/ketone metabolism (Bdh1, Oxct1, Hmgcs1).
- Lipoproteins / retinoid: Apoa4, Apob, Apoc3.
- SLC-mediated transport (q 2e-5): the S3 transporters Slc22a7, Slc22a12, Slc22a2, Slc38a3, Slc15a2, Slc17a1, Slc5a8,
  Slc6a13.
- Cysteine/methionine and glutathione synthesis: Cbs, Cth, Gclc, Gss, Mat2a.

**Reading:**
- **Transporter swap.** "SLC-mediated transport" is enriched on both sides with different members: beyond the step S3
  swaps its own transporter repertoire for the S1/S2 one.
- **Metabolic loss.** S3's lipid-handling metabolism (PPARα targets, β-oxidation, sterol synthesis, lipoproteins)
  and its sulfur-amino-acid and glutathione synthesis are lost.
- **What is gained.** Cell cycle and hypoxia/stress genes.

This gives panel e/f a pathway layer that comes from a screen with a null, not from hand-picked sets.

**Caveat:** ORA is exploratory, and the sets overlap heavily (E2F/G2-M; PPAR/FAO/peroxisome). Group them into about 5
named programs when drawing.

### Loop iteration 15: the second component, a smaller mid-PT change (scratch `f15.py`)

**Reproducibility.**
- PC2 (9%) and PC3 (3%) of the offset-removed difference curves reproduce in each IR section separately: profile
  r 0.99–1.00, and gene-score r for PC2 0.97–0.98.
- After the step (PC1), 15% of the positional sum of squares remains.

**What it contains.** The residual in mid-PT (0.45–0.70), after the step is removed:
- **Extra loss mid-PT:** S2-peaked or S2-weighted genes. Slco1a1 −1.02, Dpys, Inmt, Hpd, Pah, Slc7a13, Agps, Cyp51,
  Slc34a1.
- **Extra gain mid-PT:**
  - the S1 transporters and enzymes Slc5a2, Slc6a19, Slc34a3, Slc22a8, Gatm, Car3;
  - injury genes Havcr1 and Cyp24a1.

**Reading:**
- S2 shows a smaller version of what happens in S3: its own peaked genes dip and S1 genes extend into it.
- Together with iteration 13 (Irx3, an S2 TF, extending into S3), this suggests an "upstream programs spread
  distally" reading: S1 genes into S2, S2 genes into S3.
- This conflicts in part with iteration 1, where injured x = 0.5 matched control 0.57, slightly distal rather than
  proximal. So treat the spreading reading as a hypothesis, not a claim.
- PC2 is reproducible but second-order. Keep it to Extended Data if used.

### Loop iteration 16: test of "upstream programs spread distally" (scratch `f16.py`), inconclusive, dropped

**Method.** For the 341 graded genes (|S3 − S1| ≥1 log2 in both controls, same sign), I found where each section's
curve crosses the control mid-level.

**Problem: offsets dominate.** The IR curves never cross that level for most genes: 180 of 341 in IR2A2 and 222 in
IR2A4. A whole-curve shift puts them entirely above or below it.

**Among the genes that do cross,** the median shift from control is:
- falling (S1-high) genes cross later by 0.04–0.12 in most zones, which fits spreading;
- mid-zone rising genes cross earlier by 0.12–0.16, which does not;
- late-zone rising genes go +0.11 in one mouse and −0.20 in the other.

**Conclusion.** No consistent displacement. Drop the "spreading" reading from iteration 15. The curve evidence supports
convergence (flattening toward the middle) beyond the step, not a distal shift of upstream programs. The scaled-curve
switch positions (two waves, iteration 2 and earlier) remain the right positional statistic.

### Loop iteration 17: the step shape also appears in the null, so its size is the evidence (scratch `f17.py`)

**Method.** The same offset-removed SVD, run on three gene sets and on all three splits.

| Genes | Split | n | Total SS | PC1 share | Midpoint |
|---|---|---|---|---|---|
| all screened | condition | 5,496 | 37,588 | 0.83 | 0.675 |
| all screened | mix1 | 5,496 | 2,687 | 0.60 | 0.735 |
| all screened | mix2 | 5,496 | 3,154 | 0.69 | 0.730 |
| changed <2-fold only | condition | 4,861 | 11,800 | 0.78 | 0.690 |
| changed <2-fold only | mix1 | 4,861 | 1,505 | 0.58 | 0.750 |
| changed <2-fold only | mix2 | 4,861 | 1,703 | 0.65 | 0.720 |
| changed ≥2-fold | condition | 635 | 25,788 | 0.85 | 0.670 |
| changed ≥2-fold | mix1 | 635 | 1,182 | 0.64 | 0.725 |
| changed ≥2-fold | mix2 | 635 | 1,451 | 0.75 | 0.730 |

**Reading:**
1. **Step-shaped component in the null.** The mixed splits also have a step-shaped PC1, explaining 58–75% of their
   much smaller variance, with a midpoint of 0.72–0.75. Section-to-section differences in these sections are largest
   at the S3 end. That fits the known A2/A4 shared factor and the end of the axis being least constrained. So "one
   component explains 85%" is **not** evidence on its own; iteration 3 overstated it.
2. **Size is the evidence.** The variance along PC1 is 31,086 in the condition split (all genes), against 1,623 and
   2,186 in the mixed splits: 14–19× larger.
3. **Location differs.** The condition midpoint (0.67–0.69) sits at the S2/S3 boundary; the null's (0.72–0.75) sits
   later. The injury step is therefore not just the null's noise shape scaled up.
4. **Not a selection artifact.** The step appears in genes changed <2-fold (PC1 0.78, midpoint 0.69).

**Changes to the synthesis:**
- Panel b should show the condition and mixed-split PC1 profiles together, and quote the variance along the step
  (14–19× the null) rather than the PC1 share.
- The location claim stands: on both axes the step tracks the S2/S3 boundary.

### Loop iteration 18: the two injured mice carry the same step at the same size (scratch `f18.py`)

**Method.** For the 390 step calls (iteration 13), I compared each gene's step and offset between the two injured
sections, each taken against the control mean.

| Quantity | r (IR2A2 vs IR2A4) | Slope (orthogonal) | Median \|IR2A4\| / \|IR2A2\| |
|---|---|---|---|
| step | 0.949 | 1.06 | 0.95 |
| offset | 0.989 | 0.98 | 0.94 |

The median |step| is 1.15 (IR2A2) and 1.09 (IR2A4). The control-vs-control step on the same genes is 0.11.

**Reading:**
- **Same program, same size.** Gene by gene, both injured mice carry the same step at the same magnitude, which fits
  the cohort note that the two IR mice are of equal severity.
- **Correction to iterations 6–7.** The mouse difference there (S3 moving 27% vs 64% toward S2; S2–S3 contrast kept
  0.44–0.48 vs 0.22–0.24) is confined to the unselected S3-identity genes at the S3 end, where the null variance is
  also largest (iteration 17). So:
  - report those numbers per section;
  - do not describe the mice as differing in severity;
  - the main step claim should be "the same in both mice".

### Loop iteration 19: iteration 6 without circularity (scratch `f19.py`)

Iteration 6 scored each control against the control mean, which includes that same control, so its control values
were biased toward 0. Here genes and reference come from one control, and the other control and both IR sections are
scored against it.

| Reference | n | Other control | IR2A2 | IR2A4 |
|---|---|---|---|---|
| Ctrl1A2 | 199 | −0.02 | 0.25 | 0.66 |
| Ctrl1A4 | 207 | +0.03 | 0.28 | 0.64 |

**Reading:**
- The result holds: the other control stays at about 0, and late S3 moves 25–28% (IR2A2) or 64–66% (IR2A4) of the
  way toward S2.
- The section difference is real in this metric, even though the step calls are the same size in both mice
  (iteration 18). The difference sits in genes outside the step-call list: the S3-identity genes at the very end.

### Loop iteration 20: positional signal density, gene-agnostic (scratch `f20.py`)

**Method.** Per section, I summed the squared slope of every screened gene's curve (log2 per unit x) over the 5,496
genes, then averaged within windows of x. This measures how fast the transcriptome changes with position, without
choosing genes.

| x window | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 | IR / ctrl |
|---|---|---|---|---|---|
| 0.06–0.20 | 3,638 | 6,318 | 3,515 | 2,906 | 0.64 |
| 0.20–0.32 | 8,062 | 11,359 | 5,881 | 6,146 | 0.62 |
| 0.32–0.45 | 5,095 | 7,286 | 4,690 | 4,332 | 0.73 |
| 0.45–0.60 | 3,570 | 4,515 | 3,472 | 2,352 | 0.72 |
| **0.60–0.72** | **26,139** | **33,073** | 15,395 | 5,657 | **0.36** |
| 0.72–0.85 | 14,203 | 14,301 | 15,693 | 5,423 | 0.74 |
| 0.85–0.95 | 5,986 | 4,136 | 11,962 | 4,832 | 1.66 |
| whole PT | 9,277 | 11,363 | 8,328 | 4,413 | 0.62 |

**Reading:**
- **In health, the transition is a sharp boundary.** The PT changes fastest across the S2→S3 transition (0.60–0.72):
  3–5× the density of any other window, in both controls. The S1/S2 transition (0.20–0.32) is a smaller, second peak.
- **After injury, most of that concentration is gone.** At 0.60–0.72, IR is 0.36× control; elsewhere it is 0.62–0.74×.
- **In IR2A2, part of the change is pushed to the end** (0.85–0.95, 1.66×), carried by genes whose peaks moved distally
  (Serpina1f/a, Acsm3, Scd1, Fga/Fgg, Cyp24a1; iteration 10). In IR2A4 the profile is flat.
- **Late-S3 slopes collapse.** The genes that carry control's late-S3 slope lose it: Inmt 410 → 12, Slc34a1 356 → 52,
  Cyp4b1 327 → 46, Hsd11b1 148 → 3, Akr1c18 131 → 2.

**Panel candidate.** "Positional signal density" is a gene-agnostic opener for panel a or b. In health the
transcriptome turns over sharply at the S2→S3 transition; injury dissolves that transition, and the S1/S2 transition
is far less affected.

**Caveats:**
- It is summed over genes, so high-amplitude genes dominate.
- There is no per-window null. The two controls agree within about 1.3×, and the reduction at 0.60–0.72 (2–6×) is
  outside that.

### Loop iteration 21: positional density robustness (scratch `f21.py`)

The question is whether iteration 20 holds when high-amplitude genes can't dominate.

| x window | Scaled by control range (484 graded genes), IR/ctrl | Unscaled, same genes, IR/ctrl | Genes with \|slope\| > 3, Ctrl1A2 / Ctrl1A4 / IR2A2 / IR2A4 |
|---|---|---|---|
| 0.06–0.20 | 0.55 | 0.50 | 51 / 125 / 51 / 38 |
| 0.20–0.32 | 0.57 | 0.56 | 148 / 199 / 113 / 118 |
| 0.32–0.45 | 0.71 | 0.62 | 97 / 127 / 93 / 82 |
| 0.45–0.60 | 0.50 | 0.42 | 65 / 82 / 53 / 30 |
| **0.60–0.72** | **0.31** | **0.18** | 311 / 345 / **349** / 121 |
| 0.72–0.85 | 0.61 | 0.45 | 196 / 194 / 307 / 102 |
| 0.85–0.95 | 1.23 | 1.17 | 121 / 60 / 212 / 68 |

**Reading:**
- **The transition window is still the most reduced** (0.31× scaled; 0.18× unscaled on graded genes).
- **IR2A2 still has many steep genes there** (349). They are different genes: injury-induced ones rising across the
  window, while the healthy graded genes lose their slope there. IR2A4 has few (121).
- **Revised wording for the panel:** injury removes the healthy genes' turnover at the S2→S3 transition. It does not
  remove all change there, because injury genes switch on across the same window.
- **The S1/S2 transition is kept relatively better** (0.56–0.57) than the S2/S3 transition.

## Curve-only arc, v2 (after loop iterations 1–21; supersedes the synthesis above where they differ)

**One line.** Ischaemic injury keeps the PT's order and leaves its S1/S2 transition in place, but dissolves the
healthy S2→S3 transition. Beyond that boundary, S3's own programs (transporters, lipid and sulfur metabolism, S3
transcription factors) are lost, and proliferation and stress genes switch on. The change is the same in both
injured mice.

**Panels, each from curves with the mixed-split null:**

**a. Where the PT turns over.**
- Positional signal density, the summed squared slope of all genes (iterations 20–21).
- Healthy PT: a sharp peak at the S2→S3 transition, 3–5× any other stretch.
- Injury: that peak falls to 0.31× (graded genes, scaled), against 0.55–0.71× elsewhere.

**b. One step at that boundary.**
- Offset-removed SVD; plot the condition and mixed-split PC1 profiles together.
- Variance along the step is 14–19× the null (iteration 17).
- The midpoint tracks the S2/S3 boundary on both axes (iteration 4).
- 390 gene calls beyond the 99.9% null (about 3% false). Per gene, the step is equal in both mice (r 0.95, slope 1.0;
  iteration 18).

**c. Vulnerability by healthy position.**
- Loss at each gene's own peak, level-matched (iteration 11): S1 −0.3 to −0.7, S3 −1.1 to −1.6, null ±0.16.

**d. Two boundaries.**
- Contrast kept: S1–S2 0.63–0.73, S2–S3 0.22–0.48 (iteration 7).
- Transporter handoffs: early ones move a median 0.025; late ones move 0.15 or are lost (iteration 2).

**e. What is lost and gained beyond the step** (step-call ORA, iteration 14):
- *Lost:*
  - S3 transporters (Slc22a7/12/2, Slc38a3, Slc15a2, Slc17a1, Slc5a8);
  - PPARα / β-oxidation (Acadl/m, Acox2, Ehhadh, Cd36);
  - sterol synthesis (Hmgcr, Hmgcs1, Sqle, Cyp51);
  - lipoproteins (Apoa4/b/c3);
  - glutathione / sulfur amino acids (Cbs, Cth, Gclc, Gss);
  - S3 TFs (Hnf1b, Esr1).
- *Gained:*
  - S1/S2 transporters (Slc22a6/8, Slc34a1, Slc5a2, Slc6a19);
  - E2F / G2-M (Pcna, Mcm6/7, Tk1);
  - hypoxia / stress (Hmox1, Ccn1, Plin2);
  - the S2 TF Irx3, extending into S3;
  - Havcr1, Gdf15.
- Just beyond the boundary (0.68–0.80, normal coverage), S3 is 54–75% of the way to S2 in both mice (iteration 26). The terminal end differs by section (IR2A2 0.20, IR2A4 0.61).

**f. Named examples.**
- Gluconeogenesis (Pck1, Fbp1, Aldob, Gpd1, Slc25a10) is the exception: S1 is kept, S3 is lost, and the gradient
  becomes 2–5× steeper (iteration 8).
- Example curves: Slc22a7 (lost), Slc22a6 (gained in S3), Pck1, Hnf1b, Irx3, Havcr1, Pcna.

**Dropped or demoted:**
- the "85% in one component" framing (the null has the same shape, iteration 17);
- "upstream programs spread distally" (iterations 15–16);
- set-level gradient screens (iteration 9);
- the cell-cycle-before-transport onset lead (descriptive only, iteration 12);
- the early-S3 sub-zone claim (iteration 11);
- the severity difference between mice (iteration 18);
- the early fibrinogen state (tubule-level only).

**To build in tracked code (`fig6_interpret.py` or a new `fig6_step.py`):**
- positional density;
- step SVD with the mixed-split profiles;
- per-gene step calls and their ORA;
- peak-loss by position;
- boundary contrast retention;
- the injury-blind refit of the step.

### Loop iteration 23: module coherence along x, a decoupling story tested and reduced to flattening (scratch `f23.py`)

**Method.**
- I took the 484 genes graded in both controls and clustered their z-scored control curves (Ward, 6 modules).
- Coherence is the median pairwise correlation of the genes' curve shapes within a module, per section.

| Module (median healthy peak) | n | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 |
|---|---|---|---|---|---|
| 0.06 (S1: Slc5a12, Slc34a3, Gatm) | 69 | 0.96 | 0.96 | 0.88 | 0.91 |
| 0.20 (S1: Slc2a2, Ass1, Idh1) | 110 | 0.96 | 0.96 | 0.93 | 0.90 |
| 0.49 (S2: Pck1, Slc13a3, Fmo1/2, Hao2) | 40 | 0.93 | 0.92 | 0.85 | 0.62 |
| 0.55 (S2: Cyp4a14, Acox3, Hpd) | 22 | 0.84 | 0.82 | 0.77 | 0.82 |
| 0.78 (early S3: Acadl, Cpt2, Cat, Slc27a2, Slc7a13) | 69 | 0.95 | 0.95 | 0.73 | 0.86 |
| 0.84 (late S3: Slc23a3, Hsd11b1, Satb2, Itih5) | 134 | 0.95 | 0.94 | **0.49** | **0.52** |

**Check.** Within the late-S3 module, the genes that keep a ≥2-fold range in IR stay coherent (0.77 in IR2A2, 0.91 in
IR2A4). The flattened ones fall to 0.34–0.39, which is mostly noise once a curve is flat.

**Reading:**
- "Decoupling" is not a separate phenomenon; it is flattening seen another way.
- The useful number is how many late-S3 module genes keep a ≥2-fold range: 49 of 134 (37%, IR2A2) and 25 of 134
  (19%, IR2A4).
- The S1 modules keep their shape (r 0.95–0.97 against the control shape).
- Not a new story. It supports panel c/d as a module view if a gene-free summary is wanted.

### Loop iteration 24: what happens at the S1 end (e1 calls, change peaking in the first third)

**Method.** I took the genes whose agreed ≥2-fold change peaks in the first third (x < 0.32): 41 down and 18 up.

**Down in S1:**
- **The S1 markers themselves, by 2–3×.** Examples (log2 change in S1, then the change at the S3 end, ≈0 because these
  genes are low there anyway): Slc34a3 −1.47 / −0.04, Slc6a19 −1.01 / +0.20, Slc5a2 −0.86 / +0.11, Gatm −1.53 / +0.23,
  Car3 −1.59, Cyp2d26 −1.68, Spp2 −0.92, Dpep1 −1.33, Miox −2.03, Kap −2.01, Prodh, Asl, Mdk.
- **A subset falls in S1 but rises in S3** (positive step): Cyp4b1 −1.53 / +1.94, Cyp2e1 −2.65 / +0.43, Slc22a8
  −1.70 / +0.63, Car4, Ttr. These S1/S2 genes lose their S1 peak and spread into S3, flattening from both ends.

**Up in S1:**
- **S1-weighted inductions:** Fgb, S100a10, Slc13a1 (sulfate), Slc6a18, Dbi, Pklr, Apob, Cyp4a10, Oplah.
- **The vitamin D axis**, induced most in S1: Cyp27b1 +0.90 in S1 (+0.10 late), Gc +0.79 / +0.59, with Cyp24a1 up
  along the whole PT (+1.6 in S1, +2.9 late).

**Reading:**
- S1 is not spared. Its own identity markers drop 2–3× in place. The S1 boundary *positions* hold (iterations 2 and 7)
  and its contrast is kept about two thirds, because S2 falls too.
- A small S1-weighted induction programme exists (sulfate and amino-acid transport, vitamin D activation), but it is
  small next to the S3 step: 18 up-peaked genes against 242 in S3.
- The vitamin D pair (Cyp27b1 up in S1, Cyp24a1 up everywhere) is a candidate named example, only if a figure needs
  the S1 end.

### Loop iteration 25: where injured cross-sections sit on the axis, a caveat for the S3-end results (scratch `f25.py`)

**Method.** Share of each section's PT units per x bin. The axis is the control quantile, so controls are about
uniform by construction.

| x bin (width) | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 | IR2A2 (blind) | IR2A4 (blind) |
|---|---|---|---|---|---|---|
| 0.00–0.20 (0.20) | 0.201 | 0.199 | 0.207 | 0.217 | 0.201 | 0.204 |
| 0.20–0.40 (0.20) | 0.209 | 0.191 | 0.233 | 0.240 | 0.213 | 0.240 |
| 0.40–0.60 (0.20) | 0.193 | 0.208 | **0.145** | **0.152** | 0.141 | 0.156 |
| 0.60–0.68 (0.08) | 0.078 | 0.082 | 0.107 | 0.134 | 0.068 | 0.096 |
| 0.68–0.80 (0.12) | 0.114 | 0.126 | 0.119 | 0.123 | 0.152 | 0.183 |
| 0.80–0.90 (0.10) | 0.100 | 0.100 | **0.031** | **0.033** | 0.049 | 0.028 |
| 0.90–1.00 (0.10) | 0.105 | 0.095 | 0.158 | 0.100 | 0.176 | 0.094 |

The S3 label share is also lower in IR: 0.24–0.28 against 0.31–0.32 in the controls (shared-axis fit).

**Reading:**
1. **Gaps in the IR placement.** On both axes, IR cross-sections avoid mid-S2 (0.40–0.60, about 0.75× expected) and
   especially late S3 (0.80–0.90, about 0.3× expected). They pile up around the boundaries and at the very end.
2. **Likely cause: flattened profiles.** When the injured profiles are flattened, the curve offers fewer distinct
   positions, so placement clumps. This is an expected consequence of the biology and is not by itself a finding about
   tubule numbers.
3. **Caveat for every S3-end number.** The IR curves at 0.80–0.90 rest on about 3% of each IR section's units (≈100–170
   units), so the GAM there is largely interpolated between the S2/S3 cluster and the end cluster. This applies to:
   - the late-S3 convergence values (iterations 6 and 19);
   - the late-window density (iteration 20);
   - the peak-shift values (iteration 10).

   The step location (about 0.67–0.71) sits where IR coverage is normal, so the main claim is unaffected.
4. **Next check:** recompute the late-S3 metrics in 0.68–0.80 (normal coverage) instead of ≥0.80. If they hold, quote
   that window.

### Loop iteration 26: S3 → S2 convergence in well-covered windows (scratch `f26.py`)

**Method.** The leave-one-control-out fraction of the S3 → S2 gap closed (as in iteration 19), computed per S3 window.

| S3 window | IR coverage | Other control | IR2A2 | IR2A4 |
|---|---|---|---|---|
| 0.68–0.80 | normal | −0.06 / +0.05 | 0.54 / 0.61 | 0.73 / 0.75 |
| 0.80–0.90 | sparse (≈3%) | −0.02 / +0.02 | 0.29 / 0.32 | 0.66 / 0.66 |
| 0.90–0.95 | normal to high | −0.04 / +0.04 | 0.20 / 0.21 | 0.61 / 0.61 |

**Reading:**
- In early S3, where coverage is normal, injured S3 closes 54–75% of its gap to S2 in **both** mice. That is stronger,
  and the mice agree more closely, than in the late-window numbers of iterations 6 and 19.
- The mouse difference sits at the very end. IR2A2's terminal cluster (0.90–1.0 holds 16–18% of its units) keeps more
  S3 identity, at only 0.20 of the gap closed.
- **Quote for the paper:** "just beyond the S2/S3 boundary, injured S3 is 54–75% of the way to S2 in both mice".
  Give the terminal-end value per section.
- **Superseded:** the 0.25–0.28 / 0.61–0.68 values of iteration 19 and the synthesis.

### Loop iteration 27: step calls hold without the sparse IR window (scratch `f27.py`)

**Method.** I dropped x 0.80–0.90 (where IR coverage is about 3%) from every curve, then recomputed the PC1 step and
the per-gene step calls with the same rule: beyond the 99.9% mixed-split null, all four pairs agreeing.

**Results:**
- PC1 share is 0.81 and the midpoint is 0.66.
- Per-gene steps correlate r 0.996 with the full-grid values.
- There are 486 calls (threshold 0.67, against 0.76 before), and 388 of the original 390 are among them.
- The mixed splits put 0 and 11 genes beyond the threshold.

**Reading.** The step and its gene list do not depend on the sparse interpolated window. The higher count comes from
the lower threshold, because the null is quieter without that window. Keep the original 390 as the conservative list.

### Loop iteration 28: set-level step, a positional set statistic with two nulls (scratch `f28.py`)

**Method.** For each set of 15–300 screened genes, I took the mean per-gene step (iteration 13). A set passes when it
clears two nulls:
- random size-matched gene sets, p < 0.001 out of 2,000 draws;
- the mixed splits: the set's |step| must be ≥5× the larger of the two mixed-split set steps.

**Result.** 802 sets were tested and 33 pass.

**S3 loss:**

| Set | n | Mean step | Mixed |
|---|---|---|---|
| bile acid / bile salt synthesis | 15 | −0.47 | 0.07 |
| nicotinate metabolism | 16 | −0.47 | 0.03 |
| cholesterol homeostasis | 38 | −0.41 | 0.02 |
| water-soluble vitamins and cofactors | 72 | −0.28 | 0.05 |
| vitamins and cofactors | 103 | −0.23 | 0.04 |
| metabolism of steroids | 71 | −0.21 | 0.03 |

**S3 gain:**

| Set | n | Mean step |
|---|---|---|
| DNA strand elongation | 15 | +0.62 |
| DNA replication (KEGG) | 18 | +0.57 |
| G1/S-specific transcription | 15 | +0.55 |
| E2F targets | 67 | +0.48 |
| cell cycle, G2-M, Myc V1 | 45–124 | +0.33 |
| p53 signaling | 26 | +0.30 |
| homology-directed repair, S phase, checkpoints | 34–109 | +0.22 to +0.29 |
| mRNA splicing / spliceosome | 70–127 | +0.18 to +0.20 |
| cellular response to chemical stress | 114 | +0.15 |

For every gain set the mixed |step| is 0.01–0.04.

**Reading:**
- This is the first set-level screen in this cohort that is positional and calibrated against both nulls. It gives two
  clean programmes for panel e:
  - **lost beyond the boundary:** sterol, bile acid and steroid metabolism, plus vitamin/cofactor (nicotinate)
    metabolism;
  - **gained there:** DNA replication / cell cycle, p53, splicing.
- PPAR / β-oxidation is enriched among the *called* genes (iteration 14) but does not pass as a whole set. Its members
  move both ways.
- **Rule for the figure:** sets passing here are the set claims; the iteration-14 ORA terms are descriptive.

### Loop iteration 29: set-level offset (whole-PT change) with the same nulls, too permissive (scratch `f29.py`)

**Result.** The same two-null rule as iteration 28, applied to each set's mean whole-PT offset: 193 of 802 sets pass.
At gene level the median |offset| is 0.20 for the condition split against 0.03 for the mixed splits.

**Losses:** amino-acid and organic-acid catabolism.
- Butanoate −0.83, tryptophan −0.66, BCAA catabolism −0.64.
- Valine/leucine/isoleucine −0.55, propanoate −0.51, β-alanine, glyoxylate, glycine/serine/threonine, lysine.
- Peroxisomal lipid metabolism −0.48, bile acids, retinoids / fat-soluble vitamins, pyruvate metabolism.

**Gains:**
- RAF/MAPK and integrin sets (+0.6 to +0.7; mostly cytoskeletal and adhesion members);
- NFE2L2 targets +0.49;
- antigen cross-presentation and ER-phagosome (proteasome);
- DNA replication / E2F.

**Reading:**
- The offset arm is a broad shift: catabolism down and cytoskeleton/adhesion/proteasome up along the whole PT.
- 193 passing sets show that the random-set null ignores the correlation between genes, and the two sections of a
  condition share whole-section shifts. This matches the repo finding that offset-type set screens are not specific in
  this cohort. The clock confound also sits in this arm.
- Keep it descriptive at most, e.g. one sentence: "along the whole PT, amino-acid and peroxisomal catabolism fall".
- The positional step statistic (iteration 28) passes only 33 sets, the same two nulls, and carries the set claims.

### Loop iteration 30: caveat on iteration 28

The random-set null in iteration 28 has the same weakness as in iteration 29: it ignores the correlation between genes
within a set.

**Why the step screen holds up better:**
- It passes far fewer sets (33 against 193).
- The mixed-split set steps are 0.01–0.04 for every gain set.
- Its two programmes are the same ones the per-gene calls and the four shape clusters give independently.

**Still**, quote iteration 28 as a ranked description of the two programmes, with the mixed-split values shown, not as
set p-values.

**Upgrade path (tested in iteration 31, rejected):** camera-style variance inflation calls 96–135 sets in the mixed splits, so effect size against the mixed splits stays the criterion.
the per-gene step statistic. This should go in the tracked script.

### Loop iteration 31: camera-style set test of the step, p-values miscalibrated, so effect size against mixed splits is the rule (scratch `f31.py`)

**Method.** `pseudospace.enrichment.camera_like_enrichment` on the per-gene step (iteration 13) for 802 sets. The
variance inflation comes from within-position tubule residual correlations (c4 `Rz`: 25 position bins per section
removed, library regressed). The same test is run on the two mixed splits' step values.

**Results:**
- The median variance inflation is only 1.02, so residual gene–gene correlation is small.
- Sets at q < 0.05: **condition 162, mix1 135, mix2 96.**
- The competitive normal test calls about as many sets in the null as in the real contrast. The per-gene step has a
  tiny spread, so small but consistent set offsets in the mixed splits (0.02–0.06) become "significant".

**Reading:**
- Set p-values are not usable for the step statistic in this cohort. Calibration must come from comparing magnitudes
  against the mixed splits.
- The iteration-28 rule (|set step| ≥ 5× the larger mixed-split set step) is the right criterion. Its passing sets
  coincide with the largest camera effects:
  - **lost:** bile acid synthesis −0.47, nicotinate −0.46, terpenoid backbone −0.41, SREBF targets −0.41, cholesterol
    homeostasis −0.41, steroid metabolism −0.21;
  - **gained:** DNA strand elongation +0.62, DNA replication +0.58, G1/S transcription +0.56, E2F +0.49, TP53 → cell
    cycle +0.44, base excision / AP-site repair +0.35 to +0.43;
  - mixed-split values for all of these are 0.00–0.06.
- **Rule for the figure:** show set effect sizes with the mixed-split values beside them. No set p-values. Drop the
  camera upgrade from the to-do list; it does not fix the calibration here.

### Loop iteration 32: calibration of the iteration-28 set rule (scratch `f32.py`)

**Method.** I applied the rule (random-set p < 0.001 and |set step| ≥5× the null set step) with only one null split,
so the two mixed splits can be swapped into the "signal" role.

| Signal | Null | Sets passing |
|---|---|---|
| condition | mix1 | 34 |
| mix2 | mix1 | **0** |
| mix1 | mix2 | **0** |

**Reading.** Under its own construction the rule calls nothing in a no-injury comparison, while it calls 33–34 sets
for injury. Unlike the camera p-values (iteration 31), it is calibrated in the only way this cohort allows. The 33 sets
of iteration 28 are the pathway claims for the step.

### Loop iteration 33: swap calibration of the per-gene step calls (scratch `f33.py`)

**Method.** The same rule as iteration 13 (|step| beyond the 99.9th percentile of one null split, and all four
cross-pairs agreeing in sign), with the null taken from one split at a time.

| Signal | Null | Threshold | Calls |
|---|---|---|---|
| condition | mix1 | 0.62 | 562 |
| condition | mix2 | 0.86 | 327 |
| mix1 | mix2 | 0.86 | 0 |
| mix2 | mix1 | 0.62 | 1 |

**Reading:**
- The gene rule calls 0–1 genes in a no-injury comparison, so its false share is <0.3%.
- The call count depends on which mixed split sets the threshold (327–562). The iteration-13 list (390, pooled null
  from both splits) sits between those two counts.
- Report it as "≈330–560 genes depending on the null split; 390 with the pooled null", with ≤1 call in the swapped
  splits.

### Loop iteration 34: cross-figure link, species moves boundary 1 and injury erodes boundary 2 (scratch `f34.py`)

**Method.** Switch genes come from the hvm fit (Fig. 5 curves): 77 genes ≥2-fold in all four hvm sections, with the
same direction everywhere. They split by mouse switch position:

| Wave | Mouse switch | Human switch | Examples |
|---|---|---|---|
| 1 | 0.35 | 0.62 (moved) | Slc5a2, Slc34a3, Slc7a7/8/13, Gatm, Dpep1, Slc6a18/19 |
| 2 | 0.68 | 0.64 (kept) | Slc22a6/7/8, Slc2a2, Slc4a4, Ass1, Pah, Agt, Gpx3 |

The same genes were then read on the AKI curves (scaled half-way switch; range in log2 per section):

| Wave | n | Ctrl1A2 | Ctrl1A4 | IR2A2 | IR2A4 | Range ctrl → IR |
|---|---|---|---|---|---|---|
| 1 | 24 | 0.34 | 0.31 | 0.37 | 0.37 | 2.52 / 3.21 → 1.93 / 1.81 (≈0.65×) |
| 2 | 29 | 0.68 | 0.67 | 0.68 | 0.59 | 1.93 / 2.12 → 1.25 / 0.85 (≈0.52×) |

**Reading.** The two healthy mouse boundaries behave separately under the two contrasts:
- **Species (Fig. 5)** moves boundary 1 (S1→S2, 0.35 → 0.62) and keeps boundary 2.
- **Injury (Fig. 6)** keeps boundary 1's position (0.31–0.34 → 0.37) and erodes boundary 2 more: its range falls to
  about half, and in IR2A4 it moves 0.68 → 0.59.

A possible bridging sentence between Figs. 5 and 6: "the mouse PT's two transitions are independently variable:
evolution moved the first, ischaemic injury dissolves the second."

**Strength: modest.**
- The range difference between waves is 0.65× against 0.52×.
- The wave-2 position moves in one mouse only.
- The gene sets are small (24 and 29).
- Iteration 7's unselected-gene contrast numbers (S1–S2 kept 0.63–0.73, S2–S3 0.22–0.48) support the same direction
  more strongly.

**Use:** a Discussion or bridging point, not a main panel, unless a per-gene null for the wave difference is added.

### Correction (2026-11-28): the scratch tubule loader read the lognorm layer

**Bug.** `aki_story/lib.py::tubules()` returned `units_qc.h5ad` `X`, which is the **lognorm** layer, not counts. It now
reads `layers['counts']`.

**Affected:**
- **Iteration 4 (injury-blind refit) and iteration 12 (onset on the refit).** These fed lognorm values to COAST's NB
  GAM. Both are rerun on counts:
  - step midpoints: shared 0.67 / 0.68, blind 0.705 / 0.715; PC1 share 0.85–0.86. Unchanged.
  - onset lead (cell cycle before Slc loss): IR2A2 −0.09 (shared) and −0.18 (blind), IR2A4 −0.06 (shared) and −0.08
    (blind). The CI excludes 0 in 3 of 4, so it is slightly stronger than reported but stays descriptive.
- **Earlier tubule-level analyses:** the round-1/2 a/b/c/d scripts (states, FIB/KIM maps, partners, morphology) used
  the same loader. They were already dropped under the curve-only rule, but their numbers should not be reused.
- **c4 `Rz` (iteration 31 variance inflation)** is lognorm residuals. That is acceptable for correlation estimates, and
  the iteration-31 conclusion does not depend on it.

**Not affected:** all curve-based results (`all_curves.npz` comes from the tracked screen on counts).

**Draft figure.** `aki_story/fig_aki.py` → `fig6_aki_draft.png/pdf`. Panels a–f follow arc v2. Panel f dots are
binned tubule rates on counts with the non-mitochondrial library, matching the GAM.
