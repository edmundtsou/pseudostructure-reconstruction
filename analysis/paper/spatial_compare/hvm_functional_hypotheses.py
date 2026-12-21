"""Literature-led PT functional profile comparison on current COAST fits.

Candidate membership follows renal physiology, before inspecting this audit's
profiles. Shape, amplitude, and monotone half-position are separate descriptors.
Saved refits with the scored gene omitted assess dependence on coordinate features.
External atlases supply segment-level comparisons, on their own expression scales.
"""
from __future__ import annotations

import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import roots, load_run, reference_quantile, CTRL, HUMAN, PT
from hvm_public import donor_slopes
from stcompare_axis import make_scope, corr

# SLC-omics (10.1152/ajpcell.00197.2021), Bröer (10.1152/physrev.00018.2006),
# renal metabolism (10.1038/s41467-021-21301-5), rat tubule proteomics
# (10.1681/ASN.2020010071), endocytosis (PMC6218873), lysosomal dynamics
# (10.1038/s41467-026-70306-5), renal ammonia (10.1002/j.2040-4603.2013.tb00491.x).
MODULES = {
    "Na nutrient uptake": "Slc5a1 Slc5a2 Slc5a8 Slc5a12 Slc5a11 Slc6a19 Slc6a18 Slc6a20 Slc6a6 Slc1a1 Slc34a1 Slc34a3",
    "Other apical amino acid uptake": "Slc36a2 Slc7a9 Slc3a1 Slc7a13",
    "Basolateral nutrient transport": "Slc2a1 Slc2a2 Slc7a7 Slc7a8 Slc3a2 Slc16a10 Slc43a1 Slc43a2",
    "Basolateral organic ion uptake": "Slc22a6 Slc22a8 Slc22a7 Slc22a1 Slc22a2",
    "Luminal drug/anion efflux": "Abcc2 Abcc4 Abcb1a Abcb1b Abcg2 Slc47a1 Slc47a2 Slc17a1 Slc17a3",
    "Na and water reabsorption": "Slc9a3 Atp1a1 Atp1b1 Aqp1 Cldn2 Cldn10 Slc4a4",
    "Bicarbonate reclamation": "Slc9a3 Slc4a4 Car2 Car4 Car14",
    "Protein uptake receptors": "Lrp2 Cubn Amn Dab2",
    "Endosome trafficking": "Cltc Clta Ap2a1 Ap2b1 Ap2m1 Ap2s1 Rab5a Rab7 Rab11a Eea1 Snx17",
    "Lysosomal proteolysis": "Ctsb Ctsd Ctsl Ctsh Ctsz Ctsc Ctss Lgmn",
    "Lysosomal lipid degradation": "Lipa Pla2g15 Gba1 Asah1 Smpd1 Npc1 Npc2",
    "Lysosomal acidification": "Atp6v1a Atp6v1b2 Atp6v1c1 Atp6v1d Atp6v1e1 Atp6v1f Atp6v1g1 Atp6v1h Atp6v0a1 Atp6v0c Atp6v0d1",
    "Mitochondrial FAO": "Cpt1a Cpt2 Slc25a20 Acadvl Acadl Acadm Acads Echs1 Hadh Hadha Hadhb Acaa2 Etfa Etfb Etfdh",
    "Peroxisomal FAO": "Acox1 Acox2 Acox3 Ehhadh Hsd17b4 Acaa1a Acaa1b Abcd1 Abcd2 Abcd3",
    "TCA cycle": "Cs Aco2 Idh3a Idh3b Idh3g Ogdh Dlst Suclg1 Suclg2 Sdha Sdhb Sdhc Sdhd Fh1 Mdh2",
    "Nuclear OXPHOS": "Ndufs1 Ndufs2 Ndufs3 Ndufs7 Ndufv1 Ndufv2 Ndufb8 Sdha Sdhb Uqcrc1 Uqcrc2 Uqcrfs1 Cox4i1 Cox5a Cox5b Cox6a1 Cox6c Atp5f1a Atp5f1b Atp5f1c Atp5mc1 Atp5po",
    "Gluconeogenesis": "Pck1 Pck2 Pcx Fbp1 G6pc G6pc1 Slc37a4",
    "Pyruvate mitochondrial entry/PDH": "Mpc1 Mpc2 Pdha1 Pdhb Dlat Dld Pdk1 Pdk2 Pdk3 Pdk4 Pdp1 Pdp2",
    "Ketone metabolism": "Hmgcs2 Hmgcl Bdh1 Oxct1 Acat1",
    "Ammoniagenesis": "Slc38a3 Gls Glud1 Ogdh Pck1 Slc9a3",
    "Arginine synthesis": "Ass1 Asl",
    "Inositol-associated": "Slc5a11 Miox Dcxr",
}


def describe(table, rates, grid):
    """Add per-section end contrasts and position only for monotone graded genes."""
    table = table.copy()
    log = np.log2(rates + 2)
    k = max(1, len(grid) // 5)
    early, late = log[:, :, :k].mean(2), log[:, :, -k:].mean(2)
    delta = late - early
    signs = np.sign(delta)
    monotone = np.full(delta.shape, False)
    half = np.full(delta.shape, np.nan)
    for section in range(len(rates)):
        # Rank correlation is the signed trend, on the observed common bins.
        ranks = pd.DataFrame(log[section].T).rank().to_numpy().T
        rr = corr(ranks, np.broadcast_to(np.arange(len(grid)), ranks.shape))
        monotone[section] = (rr * signs[section] >= .65) & (np.abs(delta[section]) >= .75)
        for j in np.flatnonzero(monotone[section]):
            y = signs[section, j] * log[section, j]
            mid = signs[section, j] * (early[section, j] + late[section, j]) / 2
            crossings = np.flatnonzero((y[:-1] <= mid) & (y[1:] > mid))
            if len(crossings) == 1:
                i = crossings[0]
                half[section, j] = grid[i] + (grid[i+1]-grid[i]) * (mid-y[i]) / (y[i+1]-y[i])
    for i, sample in enumerate(CTRL + HUMAN):
        table[f"end_{sample}"] = delta[i]
        table[f"range_{sample}"] = np.ptp(log[i], axis=1)
        table[f"half_{sample}"] = half[i]
    table["end_mouse"] = delta[:2].mean(0)
    table["end_human"] = delta[2:].mean(0)
    table["end_interaction"] = table.end_human - table.end_mouse
    table["same_end_direction"] = (signs == signs[0]).all(0)
    table["monotone_common"] = table.detectable & table.both_structured & np.isfinite(half).all(0) & table.same_end_direction
    table["half_shift"] = np.where(table.monotone_common, half[2:].mean(0)-half[:2].mean(0), np.nan)
    table["half_shift_all_pairs"] = table.monotone_common & (
        (half[2:].min(0)-half[:2].max(0) >= .05) | (half[2:].max(0)-half[:2].min(0) <= -.05))
    table["conserved"] = table.both_structured & table.r_log.ge(.6)
    table["log2_range_ratio"] = np.log2((table.range_b + .01) / (table.range_a + .01))
    # The three-bin moving average reduces isolated noisy bins, especially in
    # the sparser human S2/S3. Keep the unsmoothed call as the primary result.
    smooth = np.lib.stride_tricks.sliding_window_view(log, 3, axis=2).mean(-1)
    table["smooth_range_a"] = np.ptp(smooth[:2].mean(0), axis=1)
    table["smooth_range_b"] = np.ptp(smooth[2:].mean(0), axis=1)
    table["log2_smooth_range_ratio"] = np.log2((table.smooth_range_b + .01) / (table.smooth_range_a + .01))
    return table


def coverage_sensitivity(ps, x, genes, library, mask, out):
    """Censor late position in both species and match mouse S3 representation."""
    pt = ps.segment_class.isin(PT) & ps.t.notna()
    human = pt & ps["sample"].isin(HUMAN)
    fraction = float(ps.loc[human, "segment_class"].eq("PT-S3").mean())
    keep = pt.copy()
    for sample in CTRL:
        section = pt & ps["sample"].eq(sample)
        late = ps.loc[section & ps.segment_class.eq("PT-S3")].sort_values("t")
        nonlate = int(section.sum()) - len(late)
        n_late = round(nonlate * fraction / (1 - fraction))
        keep.loc[late.index[n_late:]] = False
    trimmed = ps.t.where(keep)
    reranked = reference_quantile(trimmed, ps["sample"].isin(CTRL))
    # Transform the shorter common interval only for the existing binning API.
    short = (ps.t.where(ps.t.between(.10, .72)) - .10) * (.80/.62) + .10
    scenarios = [("reference", ps.t, 20), ("matched_s3_fixed", trimmed, 20),
                 ("matched_s3_reranked", reranked, 20), ("common_early_mid", short, 15)]
    frames = []
    for name, pos, k in scenarios:
        result = make_scope(ps.assign(t=pos), x[:, mask], genes[mask], CTRL + HUMAN, "whole", k, library)
        if result is None:
            continue
        table, rates, grid, _ = result
        if name == "common_early_mid":
            grid = (grid - .10) * (.62/.80) + .10
        frames.append(describe(table, rates, grid).assign(scenario=name, human_s3_fraction=fraction,
                                                          n_bins=len(grid)))
    pd.concat(frames, ignore_index=True).to_csv(out / "coverage_sensitivity.csv", index=False)


def profile_audit(results, out):
    ps, _, x, genes = load_run(results, "hvm", counts=True)
    library = np.asarray(x.sum(1)).ravel()
    nonmito = np.array([not g.lower().startswith("mt-") for g in genes])
    nuclear_library = np.asarray(x[:, nonmito].sum(1)).ravel()
    wanted = sorted({g for members in MODULES.values() for g in members.split()})
    mask = np.isin(genes, wanted)
    target = genes[mask]
    data = ad.read_h5ad(results / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    pool = data.var_names[~data.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    data.file.close()
    tables, profiles = [], []

    def run(frame, use, lib, name, agreement):
        r = make_scope(frame, x[:, use], genes[use], CTRL + HUMAN, "whole", 20, lib)
        if r is None:
            return
        table, rates, grid, _ = r
        tables.append(describe(table, rates, grid).assign(axis=name, agreement=agreement))
        # Individual gene values for reference profile plots.
        if name == "reference":
            for sample, section in zip(CTRL + HUMAN, rates):
                profiles.append(pd.DataFrame(section.T, index=grid, columns=genes[use]).rename_axis("position")
                    .reset_index().melt(id_vars="position", var_name="gene", value_name="cpm").assign(sample=sample))

    run(ps, mask, library, "reference", 1)
    run(ps, mask, nuclear_library, "nonmito", 1)
    coverage_sensitivity(ps, x, genes, library, mask, out)
    folder = results / "paper_figures/fig3/robustness/hvm/reruns"
    for seed in range(5):
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        cut = len(pool) // 2
        for half, offered in [("A", perm[:cut]), ("B", perm[cut:])]:
            path = folder / f"gene_half_s{seed}_{half}.parquet"
            info = json.loads(path.with_suffix(".json").read_text())
            assert (len(pool), len(offered)) == (info["n_pool"], info["n_offered"])
            values = pd.read_parquet(path).t.reindex(ps.index).where(ps.segment_class.isin(PT))
            axis = reference_quantile(values, ps["sample"].isin(CTRL))
            valid = np.isfinite(axis) & ps.t.notna()
            agreement = spearmanr(axis[valid], ps.t.to_numpy()[valid]).statistic
            if not np.isfinite(agreement) or agreement < .5:
                continue
            use = mask & ~np.isin(genes, pool[offered])
            run(ps.assign(t=axis), use, library, f"{seed}{half}", agreement)

    audit = pd.concat(tables, ignore_index=True)
    audit.to_csv(out / "axis_gene_metrics.csv", index=False)
    pd.concat(profiles, ignore_index=True).to_csv(out / "reference_profiles.csv", index=False)
    return target, audit


def external_audit(data, results, targets, out):
    ortho = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    ortho = ortho.loc[ortho.mouse_symbol.isin(targets), ["mouse_symbol", "human_symbol"]].drop_duplicates()
    assert ortho.mouse_symbol.is_unique and ortho.human_symbol.is_unique
    m, h = ortho.mouse_symbol.to_numpy(str), ortho.human_symbol.to_numpy(str)
    tpm = pd.read_csv(data / "external/segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz",
                      sep="\t").groupby("Gene_symbol").sum().reindex(m)
    chen = []
    for donor in sorted({col.split("_")[0] for col in tpm if "_PTS1_" in col}):
        early = tpm.filter(regex=f"^{donor}_PTS1_").mean(1)
        late = tpm.filter(regex=f"^{donor}_PTS3_").mean(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            chen.append(pd.DataFrame(dict(source="Chen", donor=donor, symbol=m,
                                         s3_vs_s1=np.log2(late / early).to_numpy())))
    a = ad.read_h5ad(data / "external/census_pt_cells/mouse_pt_cells.h5ad")
    mask = a.obs.development_stage.eq("3-6 month-old mature stage")
    labels = "PT-S" + a.obs.cell_type.astype(str).str.extract(r"segment (\d)$")[0]
    census = donor_slopes(a, a.X.tocsr(), a.var_names, m, mask, labels, "Census")
    del a
    a = ad.read_h5ad(data / "external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad", backed="r")
    mask = a.obs.disease.eq("normal") & a.obs.region.eq("C")
    lake = donor_slopes(a, a.raw.X, a.raw.var.feature_name, h, mask, a.obs["subclass.l2"], "Lake")
    # Corticomedullary samples and the one medullary specimen with sufficient
    # S1/S3 annotations are sensitivity checks, separate from cortex donors.
    regional = []
    for region in ["C-M", "M"]:
        mask = a.obs.disease.eq("normal") & a.obs.region.eq(region)
        extra = donor_slopes(a, a.raw.X, a.raw.var.feature_name, h, mask, a.obs["subclass.l2"], f"Lake_{region}")
        extra["symbol"] = extra.symbol.map(dict(zip(h, m)))
        regional.append(extra)
    a.file.close()
    lake["symbol"] = lake.symbol.map(dict(zip(h, m)))
    donor = pd.concat([*chen, census, lake, *regional], ignore_index=True)
    donor.to_csv(out / "external_donor_slopes.csv", index=False)
    # Additional outgroup and same-platform pooled SAGE evidence, with low or
    # zero detection visible in the exported raw summaries.
    rat = pd.read_csv(data / "external/ktea_rat_proteomics/KTEA_proteome.txt", sep="\t")
    rat = rat.groupby(rat.gene.astype(str).str.upper())[["S1", "S2", "S3"]].mean()
    rat = rat.reindex([g.upper() for g in m]).set_axis(m)
    rat.rename_axis("gene").to_csv(out / "rat_proteomics.csv")
    sage = pd.read_csv(data / "external/cheval2012/cheval2012_table_s1.csv")
    cols = ["human_S1", "human_S3", "mouse_S1", "mouse_S3"]
    sage = sage.groupby(sage.human_symbol.astype(str).str.upper())[cols].mean()
    sage = sage.reindex([g.upper() for g in h]).set_axis(m)
    sage.rename_axis("gene").to_csv(out / "cheval_sage.csv")
    return donor


def summarize(audit, donor, out):
    ref = audit.loc[audit.axis.eq("reference")].set_index("gene").copy()
    nonmito = audit.loc[audit.axis.eq("nonmito")].set_index("gene")
    halves = audit.loc[~audit.axis.isin(["reference", "nonmito"])]
    n = halves.groupby("gene").size()
    ref["n_halves"] = n
    for metric in ["attenuation", "gained", "conserved", "reversal"]:
        count = halves.groupby("gene")[metric].sum()
        ref[f"{metric}_stable"] = ref[metric] & nonmito[metric] & (n >= 4) & (count / n >= .8)
    for sign in [1, -1]:
        name = "distal" if sign == 1 else "proximal"
        ok = (halves.half_shift * sign >= .05) & halves.half_shift_all_pairs
        h = ok.groupby(halves.gene).sum()
        ref[f"{name}_shift_stable"] = ((ref.half_shift * sign >= .05) & ref.half_shift_all_pairs
            & (nonmito.half_shift * sign >= .05) & nonmito.half_shift_all_pairs & (n >= 4) & (h / n >= .8))
    # Continuous effect and external segment effect are different descriptors.
    # Check their direction across all available donor pairs, excluding zero / missing ratios.
    ext = donor.replace([np.inf, -np.inf], np.nan)
    donor_wide = ext.pivot(index=["source", "donor"], columns="symbol", values="s3_vs_s1")
    # The median of donor-level contrasts is distinct from a pooled ratio.
    functional = pd.DataFrame({
        "arginine_synthesis": donor_wide[["Ass1", "Asl"]].mean(axis=1, skipna=False),
        "arginine_handling": donor_wide[["Slc6a19", "Ass1", "Asl", "Slc7a7"]].mean(axis=1, skipna=False),
        "LIPA_minus_CTSB": donor_wide.Lipa - donor_wide.Ctsb,
        "PCK1_minus_GLUT2": donor_wide.Pck1 - donor_wide.Slc2a2,
    })
    functional.to_csv(out / "external_functional_contrasts.csv")
    ref["external_abs_gradient_smaller_human"] = pd.Series(pd.NA, index=ref.index, dtype="boolean")
    for gene, group in ext.groupby("symbol"):
        values = {s: group.loc[group.source.eq(s), "s3_vs_s1"].dropna().to_numpy() for s in ["Chen", "Census", "Lake"]}
        if gene not in ref.index:
            continue
        for s, v in values.items():
            ref.loc[gene, f"{s}_median"] = np.median(v) if len(v) else np.nan
            ref.loc[gene, f"{s}_n"] = len(v)
        direction = np.sign(ref.loc[gene, "end_interaction"])
        for source in ["Chen", "Census"]:
            a, b = values[source], values["Lake"]
            if min(len(a), len(b)) >= 2 and direction:
                ref.loc[gene, f"{source}_Lake_interaction_fraction"] = ((b[:, None]-a[None, :])*direction > 0).mean()
        # Amplitude proxy with external S3-to-S1 absolute contrast. Report only
        # comparison in direction, and never equate with whole-profile range.
        if all(len(v) >= 2 for v in values.values()):
            ref.loc[gene, "external_abs_gradient_smaller_human"] = (
                abs(np.median(values["Lake"])) < abs(np.median(values["Chen"])) and
                abs(np.median(values["Lake"])) < abs(np.median(values["Census"])))
    records = []
    members = []
    for name, genes in MODULES.items():
        requested = genes.split()
        q = ref.reindex(requested).copy()
        q["module"] = name
        members.append(q.reset_index(names="gene"))
        d = q.loc[q.detectable.eq(True)]
        s = d.loc[d.structured_a.eq(True) | d.structured_b.eq(True)]
        stable = [f"{m}_stable" for m in ["attenuation", "gained", "conserved", "reversal",
                                          "distal_shift", "proximal_shift"]]
        half = s.half_shift.dropna()
        data = dict(module=name, requested=len(requested), measured=int(q.axis.notna().sum()), detected=len(d),
                    structured_either=len(s), median_human_mouse_range_ratio=2 ** s.log2_range_ratio.median(),
                    median_human_mouse_smoothed_range_ratio=2 ** s.log2_smooth_range_ratio.median(),
                    median_profile_r=s.r_log.median(), median_half_shift=half.median() if len(half) else np.nan,
                    half_shift_evaluable=len(half))
        data.update({m: int(s[m].sum()) for m in stable})
        data.update(external_eligible=int(s.external_abs_gradient_smaller_human.notna().sum()),
                    external_smaller_human=int(s.external_abs_gradient_smaller_human.eq(True).sum()))
        records.append(data)
    pd.concat(members, ignore_index=True).to_csv(out / "module_gene_summary.csv", index=False)
    summary = pd.DataFrame(records)
    summary.to_csv(out / "module_summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)


def main():
    data, results = roots()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=type(data), default=data)
    p.add_argument("--results-root", type=type(results), default=results)
    p.add_argument("--reuse", action="store_true", help="Reuse previously audited profile and external tables")
    p.add_argument("--coverage-only", action="store_true", help="Recompute only the support sensitivity")
    p.add_argument("--external-only", action="store_true", help="Recompute only external comparisons")
    args = p.parse_args()
    out = args.results_root / "paper_figures/fig5/functional_hypotheses"
    out.mkdir(parents=True, exist_ok=True)
    if args.coverage_only:
        ps, _, x, genes = load_run(args.results_root, "hvm", counts=True)
        wanted = sorted({g for members in MODULES.values() for g in members.split()})
        coverage_sensitivity(ps, x, genes, np.asarray(x.sum(1)).ravel(), np.isin(genes, wanted), out)
        return
    if args.external_only:
        audit = pd.read_csv(out / "axis_gene_metrics.csv")
        target = audit.loc[audit.axis.eq("reference"), "gene"].to_numpy()
        donor = external_audit(args.data_root, args.results_root, target, out)
        summarize(audit, donor, out)
        return
    if args.reuse:
        audit = pd.read_csv(out / "axis_gene_metrics.csv")
        donor = pd.read_csv(out / "external_donor_slopes.csv")
    else:
        target, audit = profile_audit(args.results_root, out)
        donor = external_audit(args.data_root, args.results_root, target, out)
    summarize(audit, donor, out)


if __name__ == "__main__":
    main()
