"""Prospective literature-derived tests for the Draft 2 AKI narrative.

Compare external early-to-repair expression, oxysterol metabolism, and cycling
composition in current, target-withheld COAST PT units and PT-assigned cells.
All prediction and association estimates are within-kidney and descriptive.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import expit
import statsmodels.api as sm

import fig5_aki_last_row as row
from fig5_aki_sensitivity import _conditional_rho, _cv_gain, input_fingerprints
from fig5_aki_cell_validation import cell_counts, NEIGHBORS


STRESS = ["Acsl4", "Gpx4", "Slc7a11", "Chac1", "Hmox1", "Atf3"]
IDENTITY = ["Slc34a1", "Slc5a2", "Lrp2", "Cubn", "Aqp1", "Slc22a6", "Slc7a13", "Slc5a10"]
S_PHASE = "Gins2 Pola1 Pole Rfc2 Rfc3 Rfc4 Rfc5 Fen1 Lig1 Prim1 Dtl Cdc6 Cdt1".split()
G2M_PHASE = "Foxm1 E2f8 Kif11 Prc1 Anln Incenp Gtse1 Aurka Aurkb Plk1 Ccnb1 Ccnb2 Bub1 Bub1b Mad2l1 Cenpa Cenpe Nusap1 Tpx2 Ube2c".split()
LITERATURE_STATES = {
    "Buse_STC_noninput": ["S100a6", "Krt18", "Lgals3", "Sfn", "Cryab", "Rbp4"],
    "Lake_degenerative_without_Spp1": ["Cst3", "Clu", "Igfbp7"],
    "Lake_adaptive_without_Havcr1": ["Vcam1", "Dcdc2a", "Cdh6"],
    "Sox9": ["Sox9"],
}
STATE_INPUTS = set(row.INFL_GENES + row.INJ_GENES + row.REGEN_GENES + [
    g for _, genes, _ in row.PROGRAMMES for g in genes
] + "Acox1 Cpt1a Acadl Acadm Hadha Hadhb Ehhadh Ppara Slc27a2 Rrm2 Uhrf1 Mcm2 Mcm3 Mcm5 Mcm6 Birc5 Cdk1 Tyms".split())
OXYSTEROL_SET = "Reactome_2022::Synthesis Of Bile Acids And Bile Salts Via 27-Hydroxycholesterol R-HSA-193807"
TIMES = ["Control", "4hours", "12hours", "2days", "14days", "6weeks"]


def phase_signatures(root, eligible):
    """Freeze a balanced early-vs-day-2 contrast on external pseudobulks.

    Hold out the replicate number across times when selecting genes. The
    section-level projection uses all external replicates after that internal
    check. Whole-PT includes injured PT labels, and PTS2-only is a sensitivity.
    """
    raw = pd.read_csv(root / "pt_external_iri/tables/pseudobulk_counts.csv.gz", index_col=0)
    group = pd.MultiIndex.from_tuples([tuple(c.split("|")) for c in raw], names=["time", "replicate", "label"])
    raw.columns = group
    folds, signatures = [], {}
    for name, labels in [("whole_PT", None), ("PTS2", ["PTS2"])]:
        a = raw if labels is None else raw.loc[:, raw.columns.get_level_values("label").isin(labels)]
        a = a.T.groupby(level=["time", "replicate"]).sum()
        expr = np.log2(1 + a.div(a.sum(axis=1), axis=0) * 1e6).loc[:, sorted(set(a.columns) & eligible)]
        reps = sorted(set(expr.index.get_level_values("replicate")))
        for hold in [*reps, None]:
            train = expr if hold is None else expr.loc[expr.index.get_level_values("replicate") != hold]
            delta = train.loc["2days"].mean() - train.loc[["4hours", "12hours"]].mean()
            plus = delta.nlargest(80).index.tolist()
            minus = delta.nsmallest(80).index.tolist()
            if len(set(plus) & set(minus)) or delta[plus].min() <= 0 or delta[minus].max() >= 0:
                raise ValueError("Insufficient external time contrast")
            if hold is None:
                signatures[name] = (plus, minus)
            else:
                held = expr.xs(hold, level="replicate").reindex(TIMES)
                score = held[plus].mean(axis=1) - held[minus].mean(axis=1)
                folds.extend({"signature": name, "replicate": hold, "time": tm, "score": value,
                              "day2_minus_early_mean": score.loc["2days"] - score.loc[["4hours", "12hours"]].mean()}
                             for tm, value in score.items())
    return signatures, pd.DataFrame(folds)


def load_tubules(root):
    valid = root / "paper_figures/fig5_aki/last_row/validation"
    provenance = json.loads((valid / "matched_summary.json").read_text())
    if provenance["inputs"] != input_fingerprints(root, valid):
        raise ValueError("Current coordinate fingerprint differs from the audited withheld fit")
    withheld = set(json.loads((valid / "injury_blind_current.json").read_text())["genes"])
    run = root / "coast_runs/aki"
    all_ps = pd.read_parquet(run / "04_pseudospace/pseudospace.parquet")
    ps = all_ps[all_ps.segment_class.isin(row.PT_SEGS)].copy()
    ps["reference"] = row._normalize_pt_axis(ps, "pseudospace")
    blind = pd.read_parquet(valid / "injury_blind_current.parquet")
    ps = ps.join(blind[["t", "segment_class"]].rename(columns={"t": "raw_blind", "segment_class": "blind_label"}), how="inner")
    ps["position"] = row._normalize_pt_axis(ps, "raw_blind")
    lo, hi = ps.loc[ps["sample"].isin(row.CTRL) & ps.segment_class.eq("PT-S2"), "reference"].quantile([.1, .9])
    ps["core"] = ps.segment_class.eq("PT-S2") & ps.blind_label.eq("PT-S2") & ps.reference.between(lo, hi)
    qc = ad.read_h5ad(run / "02_qc/units_qc.h5ad", backed="r")
    obs = qc.obs.loc[ps.index].copy()
    if not obs["sample"].astype(str).eq(ps["sample"].astype(str)).all():
        raise ValueError("QC sample mismatch")
    ps = ps.join(obs[["feature_index", "area_um2", "bin_coverage"]])
    xy = obs[["x_centroid", "y_centroid"]].to_numpy(float) * np.sqrt(obs.area_um2 / obs.polygon_area_px).to_numpy()[:, None]
    ps[["x_um", "y_um"]] = xy
    ps["depth"] = np.nan
    ps["ray"] = np.nan
    ps["log_glom"] = np.nan
    all_obs = qc.obs
    for sample in row.ALL_SEC:
        m = ps["sample"].eq(sample)
        ps.loc[m, "depth"] = row._radial_boundary_depth(xy[m])
        distal = all_ps.loc[all_ps["sample"].eq(sample) & all_ps.segment_class.isin(["mTAL", "cTAL", "DCT1", "DCT2", "CNT", "CCD", "IMCD"])]
        glom = all_obs.loc[all_obs["sample"].eq(sample) & all_obs.seg_class.eq("glomerulus")]
        de = all_obs.loc[distal.index]
        dxy = de[["x_centroid", "y_centroid"]].to_numpy(float) * np.sqrt(de.area_um2 / de.polygon_area_px).to_numpy()[:, None]
        _, near = cKDTree(dxy).query(xy[m], k=6)
        ps.loc[m, "ray"] = distal.segment_class.isin(["mTAL", "cTAL", "CCD", "IMCD"]).to_numpy()[near].mean(axis=1)
        gxy = glom[["x_centroid", "y_centroid"]].to_numpy(float) * np.sqrt(glom.area_um2 / glom.polygon_area_px).to_numpy()[:, None]
        ps.loc[m, "log_glom"] = np.log1p(cKDTree(gxy).query(xy[m], k=1)[0])
    return ps, qc, withheld


def expression_profiles(ps, counts, lib, targets, assay):
    """Report pooled library-normalized rates and detection in fixed deciles."""
    records = []
    for sample, d in ps.groupby("sample", observed=True):
        for interval, ids in d.groupby(pd.cut(d.position, np.linspace(0, 1, 11), include_lowest=True), observed=True).groups.items():
            c = counts.loc[ids]
            total = lib.loc[ids].sum()
            for name, genes in targets.items():
                y = c[genes]
                records.append({"assay": assay, "sample": sample, "bin": str(interval), "n": len(ids),
                                "target": name, "mean_cp10k_per_gene": 1e4 * y.to_numpy().sum() / (total * len(genes)),
                                "detection_any": (y.sum(axis=1) > 0).mean()})
        for name, genes in targets.items():
            ids = d.index[d.core]
            y = counts.loc[ids, genes]
            records.append({"assay": assay, "sample": sample, "bin": "central_S2", "n": len(ids),
                            "target": name, "mean_cp10k_per_gene": 1e4 * y.to_numpy().sum() / (lib.loc[ids].sum() * len(genes)),
                            "detection_any": (y.sum(axis=1) > 0).mean()})
    return records


def healthy_difference(ps, expr):
    """Subtract control expression expected at the withheld coordinate.

    Fit fixed position-bin means (cross-fit controls); no injury outcomes
    contribute to these baseline estimates.
    """
    expr = expr.astype(float)
    result = expr.copy()
    for sample in row.ALL_SEC:
        ref = ps["sample"].isin(row.CTRL) & ps["sample"].ne(sample)
        dest = ps["sample"].eq(sample)
        bins = np.clip((ps.loc[ref, "position"] * 20).to_numpy().astype(int), 0, 19)
        binned = expr.loc[ref].groupby(bins).mean()
        knots = (binned.index.to_numpy() + .5) / 20
        t = ps.loc[dest, "position"]
        expected = np.column_stack([np.interp(t, knots, binned[g]) for g in expr])
        result.loc[dest] = expr.loc[dest].to_numpy() - expected
    return result


def phase_score(expr, signatures, ps):
    controls = expr.loc[ps["sample"].isin(row.CTRL)]
    scale = controls.std().clip(lower=.25)
    standardized = expr.div(scale, axis=1)
    delta = healthy_difference(ps, standardized)
    scores = {}
    for name, (plus, minus) in signatures.items():
        scores[name] = delta[plus].mean(axis=1) - delta[minus].mean(axis=1)
        scores["raw_" + name] = standardized[plus].mean(axis=1) - standardized[minus].mean(axis=1)
    return pd.DataFrame(scores)


def analyze(ps, counts, lib, targets, signatures, assay):
    expr = np.log1p(counts.div(lib, axis=0) * 1e4)
    vals = pd.DataFrame({name: expr[genes].mean(axis=1) for name, genes in targets.items()})
    phase = phase_score(expr, signatures, ps)
    vals = vals.join(phase.add_prefix("time_"))
    vals["injury_balance"] = vals["KIM1_dediff"] - vals["Fibrinogen"]
    delta = healthy_difference(ps, vals[["Cyp7b1", "Oxysterol"]])
    vals = vals.join(delta.add_suffix("_deviation"))
    records, coupling = [], []
    for sample in row.ALL_SEC:
        idx = ps.index[ps["sample"].eq(sample) & ps.core]
        d = ps.loc[idx]
        y = vals.loc[idx]
        t = d.position.to_numpy()
        _, tile = np.unique(np.floor(d[["x_um", "y_um"]].to_numpy() / 500).astype(int), axis=0, return_inverse=True)
        cov = np.column_stack([np.log(lib.loc[idx]), row._poly_design(d.depth.to_numpy()), np.log(d.area_um2),
                               d.bin_coverage, d.ray, d.log_glom])
        if assay == "PT_cells":
            cov = np.column_stack([cov, np.log1p(d.n_pt_cells), np.log1p(d[NEIGHBORS].to_numpy())])
        fe = pd.get_dummies(tile, drop_first=True).to_numpy(float)
        tile_cov = np.column_stack([cov, fe])
        names = [c for c in y if c != "Identity"]
        rho = _conditional_rho(t, y[names].to_numpy(), tile_cov)
        cv = _cv_gain(t, y[names].to_numpy(), cov, tile)
        cv_identity = _cv_gain(t, y[names].to_numpy(), np.column_stack([cov, y.Identity]), tile)
        records.extend({"assay": assay, "sample": sample, "target": name, "n": len(idx),
                        "tile_rho": r, "heldout_gain": v, "gain_with_identity": vi}
                       for name, r, v, vi in zip(names, rho, cv, cv_identity))
        adjusted = np.column_stack([tile_cov, row._poly_design(t), y.Identity])
        for target in ["Cyp7b1_deviation", "Oxysterol_deviation", "time_whole_PT", "time_PTS2", "Buse_STC_noninput"]:
            outcomes = [g for g in STRESS if g in y] + ["Fibrinogen", "KIM1_dediff", "injury_balance"]
            correlations = _conditional_rho(y[target].to_numpy(), y[outcomes].to_numpy(), adjusted)
            coupling.extend({"assay": assay, "sample": sample, "predictor": target, "outcome": name, "rho": r}
                            for name, r in zip(outcomes, correlations))
        # The prediction effect of position conditional on an externally defined
        # stage score is descriptive and does not establish mediation.
        for signature in [*signatures, *("raw_" + name for name in signatures)]:
            score = y["time_" + signature].to_numpy()
            for name in ["Fibrinogen", "KIM1_dediff", "injury_balance"]:
                extra = _cv_gain(t, y[[name]].to_numpy(), np.column_stack([cov, score]), tile)[0]
                with_identity = _cv_gain(t, y[[name]].to_numpy(), np.column_stack([cov, score, y.Identity]), tile)[0]
                records.append({"assay": assay, "sample": sample, "target": name + "_given_" + signature,
                                "n": len(idx), "tile_rho": _conditional_rho(t, y[[name]].to_numpy(),
                                    np.column_stack([tile_cov, score]))[0], "heldout_gain": extra,
                                "gain_with_identity": with_identity})
    return records, coupling, vals


def cycle_composition(ps, counts, lib, vals, phases):
    """Logit of G2/M reads among independent phase-marker reads.

    A transcript composition measure, not a classification of cell-cycle phase.
    Compare segment-specific and continuous interactions at matched anatomy.
    """
    rows = []
    for sample in row.ALL_SEC:
        d = ps.loc[ps["sample"].eq(sample) & ps.blind_label.eq(ps.segment_class)]
        s = counts.loc[d.index, phases[0]].sum(axis=1).to_numpy()
        g = counts.loc[d.index, phases[1]].sum(axis=1).to_numpy()
        keep = (s + g) > 0
        d, s, g = d.loc[keep], s[keep], g[keep]
        total = s + g
        t = d.position.to_numpy()
        balance = vals.loc[d.index, "injury_balance"].to_numpy()
        z = (balance - balance.mean()) / max(balance.std(), 1e-6)
        labels = pd.get_dummies(d.segment_class, drop_first=True).to_numpy(float)
        cov = np.column_stack([np.ones(len(d)), np.log(lib.loc[d.index]), row._poly_design(d.depth.to_numpy()),
                               np.log(d.area_um2), d.bin_coverage, d.ray, d.log_glom, labels, z, labels * z[:, None]])
        main = np.column_stack([cov, t])
        aug = np.column_stack([main, t * z])
        _, tile = np.unique(np.floor(d[["x_um", "y_um"]].to_numpy() / 500).astype(int), axis=0, return_inverse=True)
        fold = (np.random.default_rng(24).permutation(tile.max() + 1) % 5)[tile]
        y = np.column_stack([g, s])
        fit = sm.GLM(y, aug, family=sm.families.Binomial()).fit()
        dev = []
        for design in (cov, main, aug):
            error = 0.
            for i in range(5):
                test = fold == i
                m = sm.GLM(y[~test], design[~test], family=sm.families.Binomial()).fit()
                p = np.clip(expit(design[test] @ m.params), 1e-8, 1 - 1e-8)
                error -= np.sum(g[test] * np.log(p) + s[test] * np.log1p(-p))
            dev.append(error)
        rows.append({"sample": sample, "n_with_phase_reads": len(d), "phase_reads": int(total.sum()),
                     "position_by_balance_log_odds": fit.params[-1],
                     "heldout_logloss_gain": (dev[0] - dev[2]) / dev[0],
                     "interaction_only_gain": (dev[1] - dev[2]) / dev[1]})
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT", row.REPO / "results")))
    p.add_argument("--data-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT", row.REPO / "data")))
    args = p.parse_args()
    root, data = args.results_root, args.data_root
    out = root / "paper_figures/fig5_aki/literature_story_test"
    out.mkdir(parents=True, exist_ok=True)
    ps, qc, withheld = load_tubules(root)
    checkpoint = data / "bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints"
    measured = set(qc.var_names)
    for s in row.ALL_SEC:
        path = checkpoint / f"{s.replace('Ctrl', 'Ctrl_').replace('IR', 'IR_')}_filtered.h5ad"
        a = ad.read_h5ad(path, backed="r")
        measured &= set(a.var_names)
        a.file.close()
    ox = json.loads((root / "paper_figures/gene_sets.json").read_text())[OXYSTEROL_SET]
    targets = {g: [g] for g in ["Cyp7b1", *STRESS] if g in measured}
    targets.update({"Fibrinogen": row.FIB_GENES, "KIM1_dediff": row.INJ_GENES, "Oxysterol": sorted(set(ox) & measured & withheld),
                    "Identity": sorted(set(IDENTITY) & measured)})
    targets.update({name: sorted(set(genes) & measured & withheld) for name, genes in LITERATURE_STATES.items()})
    targets = {name: genes for name, genes in targets.items() if genes}
    buse = targets["Buse_STC_noninput"]
    for g in buse:
        targets[f"Buse_{g}"] = [g]
        targets[f"Buse_without_{g}"] = [member for member in buse if member != g]
    phases = [sorted(set(genes) & measured & withheld) for genes in [S_PHASE, G2M_PHASE]]
    excluded = STATE_INPUTS | set(g for genes in targets.values() for g in genes) | set(S_PHASE + G2M_PHASE)
    signatures, external = phase_signatures(root, (measured & withheld) - excluded)
    external.to_csv(out / "external_phase_holdout.csv", index=False)
    genes = sorted({g for gs in targets.values() for g in gs} | {g for pair in signatures.values() for gs in pair for g in gs}
                   | set(phases[0] + phases[1] + ["Mki67", "Top2a"]))
    if not set(genes) <= measured:
        raise ValueError(f"Unmeasured required genes: {set(genes) - measured}")
    manifest = {"targets": targets, "unmeasured_stress_targets": sorted(set(STRESS) - measured),
                "withheld_targets": {g: g in withheld for g in genes},
                "phase_signatures": signatures, "cycle_phase_markers": phases, "core_units": ps.groupby("sample").core.sum().to_dict()}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    qidx = qc.obs_names.get_indexer(ps.index)
    counts = qc.layers["counts"][qidx]
    lib = pd.Series(np.asarray(counts.sum(axis=1)).ravel(), index=ps.index)
    bulk = pd.DataFrame(counts[:, qc.var_names.get_indexer(genes)].toarray(), columns=genes, index=ps.index)
    qc.file.close()
    records, coupling, _ = analyze(ps, bulk, lib, targets, signatures, "tubule")
    profiles = expression_profiles(ps, bulk, lib, targets, "tubule")
    print("Tubule-level tests complete", flush=True)
    cells = pd.read_parquet(root / "paper_figures/supplementary/niche/cells.parquet")
    cells = cells[cells.unit.isin(ps.index) & cells.cell_type.str.startswith("PT_") & cells.in_tubule].copy()
    if not np.array_equal(cells.unit.map(ps.feature_index).to_numpy(), cells.feature_index.to_numpy()):
        raise ValueError("Cell-to-tubule feature mismatch")
    if not cells.unit.map(ps["sample"]).astype(str).eq(cells["sample"].astype(str)).all():
        raise ValueError("Cell-to-tubule sample mismatch")
    agg = pd.concat([cell_counts(cells[cells["sample"].eq(s)].reset_index(drop=True), s, checkpoint, data, genes)
                     for s in row.ALL_SEC])
    agg = agg.loc[agg.lib >= 500]
    pt = ps.join(agg, how="inner")
    records2, coupling2, vals = analyze(pt, pt[genes], pt.lib, targets, signatures, "PT_cells")
    profiles.extend(expression_profiles(pt, pt[genes], pt.lib, targets, "PT_cells"))
    pd.DataFrame(records + records2).to_csv(out / "central_s2_position.csv", index=False)
    pd.DataFrame(coupling + coupling2).to_csv(out / "central_s2_coupling.csv", index=False)
    pd.DataFrame(profiles).to_csv(out / "expression_profiles.csv", index=False)
    pd.DataFrame(cycle_composition(pt, pt[genes], pt.lib, vals, phases)).to_csv(out / "cycle_composition.csv", index=False)
    print(f"Results written to {out}")


if __name__ == "__main__":
    main()
