"""Assess continuous information for selected physiological hypotheses.

Read the same saved gene-half reconstructions as the profile screen. Require
all members of a scored group to have been excluded from integration features.
Compare continuous position against a label/technical/anatomical baseline in
spatial tile-held-out folds, on matching labels and common positional support.
"""
from __future__ import annotations

import argparse
import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold

from common import roots, load_run, reference_quantile, CTRL, HUMAN, PT, REPO
from stcompare_axis import make_scope
from hvm_functional_hypotheses import describe

sys.path.insert(0, str(REPO / "analysis/paper"))
from fig5_hvm_inositol_audit import centroid_audit
from fig5_aki_last_row import _radial_boundary_depth
from hvm_literature_hypotheses import design, ols_gain, tile_residual, WINDOWS
from hvm_literature_cell_test import aggregate_cells, check_polygons

GROUPS = {
    "arginine_synthesis": ["Ass1", "Asl"],
    "arginine_handling": ["Slc6a19", "Ass1", "Asl", "Slc7a7"],
    "gluconeogenesis_entry": ["Pck1", "Pcx"],
    "pyruvate_import": ["Mpc1", "Mpc2"],
    "ketone_utilization": ["Bdh1", "Oxct1", "Acat1"],
    "peroxisomal_beta_oxidation": ["Acox2", "Ehhadh", "Acaa1a"],
    "inositol_score": ["Slc5a11", "Miox", "Dcxr"],
    "protein_uptake": ["Lrp2", "Cubn", "Amn", "Dab2"],
}
SINGLES = "Pdk4 Lipa Ctsb Ctsd Ctsl Slc7a7 Slc6a19 Slc7a9 Slc3a1 Slc34a1 Slc2a2 Slc22a6 Slc22a8 Gls Glud1".split()
CONTRASTS = {
    "LIPA_minus_CTSB": ["Lipa", "Ctsb"],
    "PCK1_minus_GLUT2": ["Pck1", "Slc2a2"],
}
JOINT_FITS = ["joint_full", *[f"joint_half_{seed}" for seed in range(5)]]


def fit_joint(args, out, genes):
    from fig3_robustness import run_job

    qc = ad.read_h5ad(args.results_root / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    centroid_audit(qc.obs, args.data_root)
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    qc.file.close()
    withdrawn = set(genes) & set(pool)
    if args.fit != "joint_full":
        seed = int(args.fit.rsplit("_", 1)[1])
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        withdrawn.update(pool[perm[len(pool)//2:]])
    run_job(argparse.Namespace(run="hvm", results_root=args.results_root, threads=args.threads),
            args.fit, out, {"condition": "exclude", "fraction": 1., "seed": 0,
                            "half": "", "genes": sorted(withdrawn)})


def axis_files(results, pool, out, joint):
    if joint:
        for name in JOINT_FITS:
            path = out / f"{name}.parquet"
            info = json.loads(path.with_suffix(".json").read_text())
            assert info["n_pool"] == len(pool)
            yield name, path, np.setdiff1d(pool, info["genes"])
        return
    folder = results / "paper_figures/fig3/robustness/hvm/reruns"
    for seed in range(5):
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        cut = len(pool) // 2
        for half, offered in [("A", perm[:cut]), ("B", perm[cut:])]:
            path = folder / f"gene_half_s{seed}_{half}.parquet"
            info = json.loads(path.with_suffix(".json").read_text())
            assert (len(pool), len(offered)) == (info["n_pool"], info["n_offered"])
            yield f"{seed}{half}", path, pool[offered]


def pt_cell_counts(args, ref, qobs, genes, targets):
    """Aggregate only PT-assigned nuclei/cells using established polygon checks."""
    root = args.results_root
    ortho = pd.read_csv(root / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    ortho = ortho.drop_duplicates("mouse_symbol").set_index("mouse_symbol")
    shared_human = ortho.loc[ortho.index.intersection(genes), "human_symbol"]
    h = ad.read_h5ad(root / "paper_figures/supplementary/human_cells/human_pt.h5ad")
    human_targets = ortho.loc[targets, "human_symbol"]
    # The primary target universe is shared by the assays. Be explicit if a
    # target is unavailable in a cell-level input, including ortholog mapping.
    target_set = set(human_targets.index[human_targets.isin(h.var_names)])
    mouse_files = {sample: args.data_root / "bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints"
                   / f"{sample.replace('Ctrl', 'Ctrl_')}_filtered.h5ad" for sample in CTRL}
    for file in mouse_files.values():
        m = ad.read_h5ad(file, backed="r")
        target_set &= set(m.var_names)
        m.file.close()
    targets = sorted(target_set)
    missing = sorted(set(human_targets.index) - target_set)
    print("Cell targets unavailable:", missing, flush=True)
    h = h[h.obs.unit.isin(ref.index)].copy()
    for sample in HUMAN:
        rows = h.obs.loc[h.obs.section.eq(sample)]
        if not rows.unit.map(ref["sample"]).eq(sample).all():
            raise ValueError("Human unit/section mismatch")
        check_polygons(rows, qobs, args.data_root, sample, "unit", "nucleus_x_fullres_px", "nucleus_y_fullres_px")
    tables = [aggregate_cells(h.layers["counts"].tocsr(), h.var_names, h.obs.unit.to_numpy(),
                              ortho.loc[targets, "human_symbol"].tolist(), shared_human, targets)]
    del h
    meta = pd.read_parquet(root / "paper_figures/supplementary/niche/cells.parquet")
    meta = meta[meta.in_tubule & meta.unit.isin(ref.index) & meta.cell_type.str.startswith("PT_")]
    for sample, file in mouse_files.items():
        rows = meta.loc[meta["sample"].eq(sample)]
        if not np.array_equal(rows.unit.map(qobs.feature_index), rows.feature_index):
            raise ValueError("Mouse unit/feature mismatch")
        check_polygons(rows, qobs, args.data_root, sample, "unit", "nucleus_x_fullres_px", "nucleus_y_fullres_px")
        a = ad.read_h5ad(file)
        ids = rows.cell_uid.str.rsplit("-", n=1).str[0]
        idx = a.obs_names.get_indexer(ids)
        if (idx < 0).any() or not ids.is_unique:
            raise ValueError("Unresolved mouse cell IDs")
        counts = a.layers["counts"][idx].tocsr()
        if not np.allclose(np.log(np.asarray(counts.sum(1)).ravel()), rows.loglib):
            raise ValueError("Mouse cell library mismatch")
        tables.append(aggregate_cells(counts, a.var_names, rows.unit.to_numpy(), targets, genes, targets))
    d = pd.concat(tables)
    d = d.loc[d.lib >= 500]
    assert d.index.is_unique
    cell_ref = ref.loc[ref.index.isin(d.index)].copy()
    d = d.reindex(cell_ref.index)
    cell_ref["lib"], cell_ref["mito"] = d.lib, 1 - d.lib / d.total
    cell_ref["n_pt_cells"] = d.n_cells
    provenance = dict(n_units=cell_ref.groupby("sample", observed=True).size().to_dict(),
                      n_cells=d.n_cells.groupby(cell_ref["sample"], observed=True).sum().to_dict(),
                      missing_targets=missing)
    return cell_ref, d[targets], provenance


def main():
    data, results = roots()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=type(data), default=data)
    p.add_argument("--results-root", type=type(results), default=results)
    p.add_argument("--fit", choices=JOINT_FITS, help="Generate one joint-target-withheld COAST fit")
    p.add_argument("--joint", action="store_true", help="Evaluate the new joint-target-withheld fits")
    p.add_argument("--pt-cells", action="store_true", help="Use same-tissue PT-assigned cell counts")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--targets", nargs="+", help="Evaluate a specified list of individual genes")
    p.add_argument("--output-dir", type=type(results), help="Separate output directory for custom target analyses")
    args = p.parse_args()
    if args.targets and args.output_dir is None:
        p.error("--targets requires --output-dir to preserve the existing audit")
    out = args.output_dir or (args.results_root / "paper_figures/fig5/functional_hypotheses")
    out.mkdir(parents=True, exist_ok=True)
    targets = {name: members for name, members in GROUPS.items()}
    targets.update({name: [name] for name in SINGLES})
    targets.update({g: [g] for members in GROUPS.values() for g in members})
    targets.update(CONTRASTS)
    if args.targets:
        targets = {gene: [gene] for gene in args.targets}
    target_genes = sorted({g for members in targets.values() for g in members})
    if args.fit:
        fit_joint(args, out, target_genes)
        return
    ref, _, x, genes = load_run(args.results_root, "hvm", counts=True)
    qc = ad.read_h5ad(args.results_root / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    centroid_checks = centroid_audit(qc.obs, args.data_root)
    (out / "centroid_audit.json").write_text(json.dumps(centroid_checks, indent=2) + "\n")
    obs = qc.obs.loc[ref.index]
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    qc.file.close()
    library = np.asarray(x.sum(1)).ravel()
    nucleus = np.array([not gene.lower().startswith("mt-") for gene in genes])
    ref["lib"] = np.asarray(x[:, nucleus].sum(1)).ravel()
    ref["mito"] = np.divide(library - ref.lib, library, out=np.zeros(len(ref)), where=library > 0)
    ref["log_area"] = np.log(obs.area_um2)
    ref["coverage"] = obs.bin_coverage
    for sample, rows in ref.groupby("sample", observed=True):
        ref.loc[rows.index, "depth"] = _radial_boundary_depth(rows[["x_um", "y_um"]].to_numpy(float))
    ref["tile"] = pd.factorize(pd.MultiIndex.from_frame(
        ref[["sample"]].join(np.floor(ref[["x_um", "y_um"]] / 500).astype(int))))[0]

    full_ref = ref
    if args.pt_cells:
        ref, raw, provenance = pt_cell_counts(args, full_ref, obs, genes, sorted(set(genes) & set(target_genes)))
        (out / "pt_cells_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    else:
        raw = pd.DataFrame(x[:, np.isin(genes, target_genes)].toarray(), index=ref.index,
                           columns=genes[np.isin(genes, target_genes)])
    targets = {k: v for k, v in targets.items() if set(v) <= set(raw.columns)}
    log = np.log1p(1e4 * raw.div(ref.lib.clip(lower=1), axis=0))
    scores = pd.DataFrame({
        name: log[members[0]] - log[members[1]] if name in CONTRASTS else log[members].mean(1)
        for name, members in targets.items()
    })
    rows = []
    qualities = []
    profile_metrics = []
    if args.pt_cells:
        profile_x = sparse.csr_matrix(raw.to_numpy())
        profile_genes = raw.columns.to_numpy(str)
        profile_library = ref.lib.to_numpy()
    else:
        profile_x, profile_genes, profile_library = x, genes, library
    for axis_name, path, offered in axis_files(args.results_root, pool, out, args.joint):
        blind_full = pd.read_parquet(path).reindex(full_ref.index)
        values = blind_full.t.where(blind_full.segment_class.isin(PT))
        axis_full = reference_quantile(values, full_ref["sample"].isin(CTRL))
        blind = blind_full.reindex(ref.index)
        axis = pd.Series(axis_full, index=full_ref.index).reindex(ref.index).to_numpy()
        valid = np.isfinite(axis) & ref.t.notna()
        rho = spearmanr(axis[valid], ref.t.to_numpy()[valid]).statistic
        qualities.append(dict(axis=axis_name, agreement=rho, n_shared=int(valid.sum()),
                              label_agreement=float(ref.segment_class[valid].eq(blind.segment_class[valid]).mean())))
        if not np.isfinite(rho) or rho < .5:
            continue
        excluded = set(genes) - set(offered)
        if args.joint:
            measured = np.isin(profile_genes, raw.columns) & np.isin(profile_genes, list(excluded))
            prof = make_scope(ref.assign(t=axis), profile_x[:, measured], profile_genes[measured],
                              CTRL + HUMAN, "whole", 20, profile_library)
            if prof is not None:
                profile_metrics.append(describe(*prof[:3]).assign(axis=axis_name, agreement=rho))
        allowed = {name: members for name, members in targets.items() if set(members) <= excluded}
        for scope, (lo, hi) in WINDOWS.items():
            common = (np.isfinite(axis) & (axis >= lo) & (axis <= hi) & ref.t.between(lo, hi)
                      & ref.segment_class.eq(blind.segment_class))
            if scope != "full":
                common &= ref.segment_class.eq("PT-" + scope)
            for sample in CTRL + HUMAN:
                use = common & ref["sample"].eq(sample)
                d = ref.loc[use]
                if len(d) < 30 or d.tile.nunique() < 5:
                    continue
                tiles = d.tile.to_numpy()
                folds = list(GroupKFold(5).split(d, groups=tiles))
                baseline = design(d, scope == "full")
                for fit, pos in [("withheld", axis[use]), ("reference", d.t.to_numpy())]:
                    pos_resid = tile_residual(pos, baseline, tiles)
                    for name, members in allowed.items():
                        if (raw.loc[use, members].sum() < 20).any():
                            continue
                        y = scores.loc[use, name].to_numpy()
                        y_resid = tile_residual(y, baseline, tiles)
                        if np.isfinite(y_resid).any() and np.nanstd(y_resid) > 1e-12:
                            conditional_r = spearmanr(pos_resid, y_resid, nan_policy="omit").statistic
                        else:
                            conditional_r = np.nan
                        gain = ols_gain(y, baseline, pos, folds)
                        rows.append(dict(target=name, axis=axis_name, fit=fit, scope=scope,
                                         sample=sample, n=len(d), tiles=d.tile.nunique(), rho=conditional_r,
                                         cv_gain=gain, agreement=rho))
        print("Completed", axis_name, "targets", len(allowed), flush=True)
    table = pd.DataFrame(rows)
    prefix = ("joint_" if args.joint else "") + ("pt_cells_" if args.pt_cells else "")
    pd.DataFrame(qualities).to_csv(out / f"{prefix}axis_quality.csv", index=False)
    if profile_metrics:
        pd.concat(profile_metrics, ignore_index=True).to_csv(out / f"{prefix}axis_gene_metrics.csv", index=False)
    table.to_csv(out / f"{prefix}target_position_audit.csv", index=False)
    withheld = table.loc[table.fit.eq("withheld")]
    summary = withheld.groupby(["target", "scope", "sample"]).agg(
        axes=("axis", "nunique"), mean_rho=("rho", "mean"), median_gain=("cv_gain", "median"),
        positive_gain=("cv_gain", lambda v: (v > 0).sum()), min_gain=("cv_gain", "min"),
        max_gain=("cv_gain", "max"), positive_rho=("rho", lambda v: (v > 0).sum()),
        min_n=("n", "min"))
    summary.to_csv(out / f"{prefix}target_position_summary.csv")
    print(summary.loc[(slice(None), "full", slice(None)), :].round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
