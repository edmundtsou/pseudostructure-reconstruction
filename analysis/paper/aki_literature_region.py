"""Test regional vascular/stromal expression around concordant central S2.

PT outcomes come from PT-assigned cells. Source-cell RNA is measured in
separate annotated compartments, 75–150 or 75–300 um from the target centroid.
Correlations and whole-tile prediction are descriptive within each kidney.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

import fig5_aki_last_row as row
from fig5_aki_sensitivity import _conditional_rho, _cv_gain
from fig5_aki_cell_validation import cell_counts, NEIGHBORS
from aki_literature_story_test import load_tubules


SOURCES = {
    "Plvap_positive_capillary_endothelium": ["F3", "Serpine1", "Icam1", "Sele", "Vcam1"],
    "Fibroblast_stroma": ["F3", "Serpine1", "C3"],
    "Neutrophil": ["C3", "C1qa", "C1qb"],
}


def annulus_matrix(target, source, radius):
    neighbors = cKDTree(source).query_ball_point(target, radius)
    lower = cKDTree(source).query_ball_point(target, 75.)
    index = [np.setdiff1d(n, l, assume_unique=True) for n, l in zip(neighbors, lower)]
    lengths = np.array([len(i) for i in index])
    return csr_matrix((np.ones(lengths.sum()), (np.repeat(np.arange(len(target)), lengths),
                       np.concatenate(index).astype(int))), shape=(len(target), len(source)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT", row.REPO / "results")))
    p.add_argument("--data-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT", row.REPO / "data")))
    args = p.parse_args()
    root, data = args.results_root, args.data_root
    out = root / "paper_figures/fig5_aki/literature_story_test"
    out.mkdir(parents=True, exist_ok=True)
    ps, qc, _ = load_tubules(root)
    # Restrict large cross-sections to reduce direct source overlap.
    mpp = np.sqrt(qc.obs.loc[ps.index, "area_um2"] / qc.obs.loc[ps.index, "polygon_area_px"])
    major = qc.obs.loc[ps.index, "major_axis_length_um"]
    qc.file.close()
    ps = ps.loc[ps.core & major.lt(130)].copy()
    checkpoint = data / "bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints"
    cells = pd.read_parquet(root / "paper_figures/supplementary/niche/cells.parquet")
    cells = cells[cells.unit.isin(ps.index) & cells.cell_type.str.startswith("PT_") & cells.in_tubule]
    if not np.array_equal(cells.unit.map(ps.feature_index).to_numpy(), cells.feature_index.to_numpy()):
        raise ValueError("Cell-to-tubule feature mismatch")
    if not cells.unit.map(ps["sample"]).astype(str).eq(cells["sample"].astype(str)).all():
        raise ValueError("Cell-to-tubule sample mismatch")
    genes = sorted(set(row.FIB_GENES + row.INJ_GENES + ["Spp1", "Mki67", "Top2a"]))
    all_cells = pd.read_parquet(checkpoint / "cell_to_tubule.parquet")
    records = []
    for sample in row.ALL_SEC:
        agg = cell_counts(cells[cells["sample"].eq(sample)].reset_index(drop=True), sample, checkpoint, data, genes)
        d = ps.loc[ps["sample"].eq(sample)].join(agg, how="inner")
        d = d.loc[d.lib >= 500]
        expr = np.log1p(d[genes].div(d.lib, axis=0) * 1e4)
        y = pd.DataFrame({"Fibrinogen": expr[row.FIB_GENES].mean(axis=1), "Spp1": expr.Spp1,
                          "KIM1_dediff": expr[row.INJ_GENES].mean(axis=1)})
        cov = np.column_stack([np.log(d.lib), row._poly_design(d.depth.to_numpy()), np.log(d.area_um2),
                               d.bin_coverage, d.ray, d.log_glom, row._poly_design(d.position.to_numpy(), deg=3),
                               np.log1p(d.n_pt_cells), np.log1p(d[NEIGHBORS].to_numpy())])
        xy = d[["x_um", "y_um"]].to_numpy()
        name = sample.replace("Ctrl", "Ctrl_").replace("IR", "IR_")
        a = ad.read_h5ad(checkpoint / f"{name}_filtered.h5ad")
        for source_type, targets in SOURCES.items():
            source = all_cells[all_cells["sample"].eq(name) & all_cells.cell_type.eq(source_type)].copy()
            ids = source.cell_uid.str.rsplit("-", n=1).str[0]
            ix = a.obs_names.get_indexer(ids)
            if (ix < 0).any() or not ids.is_unique:
                raise ValueError(f"{sample}: unresolved source-cell IDs")
            available = sorted(set(targets) & set(a.var_names))
            if not available or not len(source):
                continue
            raw = a.layers["counts"][ix, :]
            lib = np.asarray(raw.sum(axis=1)).ravel()
            meta = a.obs.iloc[ix]
            coords = ["nucleus_x_fullres_px", "nucleus_y_fullres_px"]
            if not np.allclose(meta[coords], source[coords]) or not np.allclose(meta.total_counts, source.total_counts):
                raise ValueError(f"{sample}: source-cell metadata mismatch")
            # Checkpoint layers omit unretained genes. Use their actual library
            # sums for normalization, after confirming matching cell metadata.
            if (lib > source.total_counts.to_numpy() + 1e-6).any():
                raise ValueError(f"{sample}: filtered source library exceeds recorded total")
            counts = raw[:, a.var_names.get_indexer(available)].toarray()
            source_xy = source[["nucleus_x_fullres_px", "nucleus_y_fullres_px"]].to_numpy(float) * np.median(mpp.loc[d.index])
            for radius in (150., 300.):
                mat = annulus_matrix(xy, source_xy, radius)
                n = np.asarray(mat.sum(axis=1)).ravel()
                valid = n >= 5
                if valid.sum() < 100:
                    records.append({"sample": sample, "source": source_type, "radius": radius, "n": int(valid.sum())})
                    continue
                raw_sum = mat @ counts
                lib_sum = mat @ lib
                source_exp = np.log1p(raw_sum[valid] / lib_sum[valid, None] * 1e4)
                basic = np.column_stack([cov[valid], np.log1p(n[valid]), np.log(lib_sum[valid])])
                _, tiles = np.unique(np.floor(xy[valid] / 500).astype(int), axis=0, return_inverse=True)
                tile_cov = np.column_stack([basic, pd.get_dummies(tiles, drop_first=True).to_numpy(float)])
                for j, gene in enumerate(available + ["mean_available"]):
                    signal = source_exp[:, j] if j < len(available) else source_exp.mean(axis=1)
                    detect = (signal > 0).mean()
                    if np.std(signal) < 1e-8:
                        continue
                    rho = _conditional_rho(signal, y.to_numpy()[valid], basic)
                    tile_rho = _conditional_rho(signal, y.to_numpy()[valid], tile_cov)
                    gain = _cv_gain(signal, y.to_numpy()[valid], basic, tiles)
                    records.extend({"sample": sample, "source": source_type, "radius": radius, "n": int(valid.sum()),
                                    "median_source_n": float(np.median(n[valid])), "source_gene": gene, "detection": detect,
                                    "target": target, "rho": r, "tile_rho": tr, "gain": cv}
                                   for target, r, tr, cv in zip(y.columns, rho, tile_rho, gain))
        print(f"{sample} regional analysis complete", flush=True)
        del a
    pd.DataFrame(records).to_csv(out / "regional_associations.csv", index=False)


if __name__ == "__main__":
    main()
