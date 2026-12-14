"""Rebuild PT core-bin counts for the four mouse AKI COAST sections.

The interior is defined by ``label_depth >= 3`` on the existing 2 um bin grid.
Counts are saved as a compact table indexed by the COAST observation name.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _roots import OUT, R, _a
sys.path.insert(0, R.rstrip("/"))

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from shapely.geometry import shape

from pseudospace.contamination import bin_grid, label_depth, unit_aggregate
from residuals import GENES


SAMPLES = {
    "Ctrl1A2": "Ctrl1A2/square_002um",
    "Ctrl1A4": "Ctrl1A4",
    "IR2A2": "IR_2A2/square_002um",
    "IR2A4": "IR_2A4/square_002um",
}
MOUSE_SAMPLES = tuple(SAMPLES)
CENTROID_TOLERANCE_PX = 1.0


def _args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--visium-root", default=os.environ.get("PSEUDOSPACE_VISIUM_ROOT"))
    return parser.parse_known_args()[0]


def _matrix_path(sample: str, visium_root: str | None, manifest: dict) -> Path:
    if visium_root:
        path = Path(visium_root) / SAMPLES[sample] / "filtered_feature_bc_matrix.h5"
        if path.is_file():
            return path
        raise FileNotFoundError(f"{sample}: no filtered_feature_bc_matrix.h5 at {path}")

    # The package manifest records the exact source directory used for stage 01. It is
    # the fallback when the Visium root is not supplied via flag or environment.
    inputs = manifest.get("inputs", [])
    geojson_name = f"{sample}_v4fix.geojson"
    for i, raw in enumerate(inputs):
        if Path(raw).name == geojson_name and i > 0:
            source_dir = Path(inputs[i - 1])
            candidate = source_dir / "filtered_feature_bc_matrix.h5"
            if candidate.is_file():
                return candidate
    raise FileNotFoundError(
        f"{sample}: Visium matrix unavailable; pass --visium-root or set PSEUDOSPACE_VISIUM_ROOT"
    )


def _validate_centroids(sample: str, qc_obs: pd.DataFrame, data_root: Path, microns_per_pixel: float) -> dict:
    features = json.loads((data_root / "segmentations" / "v4fix" / f"{sample}_v4fix.geojson").read_text())["features"]
    indices = pd.to_numeric(qc_obs["feature_index"], errors="coerce").to_numpy()
    if not np.isfinite(indices).all() or not np.equal(indices, np.floor(indices)).all():
        raise ValueError(f"{sample}: invalid feature_index in COAST QC object")
    indices = indices.astype(int)
    if len(np.unique(indices)) != len(indices) or ((indices < 0) | (indices >= len(features))).any():
        raise ValueError(f"{sample}: feature_index is duplicated or outside v4fix GeoJSON")
    xy = qc_obs[["centroid_x", "centroid_y"]].to_numpy(float)
    if not np.isfinite(xy).all():
        raise ValueError(f"{sample}: non-finite COAST centroid")
    deviations = np.empty(len(indices), float)
    for i, fi in enumerate(indices):
        geom = shape(features[fi]["geometry"])
        if not geom.is_valid:
            geom = geom.buffer(0)
        c = geom.centroid
        deviations[i] = np.hypot(c.x - xy[i, 0], c.y - xy[i, 1])
    max_dev = float(deviations.max(initial=0))
    if max_dev > CENTROID_TOLERANCE_PX:
        raise ValueError(f"{sample}: v4fix centroid mismatch max {max_dev:.3f}px")
    area_ratio = qc_obs["area_um2"].to_numpy(float) / qc_obs["polygon_area_px"].to_numpy(float)
    expected = microns_per_pixel**2
    if not np.isfinite(area_ratio).all() or not np.allclose(area_ratio, expected, rtol=0.02, atol=0):
        raise ValueError(
            f"{sample}: polygon area calibration does not match {microns_per_pixel} um/px; "
            f"median area ratio={np.nanmedian(area_ratio):.6f}, expected={expected:.6f} um^2/px^2"
        )
    return {"units_checked": len(indices), "max_centroid_deviation_px": max_dev,
            "median_um2_per_px2": float(np.median(area_ratio)), "expected_um2_per_px2": expected}


def main():
    args = _args()
    results = Path(_a.results_root)
    data_root = Path(_a.data_root)
    stage = results / "coast_runs" / "aki" / "01_units"
    manifest = json.loads((stage / "manifest.json").read_text())
    primary = ad.read_h5ad(results / "coast_runs" / "aki" / "02_qc" / "units_qc.h5ad")
    ps = pd.read_parquet(results / "coast_runs" / "aki" / "04_pseudospace" / "pseudospace.parquet")
    pt = ps.loc[ps["coarse_class"].eq("PT")].copy()
    if pt.index.has_duplicates:
        raise ValueError("COAST pseudospace observation names are not unique")
    if not pt.index.isin(primary.obs_names).all():
        raise ValueError("PT pseudospace names do not all match primary COAST obs_names")

    output = []
    for sample in MOUSE_SAMPLES:
        pt_names = pt.index[pt["sample"].eq(sample)]
        if len(pt_names) == 0:
            raise ValueError(f"{sample}: no PT units in COAST pseudospace")
        qc_obs = primary.obs.loc[pt_names]
        source = ad.read_h5ad(stage / f"{sample}_units.h5ad")
        source_names = source.obs_names.astype(str)
        source_by_feature = pd.Series(source_names.to_numpy(), index=source.obs["feature_index"].to_numpy())
        map_path = stage / f"{sample}_bin_to_unit.parquet"
        assignments = pd.read_parquet(map_path)
        if not {"bin_id", "polygon_id"}.issubset(assignments.columns):
            raise ValueError(f"{sample}: bin-to-unit parquet lacks bin_id/polygon_id")
        # Map `unit_N` polygon IDs to the corresponding stage-01 obs_name via feature_index.
        polygon_num = assignments["polygon_id"].astype(str).str.extract(r"unit_(\d+)", expand=False)
        if polygon_num.isna().any():
            raise ValueError(f"{sample}: unparseable polygon_id in bin-to-unit mapping")
        feature_index = polygon_num.astype(int).to_numpy()
        unit_names = source_by_feature.reindex(feature_index).to_numpy()
        if pd.isna(unit_names).any():
            raise ValueError(f"{sample}: bin-to-unit contains feature IDs absent from stage-01 units")
        # All assigned bins participate in the depth grid, keeping the
        # polygon labels intact for every neighbor boundary.
        is_pt_bin = np.isin(feature_index, qc_obs["feature_index"].to_numpy())
        rows, cols = bin_grid(assignments["bin_id"].astype(str))
        depth = label_depth(rows, cols, feature_index)
        interior = depth >= 3

        matrix_path = _matrix_path(sample, args.visium_root, manifest)
        scale_path = matrix_path.parent / "spatial" / "scalefactors_json.json"
        if not scale_path.is_file():
            raise FileNotFoundError(f"{sample}: missing Visium scalefactors file {scale_path}")
        scale = json.loads(scale_path.read_text())
        microns_per_pixel = float(scale["microns_per_pixel"])
        bin_size_um = float(scale.get("bin_size_um", 2.0))
        if not np.isclose(bin_size_um, 2.0):
            raise ValueError(f"{sample}: expected 2 um bins, observed {bin_size_um}")
        checks = _validate_centroids(sample, qc_obs, data_root, microns_per_pixel)
        bins = sc.read_10x_h5(matrix_path)
        bins.var_names_make_unique()
        if bins.obs_names.has_duplicates:
            raise ValueError(f"{sample}: duplicate barcode in raw bin matrix")
        loc = bins.obs_names.get_indexer(assignments["bin_id"].astype(str))
        if (loc < 0).any():
            raise ValueError(f"{sample}: assigned bins absent from raw count matrix: {(loc < 0).sum()}")
        raw = sparse.csr_matrix(bins.X[loc])
        # Reconstruct every full unit and require exact agreement with stage 01 counts.
        unit_order = source.obs_names.astype(str).tolist()
        lookup = pd.Index(unit_order).get_indexer(unit_names.astype(str))
        if (lookup < 0).any():
            raise ValueError(f"{sample}: mapped unit is absent from stage-01 obs names")
        reconstructed = unit_aggregate(raw, lookup, len(unit_order))
        reference = sparse.csr_matrix(source.layers["counts"] if "counts" in source.layers else source.X)
        delta = reconstructed - reference
        delta.eliminate_zeros()
        if delta.nnz:
            raise ValueError(
                f"{sample}: full bin counts do not exactly reconstruct stage-01 units "
                f"(nnz delta={delta.nnz}, max abs={abs(delta.data).max(initial=0)})"
            )
        if list(bins.var_names) != list(source.var_names):
            raise ValueError(f"{sample}: raw bin and stage-01 gene order differs")
        missing = sorted(set(GENES) - set(bins.var_names))
        if missing:
            raise ValueError(f"{sample}: required raw genes missing: {missing}")

        gene_idx = bins.var_names.get_indexer(GENES)
        pt_keep = interior & is_pt_bin
        interior_counts = unit_aggregate(raw[:, gene_idx], lookup, len(unit_order), keep=pt_keep)
        all_gene_counts = unit_aggregate(raw, lookup, len(unit_order), keep=pt_keep)
        selected_positions = pd.Index(unit_order).get_indexer(pt_names.str.removeprefix(sample + "_"))
        if (selected_positions < 0).any():
            raise ValueError(f"{sample}: PT COAST names fail stage-01 obs_name alignment")
        rows_out = pd.DataFrame(interior_counts[selected_positions].toarray(), index=pt_names, columns=GENES)
        rows_out["core_lib"] = np.asarray(all_gene_counts[selected_positions].sum(axis=1)).ravel().astype(np.int64)
        output.append(rows_out)
        print(f"{sample}: PT={len(pt_names):,}, interior bins={int(pt_keep.sum()):,}, "
              f"full reconstruction exact; centroid max={checks['max_centroid_deviation_px']:.4f}px; "
              f"area calibration median={checks['median_um2_per_px2']:.6f} um^2/px^2", flush=True)

    frame = pd.concat(output)
    frame.index.name = "obs_name"
    if frame.index.has_duplicates:
        raise ValueError("output obs_name index is not unique")
    out_path = Path(OUT) / "core_counts.parquet"
    frame.to_parquet(out_path)
    print(f"wrote {out_path} shape={frame.shape}", flush=True)


if __name__ == "__main__":
    main()
