"""Reproduce the exploratory NAD-branch profiles on COAST tubules and PT cells."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent / "spatial_compare"))
from common import CTRL, HUMAN, PT, load_run, rate_profile, reference_quantile, roots
from hvm_functional_position import pt_cell_counts

GENES = ("Acmsd", "Haao", "Aspdh", "Aldh8a1", "Qprt", "Kmo", "Kynu", "Slc6a19",
         "Slc7a8", "Slc22a8", "Ido2", "Nmrk1")
MARKERS = ("Umod", "Slc12a1", "Slc12a3", "Calb1", "Aqp2", "Nphs2", "Podxl", "Kcnj1")
SAMPLES = CTRL + HUMAN
GRID = 0.12 + 0.04 * np.arange(20)


def profiles(ref, x, library, position, keep):
    position = np.nan_to_num(np.asarray(position, float), nan=-1)
    bins = np.where((position >= 0.1) & (position <= 0.9),
                    np.clip((position - 0.1) / 0.04, 0, 19).astype(int), -1)
    rates = []
    for sample in SAMPLES:
        ids = np.flatnonzero(keep & ref["sample"].eq(sample).to_numpy() & (bins >= 0))
        pooled = rate_profile(x[ids], bins[ids], 20, library[ids])[0]
        rates.append(np.apply_along_axis(
            lambda values: np.convolve(np.pad(values, 1, "edge"), [0.25, 0.5, 0.25], "valid"),
            -1, pooled,
        ))
    return np.stack(rates)


def describe(values, genes, axis, eligible):
    rows = []
    points = []
    for index, gene in enumerate(genes):
        if gene not in eligible:
            continue
        rate = values[:, index]
        log = np.log2(rate + 2)
        contrast = np.log2((rate[:, -5:].mean(1) + 5) / (rate[:, :5].mean(1) + 5))
        rows.append(dict(axis=axis, gene=gene, m1=contrast[0], m2=contrast[1],
                         h1=contrast[2], h2=contrast[3], mm=np.corrcoef(log[:2])[0, 1],
                         hh=np.corrcoef(log[2:])[0, 1],
                         mh=np.corrcoef(log[:2].mean(0), log[2:].mean(0))[0, 1],
                         m_cpm=rate[:2].mean(), h_cpm=rate[2:].mean()))
        for sample, row in zip(SAMPLES, rate):
            points.extend(dict(axis=axis, gene=gene, sample=sample, position=t, cpm=cpm,
                               log2_cpm=np.log2(cpm + 2)) for t, cpm in zip(GRID, row))
    return rows, points


def main():
    data, results = roots()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=data)
    parser.add_argument("--results-root", type=Path, default=results)
    args = parser.parse_args()
    root = args.results_root
    out = root / "paper_figures/fig5/nad_acmsd_expansion"
    out.mkdir(parents=True, exist_ok=True)
    ref, _, counts, genes = load_run(root, "hvm", counts=True)
    genes = pd.Index(genes)
    targets = [gene for gene in GENES if gene in genes]
    x = counts[:, genes.get_indexer(targets)]
    library = np.asarray(counts.sum(1)).ravel()
    pt = ref.segment_class.isin(PT).to_numpy()
    position = ref.t.to_numpy(float)

    # Within-position cleanest half of tubules, using the established non-PT marker panel.
    marker_indices = genes.get_indexer([gene for gene in MARKERS if gene in genes])
    contamination = np.asarray(counts[:, marker_indices].sum(1)).ravel() / np.maximum(library, 1)
    coarse_bins = np.clip(np.nan_to_num(position * 10, nan=-1).astype(int), 0, 9)
    clean = np.zeros(len(ref), bool)
    neighbor_early = np.full(len(ref), np.nan)
    xy = ref[["x_um", "y_um"]].to_numpy(float)
    for sample in SAMPLES:
        ids = np.flatnonzero(pt & ref["sample"].eq(sample).to_numpy() & np.isfinite(position))
        for b in range(10):
            group = ids[coarse_bins[ids] == b]
            if len(group):
                clean[group] = contamination[group] <= np.median(contamination[group])
        if len(ids) > 20:
            neighbors = cKDTree(xy[ids]).query(xy[ids], 21)[1][:, 1:]
            neighbor_early[ids] = (position[ids][neighbors] < 0.35).mean(1)
    tubule_rows = []
    for name, keep in (("all", pt), ("clean_half", pt & clean)):
        rows, _ = describe(profiles(ref, x, library, position, keep), targets, name, targets)
        tubule_rows.extend(rows)
    for sample in SAMPLES:
        mask = pt & ref["sample"].eq(sample).to_numpy()
        early = mask & (position >= 0.1) & (position < 0.3)
        late = mask & (position >= 0.7) & (position <= 0.9) & (neighbor_early <= 0.1)
        rates = [1e6 * np.asarray(x[m].sum(0)).ravel() / library[m].sum() for m in (early, late)]
        for gene, a, b in zip(targets, *rates):
            tubule_rows.append(dict(axis="no_early_neighbor_late", sample=sample,
                                    gene=gene, early=a, late=b, contrast=np.log2((b + 5) / (a + 5))))
    pd.DataFrame(tubule_rows).to_csv(out / "branch_tubule_audit.csv", index=False)

    qc = ad.read_h5ad(root / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    qobs = qc.obs.loc[ref.index].copy()
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    qc.file.close()
    cell_ref, raw, provenance = pt_cell_counts(args, ref, qobs, genes, targets)
    (out / "branch_pt_cells_provenance.json").write_text(json.dumps(provenance, indent=2))
    cell_x = sparse.csr_matrix(raw.to_numpy())
    cell_genes = list(raw.columns)
    cell_pt = cell_ref.segment_class.isin(PT).to_numpy()
    cell_library = cell_ref.lib.to_numpy()
    values = profiles(cell_ref, cell_x, cell_library, cell_ref.t, cell_pt)
    rows, points = describe(values, cell_genes, "reference", cell_genes)
    folder = root / "paper_figures/fig3/robustness/hvm/reruns"
    for seed in range(5):
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        cut = len(pool) // 2
        for half, offered in (("A", perm[:cut]), ("B", perm[cut:])):
            path = folder / f"gene_half_s{seed}_{half}.parquet"
            info = json.loads(path.with_suffix(".json").read_text())
            if (len(pool), len(offered)) != (info["n_pool"], info["n_offered"]):
                raise ValueError(f"Refit feature pool mismatch: {path.name}")
            fit = pd.read_parquet(path).reindex(ref.index)
            axis = reference_quantile(fit.t.where(fit.segment_class.isin(PT)), ref["sample"].isin(CTRL))
            axis = pd.Series(axis, index=ref.index).reindex(cell_ref.index)
            values = profiles(cell_ref, cell_x, cell_library, axis, cell_pt)
            new_rows, new_points = describe(values, cell_genes, f"{seed}{half}",
                                             set(cell_genes) - set(pool[offered]))
            rows.extend(new_rows)
            points.extend(new_points)
    pd.DataFrame(rows).to_csv(out / "branch_pt_cells_metrics.csv", index=False)
    pd.DataFrame(points).to_csv(out / "branch_pt_cells_profiles.csv", index=False)


if __name__ == "__main__":
    main()
