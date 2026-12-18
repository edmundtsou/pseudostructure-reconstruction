"""Reproducible exploratory H5/H6 re-screen on the current AKI COAST fit.

The original H5/H6 selection thresholds were not saved. This audit reports an
explicit new screen, full per-section estimates, and all oriented mixed splits.
Log-normalized residual SD depends on mean abundance and detection, so the
variance ratios alone cannot establish a loss of biological canalization.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import patsy
from scipy import sparse
from scipy.spatial import cKDTree

import fig5_aki_last_row as row


def moran_weights(xy, k=6):
    """Directed row-standardized k-nearest-neighbor graph, excluding self."""
    neighbors = cKDTree(xy).query(xy, k=k+1)[1]
    n = len(xy)
    # Explicitly exclude self, even when centroids tie.
    neighbors = np.stack([r[r != i][:k] for i, r in enumerate(neighbors)])
    return sparse.csr_matrix((np.full(n*k, 1/k), (np.repeat(np.arange(n), k), neighbors.ravel())), shape=(n,n))


def moran(y, graph):
    z = y - y.mean(axis=0)
    ss = (z*z).sum(axis=0)
    return np.divide((z * (graph @ z)).sum(axis=0), ss, out=np.full_like(ss, np.nan), where=ss > 0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO / 'results')))
    args = p.parse_args()
    run = args.results_root / 'coast_runs/aki'
    out = args.results_root / 'paper_figures/fig5_aki/residual_audit'
    out.mkdir(parents=True, exist_ok=True)
    ps = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['t'] = row._normalize_pt_axis(ps, 'pseudospace')
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')[ps.index].copy()
    if not (qc.obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('Unaligned QC rows')
    counts = qc.layers['counts'].tocsr()
    ps['log_lib'] = np.log1p(np.asarray(counts.sum(axis=1)).ravel())
    keep = np.asarray((counts > 0).mean(axis=0)).ravel() >= .05
    genes = qc.var_names[keep]
    table = pd.DataFrame(index=genes)
    for s in row.ALL_SEC:
        m = (ps['sample'] == s).to_numpy()
        d = ps.loc[m].copy()
        xy = qc.obs[['x_centroid', 'y_centroid']].to_numpy(float)[m]
        d['depth'] = row._radial_boundary_depth(xy)
        graph = moran_weights(xy)
        base = patsy.dmatrix('C(segment_class) + log_lib + bs(depth, df=5)', d)
        full = patsy.dmatrix('C(segment_class) + log_lib + bs(depth, df=5) + bs(t, df=8)', d)
        lognorm = qc.layers['lognorm'][m][:, keep].tocsc()
        det = np.asarray((counts[m][:, keep] > 0).mean(axis=0)).ravel()
        table[f'detection_{s}'] = det
        table[f'mean_{s}'] = np.asarray(lognorm.mean(axis=0)).ravel()
        stats = []
        for start in range(0, len(genes), 512):
            y = lognorm[:, start:start+512].toarray().astype(float)
            residual_base = row._residualize(y, np.asarray(base))
            residual_full = row._residualize(y, np.asarray(full))
            stats.append(np.stack([moran(residual_base, graph), moran(residual_full, graph), residual_full.std(axis=0)]))
        table[[f'{name}_{s}' for name in ('moran_labels', 'moran_axis', 'sd_axis')]] = np.concatenate(stats, axis=1).T
        print(s, len(d), flush=True)

    def h5(plus, minus):
        return (table[[f'moran_axis_{s}' for s in plus]].min(axis=1, skipna=False) >= .20) & (table[[f'moran_axis_{s}' for s in minus]].max(axis=1, skipna=False) < .10)

    def h6_ratio(plus, minus):
        a = table[[f'sd_axis_{s}' for s in plus]].min(axis=1, skipna=False)
        b = table[[f'sd_axis_{s}' for s in minus]].max(axis=1, skipna=False)
        return a / b.where(b > 0)

    table['h5_call'] = h5(row.AKI, row.CTRL)
    table['h6_sd_ratio'] = h6_ratio(row.AKI, row.CTRL)
    table['h6_call'] = table.h6_sd_ratio >= 1.5
    means = table[[f'mean_{s}' for s in row.ALL_SEC]]
    detection = table[[f'detection_{s}' for s in row.ALL_SEC]]
    # Sensitivity subset only: the log-scale means must lie within 20% and
    # detection rates within 5 percentage points across all four specimens.
    table['mean_detection_matched'] = ((means.max(axis=1) <= 1.2 * means.min(axis=1))
                                       & (detection.max(axis=1) - detection.min(axis=1) <= .05))
    table['moran_aki_min'] = table[[f'moran_axis_{s}' for s in row.AKI]].min(axis=1, skipna=False)
    mixed = [((row.AKI[0], row.CTRL[1]), (row.AKI[1], row.CTRL[0])), ((row.AKI[0], row.CTRL[0]), (row.AKI[1], row.CTRL[1]))]
    orientations = [x for pair in mixed for x in (pair, pair[::-1])]
    summary = {'n_genes': len(genes), 'h5_calls': int(table.h5_call.sum()),
               'h5_mixed_calls': [int(h5(a,b).sum()) for a,b in orientations],
               'h6_calls': int(table.h6_call.sum()),
               'h6_mixed_calls': [int((h6_ratio(a,b) >= 1.5).sum()) for a,b in orientations],
               'n_mean_detection_matched': int(table.mean_detection_matched.sum()),
               'h6_mean_detection_matched_genes': table.index[table.h6_call & table.mean_detection_matched].tolist(),
               'h5_genes': table.index[table.h5_call].tolist(),
               'h5_top10_min_aki_moran': table.moran_aki_min.nlargest(10).to_dict()}
    table.to_csv(out / 'residual_genes.csv', index_label='gene')
    (out / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
