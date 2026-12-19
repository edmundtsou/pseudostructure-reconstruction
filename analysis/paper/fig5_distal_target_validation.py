"""Sensitivity of nominated distal gradients to target withholding and local covariates."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import fig5_aki_last_row as row
from fig3_robustness import run_job
from fig5_aki_sensitivity import _conditional_rho, _cv_gain
from fig5_hvm_inositol_audit import centroid_audit


SECTIONS = ('Ctrl1A2', 'Ctrl1A4', 'HUK1_COR1', 'HUK1_MED1')
TARGETS = {
    'DCT1': ['Trpm7', 'Spp1', 'Defb1', 'Slc12a3', 'Slc8a1', 'Trpm6', 'Trpv5', 'Pvalb'],
    'CNT': ['Clu', 'Ckb'],
}
WINDOWS = {'DCT1': (.56, .69), 'CNT': (.70, .91)}
PAIRS = {'DCT1': [('Slc12a3', 'Slc8a1'), ('Trpm6', 'Trpv5')], 'CNT': []}


def audit(root, data_root, out):
    run = root / 'coast_runs/hvm'
    ps = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    blind = pd.read_parquet(out / 'distal_withheld.parquet')
    meta = json.loads((out / 'distal_withheld.json').read_text())
    genes = sorted({g for gs in TARGETS.values() for g in gs})
    if not set(genes).issubset(meta['genes']):
        raise ValueError('Incomplete target withdrawal')
    # Both the fine order and label concordance are needed for comparison.
    medians = blind.groupby(['sample', 'segment_class'], observed=True).t.median().unstack()
    order = ['PT-S1', 'PT-S2', 'PT-S3', 'DCT1', 'CNT', 'CCD']
    if not (np.diff(medians[order].to_numpy(), axis=1) > 0).all():
        raise ValueError('The target-withheld reconstruction failed anatomical order')
    ps = ps.join(blind[['t', 'segment_class']].rename(columns={'t': 'withheld', 'segment_class': 'blind_label'}))
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    (out / 'centroids.json').write_text(json.dumps(centroid_audit(qc.obs, data_root), indent=2) + '\n')
    obs = qc.obs.loc[ps.index]
    xy = obs[['x_centroid', 'y_centroid']].to_numpy(float) * np.sqrt(
        obs.area_um2 / obs.polygon_area_px).to_numpy()[:, None]
    ps[['x_um', 'y_um']] = xy
    for sec in SECTIONS:
        k = ps['sample'].eq(sec)
        ps.loc[k, 'depth'] = row._radial_boundary_depth(xy[k])
    qc = qc[ps.index]
    counts = qc.layers['counts']
    total = np.asarray(counts.sum(1)).ravel().astype(np.int64)
    mt = np.asarray(counts[:, qc.var_names.str.lower().str.startswith('mt-')].sum(1)).ravel().astype(np.int64)
    data = counts[:, qc.var_names.get_indexer(genes)].toarray().astype(np.int64)
    # Thinning the target, mitochondrial and remaining nuclear counts independently
    # gives the same joint distribution as thinning every individual gene.
    counts = np.column_stack([data, mt, total - mt - data.sum(1)])
    results = []
    rng = np.random.default_rng(73)
    for seg, (lo, hi) in WINDOWS.items():
        within = ps.segment_class.eq(seg) & ps.pseudospace.between(lo, hi)
        # Concordant labels alone retain a few profiles far outside the distal
        # interval on the refit. Use the common coordinate window on both axes.
        k = within & ps.blind_label.eq(seg) & ps.withheld.between(lo, hi)
        d = ps.loc[k].copy()
        z = counts[k]
        libs = z.sum(1)
        mouse = d['sample'].isin(SECTIONS[:2]).to_numpy()
        loc = [genes.index(g) for g in TARGETS[seg]]
        names = TARGETS[seg] + [a + '/' + b for a, b in PAIRS[seg]]
        for draw in range(21):
            v = z.copy()
            if draw:
                for sec in SECTIONS[2:]:
                    h = d['sample'].eq(sec).to_numpy()
                    ranks = (np.argsort(np.argsort(libs[h]))+.5)/h.sum()
                    share = np.minimum(1, np.quantile(libs[mouse], ranks)/libs[h])
                    v[h] = rng.binomial(v[h], share[:, None])
            size = v.sum(1)
            rate = np.log1p(1e4*v[:, loc]/size[:, None])
            pair = [rate[:, TARGETS[seg].index(a)] - rate[:, TARGETS[seg].index(b)] for a, b in PAIRS[seg]]
            y = np.column_stack([rate, *pair])
            for sec in SECTIONS:
                s = d['sample'].eq(sec).to_numpy()
                o = obs.loc[d.index[s]]
                cov = np.column_stack([np.log1p(size[s]), v[s, -2]/size[s], row._poly_design(d.depth[s]),
                                       np.log(o.area_um2), o.bin_coverage])
                _, tiles = np.unique(np.floor(d.loc[s, ['x_um', 'y_um']].to_numpy()/500).astype(int),
                                     axis=0, return_inverse=True)
                tile_cov = np.column_stack([cov, pd.get_dummies(tiles, drop_first=True)])
                for axis in ('pseudospace', 'withheld'):
                    t = d.loc[s, axis].to_numpy()
                    rho = _conditional_rho(t, y[s], cov)
                    tr = _conditional_rho(t, y[s], tile_cov)
                    gain = _cv_gain(t, y[s], cov, tiles)
                    results.extend(dict(segment=seg, sample=sec, axis=axis, draw=draw, target=g, n=int(s.sum()),
                                        n_tiles=int(tiles.max()+1), rho=r, tile_rho=rr, heldout_sse_gain=cv)
                                   for g, r, rr, cv in zip(names, rho, tr, gain))
    pd.DataFrame(results).to_csv(out / 'distal_draws.csv', index=False)
    table = pd.DataFrame(results)
    table['depth_mode'] = np.where(table.draw.eq(0), 'observed', 'thinned')
    summary = table.groupby(['segment', 'sample', 'axis', 'depth_mode', 'target'], as_index=False)[
        ['n', 'n_tiles', 'rho', 'tile_rho', 'heldout_sse_gain']].mean()
    summary.to_csv(out / 'distal_summary.csv', index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', row.REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO / 'results')))
    p.add_argument('--refit', action='store_true')
    args = p.parse_args()
    out = args.results_root / 'paper_figures/fig5/parallel_explore/final_polarity_distal_audit'
    out.mkdir(parents=True, exist_ok=True)
    if args.refit or not (out / 'distal_withheld.parquet').exists():
        run_job(argparse.Namespace(run='hvm', results_root=str(args.results_root), threads=4),
                'distal_withheld', out,
                spec={'condition': 'exclude', 'fraction': 1., 'seed': 0, 'half': '',
                      'genes': sorted({g for gs in TARGETS.values() for g in gs})})
    audit(args.results_root, args.data_root, out)


if __name__ == '__main__':
    main()
