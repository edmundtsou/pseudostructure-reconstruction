"""Validate the AKI final-row programmes on current COAST units and a target-withheld fit.

Use --refit-blind to rebuild the coordinate before running fig5_aki_last_row.py.
Without the flag, compare the reference and withheld coordinates on matched
units, including a control-defined S2 interior and whole-tile held-out regressions.
The latter estimate within-section prediction, conditional on the fitted axes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

import fig5_aki_last_row as row


def input_fingerprints(root, out):
    files = [root / 'coast_runs/aki/04_pseudospace/pseudospace.parquet',
             out / 'injury_blind_current.parquet']
    fingerprints = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    qc = root / 'coast_runs/aki/02_qc/units_qc.h5ad'
    fingerprints['qc'] = [qc.stat().st_size, qc.stat().st_mtime_ns]
    return fingerprints


def refit(root, out, threads):
    from fig6_placement import responsive_genes
    from fig3_robustness import run_job

    responsive = responsive_genes(root)
    genes = set(responsive.index[responsive.responsive])
    genes.update(row.HIGHLIGHT_GENES + row.INFL_GENES + row.REGEN_GENES)
    genes.update(g for _, gs, _ in row.PROGRAMMES for g in gs)
    args = argparse.Namespace(run='aki', results_root=str(root), threads=threads)
    run_job(args, 'injury_blind_current', out,
            spec={'condition': 'exclude', 'fraction': 1., 'seed': 0, 'half': '', 'genes': sorted(genes)})
    (out / 'blind_inputs.json').write_text(json.dumps(input_fingerprints(root, out), indent=2)+'\n')


def _conditional_rho(t, y, cov):
    residuals = row._residualize(np.column_stack([t, y]), cov)
    ranks = row._rank_matrix(residuals)
    return ranks[:, 0] @ ranks[:, 1:]


def _cv_gain(t, y, cov, tiles):
    """Positive means adding linear position lowers held-out squared error."""
    n_tiles = int(tiles.max()) + 1
    if n_tiles < 5:
        return np.full(y.shape[1], np.nan)
    assignment = np.random.default_rng(24).permutation(n_tiles) % 5
    fold = assignment[tiles]
    baseline = np.column_stack([np.ones(len(t)), cov])
    augmented = np.column_stack([baseline, t])
    sse = []
    for design in (baseline, augmented):
        error = np.zeros(y.shape[1])
        for k in range(5):
            test = fold == k
            beta = np.linalg.lstsq(design[~test], y[~test], rcond=None)[0]
            error += ((y[test] - design[test] @ beta) ** 2).sum(axis=0)
        sse.append(error)
    return np.divide(sse[0] - sse[1], sse[0], out=np.full_like(sse[0], np.nan), where=sse[0] > 0)


def audit(root, out):
    run = root / 'coast_runs/aki'
    ps = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['reference'] = row._normalize_pt_axis(ps, 'pseudospace')
    b = pd.read_parquet(out / 'injury_blind_current.parquet').rename(columns={'t': 'raw_blind', 'segment_class': 'blind_label'})
    ps = ps.join(b[['raw_blind', 'blind_label']], how='inner')
    ps['withheld'] = row._normalize_pt_axis(ps, 'raw_blind')
    names = row.HIGHLIGHT_GENES + ['Fibrinogen', 'KIM1/dediff', 'Inflammatory/secretory', 'Regenerative']
    sets = [[g] for g in row.HIGHLIGHT_GENES] + [row.FIB_GENES, row.INJ_GENES, row.INFL_GENES, row.REGEN_GENES]
    meta = json.loads((out / 'injury_blind_current.json').read_text())
    genes = sorted({g for gs in sets for g in gs})
    if not set(genes).issubset(meta['genes']):
        raise ValueError('The sensitivity axis must withdraw every tested target from integration')
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    qc = qc[ps.index].copy()
    if not (qc.obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('Unaligned QC rows')
    counts = qc.layers['counts']
    ps['log_lib'] = np.log1p(np.asarray(counts.sum(axis=1)).ravel())
    lognorm = qc[:, genes].layers['lognorm']
    if sparse.issparse(lognorm):
        lognorm = lognorm.toarray()
    values = np.column_stack([lognorm[:, [genes.index(g) for g in gs]].mean(axis=1) for gs in sets])
    area = np.log(qc.obs.area_um2.to_numpy(float))
    mpp = np.sqrt(qc.obs.area_um2 / qc.obs.polygon_area_px).to_numpy(float)
    xy = qc.obs[['x_centroid', 'y_centroid']].to_numpy(float) * mpp[:, None]
    ps['depth'] = np.nan
    for s in row.ALL_SEC:
        m = (ps['sample'] == s).to_numpy()
        ps.loc[m, 'depth'] = row._radial_boundary_depth(xy[m])
    # Bound interior using reference controls and require matching fine labels.
    ctrl_s2 = ps['sample'].isin(row.CTRL) & (ps.segment_class == 'PT-S2')
    lo, hi = ps.loc[ctrl_s2, 'reference'].quantile([.10, .90])
    results = []
    coupling = []
    for sec in row.ALL_SEC:
        m = (ps['sample'] == sec).to_numpy()
        for segment, subset in [('PT-S2', 'shared'), ('PT-S2', 'interior_agree'), ('PT-S3', 'shared')]:
            k = m & (ps.segment_class == segment).to_numpy()
            if subset == 'interior_agree':
                k &= ((ps.blind_label == segment) & ps.reference.between(lo, hi)).to_numpy()
            if k.sum() < 30:
                raise ValueError(f'Insufficient support: {sec}, {segment}, {subset}')
            d = ps.loc[k]
            y = values[k]
            cov = np.column_stack([d.log_lib, row._poly_design(d.depth.to_numpy()), area[k],
                                   qc.obs.bin_coverage.to_numpy(float)[k]])
            # Whole 500 um tiles retain neighboring profiles in the same prediction fold.
            tile_xy = np.floor(xy[k] / 500).astype(int)
            _, tiles = np.unique(tile_xy, axis=0, return_inverse=True)
            tile_cov = np.column_stack([cov, pd.get_dummies(tiles, drop_first=True).to_numpy(float)])
            for axis in ('reference', 'withheld'):
                t = d[axis].to_numpy(float)
                rho = _conditional_rho(t, y, cov)
                tile_rho = _conditional_rho(t, y, tile_cov)
                gain = _cv_gain(t, y, cov, tiles)
                results.extend({'sample': sec, 'segment': segment, 'subset': subset, 'axis': axis,
                                'target': g, 'n': int(k.sum()), 'n_tiles': int(tiles.max()+1),
                                'rho': r, 'tile_adjusted_rho': tr, 'heldout_sse_gain': cv}
                               for g, r, tr, cv in zip(names, rho, tile_rho, gain))
        d = ps.loc[m]
        cov = np.column_stack([d.log_lib, row._poly_design(d.depth.to_numpy()),
                               pd.get_dummies(d.segment_class, drop_first=True).to_numpy(float)])
        for axis in ('reference', 'withheld'):
            t = d[axis].to_numpy(float)
            full = np.column_stack([cov, row._poly_design(t, deg=5)])
            r = _conditional_rho(area[m], values[m], full)
            coupling.extend({'sample': sec, 'axis': axis, 'target': g, 'area_rho': v} for g,v in zip(names,r))
            for i in range(10):
                k = (t >= i/10) & (t < (i+1)/10 + (1e-9 if i == 9 else 0))
                if k.sum() >= 30:
                    # Additional local adjustment for fine labels, depth, and area.
                    local = np.column_stack([cov[k], t[k], area[m][k]])
                    r = _conditional_rho(values[m][k, -2], values[m][k, -1:], local)[0]
                    coupling.append({'sample': sec, 'axis': axis, 'target': 'programme_coupling',
                                     'decile': i, 'n': int(k.sum()), 'rho': r})
    pd.DataFrame(results).to_csv(out / 'matched_gradients.csv', index=False)
    pd.DataFrame(coupling).to_csv(out / 'matched_coupling.csv', index=False)
    (out / 'matched_summary.json').write_text(json.dumps({'inputs': input_fingerprints(root, out), 'n_withdrawn': meta['n_withdrawn'],
        'interior_reference_range': [lo, hi], 'n_matched': ps.groupby('sample').size().to_dict()}, indent=2)+'\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO / 'results')))
    p.add_argument('--refit-blind', action='store_true')
    p.add_argument('--threads', type=int, default=4)
    args = p.parse_args()
    out = args.results_root / 'paper_figures/fig5_aki/last_row/validation'
    out.mkdir(parents=True, exist_ok=True)
    provenance = out / 'blind_inputs.json'
    if (args.refit_blind or not provenance.exists() or not (out / 'injury_blind_current.parquet').exists()
            or json.loads(provenance.read_text()) != input_fingerprints(args.results_root, out)):
        refit(args.results_root, out, args.threads)
    audit(args.results_root, out)


if __name__ == '__main__':
    main()
