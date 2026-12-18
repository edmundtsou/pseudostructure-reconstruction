"""Recheck the exploratory inositol-associated reversal on the current COAST fits.

Both human sections are cortex from one donor. The four-gene candidate was
selected from the earlier reversal screen. Nuclear-library pseudobulk profiles,
matched within-label gradients and spatially blocked prediction are descriptive.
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
from scipy.stats import spearmanr

from fig4_screen import quantile_axis
from fig5_aki_last_row import _poly_design, _radial_boundary_depth
from fig5_aki_sensitivity import _conditional_rho, _cv_gain
from fig5_hvm_reversals_row import REPO, SECTIONS

MODULE = ['Slc5a11', 'Miox', 'Dcxr', 'Aldh3b1']
CONTROLS = ['Impa1', 'Slc6a6', 'Slc5a2', 'Slc5a12', 'Slc5a3', 'Slc6a12',
            'Akr1b1', 'Akr1b3', 'Nfat5', 'Slc14a1', 'Slc14a2']
PT = ['PT-S1', 'PT-S2', 'PT-S3']
SAMPLES = SECTIONS['mouse'] + SECTIONS['human']
WINDOW = (.15, .90)
S2_WINDOW = (.38, .64)


def fingerprints(root, out):
    paths = [root / 'coast_runs/hvm/04_pseudospace/pseudospace.parquet',
             root / 'paper_figures/fig5/reversals_row/reversed_genes_summary.csv',
             out / 'target_withheld_current.parquet']
    qc = root / 'coast_runs/hvm/02_qc/units_qc.h5ad'
    return {**{p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            'qc': [qc.stat().st_size, qc.stat().st_mtime_ns]}


def refit(root, out, threads):
    from fig3_robustness import run_job

    qc = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad', backed='r')
    rev = pd.read_csv(root / 'paper_figures/fig5/reversals_row/reversed_genes_summary.csv', index_col=0).index.tolist()
    targets = set(rev + MODULE + CONTROLS + ['Mme', 'Hpgd', 'Slc17a3', 'Pck1', 'Slc22a8', 'Slc22a7'])
    genes = sorted(targets.intersection(qc.var_names))
    qc.file.close()
    args = argparse.Namespace(run='hvm', results_root=str(root), threads=threads)
    run_job(args, 'target_withheld_current', out,
            spec={'condition': 'exclude', 'fraction': 1., 'seed': 0, 'half': '', 'genes': genes})
    (out / 'blind_inputs.json').write_text(json.dumps(fingerprints(root, out), indent=2) + '\n')


def centroid_audit(obs, data_root):
    from shapely.geometry import shape

    result = {}
    for sample in SAMPLES:
        path = (data_root / 'segmentations/v4fix' / f'{sample}_v4fix.geojson' if sample in SECTIONS['mouse']
                else data_root / f'{sample}_v2.geojson')
        features = json.loads(path.read_text())['features']
        rows = obs[obs['sample'] == sample]
        errors = []
        for row in rows.iloc[::max(1, len(rows) // 400)].itertuples():
            polygon = shape(features[int(row.feature_index)]['geometry'])
            if not polygon.is_valid:
                polygon = polygon.buffer(0)
            center = polygon.centroid
            errors.append(np.hypot(center.x - row.x_centroid, center.y - row.y_centroid))
        if not np.isfinite(errors).all() or max(errors) > 1.0:
            raise ValueError(f'Centroid verification failed for {sample}')
        result[sample] = {'n_checked': len(errors), 'max_error_pixels': max(errors)}
    return result


def shared_pt_positions(root, blind_file):
    """Place identical PT units on each fit's mouse-reference quantile axis."""
    p = pd.read_parquet(root / 'coast_runs/hvm/04_pseudospace/pseudospace.parquet')
    b = pd.read_parquet(blind_file)
    p = p[p.segment_class.isin(PT)].join(
        b[b.segment_class.isin(PT)][['segment_class', 't']].rename(columns={'segment_class': 'blind_label'}), how='inner')
    mouse = p['sample'].isin(SECTIONS['mouse']).to_numpy()
    p['reference'] = quantile_axis(p.pseudospace.to_numpy(float), mouse)
    p['withheld'] = quantile_axis(p.t.to_numpy(float), mouse)
    return p


def same_s2_mask(p):
    """Both fits agree on S2 and position is in the shared interior on both."""
    return (p.segment_class.eq('PT-S2') & p.blind_label.eq('PT-S2')
            & p.reference.between(*S2_WINDOW) & p.withheld.between(*S2_WINDOW))


def audit(root, data_root, out):
    run = root / 'coast_runs/hvm'
    p = shared_pt_positions(root, out / 'target_withheld_current.parquet')
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    centroids = centroid_audit(qc.obs, data_root)
    # Depth proxy comes from all retained QC profiles in the section.
    depth = pd.Series(index=qc.obs_names, dtype=float)
    for sample in SAMPLES:
        d = qc.obs[qc.obs['sample'] == sample]
        depth.loc[d.index] = _radial_boundary_depth(d[['x_centroid', 'y_centroid']].to_numpy(float))
    qc = qc[p.index]
    if not np.array_equal(qc.obs['sample'].astype(str), p['sample'].astype(str)):
        raise ValueError('QC units do not match position rows')
    meta = json.loads((out / 'target_withheld_current.json').read_text())
    # Audit all previously nominated reversals against the same discrete and continuous baselines.
    genes = list(dict.fromkeys(g for g in MODULE + CONTROLS + meta['genes'] if g in qc.var_names))
    if not set(genes).issubset(meta['genes']):
        raise ValueError('Some targets were not withdrawn from integration')
    counts = qc.layers['counts'].tocsr()
    mt = qc.var_names.str.lower().str.startswith('mt-')
    library = np.asarray(counts[:, ~mt].sum(1)).ravel()
    total = np.asarray(counts.sum(1)).ravel()
    mito = 1 - library / total
    y = counts[:, qc.var_names.get_indexer(genes)].toarray()
    scores = np.log1p(1e4 * y / library[:, None])
    module_scores = scores[:, :len(MODULE)]
    scores = np.column_stack([scores, module_scores.mean(1),
                              *[np.delete(module_scores, i, axis=1).mean(1) for i in range(len(MODULE))]])
    names = genes + ['module'] + [f'module_without_{g}' for g in MODULE]
    covariates = np.column_stack([np.log1p(library), mito, np.log(qc.obs.area_um2), qc.obs.bin_coverage])
    xy = qc.obs[['x_centroid', 'y_centroid']].to_numpy(float)
    # Fixed pixel tiles avoid assuming the currently uncertain human microns-per-pixel.
    tile_xy = np.floor(xy / 1000).astype(int)
    edges = np.linspace(*WINDOW, 11)
    profiles, gradients, windows, detections, discrete = [], [], [], [], []
    for sample in SAMPLES:
        s = (p['sample'] == sample).to_numpy()
        detections.extend({'sample': sample, 'gene': gene, 'fraction_detected': (y[s, i] > 0).mean()}
                          for i, gene in enumerate(genes))
        # Same labels on both fits, same nuclear library denominator, no fine coordinate.
        rates = []
        for label in ('PT-S1', 'PT-S3'):
            k = s & ((p.segment_class == label) & (p.blind_label == label)).to_numpy()
            rates.append(np.log2(1e6 * y[k].sum(0) / library[k].sum() + .5))
        discrete.extend({'sample': sample, 'target': gene, 's3_minus_s1': delta}
                        for gene, delta in zip(genes, rates[1]-rates[0]))
    for axis in ('reference', 'withheld'):
        t = p[axis].to_numpy()
        for sample in SAMPLES:
            s = (p['sample'] == sample).to_numpy()
            for subset, available in [('all', s), ('low_mito', s & (mito <= np.median(mito[s])))]:
                for lo, hi in zip(edges[:-1], edges[1:]):
                    k = available & (t >= lo) & (t < hi)
                    if k.sum() < 15:
                        continue
                    rates = np.log2(1e6 * y[k].sum(0) / library[k].sum() + .5)
                    profiles.extend({'axis': axis, 'sample': sample, 'subset': subset, 'position': (lo + hi) / 2,
                                     'n': int(k.sum()), 'target': gene, 'log2_rate': rate}
                                    for gene, rate in zip(genes + ['module'], np.r_[rates, rates[:len(MODULE)].mean()]))
        # Use label and coordinate overlap among all four sections, requiring the
        # two fits to agree on label. Label-free analysis adjusts for reference label.
        subsets = [('all_PT', WINDOW, np.ones(len(p), dtype=bool))]
        for label in PT:
            agree = ((p.segment_class == label) & (p.blind_label == label)).to_numpy()
            spans = np.array([np.quantile(t[agree & (p['sample'] == s).to_numpy()], [.1, .9]) for s in SAMPLES])
            subsets.append((label, (spans[:, 0].max(), spans[:, 1].min()), agree))
        # Common S2 interior on both fits, preserving exactly the same units.
        subsets.append(('PT-S2_same_units', S2_WINDOW, same_s2_mask(p).to_numpy()))
        for subset, (lo, hi), agree in subsets:
            common = agree & (t >= lo) & (t <= hi)
            support = {s: int((common & (p['sample'] == s).to_numpy()).sum()) for s in SAMPLES}
            windows.append({'axis': axis, 'subset': subset, 'lo': lo, 'hi': hi, **support})
            if min(support.values()) < 30:
                continue
            for sample in SAMPLES:
                k = common & (p['sample'] == sample).to_numpy()
                cov = np.column_stack([covariates[k], _poly_design(depth.loc[p.index[k]].to_numpy())])
                if subset == 'all_PT':
                    cov = np.column_stack([cov, pd.get_dummies(p.loc[k, 'segment_class'], drop_first=True).to_numpy(float)])
                _, tiles = np.unique(tile_xy[k], axis=0, return_inverse=True)
                rho = _conditional_rho(t[k], scores[k], cov)
                cv = _cv_gain(t[k], scores[k], cov, tiles)
                gradients.extend({'axis': axis, 'sample': sample, 'subset': subset, 'n': int(k.sum()),
                                  'n_tiles': int(tiles.max()+1), 'target': g, 'conditional_rho': r,
                                  'heldout_sse_gain': gain} for g, r, gain in zip(names, rho, cv))
    profiles = pd.DataFrame(profiles)
    profiles.to_csv(out / 'profiles.csv', index=False)
    # Linear gradient of equally spaced bin log-rates, expressed per COAST unit.
    slopes = []
    for key, d in profiles.groupby(['axis', 'sample', 'subset', 'target']):
        if len(d) == 10:
            slopes.append(dict(zip(['axis', 'sample', 'subset', 'target'], key),
                               slope=np.polyfit(d.position, d.log2_rate, 1)[0], min_bin_n=int(d.n.min())))
    pd.DataFrame(slopes).to_csv(out / 'slopes.csv', index=False)
    pd.DataFrame(gradients).to_csv(out / 'conditional_gradients.csv', index=False)
    pd.DataFrame(windows).to_csv(out / 'matched_windows.csv', index=False)
    pd.DataFrame(detections).to_csv(out / 'detection.csv', index=False)
    pd.DataFrame(discrete).to_csv(out / 'discrete_contrasts.csv', index=False)
    summary = {'inputs': fingerprints(root, out), 'centroids': centroids, 'n_withdrawn': meta['n_withdrawn'],
               'n_matched': p.groupby('sample').size().to_dict(), 'missing_genes': sorted(set(MODULE + CONTROLS)-set(genes)),
               'reference_withheld_rho': {s: spearmanr(d.reference, d.withheld).statistic for s,d in p.groupby('sample')}}
    (out / 'audit_summary.json').write_text(json.dumps(summary, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    parser.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')))
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--refit-blind', action='store_true')
    args = parser.parse_args()
    out = args.results_root / 'paper_figures/fig5/inositol_candidate'
    out.mkdir(parents=True, exist_ok=True)
    prov = out / 'blind_inputs.json'
    if (args.refit_blind or not prov.exists() or not (out / 'target_withheld_current.parquet').exists()
            or json.loads(prov.read_text()) != fingerprints(args.results_root, out)):
        refit(args.results_root, out, args.threads)
    audit(args.results_root, args.data_root, out)


if __name__ == '__main__':
    main()
