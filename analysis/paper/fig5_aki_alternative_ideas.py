"""Exploratory alternatives to the validated AKI S2 final row.

Three questions: can an injury effect reverse (or disappear) inside a single
segment; does a previously defined transporter pair redistribute its relative
expression or change residual coexpression; does cTAL independently show
within-segment remodeling? All condition comparisons are descriptive.

Reads the current COAST QC and stage-04 results plus the frozen mouse handoff
pairs and pathway catalogue. Writes per-specimen evidence under results-root.
"""
from __future__ import annotations

import argparse
import json
import os
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import patsy
from scipy.stats import spearmanr

import fig5_aki_last_row as row


# The two mixed splits, each in both directions. A directional screen must
# repeat its whole rule, not compare only the condition-selected genes.
MIXED = [((row.AKI[0], row.CTRL[1]), (row.AKI[1], row.CTRL[0])),
         ((row.AKI[0], row.CTRL[0]), (row.AKI[1], row.CTRL[1]))]
SPLITS = [(row.AKI, row.CTRL)] + [x for pair in MIXED for x in (pair, pair[::-1])]


def pair_differences(values, split):
    plus, minus = split
    return np.stack([values[a] - values[b] for a in plus for b in minus])


def consistent_score(differences):
    """Worst signed pair contrast; positive iff all four pairs agree in sign."""
    return np.maximum(differences.min(axis=0), -differences.max(axis=0))


def reversal_score(differences):
    """Positive iff both windows have replicated effects with opposite signs."""
    early, late = differences[:, 0], differences[:, 1]
    return np.maximum(np.minimum(early.min(0), -late.max(0)),
                      np.minimum(-early.max(0), late.min(0)))


def window_calls(rates, bulk, split, threshold=.5):
    d = pair_differences(rates, split)
    b = pair_differences(bulk, split)
    effect = consistent_score(d)
    flat = np.abs(d).max(0) < .3
    hidden = np.abs(b).max(0) < .5
    local_only = ((effect[0] >= 1) & flat[1]) | ((effect[1] >= 1) & flat[0])
    return {'reversal': reversal_score(d) >= threshold,
            'local_only': local_only & hidden,
            'interaction': (consistent_score(d[:, 1] - d[:, 0]) >= 1) & hidden}


def window_rates(counts, library, ps, segment):
    """Equal-weight means of two control-defined position bins per window.

    Windows span 10-35% and 65-90% of pooled control positions inside the
    segment. Require at least 20 profiles in each bin of every mouse.
    """
    seg = ps.segment_class.eq(segment).to_numpy()
    q = np.quantile(ps.loc[seg & ps['sample'].isin(row.CTRL).to_numpy(), 't'], [.1, .225, .35, .65, .775, .9])
    t = ps.t.to_numpy()
    windows = [(q[0], q[1]), (q[1], q[2]), (q[3], q[4]), (q[4], q[5])]
    rates, bulk, support = {}, {}, {}
    detection = []
    for s in row.ALL_SEC:
        m = seg & ps['sample'].eq(s).to_numpy()
        bulk[s] = np.log2(1e4 * (np.asarray(counts[m].sum(0)).ravel() + .5) / library[m].sum())
        microbins = []
        support[s] = []
        for lo, hi in windows:
            k = m & (t >= lo) & (t < hi)
            support[s].append(int(k.sum()))
            microbins.append(1e4 * (np.asarray(counts[k].sum(0)).ravel() + .5) / max(library[k].sum(), 1))
            detection.append(np.asarray((counts[k] > 0).mean(0)).ravel() if k.any() else np.zeros(counts.shape[1]))
        rates[s] = np.log2(np.stack([np.mean(microbins[:2], 0), np.mean(microbins[2:], 0)]))
    if min(min(n) for n in support.values()) < 20:
        raise ValueError(f'Insufficient support in {segment}: {support}')
    return rates, bulk, q, support, np.min(detection, axis=0)


def write_window_screen(rates, bulk, names, path, threshold=.5, eligible=None):
    d = pair_differences(rates, SPLITS[0])
    b = pair_differences(bulk, SPLITS[0])
    interaction = d[:, 1] - d[:, 0]
    tab = pd.DataFrame({'name': names, 'reversal_score': reversal_score(d),
                        'interaction_score': consistent_score(interaction),
                        'interaction_direction': np.sign(interaction.mean(0)),
                        'bulk_max_abs': np.abs(b).max(0),
                        'early_min': d[:, 0].min(0), 'early_max': d[:, 0].max(0),
                        'late_min': d[:, 1].min(0), 'late_max': d[:, 1].max(0)})
    for s in row.ALL_SEC:
        tab[f'early_{s}'], tab[f'late_{s}'] = rates[s]
        tab[f'bulk_{s}'] = bulk[s]
    if eligible is None:
        eligible = np.ones(len(names), bool)
    tab['eligible'] = eligible
    all_calls = [{k: v & eligible for k,v in window_calls(rates, bulk, split, threshold).items()} for split in SPLITS]
    for name, calls in all_calls[0].items():
        tab[name] = calls
    tab.sort_values('reversal_score', ascending=False).to_csv(path, index=False)
    return {'eligible': int(eligible.sum()), **{name: [int(c[name].sum()) for c in all_calls] for name in all_calls[0]}}


def ratio_screen(rates, bulk, genes, pairs, detection, path):
    """Log rate ratios of pairs, requiring both members detected in every microbin."""
    ix, iy = genes.get_indexer(pairs.early), genes.get_indexer(pairs.late)
    ratio_r = {s: rates[s][:,ix]-rates[s][:,iy] for s in row.ALL_SEC}
    ratio_b = {s: bulk[s][ix]-bulk[s][iy] for s in row.ALL_SEC}
    eligible = np.minimum(detection[ix], detection[iy]) >= .05
    return write_window_screen(ratio_r, ratio_b, pairs.early+'/'+pairs.late, path, eligible=eligible)


def _nuisance(ps, qc, xy):
    ps = ps.copy()
    ps['log_lib'] = np.log1p(np.asarray(qc.layers['counts'].sum(1)).ravel())
    ps['log_area'] = np.log(qc.obs.area_um2.to_numpy(float))
    ps['coverage'] = qc.obs.bin_coverage.to_numpy(float)
    ps['depth'] = np.nan
    for s in row.ALL_SEC:
        m = ps['sample'].eq(s).to_numpy()
        ps.loc[m, 'depth'] = row._radial_boundary_depth(xy[m])
    return ps


def transporter_coupling(ps, qc, xy, pairs, out):
    names = sorted(set(pairs.early) | set(pairs.late))
    y = qc[:, names].layers['lognorm'].toarray()
    ix = np.array([names.index(g) for g in pairs.early])
    iy = np.array([names.index(g) for g in pairs.late])
    ps = _nuisance(ps, qc, xy)
    summary = {}
    for segment in ('PT', *row.PT_SEGS):
        coefficients = {model: {} for model in ('label', 'coast', 'tile')}
        eligible = np.ones(len(pairs), bool)
        for s in row.ALL_SEC:
            m = ps['sample'].eq(s).to_numpy()
            if segment != 'PT':
                m &= ps.segment_class.eq(segment).to_numpy()
            d = ps.loc[m]
            detect = (y[m] > 0).mean(0)
            eligible &= np.minimum(detect[ix], detect[iy]) >= .10
            base = np.asarray(patsy.dmatrix('C(segment_class)+log_lib+bs(depth,df=4)+log_area+coverage', d))
            full = np.column_stack([base, np.asarray(patsy.dmatrix('bs(t,df=6)-1', d))])
            _, tiles = np.unique(np.floor(xy[m]/500).astype(int), axis=0, return_inverse=True)
            tile = np.column_stack([full, pd.get_dummies(tiles, drop_first=True).to_numpy(float)])
            for model, design in zip(coefficients, (base, full, tile)):
                rk = row._rank_matrix(row._residualize(y[m], design))
                coefficients[model][s] = (rk[:, ix] * rk[:, iy]).sum(0)
        tab = pairs[['family', 'early', 'late']].copy()
        tab['eligible'] = eligible
        summary[segment] = {'eligible': int(eligible.sum())}
        for model, estimates in coefficients.items():
            for s, v in estimates.items():
                tab[f'{model}_{s}'] = v
            score = consistent_score(pair_differences(estimates, SPLITS[0]))
            tab[f'{model}_score'] = score
            summary[segment][model] = {'max': float(score[eligible].max()) if eligible.any() else None,
                'calls': [int((eligible & (consistent_score(pair_differences(estimates, split)) >= .20)).sum())
                          for split in SPLITS]}
        tab.sort_values('coast_score', ascending=False).to_csv(out / f'coupling_{segment}.csv', index=False)
    return summary


def ctal_screen(ps, qc, xy, blind, metadata, run, out):
    """Check the earlier non-PT lead under matching labels and interior support."""
    ctal = ps.segment_class.eq('cTAL').to_numpy()
    ps, qc, xy = ps.loc[ctal].copy(), qc[ctal].copy(), xy[ctal]
    ps['t'] = row._normalize_pt_axis(ps, 'pseudospace')
    ps = ps.join(blind[['segment_class', 't']].rename(columns={'segment_class': 'blind_label', 't': 'raw_blind'}))
    shared = ps.raw_blind.notna()
    ps.loc[shared, 'withheld'] = row._normalize_pt_axis(ps.loc[shared], 'raw_blind')
    ps = _nuisance(ps, qc, xy)
    counts = qc.layers['counts']
    keep = (np.asarray((counts > 0).mean(0)).ravel() >= .05) & ~qc.var.mt.to_numpy(bool)
    genes = qc.var_names[keep]
    y = qc.layers['lognorm'][:, keep].toarray()
    result = pd.DataFrame({'gene': genes, 'withdrawn': genes.isin(metadata['genes'])})
    for name, file in [('pass1', 'pass1_labelled.h5ad'), ('pass2', 'pass2.h5ad')]:
        features = ad.read_h5ad(run / '03_integration' / file, backed='r').var['coast_feature']
        result[name+'_feature'] = features.astype('boolean').reindex(genes).fillna(False).to_numpy(bool)
    support = {}
    for s in row.ALL_SEC:
        m = ps['sample'].eq(s)
        support[s] = {'n': int(m.sum()), 'shared': int((m & shared).sum()),
            'agree': int((m & ps.blind_label.eq('cTAL')).sum()),
            'rho_reference_withheld': float(spearmanr(ps.loc[m & shared,'t'], ps.loc[m & shared,'withheld']).statistic)}
    summary = {'n_genes': len(genes), 'support': support, 'screens': {}}
    for subset, selected in [('all', np.ones(len(ps), bool)),
                             ('agree_core', (ps.blind_label.eq('cTAL') & ps.t.between(.1,.9)).to_numpy())]:
        for axis in ('t', 'withheld'):
            prefix = f'{subset}_{axis}'
            rho, tile_rho, tile_p = {}, {}, {}
            for s in row.ALL_SEC:
                m = selected & ps['sample'].eq(s).to_numpy() & ps[axis].notna().to_numpy()
                d = ps.loc[m]
                support[s][prefix] = int(m.sum())
                cov = np.column_stack([d.log_lib, row._poly_design(d.depth.to_numpy()), d.log_area, d.coverage])
                t = d[axis].to_numpy()
                rho[s] = row._rank_matrix(row._residualize(y[m], cov)).T @ row._rank_matrix(row._residualize(t[:,None], cov)).ravel()
                _, tiles = np.unique(np.floor(xy[m]/500).astype(int), axis=0, return_inverse=True)
                tile_rho[s], tile_p[s] = row._tile_screen(t, y[m], cov, tiles)
                result[f'{prefix}_rho_{s}'], result[f'{prefix}_tile_rho_{s}'], result[f'{prefix}_tile_max_p_{s}'] = rho[s], tile_rho[s], tile_p[s]
            # Magnitude-only screen provides a comparable descriptive lead count.
            uncalibrated = {s: np.zeros(len(genes)) for s in row.ALL_SEC}
            result[prefix+'_effect_call'] = row._gradient_calls(rho, uncalibrated, row.AKI, row.CTRL)
            result[prefix+'_tile_call'] = row._gradient_calls(tile_rho, tile_p, row.AKI, row.CTRL)
            summary['screens'][prefix] = {'effect': [int(row._gradient_calls(rho, uncalibrated, a,b).sum()) for a,b in SPLITS],
                'tile': [int(row._gradient_calls(tile_rho, tile_p, a,b).sum()) for a,b in SPLITS]}
    result.to_csv(out / 'ctal_gradients.csv', index=False)
    summary['concordant_interior_effect_genes'] = result.loc[result.agree_core_t_effect_call & result.agree_core_withheld_effect_call, 'gene'].tolist()
    summary['concordant_interior_tile_genes'] = result.loc[result.agree_core_t_tile_call & result.agree_core_withheld_tile_call, 'gene'].tolist()
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO/'results')))
    args = parser.parse_args()
    root = args.results_root
    run = root/'coast_runs/aki'
    out = root/'paper_figures/fig5_aki/alternative_ideas'
    out.mkdir(parents=True, exist_ok=True)
    ps = pd.read_parquet(run/'04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin((*row.PT_SEGS, 'cTAL'))].copy()
    qc = ad.read_h5ad(run/'02_qc/units_qc.h5ad')[ps.index].copy()
    if not (qc.obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('QC and COAST section mismatch')
    xy = qc.obs[['x_centroid','y_centroid']].to_numpy(float) * np.sqrt(qc.obs.area_um2/qc.obs.polygon_area_px).to_numpy()[:,None]
    pt = ps.segment_class.isin(row.PT_SEGS).to_numpy()
    p, a = ps.loc[pt].copy(), qc[pt].copy()
    p['t'] = row._normalize_pt_axis(p, 'pseudospace')
    counts = a.layers['counts'].tocsr()
    nuclear = ~a.var.mt.to_numpy(bool)
    library = np.asarray(counts[:, nuclear].sum(1)).ravel()
    keep = (np.asarray((counts > 0).mean(0)).ravel() >= .05) & nuclear
    genes = a.var_names[keep]
    counts = counts[:, keep]
    pairs = pd.read_csv(root/'pt_transporter_handoffs/tables/pairs.csv')
    pairs = pairs[pairs.species.eq('mouse') & pairs.confirmed].copy()
    pairs = pairs[pairs.early.isin(genes) & pairs.late.isin(genes)]
    family = pd.read_csv(root/'pt_transporter_handoffs/tables/eligible.csv', index_col=0)['family']
    family = family[family.index.isin(genes)]
    family_pairs = pd.DataFrame([(f, a, b) for f, parts in family.groupby(family)
                                 for a,b in combinations(sorted(parts.index), 2)], columns=['family', 'early', 'late'])
    sets = json.loads((root/'paper_figures/gene_sets.json').read_text())
    gene_set = set(genes)
    member_indices = {k: genes.get_indexer(sorted(set(v)&gene_set)) for k,v in sets.items()}
    member_indices = {k:v for k,v in member_indices.items() if 10 <= len(v) <= 500}
    summary = {'n_pt_genes': len(genes), 'n_pathways': len(member_indices), 'n_frozen_pairs_measured': len(pairs),
               'n_family_pairs_measured': len(family_pairs), 'windows': {}}
    for segment in row.PT_SEGS:
        rates, bulk, bounds, support, detection = window_rates(counts, library, p, segment)
        gene = write_window_screen(rates, bulk, genes, out/f'gene_windows_{segment}.csv', eligible=detection >= .05)
        pathway_r = {s: np.stack([rates[s][:, idx].mean(axis=1) for idx in member_indices.values()], axis=1) for s in row.ALL_SEC}
        pathway_b = {s: np.array([bulk[s][idx].mean() for idx in member_indices.values()]) for s in row.ALL_SEC}
        pathway = write_window_screen(pathway_r, pathway_b, list(member_indices), out/f'pathway_windows_{segment}.csv', threshold=.3)
        ratio = ratio_screen(rates, bulk, genes, pairs, detection, out/f'pair_windows_{segment}.csv')
        family_ratio = ratio_screen(rates, bulk, genes, family_pairs, detection, out/f'family_ratio_windows_{segment}.csv')
        summary['windows'][segment] = {'bounds': bounds.tolist(), 'support': support, 'genes': gene,
            'pathways': pathway, 'ratios': ratio, 'family_ratios': family_ratio}
    summary['coupling'] = transporter_coupling(p, a, xy[pt], pairs, out)
    validation = root/'paper_figures/fig5_aki/last_row/validation'
    blind = pd.read_parquet(validation/'injury_blind_current.parquet')
    metadata = json.loads((validation/'injury_blind_current.json').read_text())
    from fig5_aki_sensitivity import input_fingerprints
    if json.loads((validation/'matched_summary.json').read_text())['inputs'] != input_fingerprints(root, validation):
        raise ValueError('Refresh the target-withheld validation before running the alternative screen')
    matched = p.join(blind[['segment_class', 't']].rename(columns={'segment_class': 'blind_label', 't': 'raw_blind'}))
    shared = matched.raw_blind.notna()
    matched.loc[shared, 'withheld'] = row._normalize_pt_axis(matched.loc[shared], 'raw_blind')
    agree = shared & matched.segment_class.eq(matched.blind_label)
    # Use the same concordant profiles to screen both positions in S2.
    summary['matched_s2_ratios'] = {}
    summary['matched_gene_windows'] = {}
    for axis in ('t', 'withheld'):
        subset = matched.loc[agree].copy()
        subset['t'] = subset[axis]
        r, b, q, support, det = window_rates(counts[agree.to_numpy()], library[agree.to_numpy()], subset, 'PT-S2')
        summary['matched_s2_ratios'][axis] = {'support': support, 'bounds': q.tolist(),
            'families': ratio_screen(r, b, genes, family_pairs, det, out/f'matched_s2_family_ratios_{axis}.csv')}
        summary['matched_gene_windows'][axis] = {}
        for segment in row.PT_SEGS:
            try:
                r, b, q, support, det = window_rates(counts[agree.to_numpy()], library[agree.to_numpy()], subset, segment)
            except ValueError as exc:
                if not str(exc).startswith('Insufficient support'):
                    raise
                summary['matched_gene_windows'][axis][segment] = {'unavailable': str(exc)}
                continue
            calls = write_window_screen(r,b,genes,out/f'matched_gene_windows_{segment}_{axis}.csv',eligible=det>=.05)
            summary['matched_gene_windows'][axis][segment] = {'support':support,'calls':calls}
    summary['ctal'] = ctal_screen(ps, qc, xy, blind, metadata, run, out)
    (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
