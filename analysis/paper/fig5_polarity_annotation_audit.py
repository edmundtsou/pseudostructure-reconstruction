"""Independently annotate PT membrane polarity using QuickGO downloads.

The lists are derived from GO membership without using the measured gradients.
Compare exclusive apical/basolateral annotations among measured PT orthologs.
Gene-level regressions describe the cohort; specimens remain the replication units.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

from fig5_aki_last_row import REPO


def annotations(directory, taxon):
    sets = {}
    for name, term in [('apical', '0016324'), ('basolateral', '0016323'), ('transporter', '0005215')]:
        tab = pd.read_csv(directory / f'{taxon}_GO_{term}.tsv', sep='\t')
        tab = tab[~tab.QUALIFIER.str.contains(r'\bNOT\b', na=False)]
        sets[name] = set(tab.SYMBOL.dropna())
    return sets


def evaluate(table, name, platform, genes):
    data = table.loc[genes].copy()
    if platform in ('ref', 'wh'):
        controls = [f'{platform}_amp_mouse', f'{platform}_amp_human',
                    f'{platform}_CoM_rep_diff_mouse', f'{platform}_CoM_rep_diff_human']
        for species in ('mouse', 'human'):
            col = f'{platform}_mean_cpm_{species}'
            data[col] = np.log1p(data[col])
            controls.append(col)
        # Account for regression towards the coordinate midpoint.
        data['center_distance'] = (data[f'{platform}_CoM_mouse'] - .525).abs()
        controls.append('center_distance')
    else:
        mouse = platform.split('_')[0]
        controls = [f'{mouse}_amp', 'Lake_amp', f'{mouse}_mean_expr', 'Lake_mean_expr']
        for col in controls[-2:]:
            data[col] = np.log1p(data[col])
        data['center_distance'] = (data[f'{mouse}_CoM'] - .5).abs()
        controls.append('center_distance')
    rows = []
    for metric in ('abs_delta_CoM', 'one_minus_r'):
        outcome = f'{platform}_{metric}'
        d = data.dropna(subset=[outcome, *controls])
        groups = d.groupby('polarity')[outcome]
        n = groups.size()
        if len(n) != 2 or n.min() < 5:
            continue
        x = pd.DataFrame({'apical': d.polarity.eq('apical').astype(float)}, index=d.index)
        x = x.join(d[controls])
        fit = sm.OLS(d[outcome], sm.add_constant(x)).fit(cov_type='HC3')
        rows.append(dict(selection=name, platform=platform, metric=metric,
                         n_apical=n['apical'], n_basolateral=n['basolateral'],
                         mean_apical=groups.mean()['apical'], mean_basolateral=groups.mean()['basolateral'],
                         median_apical=groups.median()['apical'], median_basolateral=groups.median()['basolateral'],
                         adjusted_difference=fit.params['apical'], hc3_p=fit.pvalues['apical']))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    args = p.parse_args()
    source = args.data_root / 'external/quickgo_2026-12-19'
    root = args.results_root / 'paper_figures/fig5/parallel_explore'
    out = root / 'final_polarity_distal_audit'
    out.mkdir(parents=True, exist_ok=True)
    table = pd.read_csv(root / 'round2_apical_basolateral/master_gene_metrics.csv').set_index('gene')
    orth = pd.read_csv(args.results_root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    orth = orth[~orth.human_symbol.duplicated(keep=False) & ~orth.mouse_symbol.duplicated(keep=False)]
    h2m = orth.set_index('human_symbol').mouse_symbol
    m = annotations(source, 10090)
    h = {k: set(h2m.loc[h2m.index.intersection(gs)]) for k, gs in annotations(source, 9606).items()}
    results, membership = [], []
    for label, sets in [('mouse_go', m), ('human_go', h),
                        ('both_go', {k: m[k] & h[k] for k in m})]:
        a = sets['apical'] - sets['basolateral']
        b = sets['basolateral'] - sets['apical']
        if label == 'both_go':
            dual = (m['apical'] | h['apical']) & (m['basolateral'] | h['basolateral'])
            a -= dual
            b -= dual
        t = table.copy()
        t['polarity'] = np.where(t.index.isin(a), 'apical',
                                 np.where(t.index.isin(b), 'basolateral', 'other'))
        t = t[t.polarity.ne('other')]
        for only_transport in (False, True):
            select = t.index.isin(sets['transporter']) if only_transport else np.ones(len(t), bool)
            for screen in ('assessable', 'screened'):
                selected = t.index[select & t[screen]]
                name = f'{label}_{"transporters" if only_transport else "membrane"}_{screen}'
                membership.extend(dict(selection=name, gene=g, polarity=t.loc[g, 'polarity']) for g in selected)
                for platform in ('ref', 'wh', 'Chen_vs_Lake', 'Census_vs_Lake'):
                    results.extend(evaluate(t, name, platform, selected))
    pd.DataFrame(results).to_csv(out / 'go_polarity_comparisons.csv', index=False)
    pd.DataFrame(membership).to_csv(out / 'go_polarity_membership.csv', index=False)


if __name__ == '__main__':
    main()
