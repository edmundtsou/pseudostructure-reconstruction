"""Summarize the healthy controls with a common pair universe across the three designs."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def summarize(frame):
    rows, examples = [], []
    for seed, part in frame.groupby('seed'):
        keys = ['sample', 'neighbour', 'gene']
        w = part.pivot(index=keys, columns='design', values=['t', 'beta', 'marker_ratio'])
        if w.isna().any().any():
            raise ValueError('Each tested pair needs three valid fits and a marker ratio')
        # Apply thresholds BEFORE filtering and across both complementary halves.
        n = w.groupby(level='sample').size()
        limits = norm.isf(.025 / n.reindex(w.index.get_level_values('sample')).to_numpy())
        hits = w.t.abs().gt(limits, axis=0) & np.sign(w.t).eq(np.sign(w.t.label), axis=0)
        keep = pd.concat([hits, w.t.label.rename('baseline'), w.marker_ratio.label.rename('ratio'),
                          w.beta['label+COAST'].div(w.beta.label).abs().rename('ratio_coast'),
                          w.beta['label+shuffled'].div(w.beta.label).abs().rename('ratio_shuffle')], axis=1)
        a, b = [keep.xs(s) for s in ('Ctrl1A2', 'Ctrl1A4')]
        both = a.join(b, how='inner', lsuffix='_a', rsuffix='_b')
        replicated = both.label_a & both.label_b & (both.baseline_a * both.baseline_b > 0)
        ratios = w.marker_ratio.label.groupby(level='gene').max()
        any_type = ratios.reindex(both.index.get_level_values('gene')).to_numpy()
        for scope, cutoff in [('pair', np.inf), ('pair', 2.), ('pair', 1.), ('any', 2.)]:
            passed = both[['ratio_a', 'ratio_b']].max(axis=1) <= cutoff if scope == 'pair' else any_type <= cutoff
            selected = both[replicated & passed]
            coast = selected['label+COAST_a'] & selected['label+COAST_b']
            shuffle = selected['label+shuffled_a'] & selected['label+shuffled_b']
            rows.append(dict(seed=seed, scope=scope, max_ratio=cutoff, tests_a=n['Ctrl1A2'], tests_b=n['Ctrl1A4'],
                             shared=len(both), baseline=len(selected), coast=coast.sum(), shuffled=shuffle.sum(),
                             beta_coast=selected[['ratio_coast_a', 'ratio_coast_b']].stack().median(),
                             beta_shuffled=selected[['ratio_shuffle_a', 'ratio_shuffle_b']].stack().median()))
            if cutoff == 2 and scope == 'pair':
                examples.append(selected.assign(seed=seed, coast=coast, shuffled=shuffle).reset_index())
    return pd.DataFrame(rows), pd.concat(examples)


if __name__ == '__main__':
    from _roots import OUT
    root = Path(OUT)
    counts, pairs = summarize(pd.read_parquet(root / 'screen_splits.parquet'))
    counts.to_csv(root / 'screen_counts.csv', index=False)
    pairs.to_csv(root / 'screen_pairs.csv', index=False)
    print(counts.round(3).to_string(index=False))
