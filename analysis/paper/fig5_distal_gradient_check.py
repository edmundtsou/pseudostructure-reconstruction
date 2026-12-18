"""Are the human-only gradients inside DCT1 and CNT (open question Q-002) explained by label range or read depth?

  spans    5-95 % COAST positions and median counts of each label per section
  classes  gene classes of fig5_last_row_audit.classify for partial Spearman rho with position (library, mitochondrial
           share and tissue depth removed): as measured, after thinning the human counts to the mouse library sizes
           (20 binomial draws, rho averaged), and for both mixed-species section swaps

  python analysis/paper/fig5_distal_gradient_check.py
Writes <results-root>/paper_figures/fig5/distal_check/{spans,genes}.csv and summary.json.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_hvm_last_row as row  # noqa: E402
from fig5_last_row_audit import classify  # noqa: E402

MOUSE, SECTIONS, LABELS, N_DRAWS = row.MOUSE, row.ALL_SEC, ('DCT1', 'CNT'), 20


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    root = Path(p.parse_args().results_root)
    out = root / 'paper_figures/fig5/distal_check'
    out.mkdir(parents=True, exist_ok=True)
    u = pd.read_parquet(root / 'coast_runs/hvm/04_pseudospace/pseudospace.parquet')
    a = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad')[u.index]
    names, counts = a.var_names.to_numpy(str), a.layers['counts'].tocsr()
    section, label, t = u['sample'].to_numpy(str), u['segment_class'].to_numpy(str), u['pseudospace'].to_numpy(float)
    mt, mouse = np.char.startswith(np.char.lower(names), 'mt-'), np.isin(section, MOUSE)
    depth = np.empty(len(u))
    for s in SECTIONS:
        k = section == s
        depth[k] = row._radial_boundary_depth(a.obs.loc[k, ['x_centroid', 'y_centroid']].to_numpy(float))
    rng, spans, table, summary = np.random.default_rng(0), [], {}, {}

    for g in LABELS:
        unit = np.flatnonzero(label == g)
        X = counts[unit].toarray().astype(np.int64)
        sec, total = section[unit], X.sum(1)
        for s in SECTIONS:
            k = sec == s
            spans.append({'label': g, 'section': s, 'units': int(k.sum()), 'counts, median': int(np.median(total[k])),
                          **dict(zip(('p05', 'median', 'p95'), np.quantile(t[unit][k], [.05, .5, .95]).round(3)))})
        seen = lambda k: (X[k] > 0).mean(0) >= 0.05  # noqa: E731
        keep = np.flatnonzero(seen(mouse[unit]) & seen(~mouse[unit]) & ~mt)

        def rho(Z) -> pd.DataFrame:
            n = Z.sum(1)
            Y, mito, r = np.log1p(Z[:, keep] / n[:, None] * 1e4), Z[:, mt].sum(1) / n, {}
            for s in SECTIONS:
                k = sec == s
                cov = np.column_stack([np.log1p(n[k]), mito[k], row._poly_design(depth[unit][k], 3)])
                # a tiny jitter breaks the ties among zeros at random instead of by tubule order
                y = row._residualize(Y[k], cov) + rng.normal(0, 1e-9, (k.sum(), len(keep)))
                r[s] = row._rank_matrix(y).T @ row._rank_matrix(row._residualize(t[unit][k][:, None], cov)).ravel()
            return pd.DataFrame(r, index=pd.Index(names[keep], name='gene'))

        thin = 0
        for _ in range(N_DRAWS):   # the q-th human unit by library size gets the q-th quantile of the mouse library sizes
            Z = X.copy()
            for s in row.HUMAN:
                k = np.flatnonzero(sec == s)
                rank = (np.argsort(np.argsort(total[k])) + 0.5) / len(k)
                share = np.minimum(1, np.quantile(total[mouse[unit]], rank) / total[k])
                Z[k] = rng.binomial(X[k], share[:, None])
            thin = thin + rho(Z) / N_DRAWS
        full = rho(X)
        table[g] = pd.concat({'measured': full, 'human thinned': thin}, axis=1)
        c, d = classify(full), classify(thin)
        swaps = []
        for pair in ((0, 2, 1, 3), (0, 3, 1, 2)):
            w = full.iloc[:, list(pair)].set_axis(list(SECTIONS), axis=1)
            swaps.append(classify(w).value_counts().to_dict())
        human = c.index[c == 'human only']
        summary[g] = {'genes': len(keep), 'measured': c.value_counts().to_dict(), 'human thinned to mouse depth': d.value_counts().to_dict(),
                      'section swaps': swaps, 'fate of the human-only genes after thinning': d[human].value_counts().to_dict(),
                      'median |rho| of those genes, human': {'measured': round(float(full.loc[human, list(row.HUMAN)].abs().median(axis=None)), 2),
                                                           'thinned': round(float(thin.loc[human, list(row.HUMAN)].abs().median(axis=None)), 2)},
                      'human only in both': [x for x in human if d[x] == 'human only'],
                      'inverted in both': c.index[(c == 'inverted') & (d == 'inverted')].tolist()}
    pd.DataFrame(spans).to_csv(out / 'spans.csv', index=False)
    pd.concat(table).to_csv(out / 'genes.csv')
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(pd.DataFrame(spans).to_string(index=False))
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
