"""Which genes move with fibrinogen, before and after removing the PT axis?"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from _roots import OUT, RES
from residuals import FIB, design, load_mouse, residual, zscore

INJURED = ['IR2A2', 'IR2A4']
AXIS = 'bs(pseudospace, df=8)'


def correlations(f, y, x):
    """Correlation of fibrinogen with every gene after projecting both off the design x."""
    return zscore(residual(f, x)) @ zscore(residual(y, x)) / len(f)


def main():
    p = load_mouse(Path(RES))
    p = p[p['sample'].isin(INJURED)]
    qc = ad.read_h5ad(Path(RES) / 'coast_runs/aki/02_qc/units_qc.h5ad', backed='r')
    counts = qc.layers['counts'][qc.obs_names.get_indexer(p.index)]
    # Genes detected in at least 5% of PT profiles in both injured mice.
    keep = np.min([np.asarray((counts[(p['sample'] == s).to_numpy()] > 0).mean(0)).ravel() for s in INJURED], 0) >= .05
    fib_cols = [qc.var_names.get_loc(g) for g in FIB]
    cols = {}
    for s in INJURED:
        rows = (p['sample'] == s).to_numpy()
        d, lib = p[rows], p.lib.to_numpy()[rows, None]
        y = np.log1p(counts[rows][:, keep].toarray() * 1e4 / lib)
        f = np.log1p(counts[rows][:, fib_cols].toarray() * 1e4 / lib).mean(1)
        cols['before', s] = correlations(f, y, np.ones((len(d), 1)))
        cols['after', s] = correlations(f, y, design(d, AXIS))
        cols['position', s] = zscore(d.pseudospace.to_numpy()) @ zscore(y) / len(d)
    t = pd.DataFrame(cols, index=qc.var_names[keep]).drop(FIB)
    t = t.T.groupby(level=0).mean().T.join(t.set_axis([f'{a}_{b}' for a, b in t.columns], axis=1))
    t.sort_values('after').to_csv(Path(OUT) / 'patch_genes.csv')


if __name__ == '__main__':
    main()
