"""Remove the PT axis, then ask which genes move with the fibrinogen that is left."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from _roots import OUT, RES
from residuals import FIB, MODEL, design, load_mouse, residual, zscore

INJURED = ['IR2A2', 'IR2A4']


def main():
    p = load_mouse(Path(RES))
    p = p[p['sample'].isin(INJURED)]
    qc = ad.read_h5ad(Path(RES) / 'coast_runs/aki/02_qc/units_qc.h5ad', backed='r')
    counts = qc.layers['counts'][qc.obs_names.get_indexer(p.index)]
    # Genes detected in at least 5% of PT profiles in both injured mice.
    keep = np.min([np.asarray((counts[(p['sample'] == s).to_numpy()] > 0).mean(0)).ravel() for s in INJURED], 0) >= .05
    genes = qc.var_names[keep]
    fib_cols = [qc.var_names.get_loc(g) for g in FIB]
    out = {}
    for s in INJURED:
        rows = (p['sample'] == s).to_numpy()
        d, lib = p[rows], p.lib.to_numpy()[rows, None]
        x = design(d, MODEL)
        fib = zscore(residual(np.log1p(counts[rows][:, fib_cols].toarray() * 1e4 / lib).mean(1), x))
        r = zscore(residual(np.log1p(counts[rows][:, keep].toarray() * 1e4 / lib), x))
        out[s] = fib @ r / len(fib)
    table = pd.DataFrame(out, index=genes).drop(FIB)
    table['min_abs'] = np.where(np.sign(table[INJURED[0]]) == np.sign(table[INJURED[1]]),
                                table[INJURED].abs().min(1), 0) * np.sign(table[INJURED[0]])
    table.sort_values('min_abs').to_csv(Path(OUT) / 'patch_genes.csv')
    print(table.sort_values('min_abs').round(3).head(25).to_string())
    print(table.sort_values('min_abs').round(3).tail(25).to_string())


if __name__ == '__main__':
    main()
