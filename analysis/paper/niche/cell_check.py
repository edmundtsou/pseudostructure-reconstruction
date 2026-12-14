"""Compare reconstructed PT cells inside the very same cross-section in injured mice."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import patsy

from _roots import D, OUT, RES
from residuals import FIB, MODEL, design, evaluate, load_mouse, residual, scores


def within(y, units):
    frame = pd.DataFrame(y)
    return (frame - frame.groupby(units, observed=True).transform('mean')).to_numpy()


def composition_check(d, cells, h):
    """Adjust full profiles for nearby cell counts, then use PT-assigned counts alone."""
    n = [c for c in cells if c.startswith('n_')]
    neighbors = cells.groupby('unit')[n].mean()
    pt = h.groupby(cells.unit).sum()
    pt = pt.loc[pt.lib >= 500]
    sub = d.loc[pt.index]
    x = design(sub, MODEL)
    mix = np.log1p(neighbors.loc[sub.index].to_numpy())
    y = scores(sub, 'lib')[['Fibrinogen', 'Lrg1']]
    pt_y = np.log1p(pt[FIB + ['Lrg1']].div(pt.lib, axis=0) * 1e4)
    pt_y['Fibrinogen'] = pt_y[FIB].mean(axis=1)
    rows = []
    for arm, target, matrix in [
        ('same_profiles', y, x),
        ('neighbor_adjusted', y, np.c_[x, mix]),
        ('PT_cells_only', pt_y[y.columns], np.c_[design(sub.assign(lib=pt.lib), MODEL), mix]),
    ]:
        table, _ = evaluate(sub, target, matrix)
        rows.append(table.assign(model=arm, sample=sub['sample'].iloc[0]))
    return pd.concat(rows)


def main():
    out = Path(OUT)
    cells = pd.read_parquet(out / 'cells.parquet')
    p = load_mouse(Path(RES))
    rows, specificity, sensitivity = [], [], []
    meta = pd.read_parquet(Path(D) / 'cell_metadata.parquet', columns=['cell_uid', 'sample', 'cell_type'])
    for sample in ('IR2A2', 'IR2A4'):
        v = cells[cells['sample'] == sample].reset_index(drop=True)
        a = ad.read_h5ad(Path(D) / f'IR_{sample[2:]}_filtered.h5ad', backed='r')
        ids = v.cell_uid.str.rsplit('-', n=1).str[0]
        ix = a.obs_names.get_indexer(ids)
        if (ix < 0).any() or not ids.is_unique:
            raise ValueError('Unresolved or duplicated PT cell IDs')
        genes = FIB + ['Lrg1', 'Havcr1', 'Mki67', 'Top2a']
        raw = a.layers['counts']
        counts = raw[ix]
        ann = meta[meta['sample'] == f'IR_{sample[2:]}']
        idx = a.obs_names.get_indexer(ann.cell_uid.str.rsplit('-', n=1).str[0])
        if (idx < 0).any() or len(np.unique(idx)) != len(ann):
            raise ValueError('Cannot align all cell annotations')
        totals = np.asarray(raw.sum(axis=1)).ravel()
        expr = pd.DataFrame(raw[:, [a.var_names.get_loc(g) for g in genes]].toarray()[idx], columns=genes)
        expr['lib'] = totals[idx]
        labels = ann.cell_type.astype(str).str.replace(r'^PT_.*', 'PT', regex=True)
        sums = expr.groupby(labels.to_numpy()).sum()
        cp = sums[genes].div(sums.lib, axis=0) * 1e4
        specificity.append(cp.assign(sample=sample, lineage=cp.index, cells=labels.value_counts().reindex(cp.index)))
        a.file.close()
        if not np.allclose(np.log(np.asarray(counts.sum(axis=1)).ravel()), v.loglib):
            raise ValueError('Cell library sizes changed')
        h = pd.DataFrame(counts[:, [a.var_names.get_loc(g) for g in genes]].toarray(), columns=genes)
        h['lib'] = totals[ix]
        sensitivity.append(composition_check(p[p['sample'] == sample], v, h))
        outcomes = {'Lrg1': h.Lrg1, 'Havcr1': h.Havcr1, 'Mki67_or_Top2a': h.Mki67 + h.Top2a}
        for cutoff in [1, 2]:
            positive = ((h[FIB] > 0).sum(axis=1) >= cutoff).astype(float)
            mixed = positive.groupby(v.unit).transform('nunique').eq(2)
            sub = v[mixed]
            unit = sub.unit.to_numpy()
            base = patsy.dmatrix('bs(loglib, df=4) + bs(np.log(cell_area_um2), df=4) + C(cell_type)', sub)
            for gene, obs in outcomes.items():
                y = (obs[mixed] > 0).to_numpy(float)
                f = positive[mixed].to_numpy()
                adj = residual(within(np.c_[f, y], unit), within(base, unit))
                beta = adj[:, 0] @ adj[:, 1] / (adj[:, 0] @ adj[:, 0])
                rows.append(dict(sample=sample, min_chains=cutoff, target=gene,
                                 units=sub.unit.nunique(), cells=len(sub), positive=int(f.sum()),
                                 rate_positive=y[f > 0].mean(), rate_negative=y[f == 0].mean(),
                                 adjusted_pp=100 * beta))
    pd.concat(sensitivity).to_csv(out / 'composition.csv', index=False)
    pd.concat(specificity).to_csv(out / 'lineage_rates.csv', index=False)
    table = pd.DataFrame(rows)
    table.to_csv(out / 'cell_check.csv', index=False)
    print(table.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
