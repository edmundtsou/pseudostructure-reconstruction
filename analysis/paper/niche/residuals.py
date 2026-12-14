"""Spatial structure remaining after conditioning on position, within each mouse or public section."""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import patsy
from scipy.spatial import cKDTree

FIB = ['Fga', 'Fgb', 'Fgg']
PROGRAMS = {
    'Fibrinogen': FIB,
    'Injury': ['Havcr1', 'Krt20', 'Krt8', 'Sox9', 'Hmox1'],
    'Cycling': 'Mki67 Top2a Pcna Cdk1 Ccnb2 Ube2c Birc5 Mcm2 Mcm6 Rrm2 Aurkb'.split(),
    'Complement': ['C3', 'Cfb', 'Cfh'],
}
GENES = sum(PROGRAMS.values(), []) + ['Lrg1', 'Cebpd', 'Xbp1', 'Bhlhe40']


BASE = ('C(segment_class) + bs(np.log(lib), df=4) + bs(np.log(area), df=4)'
        ' + solidity + coverage + np.log(aspect) + bs(depth, df=6)')
MODEL = BASE + ' + bs(pseudospace, df=8)'

def scores(d, lib):
    log = np.log1p(d[GENES].div(d[lib], axis=0) * 1e4)
    return pd.concat([pd.DataFrame({k: log[g].mean(axis=1) for k, g in PROGRAMS.items()}), log], axis=1)


def residual(y, design):
    """Allow rank deficiency, e.g. constant marker weights in an external section."""
    x = np.asarray(design, float)
    return y - x @ np.linalg.lstsq(x, y, rcond=None)[0]


def blocked_residual(y, x, tiles):
    """Predict each 500 µm tile from four other folds of whole tiles."""
    folds = np.random.default_rng(24).permutation(tiles.max() + 1)[tiles] % 5
    r = np.empty_like(y, dtype=float)
    for fold in range(5):
        test = folds == fold
        coef = np.linalg.lstsq(x[~test], y[~test], rcond=None)[0]
        r[test] = y[test] - x[test] @ coef
    return r


def zscore(y):
    sd = np.std(y, axis=0)
    return (y - np.mean(y, axis=0)) / np.where(sd > 1e-10, sd, np.nan)


def pairs(xy, diameter=None):
    """Undirected pairs, each counted once. Keep a gap between the two distance bands."""
    i, j = cKDTree(xy).query_pairs(500, output_type='ndarray').T
    r = np.linalg.norm(xy[i] - xy[j], axis=1)
    ok = np.ones(len(r), bool) if diameter is None else r > 1.25 * (diameter[i] + diameter[j]) / 2
    return {k: (i[m], j[m]) for k, m in {
        'near': ok & (r >= 75) & (r <= 150),
        'far': ok & (r >= 300) & (r <= 500),
    }.items()}


def contrast(z, edges):
    """Difference of mean standardized products at near versus far pairs."""
    values = [np.mean(z[i] * z[j], axis=0) for i, j in (edges['near'], edges['far'])]
    return values[0] - values[1]


def shuffled(z, strata, edges, draws=499):
    """Conditional arrangement reference, not a population test. Shuffle whole profiles."""
    rng = np.random.default_rng(731)
    order = np.argsort(strata, kind='stable')
    out = []
    for _ in range(draws):
        perm = np.empty(len(z), int)
        perm[order] = np.lexsort((rng.random(len(z)), strata))
        out.append(contrast(z[perm], edges))
    return np.array(out)


def drop_tiles(z, edges, tiles):
    """Delete every pair touching each tile in turn, holding the section fit and scale fixed."""
    estimates = []
    for i, j in (edges['near'], edges['far']):
        prod = z[i] * z[j]
        # A within-tile pair disappears only once.
        cross = tiles[i] != tiles[j]
        labels = np.r_[tiles[i], tiles[j[cross]]]
        removed = np.bincount(labels, weights=np.r_[prod, prod[cross]], minlength=tiles.max() + 1)
        counts = np.bincount(labels, minlength=tiles.max() + 1)
        estimates.append((prod.sum() - removed) / (len(prod) - counts))
    return estimates[0] - estimates[1]


def load_mouse(root):
    import anndata as ad
    from PIL import Image
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from fig3_depth import capsule_and_depth, tissue_mask
    from fig4_screen import quantile_axis

    run = root / 'coast_runs/aki'
    p = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    p = p.loc[p.coarse_class == 'PT'].copy()
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    o = qc.obs.loc[p.index]
    if not (o['sample'].astype(str) == p['sample'].astype(str)).all() or not p.index.is_unique:
        raise ValueError('QC to PT alignment failed')
    counts = qc[p.index].layers['counts']
    p[GENES] = counts[:, [qc.var_names.get_loc(g) for g in GENES]].toarray()
    p['lib'] = np.asarray(counts.sum(1)).ravel()
    p['diameter'] = o.equivalent_diameter_um
    p['area'] = o.area_um2
    p['solidity'] = o.solidity
    p['coverage'] = o.bin_coverage
    p['aspect'] = o.aspect_ratio
    p['histology'] = o.seg_class.astype(str)
    mpp = np.sqrt(o.area_um2 / o.polygon_area_px)
    p['u'], p['v'] = o.centroid_x * mpp, o.centroid_y * mpp
    blind = root / 'paper_figures/fig6/placement/injury_blind'
    if not set(FIB).issubset(json.loads(blind.with_suffix('.json').read_text())['genes']):
        raise ValueError('Fibrinogen genes must be withdrawn from the sensitivity fit')
    p['blind'] = pd.read_parquet(blind.with_suffix('.parquet')).t
    for col in ['pseudospace', 'blind']:
        ok = p[col].notna()
        p.loc[ok, col] = quantile_axis(p.loc[ok, col].to_numpy(), (p.loc[ok, 'condition'] == 'Control').to_numpy())
    # The pre-v4fix depth table cannot be joined by unit ID. Resample the H&E masks at current centroids.
    for s, d in p.groupby('sample', observed=True):
        thumb = root / f'paper_figures/fig3/depth/thumbs/{s}.png'
        mask = tissue_mask(np.asarray(Image.open(thumb).convert('RGB')))
        scale = float(mpp.loc[d.index].median()) * 16
        _, depth = capsule_and_depth(mask, scale, 100.)
        iy, ix = (d[['v', 'u']].to_numpy() / scale).astype(int).T
        if not mask[iy, ix].mean() > .99:
            raise ValueError(f'{s}: verify H&E thumbnail and registration')
        p.loc[d.index, 'depth'] = depth[iy, ix]
        p.loc[d.index, 'in_mask'] = mask[iy, ix]
    return p


def design(d, formula):
    return np.asarray(patsy.dmatrix(formula, d, NA_action='raise'))


def evaluate(d, y, x, *, external=False, calibrate=False):
    xy = d[['u', 'v']].to_numpy()
    edges = pairs(xy, None if external else d.diameter.to_numpy())
    r = zscore(residual(y.to_numpy(float), x))
    tiles = np.unique((xy // 500).astype(int), axis=0, return_inverse=True)[1]
    fib = r[:, 0]
    near, far = [np.mean(r[i] * r[j], axis=0) for i, j in edges.values()]
    out = pd.DataFrame(dict(target=y.columns, n=len(d), near_pairs=len(edges['near'][0]),
                            far_pairs=len(edges['far'][0]), near=near, far=far, delta=near-far,
                            corr_fib=(fib[:, None] * r).mean(0), detection=(y > 0).mean().values))
    if calibrate:
        held = zscore(blocked_residual(y.to_numpy(float), x, tiles))
        out['blocked_delta'] = contrast(held, edges)
        strata = [pd.qcut(d[c], q, labels=False, duplicates='drop').fillna(0)
                  for c, q in [('pseudospace', 10), ('depth', 3), ('lib', 3)]]
        if not external:
            strata.append(d.segment_class)
        groups = pd.factorize(pd.MultiIndex.from_arrays(strata))[0]
        null = shuffled(fib, groups, edges)
        out.loc[0, ['null025', 'null975']] = np.quantile(null, [.025, .975])
        deleted = drop_tiles(fib, edges, tiles)
        out.loc[0, ['delete_min', 'delete_max']] = [deleted.min(), deleted.max()]
        out.loc[0, 'n_tiles'] = len(deleted)
    # Cross-profile association with a different readout avoids shared counts.
    cross = []
    for i, j in (edges['near'], edges['far']):
        cross.append((fib[i] @ r[j] + fib[j] @ r[i]) / (2 * len(i)))
    out['cross_fib_delta'] = cross[0] - cross[1]
    # Ask how much is left once each target is also conditioned on its own fibrinogen score.
    # Retain the original scale so the decomposition is additive.
    out['cross_beyond_own'] = out.cross_fib_delta - out.corr_fib * out.delta.iloc[0]
    return out, pd.DataFrame(r, columns=y.columns, index=d.index)


def abundance_check(d, x, target):
    """Thin each chain to pooled control abundance per UMI, keeping exposure and positions fixed."""
    rng = np.random.default_rng(143)
    prob = np.minimum(1., target / (d[FIB].sum() / d.lib.sum()))
    counts = rng.binomial(d[FIB].to_numpy(int), prob.to_numpy(), size=(100, len(d), 3))
    y = np.log1p(1e4 * counts / d.lib.to_numpy()[None, :, None]).mean(axis=2).T
    z = zscore(residual(y, x))
    edges = pairs(d[['u', 'v']].to_numpy(), d.diameter.to_numpy())
    return pd.DataFrame({'draw': np.arange(z.shape[1]), 'detection': (y > 0).mean(0),
                         'delta': [contrast(v, edges) for v in z.T]})


def matched_partners(d, values):
    """Compare the same anchor's close and distant partners within covariate tolerances."""
    xy = d[['u', 'v']].to_numpy()
    edges = pairs(xy, d.diameter.to_numpy())
    rows = []
    for key, (i, j) in edges.items():
        same = d.segment_class.to_numpy()[i] == d.segment_class.to_numpy()[j]
        for col, tol in [('pseudospace', .05), ('depth', 150), ('lib', np.log(2))]:
            a = d[col].to_numpy()
            if col == 'lib':
                a = np.log(a)
            same &= np.abs(a[i] - a[j]) <= tol
        i, j = i[same], j[same]
        a, b = np.r_[i, j], np.r_[j, i]
        rows.append(pd.Series(values[b], index=a).groupby(level=0).mean().rename(key))
    return pd.concat(rows, axis=1).dropna()


def matched(d, z, x):
    fib = z.Fibrinogen.to_numpy()
    anchors = matched_partners(d, fib)
    effects = fib[anchors.index] * (anchors.near - anchors.far)
    result = dict(n_matched=len(anchors), matched_delta=effects.mean())
    # Separate RNA readouts, scored without the fibrinogen chains. Report differences in percentage points.
    for name, genes in [('mitotic', ['Mki67', 'Top2a']), ('Lrg1', ['Lrg1']), ('Havcr1', ['Havcr1'])]:
        observed = (d[genes].sum(axis=1) > 0).to_numpy(float)
        adjusted = residual(observed, x)
        lo, hi = np.quantile(fib, [.25, .75])
        result[name + '_low'] = observed[fib <= lo].mean()
        result[name + '_high'] = observed[fib >= hi].mean()
        result[name + '_adj_pp'] = 100 * (adjusted[fib >= hi].mean() - adjusted[fib <= lo].mean())
    return result


def mouse(root, out):
    p = load_mouse(root)
    core = pd.read_parquet(out / 'core_counts.parquet')
    if not core.index.is_unique or not p.index.isin(core.index).all():
        raise ValueError('Missing or duplicate core profiles')
    tables, maps, checks, thin = [], [], [], []
    control = p.loc[p.condition == 'Control']
    target = control[FIB].sum() / control.lib.sum()
    for s, d in p.groupby('sample', observed=True):
        d = d.copy()
        y = scores(d, 'lib')
        base, model = BASE, MODEL
        x = design(d, model)
        if s.startswith('IR'):
            thin.append(abundance_check(d, x, target).assign(sample=s))
        blocks = pd.factorize(pd.MultiIndex.from_arrays([d.u // 500, d.v // 500]))[0]
        q = core.loc[d.index]
        good = q.core_lib >= 200
        for name, sub, response, matrix in [
                ('raw', d, y, np.ones((len(d), 1))),
                ('labels_qc', d, y, design(d, base)),
                ('adjusted', d, y, x),
                ('blind', d.dropna(subset=['blind']), y[d.blind.notna()],
                 design(d.dropna(subset=['blind']), model.replace('pseudospace', 'blind'))),
                ('flexible', d, y, design(d, base + ' + C(segment_class):bs(pseudospace, df=10)')),
                ('local', d, y, np.c_[x, pd.get_dummies(blocks).to_numpy(float)]),
                ('injury', d, y, np.c_[x, y[['Injury', 'Cycling']]]),
                ('core', d[good], scores(q[good], 'core_lib'),
                 design(d[good].assign(lib=q.core_lib[good]), model)),
                ('histology_PT', d[d.histology == 'tubule_proximal'], y[d.histology == 'tubule_proximal'],
                 design(d[d.histology == 'tubule_proximal'], model))]:
            tab, z = evaluate(sub, response, matrix, calibrate=name == 'adjusted')
            tables.append(tab.assign(sample=s, model=name))
            if name in ('adjusted', 'blind', 'core'):
                match_data = sub.copy()
                if name == 'blind':
                    match_data['pseudospace'] = sub.blind
                if name == 'core':
                    match_data[GENES] = q.loc[sub.index, GENES]
                    match_data['lib'] = q.loc[sub.index, 'core_lib']
                check = matched(match_data, z, matrix)
                checks.append(dict(sample=s, model=name, **check))
            if name == 'adjusted':
                maps.append(d[['sample', 'segment_class', 'u', 'v', 'depth', 'pseudospace', 'lib']].join(
                    y[list(PROGRAMS)]).join(z[list(PROGRAMS)].add_suffix('_resid')))
        print(s, len(d), 'complete', flush=True)
    pd.DataFrame(checks).to_csv(out / 'matched.csv', index=False)
    pd.concat(thin).to_csv(out / 'thinning.csv', index=False)
    pd.concat(maps).to_parquet(out / 'profiles.parquet')
    pd.concat(tables).to_csv(out / 'mouse.csv', index=False)



def external(out):
    """Same distance contrast on 55 µm mixtures. The independent marker rank is a proxy for PT position."""
    from pseudospace.external_spatial import visium_v1_um
    spots = pd.read_parquet(out / 'external_counts.parquet')
    spots['u'], spots['v'] = visium_v1_um(spots.row, spots.col)
    spots = spots.rename(columns={'x': 'pseudospace', 'library_raw': 'lib'})
    tables = []
    for section, frame in spots.groupby('section'):
        for arm, d in [('adjusted', frame), ('top25', frame[frame['pt rank'] >= .75])]:
            x = design(d, 'bs(pseudospace, df=8) + bs(np.log(lib), df=4) + bs(depth, df=4) + pt')
            x = np.c_[x, d.filter(regex='^w ').to_numpy()]
            tab, _ = evaluate(d, scores(d, 'lib'), x, external=True, calibrate=arm == 'adjusted')
            tables.append(tab.assign(sample=section, dataset=d.dataset.iloc[0], time=d.time.iloc[0],
                                     condition=d.condition.iloc[0], model=arm, median_lib=d.lib.median()))
    pd.concat(tables).to_csv(out / 'external.csv', index=False)


if __name__ == '__main__':
    from _roots import RES, OUT, R
    sys.path.insert(0, R)
    external(Path(OUT))
    mouse(Path(RES), Path(OUT))
