"""Load current COAST observations and exposure-aware count profiles."""
from __future__ import annotations

import os
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

REPO = Path(__file__).resolve().parents[3]
PT = ('PT-S1', 'PT-S2', 'PT-S3')
CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
HUMAN = ('HUK1_COR1', 'HUK1_MED1')


def roots():
    return (Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO/'data')),
            Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO/'results')))


def reference_quantile(t, ref):
    t = np.asarray(t, float)
    ref = np.asarray(ref, bool)
    x = np.full(len(t), np.nan)
    valid = ref & np.isfinite(t)
    vals = t[valid]
    ranks = (pd.Series(vals).rank(method='average').to_numpy()-.5)/len(vals)
    order = np.argsort(vals)
    x[np.isfinite(t)] = np.interp(t[np.isfinite(t)], vals[order], ranks[order])
    return x


def load_run(results, kind, counts=False):
    run = results/'coast_runs'/kind
    ps = pd.read_parquet(run/'04_pseudospace/pseudospace.parquet')
    data = ad.read_h5ad(run/'02_qc/units_qc.h5ad', backed='r')
    obs = data.obs.loc[ps.index]
    mpp = np.sqrt(obs.area_um2.to_numpy(float)/obs.polygon_area_px.to_numpy(float))
    ps[['x_um','y_um']] = obs[['x_centroid','y_centroid']].to_numpy(float)*mpp[:,None]
    ps['mpp'] = mpp
    ps['feature_index'] = obs.feature_index.astype(int).to_numpy()
    glom = data.obs.loc[data.obs.seg_class.eq('glomerulus')].copy()
    glom[['x_um','y_um']] = glom[['x_centroid','y_centroid']].to_numpy(float)*np.sqrt(
        glom.area_um2.to_numpy(float)/glom.polygon_area_px.to_numpy(float))[:,None]
    tcol = 'pseudospace' if 'pseudospace' in ps else 't'
    raw = ps[tcol].copy()
    if kind == 'aki':
        blind = pd.read_parquet(results/'paper_figures/fig6/placement/injury_blind.parquet')
        raw = blind['pseudospace' if 'pseudospace' in blind else 't'].reindex(ps.index)
    is_pt = ps.segment_class.isin(PT).to_numpy()
    raw = raw.where(is_pt)
    ps['t'] = reference_quantile(raw, ps['sample'].isin(CTRL))
    if counts:
        # Backed layers are loaded eagerly by AnnData; retain only the current
        # PT entries and original gene columns.
        index = data.obs_names.get_indexer(ps.index)
        if (index < 0).any():
            raise ValueError('COAST and QC indices differ')
        x = data.layers['counts'][index].tocsr()
        genes = np.asarray(data.var_names, dtype=str)
    else:
        x = genes = None
    data.file.close()
    return ps, glom, x, genes


def rate_profile(x, groups, n_groups, library=None):
    """Counts and total-library exposure summed by bin, then converted to CPM."""
    groups = np.asarray(groups)
    ok = groups >= 0
    g = sparse.csr_matrix((np.ones(ok.sum()), (groups[ok], np.flatnonzero(ok))),
                          shape=(n_groups, len(groups)))
    pooled = (g @ x).toarray()
    lib = pooled.sum(axis=1) if library is None else np.asarray(g @ library).ravel()
    cpm = np.divide(1e6*pooled, lib[:,None],
                    out=np.zeros_like(pooled, dtype=float), where=lib[:,None]>0)
    n = np.asarray(g.sum(axis=1)).ravel().astype(int)
    return cpm.T, n, lib
