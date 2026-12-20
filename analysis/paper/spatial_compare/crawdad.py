"""Directional CRAWDAD statistics on fixed unions of physical neighborhoods.

The query counts under within-tile label permutation are sampled directly from
independent hypergeometric distributions, which gives exactly the same marginal
distribution as shuffling the point labels for a given reference/query pair.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import norm


def fixed_reference_union(xy, labels, pairs, radius_um, tile_um=500.,
                          offsets=tuple(np.arange(0., 1., .1)), n_draws=10,
                          strata=None, seed=20261220):
    """Average the published two-proportion Z across offset and shuffle draws.

    A point is counted once if it is within radius of any *other* reference
    point. Optional strata restrict exchangeability within each physical tile.
    Z describes within-section neighborhood enrichment, not a condition test.
    """
    xy = np.asarray(xy, float)
    labels = np.asarray(labels, str)
    pairs = list(dict.fromkeys(pairs))
    rng = np.random.default_rng(seed)
    reference_masks = {}
    for ref in set(a for a, _ in pairs):
        is_ref = labels == ref
        if not is_ref.any():
            continue
        tree = cKDTree(xy[is_ref])
        d, _ = tree.query(xy, k=2)
        nearest_other = np.where(is_ref, d[:, 1], d[:, 0])
        reference_masks[ref] = nearest_other <= radius_um
    valid = [(ref, query) for ref, query in pairs
             if ref in reference_masks and np.any(labels == query)
             and reference_masks[ref].any()]
    if not valid:
        return pd.DataFrame()
    q_masks = {q: labels == q for _, q in valid}
    rec = []
    for offset in offsets:
        tile = np.floor(xy / tile_um + offset).astype(np.int64)
        if strata is not None:
            tile = np.column_stack((tile, strata))
        _, inv, total = np.unique(tile, axis=0, return_inverse=True, return_counts=True)
        q_count = {q: np.bincount(inv[m], minlength=len(total))
                   for q, m in q_masks.items()}
        union_count = {a: np.bincount(inv[m], minlength=len(total))
                       for a, m in reference_masks.items()}
        for ref, query in valid:
            mask = reference_masks[ref]
            n = int(mask.sum())
            observed = int(np.sum(mask & q_masks[query]))
            m = union_count[ref]
            good = m > 0
            q = q_count[query][good]
            t = total[good]
            m = m[good]
            expected = np.sum(m * q / t)
            null = rng.hypergeometric(q, t-q, m, size=(n_draws, len(q))).sum(axis=1)
            p = (observed + null) / (2 * n)
            den = np.sqrt(2 * p * (1-p) * n)
            z = np.divide(observed-null, den, out=np.zeros_like(den), where=den>0)
            rec.extend(dict(ref=ref, query=query, radius_um=radius_um, tile_um=tile_um,
                            n_neighborhood=n, observed=observed, expected=expected,
                            null_count=int(draw), binomial_z=float(val),
                            enrichment=observed/expected if expected else np.nan)
                       for val, draw in zip(z, null))
    df = pd.DataFrame(rec)
    return df.groupby(['ref', 'query', 'radius_um', 'tile_um'], as_index=False).agg(
        binomial_z=('binomial_z','mean'), z_sd=('binomial_z','std'),
        observed=('observed','first'), n_neighborhood=('n_neighborhood','first'),
        expected=('expected','mean'), enrichment=('enrichment','mean'),
        null_sd=('null_count','std'))


def trend_summary(frame, groups, tested_pairs):
    """Signed Z AUC divided by scale range and first Bonferroni crossing."""
    threshold = norm.isf(.05 / (2 * tested_pairs))
    rows = []
    for key, g in frame.groupby(groups, sort=False):
        g = g.sort_values('tile_um')
        scales = g.tile_um.to_numpy()
        z = g.binomial_z.to_numpy()
        hit = np.flatnonzero(np.abs(z) >= threshold)
        rows.append(dict(zip(groups, key),
                         z_auc=np.trapz(z, scales)/(scales[-1]-scales[0]),
                         first_scale=scales[hit[0]] if len(hit) else np.nan,
                         first_z=z[hit[0]] if len(hit) else np.nan,
                         threshold=threshold))
    return pd.DataFrame(rows)
