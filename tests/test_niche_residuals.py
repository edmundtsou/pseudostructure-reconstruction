"""Synthetic checks for the section-level spatial contrast."""
import numpy as np
import pytest

pytest.importorskip("patsy")
from analysis.paper.niche.residuals import contrast, drop_tiles, pairs, residual, shuffled, zscore


def test_position_only_and_local_patch():
    rng = np.random.default_rng(71)
    xy = rng.uniform(0, 3000, size=(1500, 2))
    t = xy[:, 0] / 3000
    x = np.column_stack([np.ones(len(t)), t, t**2])
    edges = pairs(xy)
    noise = rng.normal(0, .1, len(t))
    clean = zscore(residual(t**2 + noise, x))
    assert abs(contrast(clean, edges)) < .05
    patch = zscore(residual(t**2 + np.cos(xy[:, 1] / 110) + noise, x))
    assert contrast(patch, edges) > .5
    null = shuffled(patch, (t * 10).astype(int), edges, draws=40)
    assert np.max(null) < .15
    # Singleton strata cannot move.
    fixed = shuffled(patch, np.arange(len(t)), edges, draws=2)
    np.testing.assert_allclose(fixed, contrast(patch, edges))


def test_distance_gap_and_tile_deletion():
    xy = np.c_[np.arange(12) * 100., np.zeros(12)]
    diameter = np.full(12, 40.)
    diameter[0] = 140.
    edges = pairs(xy, diameter)
    assert len(edges['near'][0]) == 10 and 0 not in edges['near'][0]
    tiles = np.arange(12) // 3
    z = zscore(np.arange(12))
    for tile, got in enumerate(drop_tiles(z, edges, tiles)):
        keep = tiles != tile
        assert got == pytest.approx(contrast(z[keep], pairs(xy[keep], diameter[keep])))


def test_screen_requires_sign_retention_and_filters_both_mice():
    import pandas as pd
    from analysis.paper.niche.screen_summary import summarize

    rows = []
    for sample in ['Ctrl1A2', 'Ctrl1A4']:
        for gene in ['stable', 'reversed', 'spillover']:
            for design in ['label', 'label+COAST', 'label+shuffled']:
                marker = 3 if sample == 'Ctrl1A4' and gene == 'spillover' else .8
                t = -8. if gene == 'reversed' and design == 'label+COAST' else 8.
                rows.append(dict(sample=sample, gene=gene, neighbour='EC', seed=0, design=design,
                                 marker_ratio=marker, t=t, beta=t / 10))
    counts, examples = summarize(pd.DataFrame(rows))
    filtered = counts.query("scope == 'pair'").set_index('max_ratio').loc[2.]
    assert (filtered.baseline, filtered.coast, filtered.shuffled) == (2, 1, 2)
    assert set(examples.gene) == {'stable', 'reversed'}
