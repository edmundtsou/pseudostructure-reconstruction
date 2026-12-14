"""Synthetic checks for the section-level spatial contrast."""
import numpy as np
import pytest

pytest.importorskip("patsy")
from analysis.paper.niche.residuals import contrast, drop_tiles, pairs, residual, shuffled, zscore


def test_maps_preserve_scale_and_use_the_same_neighborhood_across_columns():
    import pandas as pd
    pytest.importorskip("matplotlib")
    from analysis.paper.niche.axis_maps import compare, local_average

    t = np.linspace(0, 1, 60)
    d = pd.DataFrame(dict(pseudospace=t, segment_class=np.repeat(['S1', 'S2', 'S3'], 20)))
    y = t ** 2
    r = compare(d, y)
    np.testing.assert_allclose(r.Before, zscore(y))
    means = pd.Series(y).groupby(d.segment_class).transform('mean')
    np.testing.assert_allclose(r.Segments, (y - means) / y.std())
    np.testing.assert_allclose(r.COAST, 0, atol=1e-12)
    nearby = local_average([[0, 0], [125, 0], [251, 0]], r.iloc[:3])
    mean = r.iloc[:2].mean()
    np.testing.assert_allclose(nearby, np.vstack([mean, mean, r.iloc[2]]))


def test_peak_check_aligns_the_selected_gene_half_and_scores_spatial_holdouts(tmp_path):
    import pandas as pd
    pytest.importorskip("pyarrow")
    pytest.importorskip("matplotlib")
    from analysis.paper.niche.axis_maps import check_peak

    reruns = tmp_path / 'paper_figures/fig3/robustness/aki/reruns'
    reruns.mkdir(parents=True)
    t = np.linspace(0, 1, 200)
    profiles = pd.DataFrame(dict(target='Pigr', sample='control', expression=t**2, segment_class='S1',
                                 u=np.arange(len(t)) % 25 * 500, v=0))
    splits = pd.DataFrame(dict(gene='Pigr', seed=range(5), axis=list('ABAAB')))
    splits.to_parquet(tmp_path / 'screen_splits.parquet')
    for s in splits.itertuples():
        pd.DataFrame({'t': t}).iloc[::-1].to_parquet(reruns / f'gene_half_s{s.seed}_{s.axis}.parquet')
    result = check_peak(profiles, tmp_path, tmp_path)
    assert result.axis.tolist() == list('ABAAB')
    np.testing.assert_allclose(result.coast_r2, 1)
    np.testing.assert_allclose(result.segment_r2, 0)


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


def test_fibrinogen_subtraction():
    import pandas as pd
    pytest.importorskip("matplotlib")
    from analysis.paper.niche.fibrinogen import decompose

    t = np.linspace(0, 1, 100)
    curve = decompose(pd.DataFrame(dict(pseudospace=t, Fibrinogen=t**2)))
    np.testing.assert_allclose(curve.remaining, 0, atol=1e-12)
    np.testing.assert_allclose(curve.positional, zscore(t**2))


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


def test_position_shared_gene_vanishes_and_hidden_gene_appears():
    from analysis.paper.niche.fibrinogen import group
    import pandas as pd
    patsy = pytest.importorskip("patsy")
    t = np.random.default_rng(3).uniform(0, 1, 2000)
    local = np.random.default_rng(4).normal(0, .3, len(t))
    fib = 1 - t + local
    shared = 1 - t + np.random.default_rng(5).normal(0, .3, len(t))  # early-PT gene, nothing else
    hidden = 2 * t + local  # late-PT gene that also follows the local signal
    x = np.asarray(patsy.dmatrix('bs(t, df=8)', {'t': t}))
    y = np.c_[shared, hidden]
    before = zscore(fib) @ zscore(y) / len(t)
    after = zscore(residual(fib, x)) @ zscore(residual(y, x)) / len(t)
    assert before[0] > .4 and abs(after[0]) < .06
    assert before[1] < .05 and after[1] > .5
    kinds = group(pd.DataFrame(dict(before=before, after=after), index=['shared', 'hidden']))
    assert kinds.tolist() == ['Explained by position', 'Uncovered']
