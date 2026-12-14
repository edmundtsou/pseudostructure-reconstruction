"""Synthetic checks for the held-out niche screen helpers."""
import pytest

pytest.importorskip('anndata')
import numpy as np
import pandas as pd
from scipy import sparse

from analysis.paper.niche.screen import align_axis, design_matrices, half_assignment, marker_ratios


def test_half_assignment_matches_fig3_gene_half_protocol():
    pool = np.array([f'g{i}' for i in range(11)])
    a, b = half_assignment(pool, 3)
    perm = np.random.default_rng([4, 3]).permutation(len(pool))
    assert a == set(pool[perm[:5]])
    assert b == set(pool[perm[5:]])
    assert not a & b and a | b == set(pool)


def test_axis_alignment_and_valid_subset_spline():
    pos = align_axis(pd.Series([.2, .8], index=['u1', 'u3']), pd.Series(['u1', 'u2', 'u3']))
    assert np.allclose(pos[[0, 2]], [.2, .8]) and np.isnan(pos[1])
    x = pd.DataFrame({'segment_class': ['S1', 'S2', 'S1'], 'loglib': [1., 2., 3.]})
    d = design_matrices(x, pos, np.array([.3, .5, .7]))
    assert np.isfinite(d['label+COAST'][[0, 2]]).all()
    assert np.isnan(d['label+COAST'][1, 3:]).all()


def test_marker_ratio_uses_pseudobulk_cp10k():
    counts = sparse.csr_matrix([[10, 0], [10, 10], [20, 0]])
    ratios = marker_ratios(counts, ['a', 'b'], ['PT_S1', 'EC', 'PT_S2'],
                           np.array([True, False, True]), ['EC'])['EC']
    assert np.isclose(ratios['a'], .5)
    assert ratios['b'] > 1e12


def test_vectorized_sandwich_matches_separate_clustered_regressions():
    sm = pytest.importorskip('statsmodels.api')
    from analysis.paper.niche.screen import fit_design

    rng = np.random.default_rng(17)
    codes = np.repeat(np.arange(30), 4)
    base = np.c_[np.ones(len(codes)), rng.normal(size=len(codes))]
    features = rng.normal(size=(len(codes), 3))
    y = rng.normal(size=(len(codes), 2)) + features[:, :2]
    beta, t = fit_design(y, features, codes, base)
    for i, f in enumerate(features.T):
        for j, response in enumerate(y.T):
            fit = sm.OLS(response, np.c_[base, f]).fit(
                cov_type='cluster', cov_kwds={'groups': codes, 'use_correction': False})
            np.testing.assert_allclose([beta[i, j], t[i, j]], [fit.params[-1], fit.tvalues[-1]])
