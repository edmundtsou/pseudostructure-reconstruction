"""Synthetic checks for the exploratory spatial comparison statistics."""
from pathlib import Path
import sys

import numpy as np
import pytest

pytest.importorskip("anndata")
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis/paper/spatial_compare"))
from common import rate_profile
from crawdad import fixed_reference_union
from stcompare_axis import comparisons, variogram_null


def test_fixed_reference_union_counts_neighbors_once():
    xy = np.array([[0, 0], [1, 0], [2, 0], [10, 0], [11, 0], [12, 0]])
    labels = ["A", "A", "A", "B", "B", "B"]
    result = fixed_reference_union(xy, labels, [("A", "A"), ("A", "B")], 3,
                                   tile_um=20, offsets=(0,), n_draws=200)
    a = result.set_index("query")
    assert a.loc["A", "n_neighborhood"] == 3
    assert a.loc["A", "observed"] == 3
    assert a.loc["B", "observed"] == 0
    assert a.loc["A", "expected"] == pytest.approx(1.5)
    assert a.loc["B", "expected"] == pytest.approx(1.5)
    assert a.loc["A", "binomial_z"] > 0
    assert a.loc["B", "binomial_z"] < 0


def test_rate_profile_uses_full_library_exposure():
    x = sparse.csr_matrix([[1], [2], [3]])
    rate, n, library = rate_profile(x, [0, 0, 1], 2, np.array([100, 300, 100]))
    np.testing.assert_allclose(rate, [[7500., 30000.]])
    np.testing.assert_array_equal(n, [2, 1])
    np.testing.assert_array_equal(library, [400, 100])


def test_replicated_crossover_and_mixed_swap():
    x = np.array([1., 2., 3., 4., 5., 6.]) * 10
    profiles = np.array([x, x, x[::-1], x[::-1]])[:, None, :]
    bulk = profiles.mean(axis=-1)
    result = comparisons(profiles, bulk, bulk, [0, 1, 2, 3])
    assert bool(result.crossover.iloc[0])
    assert bool(result.reversal.iloc[0])
    assert result.r_linear.iloc[0] == pytest.approx(-1.)
    assert not bool(comparisons(profiles, bulk, bulk, [0, 2, 1, 3]).crossover.iloc[0])


def test_variogram_null_supports_unequal_grid():
    rng = np.random.default_rng(10)
    grid = np.array([0., 1., 3., 4., 5., 7., 8.])
    x = np.array([1., 3., 2., 5., 3., 1., 4.])
    p, error = variogram_null(x, x[::-1], rng, n_perm=19, grid=grid)
    assert 1/20 <= p <= 1
    assert error >= 0
