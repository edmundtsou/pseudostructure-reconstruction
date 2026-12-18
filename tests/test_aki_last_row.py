"""Synthetic checks for the final-row screen and held-out prediction audit."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import spearmanr

pytest.importorskip('anndata')
pytest.importorskip('matplotlib')
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis/paper'))
import fig5_aki_last_row as row
from fig5_aki_sensitivity import _cv_gain
from fig5_aki_residual_audit import moran, moran_weights


def test_rank_matrix_matches_spearman_and_constant():
    data = np.array([[1, 4, 0], [1, 3, 0], [2, 3, 0], [3, 2, 0]], dtype=float)
    ranks = row._rank_matrix(data)
    assert ranks[:, 0] @ ranks[:, 1] == pytest.approx(spearmanr(data[:, 0], data[:, 1]).statistic)
    assert not ranks[:, 2].any()


def test_directional_mixed_splits_include_both_orientations():
    rho = dict(zip(row.ALL_SEC, map(np.array, [[0.4], [0.0], [0.0], [0.4]])))
    p = {s: np.array([0.001]) for s in row.ALL_SEC}
    assert row._mixed_counts(rho, p) == [0, 1, 0, 0]


def test_tile_screen_removes_between_tile_only_signal():
    rng = np.random.default_rng(12)
    tiles = np.repeat(np.arange(5), 40)
    t = tiles + rng.normal(size=len(tiles)) * .1
    y = np.column_stack([t, tiles.astype(float)])
    rho, p = row._tile_screen(t, y, np.empty((len(t), 0)), tiles, n_perm=99)
    assert rho[0] > .99 and p[0] == pytest.approx(.01)
    assert rho[1] == pytest.approx(0.) and p[1] == pytest.approx(1.)


def test_whole_tile_prediction_gain_and_moran():
    rng = np.random.default_rng(4)
    t = rng.random(500)
    tiles = np.repeat(np.arange(10), 50)
    cov = rng.normal(size=(500, 1))
    y = (2*t + cov[:, 0] + rng.normal(0, .1, len(t)))[:, None]
    assert _cv_gain(t, y, cov, tiles)[0] > .95
    xy = np.column_stack([np.arange(10), np.zeros(10)])
    w = moran_weights(xy, k=2)
    assert np.allclose(np.asarray(w.sum(axis=1)).ravel(), 1)
    assert not w.diagonal().any()
    assert moran(np.arange(10.)[:, None], w)[0] > .7
