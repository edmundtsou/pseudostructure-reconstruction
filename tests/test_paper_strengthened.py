"""Synthetic unit tests for the strengthened Nature Methods paper scripts (no private data required)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))


def test_medullary_ray_drop_position_detects_sharp_step():
    from fig4_medullary_ray import drop_position, running_median_profile

    rng = np.random.default_rng(0)
    xq = rng.uniform(0.0, 1.0, size=600)
    dist = np.where(xq < 0.65, 145.0, 40.0) + rng.normal(0.0, 4.0, size=600)
    grid = np.linspace(0.05, 0.95, 91)
    med = running_median_profile(xq, dist, grid, half_win=0.05)
    dp, plat, flr = drop_position(grid, med)
    assert 0.62 <= dp <= 0.68
    assert plat > 135.0 and flr < 50.0


def test_spectral_linear_order_recovers_1d_manifold():
    from scipy.stats import spearmanr
    from fig2_benchmark_extras import spectral_linear_order

    rng = np.random.default_rng(1)
    t = np.linspace(0.0, 1.0, 120)
    X = np.column_stack([np.sin(np.pi * t), np.cos(np.pi * t), t]) + rng.normal(0.0, 0.05, size=(120, 3))
    pred = spectral_linear_order(X, t, n_neighbors=10)
    assert spearmanr(pred, t).statistic > 0.95


def test_spatial_morans_i_and_position_residualization():
    from fig6_spatial_histology import morans_i_knn, residualize_on_position

    rng = np.random.default_rng(2)
    xy = rng.uniform(0.0, 100.0, size=(200, 2))
    # Purely 1D axial signal correlated with x-coordinate
    xq = xy[:, 0] / 100.0
    y_axial = 3.0 * xq + rng.normal(0.0, 0.2, size=200)
    raw_i = morans_i_knn(xy, y_axial, k=6)
    res_i = morans_i_knn(xy, residualize_on_position(xq, y_axial, n_bins=10), k=6)
    assert raw_i > 0.5 and res_i < 0.15


def test_build_manuscript_inline_markdown():
    from build_manuscript import md_inline

    out = md_inline('**Fig. 1** *Slc5a2* and SGLT2^1,2 `COAST`')
    assert '<strong>Fig. 1</strong>' in out
    assert '<em>Slc5a2</em>' in out
    assert '<sup>1,2</sup>' in out
    assert '<code>COAST</code>' in out
