"""Synthetic checks of the position-matched and regional literature tests."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("anndata")
pytest.importorskip("matplotlib")
pytest.importorskip("statsmodels")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis/paper"))

from aki_literature_story_test import healthy_difference
from aki_literature_region import annulus_matrix


def test_healthy_difference_cross_fits_and_excludes_injury():
    samples = np.repeat(["Ctrl1A2", "Ctrl1A4", "IR2A2", "IR2A4"], 20)
    t = np.tile((np.arange(20) + .5) / 20, 4)
    ps = pd.DataFrame({"sample": samples, "position": t})
    expr = pd.DataFrame({"gene": t + np.repeat([0., 2., 7., 9.], 20)}, dtype=np.float32)
    delta = healthy_difference(ps, expr)
    assert np.allclose(delta.gene.to_numpy().reshape(4, 20), np.array([-2., 2., 6., 8.])[:, None])


def test_annulus_excludes_inner_and_outer_source_cells():
    target = np.array([[0., 0.], [200., 0.]])
    source = np.array([[0., 0.], [75., 0.], [100., 0.], [150., 0.], [151., 0.], [300., 0.]])
    expected = np.array([[0., 0., 1., 1., 0., 0.], [0., 1., 1., 0., 0., 1.]])
    assert np.array_equal(annulus_matrix(target, source, 150.).toarray(), expected)
