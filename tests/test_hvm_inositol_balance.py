"""Synthetic check of shared pair directions and earlier/later changes."""
import sys
from pathlib import Path

import numpy as np
import pytest

pd = pytest.importorskip('pandas')
for package in ('anndata', 'statsmodels', 'sklearn', 'matplotlib'):
    pytest.importorskip(package)
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis/paper'))


def test_relative_change_is_invariant_to_depth_and_pair_order():
    from fig5_hvm_inositol_balance import AXES, SAMPLES, SECTIONS, contrasts, pair_context

    np.testing.assert_allclose(contrasts(np.array([3, 2, 0])), [-3, -1, -2, 1])
    groups = pd.DataFrame({'block': [1, 1]}, index=['A', 'B'])
    totals = {}
    for axis in AXES:
        for sample in SAMPLES:
            ratio = [8, 4, 1] if sample in SECTIONS['mouse'] else [8, 2, 1]
            depth = np.array([5., 1., 40.])
            totals[axis, sample] = pd.DataFrame({'A': ratio * depth, 'B': depth})
    for order in (groups, groups.iloc[::-1]):
        row = pair_context(order, totals).iloc[0]
        assert row.shared and row.mouse_later and not row.human_later
    totals['withheld', SAMPLES[0]].loc[2, 'A'] = 500
    assert not pair_context(groups, totals).iloc[0].shared
