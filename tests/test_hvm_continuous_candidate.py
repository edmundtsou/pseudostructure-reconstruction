"""Synthetic checks for the HVM discrete and continuous comparison."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip('anndata')
pytest.importorskip('statsmodels')
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis/paper'))
from fig5_hvm_discrete_audit_figure import candidates, opposite
from fig5_hvm_inositol_audit import SAMPLES, same_s2_mask
from fig5_hvm_ratio_screen import screen


def test_discrete_direction_does_not_imply_continuous_signal():
    targets = ['replicated', 'fails_withheld', 'no_gain']
    contrasts = pd.DataFrame(np.tile([-1, -1, 1, 1], (3, 1)), index=targets, columns=SAMPLES)
    assert opposite(contrasts, .5).all()
    rows = []
    for axis in ('reference', 'withheld'):
        for gene in targets:
            for sample, value in zip(SAMPLES, [-.2, -.2, .2, .2]):
                if axis == 'withheld' and gene == 'fails_withheld':
                    value = -value
                gain = -.1 if gene == 'no_gain' and sample == SAMPLES[-1] else .1
                rows.append(dict(axis=axis, subset='S2', target=gene, sample=sample,
                                 conditional_rho=value, heldout_sse_gain=gain))
    assert candidates(pd.DataFrame(rows), targets, 'S2', .05).tolist() == [True, False, False]


def test_hidden_interaction_requires_small_bulk_and_each_cross_contrast(tmp_path):
    # First target has opposite slopes despite an identical bulk rate. The
    # second target has a conspicuous bulk difference and the third is ineligible.
    rates = {s: np.array([[1., 1., 1.], [-1., -1., -1.]]) for s in SAMPLES[:2]}
    rates.update({s: np.array([[-1., -1., -1.], [1., 1., 1.]]) for s in SAMPLES[2:]})
    bulk = {s: np.array([0., 0., 0.]) for s in SAMPLES[:2]}
    bulk.update({s: np.array([0., 2., 0.]) for s in SAMPLES[2:]})
    table = screen(rates, bulk, ['hidden', 'bulk', 'rare'], np.array([True, True, False]), tmp_path/'screen.csv')
    assert table.hidden_interaction.tolist() == [True, False, False]
    assert table.interaction_score.tolist() == [4., 4., 4.]


def test_same_s2_requires_both_axes_and_labels():
    p = pd.DataFrame({'segment_class':['PT-S2','PT-S2','PT-S1','PT-S2','PT-S2'],
                      'blind_label':['PT-S2','PT-S1','PT-S2','PT-S2','PT-S2'],
                      'reference':[.38,.50,.50,.37,.50], 'withheld':[.64,.50,.50,.50,.65]})
    assert same_s2_mask(p).tolist() == [True, False, False, False, False]
