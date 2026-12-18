"""Synthetic regression checks for the AKI position-dependent ratio search."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip('anndata')
pytest.importorskip('statsmodels')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis/paper'))
from fig5_aki_alternative_ideas import SPLITS, reversal_score, window_calls
from fig5_aki_ratio_validation import PAIR, marker_proxy, ratio_model, read_dge_genes
import fig5_aki_last_row as row


def test_window_calls_require_replicated_contrast_with_weak_bulk():
    rates = {s: np.array([[0., 0., 0.], [2., 2., 0.]]) for s in row.CTRL}
    rates.update({s:np.array([[.6, .6, 1.], [.6, .6, -1.]]) for s in row.AKI})
    bulk = {s: np.array([0., 2., 0.]) for s in row.CTRL}
    bulk.update({s:np.zeros(3) for s in row.AKI})
    calls = window_calls(rates,bulk,SPLITS[0])
    assert calls['reversal'].tolist() == [True,True,True]
    assert calls['interaction'].tolist() == [True,False,True]
    for split in SPLITS[1:]:
        assert not window_calls(rates,bulk,split)['reversal'].any()
        assert not window_calls(rates,bulk,split)['interaction'].any()
    assert reversal_score(np.array([[[1.],[-1.]],[[.8],[-.6]],[[1.2],[-.8]],[[1.],[-.7]]]))[0] == pytest.approx(.6)


def test_count_ratio_model_recovers_slope_and_heldout_gain():
    rng=np.random.default_rng(5)
    tiles=np.repeat(np.arange(10),50)
    t=rng.random(len(tiles))
    cov=rng.normal(size=(len(t),1))
    total=rng.integers(10,50,size=len(t))
    logit=-1+3*t+.5*cov[:,0]
    count=rng.binomial(total,1/(1+np.exp(-logit)))
    result=ratio_model(np.column_stack([count,total-count]),t,cov,tiles)
    assert result['slope_log2_ratio'] == pytest.approx(3/np.log(2),abs=.4)
    assert result['tile_slope_log2_ratio'] > 3.8
    assert result['heldout_loss_gain'] > .08


def test_dge_without_gene_column_header_and_measured_marker_mask(tmp_path):
    path=tmp_path/'sample.dge.txt.gz'
    with gzip.open(path,'wt') as f:
        f.write('a\tb\tc\nSlc6a13\t1\t2\t3\nSlc6a19\t4\t5\t6\nG1\t7\t8\t9\n')
    meta=pd.DataFrame(index=['a','c'])
    counts=read_dge_genes(path,meta,pd.Index([*PAIR,'G1','G2']))
    assert counts.index.tolist()==['a','c']
    assert counts['Slc6a13'].tolist()==[1,3]
    assert 'G2' not in counts
    proxy,total=marker_proxy(counts.to_numpy(),counts.columns,{'early':['Slc6a19'],'late':['G1']})
    assert np.allclose(total,[11,15])
    assert (proxy>0).all()
    with pytest.raises(ValueError,match='requires all selected genes'):
        marker_proxy(counts.to_numpy(),counts.columns,{'early':['G2'],'late':['G1']})
