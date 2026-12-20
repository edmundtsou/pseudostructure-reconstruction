"""Spatial tile holdout of label-only versus finer axial or depth strata.

Use the same three-bin complexity for the axial and physical-depth models
inside each annotated PT segment. Score held-out Poisson deviance on counts
with library exposure. This is predictive resolution, separate from condition inference.
"""
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd

from common import roots, load_run, CTRL, AKI, HUMAN, PT
from candidate_audit import frozen_candidates
from scipy.special import xlogy
import sys
from common import REPO
sys.path.insert(0,str(REPO/'analysis/paper'))
from fig5_aki_last_row import _radial_boundary_depth


def poisson_deviance(y,mu):
    return 2*np.sum(xlogy(y,y/np.maximum(mu,1e-12))-y+mu,axis=0)


def codes(segment,t,train):
    # Segment labels fixed from the reference. Training-only quantile cuts
    # prevent use of test outcomes and balance bins within the segment.
    result=np.zeros(len(t),int)
    for j,label in enumerate(PT):
        m=segment==label
        cut=np.quantile(t[m&train],[1/3,2/3]) if (m&train).any() else [np.inf,np.inf]
        result[m]=3*j+np.digitize(t[m],cut)
    return result


def predict_rate(y,lib,group,train,test,base):
    pred=np.empty((test.sum(),y.shape[1]))
    for g in np.unique(group[test]):
        fit=train&(group==g)
        # Fall back to the parent segment when a fine bin is sparse.
        if fit.sum()<10:
            fit=train&(base==base[np.flatnonzero(group==g)[0]])
        pred[group[test]==g]=(y[fit].sum(0)+.5)/(lib[fit].sum()+1e3)
    return pred*lib[test,None]


def main():
    _,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    rows=[]
    for kind,secs in [('aki',CTRL+AKI),('hvm',CTRL+HUMAN)]:
        selected=frozen_candidates(out/'stcompare',kind)
        wanted=set(g for v in selected.values() for g in v)
        ps,_,x,genes=load_run(args.results_root,kind,counts=True)
        keep=np.isin(genes,list(wanted))
        target=genes[keep]
        for sec in secs:
            sample=ps['sample'].eq(sec)
            xy_all=ps.loc[sample,['x_um','y_um']].to_numpy(float)
            depth=pd.Series(_radial_boundary_depth(xy_all),index=ps.index[sample])
            m=sample&ps.segment_class.isin(PT)&ps.t.notna()
            df=ps.loc[m]
            xy=df[['x_um','y_um']].to_numpy(float)
            t=df.t.to_numpy()
            dep=depth.reindex(df.index).to_numpy()
            y=x[m.to_numpy()][:,keep].toarray().astype(float)
            lib=np.asarray(x[m.to_numpy()].sum(1)).ravel()
            segment=df.segment_class.to_numpy()
            base=pd.Categorical(segment,categories=PT).codes
            # Each 500 µm tile is held out together, across five folds.
            _,tiles=np.unique(np.floor(xy/500).astype(int),axis=0,return_inverse=True)
            rng=np.random.default_rng(4)
            order=rng.permutation(tiles.max()+1)%5
            fold=order[tiles]
            loss=np.zeros((3,len(target)))
            loss_seg=np.zeros((len(PT),3,len(target)))
            for k in range(5):
                test=fold==k
                train=~test
                if not test.any(): continue
                models=[base,codes(segment,t,train),codes(segment,dep,train)]
                for j,group in enumerate(models):
                    mu=predict_rate(y,lib,group,train,test,base)
                    loss[j]+=poisson_deviance(y[test],mu)
                    for h,label in enumerate(PT):
                        s=segment[test]==label
                        loss_seg[h,j]+=poisson_deviance(y[test][s],mu[s])
            for scope,ls in [('whole',loss),*zip(PT,loss_seg)]:
                rows.append(pd.DataFrame(dict(run=kind,sample=sec,scope=scope,gene=target,
                    label_deviance=ls[0],axis_gain=(ls[0]-ls[1])/np.maximum(ls[0],1e-9),
                    depth_gain=(ls[0]-ls[2])/np.maximum(ls[0],1e-9))))
        del x
    pd.concat(rows,ignore_index=True).to_csv(out/'label_baseline.csv',index=False)


if __name__=='__main__':
    main()
