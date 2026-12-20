"""Relate candidates from axial comparison to local injury-state niches in S2.

Use PT-assigned counts, within-section covariate adjustment and 500 µm tile
centering. Association with local composition is exploratory and descriptive.
"""
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd

from common import roots, load_run, CTRL, AKI, REPO
from crawdad_niche import CELL_TYPES, residualize, poly
from stcompare_axis import corr
import sys
sys.path.insert(0,str(REPO/'analysis/paper'))
from fig5_aki_last_row import _radial_boundary_depth


def main():
    _,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    candidates=pd.read_csv(out/'candidate_summary.csv')
    genes=sorted(set(candidates.loc[(candidates.run=='aki')&candidates.stable&candidates.pt_cell_confirmed,'gene']))
    counts=pd.read_parquet(out/'pt_cell_candidate_counts.parquet')
    local=pd.read_parquet(out/'niche/s2_niche_features.parquet')
    state=pd.read_parquet(out/'niche/s2_states.parquet')
    ps,_,_,_=load_run(args.results_root,'aki')
    rows=[]
    for sec in CTRL+AKI:
        m=ps['sample'].eq(sec)
        depth=pd.Series(_radial_boundary_depth(ps.loc[m,['x_um','y_um']].to_numpy()),index=ps.index[m],name='depth')
        for radius in (60,100):
            block=state[state['sample'].eq(sec)].join(local[local.radius_um.eq(radius)],how='inner')
            block=block.join(depth).join(counts[genes+['library']],how='inner')
            xy=block[['x_um','y_um']].to_numpy()
            _,tile=np.unique(np.floor(xy/500).astype(int),axis=0,return_inverse=True)
            expr=np.log1p(1e4*block[genes].to_numpy()/block.library.to_numpy()[:,None])
            cols=['score',*CELL_TYPES[:-1]]
            f=block[cols].to_numpy()
            cov=np.column_stack([poly(block.t.to_numpy(),5),poly(block.depth.to_numpy(),3),
                                 np.log1p(block.library),np.log1p(block.n_external)])
            # Demean all outcomes and covariates inside the geographic tile
            # before adjustment, so spatially broad gradients cannot drive R.
            joined=np.column_stack([expr,f,cov])
            z=pd.DataFrame(joined).groupby(tile).transform(lambda v:v-v.mean()).to_numpy()
            x=residualize(z[:,:len(genes)],z[:,len(genes)+len(cols):])
            y=residualize(z[:,len(genes):len(genes)+len(cols)],z[:,len(genes)+len(cols):])
            for j,key in enumerate(cols):
                r=corr(x.T,y[:,j])
                rows.append(pd.DataFrame(dict(section=sec,radius_um=radius,gene=genes,feature=key,r=r,n=len(block))))
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(out/'joint_niche_associations.csv',index=False)
    summary=[]
    for (gene,feature,radius),g in d.groupby(['gene','feature','radius_um']):
        r=g.set_index('section').r
        a=r.loc[list(AKI)].to_numpy(); c=r.loc[list(CTRL)].to_numpy()
        if np.all(a>=.1) or np.all(a<=-.1):
            summary.append(dict(gene=gene,feature=feature,radius_um=radius,
                **r.to_dict(),min_aki_abs=np.min(np.abs(a)),max_control_abs=np.max(np.abs(c)),
                excess=np.min(np.abs(a))-np.max(np.abs(c))))
    pd.DataFrame(summary).to_csv(out/'joint_niche_candidates.csv',index=False)


if __name__=='__main__':
    main()
