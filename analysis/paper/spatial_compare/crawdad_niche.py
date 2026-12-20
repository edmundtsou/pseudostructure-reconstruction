"""COAST-conditioned injury-state neighborhood tests on PT-assigned cell RNA.

External cell types remain fixed. State labels are exchanged inside tissue
tiles and matched axial-position/depth bins; inference is within section.
"""
from __future__ import annotations

import argparse
import sys
import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import binom, spearmanr
from sklearn.linear_model import Ridge

from common import REPO, roots, load_run, CTRL, AKI, PT
from crawdad import fixed_reference_union

sys.path.insert(0,str(REPO/'analysis/paper'))
from fig5_aki_last_row import _radial_boundary_depth

PROGRAMMES = {
    'Fibrinogen':['Fga','Fgb','Fgg'], 'Spp1':['Spp1'], 'Acute_phase':['Lrg1','C3'],
    'Proliferation':['Mki67','Top2a','Pcna'], 'KIM1':['Havcr1'],
    'Dediff':['Krt8','Krt20','Anxa2','Anxa3'], 'Arrest':['Cdkn1a'],
    'FAO':['Acox1','Cpt1a','Acadl','Acadm','Hadha','Hadhb','Ehhadh','Ppara','Slc27a2'],
    'E2F':['Rrm2','Uhrf1','Top2a','Mki67','Pcna','Mcm2','Mcm3','Mcm5','Mcm6','Birc5','Cdk1','Tyms'],
}
MAC=['Cd68','C1qa','C1qb','Lyz2','Adgre1','Csf1r']
FIB=['Col1a1','Col1a2','Col3a1','Acta2','Pdgfrb']
CELL_TYPES=['Myofib_2p','Macro_2p','VascSMC','Plvap_EC','Other_out']


def residualize(y, cov):
    a=np.column_stack([np.ones(len(cov)),cov])
    return y-a@np.linalg.lstsq(a,y,rcond=None)[0]


def standardize(x):
    return (x-x.mean(0))/np.maximum(x.std(0),1e-8)


def poly(x,degree):
    z=standardize(x)
    return np.column_stack([z**k for k in range(1,degree+1)])


def prepare(data_root,results):
    ps,_,_,_=load_run(results,'aki')
    b2=data_root/'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    ct=pd.read_parquet(b2/'cell_to_tubule.parquet')
    ct['sample_norm']=ct['sample'].str.replace('_','',regex=False)
    needs=sorted(set(g for l in PROGRAMMES.values() for g in l)|set(MAC)|set(FIB))
    frames={}
    outside={}
    for sec in CTRL+AKI:
        suffix=sec[:4]+'_'+sec[4:] if sec.startswith('Ctrl') else sec[:2]+'_'+sec[2:]
        a=ad.read_h5ad(b2/f'{suffix}_filtered.h5ad')
        available=[g for g in needs if g in a.var_names]
        if not set(needs)<=set(available):
            raise ValueError(f'{sec}: missing programme genes {set(needs)-set(available)}')
        genes={g:i for i,g in enumerate(available)}
        sec_ps=ps[ps['sample'].eq(sec)].copy()
        sec_ps['depth']=_radial_boundary_depth(sec_ps[['x_um','y_um']].to_numpy(float))
        pt=sec_ps[sec_ps.segment_class.isin(PT)&sec_ps.t.notna()].copy()
        f_to_uid=dict(zip(pt.feature_index,pt.index))
        cx=ct[(ct.sample_norm.eq(sec))&ct.in_tubule&ct.cell_type.isin(['PT_S1','PT_S2','PT_S3'])]
        cx=cx[cx.feature_index.astype(int).isin(f_to_uid)]
        idx=a.obs_names.get_indexer(cx.cell_uid.str.rsplit('-',n=1).str[0])
        cx,idx=cx.loc[idx>=0],idx[idx>=0]
        mat=a.layers['counts'][idx]
        lib=np.asarray(mat.sum(1)).ravel()
        raw=mat[:,a.var_names.get_indexer(available)].toarray()
        df=pd.DataFrame(raw,columns=available).assign(feature_index=cx.feature_index.astype(int).to_numpy(),lib=lib)
        pooled=df.groupby('feature_index').sum()
        pooled=pooled[pooled.lib>=500]
        expr=np.log2(1+pooled[available].div(pooled.lib,axis=0)*1e4)
        expr.index=[f_to_uid[f] for f in expr.index]
        pt=pt.loc[expr.index].copy()
        pt['lib']=pooled.lib.to_numpy()
        scores=np.column_stack([expr[gs].mean(1) for gs in PROGRAMMES.values()])
        Z=np.empty_like(scores)
        for seg in PT:
            m=pt.segment_class.eq(seg).to_numpy()
            cov=np.column_stack([np.log1p(pt.lib.to_numpy()[m]),poly(pt.t.to_numpy()[m],5),poly(pt.depth.to_numpy()[m],3)])
            Z[m]=standardize(residualize(scores[m],cov))
        frames[sec]=(pt,Z)
        # Include the whole observed outside-tubule population as denominator.
        out=ct[ct.sample_norm.eq(sec)&~ct.in_tubule&~ct.cell_type.isin(['PT_S1','PT_S2','PT_S3'])]
        ix=a.obs_names.get_indexer(out.cell_uid.str.rsplit('-',n=1).str[0])
        out,ix=out.loc[ix>=0],ix[ix>=0]
        raw=a.layers['counts'][ix][:,a.var_names.get_indexer(available)].toarray()
        mac=(raw[:,[genes[g] for g in MAC]]>0).sum(1)>=2
        fib=(raw[:,[genes[g] for g in FIB]]>0).sum(1)>=2
        label=np.select([fib,mac,out.cell_type.eq('Vascular_SMC'),
                         out.cell_type.eq('Plvap_positive_capillary_endothelium')],
                        CELL_TYPES[:4],default='Other_out')
        xy=out[['nucleus_x_fullres_px','nucleus_y_fullres_px']].to_numpy(float)*np.median(pt.mpp)
        outside[sec]=(xy,label)
        print(sec,'PT-cell RNA tubules',len(pt),'outside cells',len(out),flush=True)
        del a
    vectors={}
    for sec in AKI:
        pt,Z=frames[sec]
        _,_,v=np.linalg.svd(Z[pt.segment_class.eq('PT-S2')],full_matrices=False)
        v=v[0]
        vectors[sec]=v*np.sign(v[list(PROGRAMMES).index('Dediff')])
    return frames,outside,vectors


def strata_ids(xy,t,depth,tile,offset=0.,condition=True):
    loc=np.floor(xy/tile+offset).astype(int)
    if condition:
        positions=np.floor(t/.08).astype(int)
        dz=np.floor(depth/200).astype(int)
        loc=np.column_stack([loc,positions,dz])
    return np.unique(loc,axis=0,return_inverse=True)[1]


def contrast_permutation(features, state, groups, rng, n_perm):
    """Shuffle the state assignment only; keep external geography fixed."""
    high=(state==2); low=(state==0)
    obs=features[high].mean(0)-features[low].mean(0)
    high_sum=np.zeros((n_perm,features.shape[1]))
    low_sum=np.zeros_like(high_sum)
    movable=0
    for group in np.unique(groups):
        ix=np.flatnonzero(groups==group)
        perm=state[ix][np.argsort(rng.random((n_perm,len(ix))),axis=1)]
        high_sum+=(perm==2)@features[ix]
        low_sum+=(perm==0)@features[ix]
        if len(np.unique(state[ix]))>1:
            movable+=len(ix)
    null=high_sum/high.sum()-low_sum/low.sum()
    center=null.mean(0)
    sd=null.std(0,ddof=1)
    z=np.divide(obs-center,sd,out=np.zeros_like(obs),where=sd>1e-12)
    p=(1+(np.abs(null-center)>=np.abs(obs-center)).sum(0))/(n_perm+1)
    return obs,center,z,p,movable/len(state)


def main():
    data,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=type(data),default=data)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration/niche'
    out.mkdir(parents=True,exist_ok=True)
    frames,outside,vectors=prepare(args.data_root,args.results_root)
    pd.DataFrame(vectors,index=list(PROGRAMMES)).to_csv(out/'loadings.csv')
    print('Loading agreement',np.corrcoef(*vectors.values())[0,1],flush=True)
    rng=np.random.default_rng(22)
    stats=[]; local=[]; state_trends=[]; models={}; states=[]; features=[]
    for sec,(pt,Z) in frames.items():
        v=vectors[AKI[1]] if sec==AKI[0] else vectors[AKI[0]] if sec==AKI[1] else np.mean(list(vectors.values()),axis=0)
        pt=pt.assign(score=Z@v)
        for seg in PT:
            sub=pt.loc[pt.segment_class.eq(seg)].copy()
            if len(sub)<60: continue
            score=sub.score.to_numpy()
            state=np.digitize(score,np.quantile(score,[1/3,2/3]))
            xy=sub[['x_um','y_um']].to_numpy(float)
            t=sub.t.to_numpy(); depth=sub.depth.to_numpy()
            state_names=np.array(['Secretory','Mid','DediffCyc'])[state]
            ox,ol=outside[sec]
            tree=cKDTree(ox)
            cov=np.column_stack([poly(t,3),poly(depth,3),np.log1p(sub.lib)])
            for radius in (30,60,100,150):
                nbr=tree.query_ball_point(xy,radius)
                counts=np.array([[np.count_nonzero(ol[ix]==q) for q in CELL_TYPES] for ix in nbr])
                total=counts.sum(1)
                # A fraction is undefined when no external cell was observed.
                ok=total>=3
                if ok.sum()<60: continue
                f=counts[ok]/total[ok,None]
                cov_o=cov[ok]
                resid_f=residualize(f,cov_o)
                st=state[ok]
                # Raw fraction contrasts remain interpretable in percentage points.
                for tile in (250,500,1000,1500):
                    for conditional in (False,True):
                        groups=strata_ids(xy[ok],t[ok],depth[ok],tile,condition=conditional)
                        obs,center,z,pval,movable=contrast_permutation(f,st,groups,rng,199)
                        for j,q in enumerate(CELL_TYPES):
                            stats.append(dict(section=sec,segment=seg,radius_um=radius,tile_um=tile,
                                              conditional=conditional,cell_type=q,n=ok.sum(),movable_fraction=movable,
                                              high_minus_low=obs[j],null_mean=center[j],
                                              excess=obs[j]-center[j],Z=z[j],p=pval[j]))
                # Original CRAWDAD local subsetting: enrichments vs section
                # population. Assess score differences independently in each
                # section after covariate and geographic tile centering.
                tgroup=strata_ids(xy[ok],t[ok],depth[ok],500,condition=True)
                for j,q in enumerate(CELL_TYPES[:-1]):
                    near=binom.sf(counts[ok,j]-1,total[ok],np.mean(ol==q))<.05
                    if near.sum()<10 or (~near).sum()<10: continue
                    feat=near.astype(float)[:,None]
                    obs,center,z,pval,movable=contrast_permutation(feat,st,tgroup,rng,199)
                    local.append(dict(section=sec,segment=seg,radius_um=radius,cell_type=q,n=ok.sum(),
                                      n_near=near.sum(),mean_score_near=score[ok][near].mean(),
                                      mean_score_other=score[ok][~near].mean(),
                                      high_minus_low_fraction=obs[0],conditional_excess=obs[0]-center[0],
                                      Z=z[0],p=pval[0],movable=movable))
                if seg=='PT-S2' and radius in (60,100):
                    frame=pd.DataFrame(f,columns=CELL_TYPES,index=sub.index[ok])
                    frame['n_external']=total[ok]
                    frame['radius_um']=radius
                    features.append(frame)
                if seg=='PT-S2' and radius==100:
                    models[sec]=(resid_f,score[ok])
            if seg=='PT-S2':
                for radius in (60,100,150):
                    pairs=[('Secretory','DediffCyc'),('DediffCyc','Secretory'),
                           ('Secretory','Secretory'),('DediffCyc','DediffCyc')]
                    for tile in (250,500,1000,1500):
                        post=strata_ids(xy,t,depth,1e9,condition=True)
                        for conditional in (False,True):
                            f=fixed_reference_union(xy,state_names,pairs,radius,tile,
                                                    offsets=(0.,.2,.4,.6,.8),n_draws=12,
                                                    strata=post if conditional else None)
                            state_trends.append(f.assign(section=sec,conditional=conditional))
                states.append(sub[['sample','segment_class','t','x_um','y_um','score']].assign(state=state_names))
        print('finished',sec,flush=True)
    pd.DataFrame(stats).to_csv(out/'conditional_microenvironment.csv',index=False)
    pd.DataFrame(local).to_csv(out/'local_subsets.csv',index=False)
    pd.concat(state_trends,ignore_index=True).to_csv(out/'state_trends.csv',index=False)
    pd.concat(states).to_parquet(out/'s2_states.parquet')
    pd.concat(features).to_parquet(out/'s2_niche_features.parquet')
    # Cross-section prediction from covariate-adjusted niche composition alone.
    rows=[]
    for train in AKI:
        x,y=models[train]
        m=Ridge(alpha=1.).fit(x,y)
        for test,(xx,yy) in models.items():
            if test==train: continue
            pred=m.predict(xx)
            rows.append(dict(train=train,test=test,rho=spearmanr(pred,yy).statistic,
                             r=np.corrcoef(pred,yy)[0,1],n=len(yy)))
    pd.DataFrame(rows).to_csv(out/'cross_aki_prediction.csv',index=False)


if __name__=='__main__':
    main()
