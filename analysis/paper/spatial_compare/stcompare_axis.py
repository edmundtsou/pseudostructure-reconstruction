"""Replicate-aware STcompare-style comparison on a common linear COAST grid.

Screen shape and fold-change independently. Within-segment crossovers require
all four cross-group specimen contrasts and are compared with both mixed swaps.
"""
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from common import roots, load_run, rate_profile, CTRL, AKI, HUMAN, PT

MIN_RATE = 2.0  # CPM; avoid binary changes at nearly undetectable abundance


def corr(a,b):
    a = a-a.mean(axis=-1,keepdims=True)
    b = b-b.mean(axis=-1,keepdims=True)
    den = np.linalg.norm(a,axis=-1)*np.linalg.norm(b,axis=-1)
    return np.divide((a*b).sum(axis=-1),den,out=np.full_like(den,np.nan),where=den>1e-12)


def lfc(a,b):
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.log2(np.divide(b,a,out=np.full_like(b,np.nan,dtype=float),where=(a>0)&(b>0)))


def comparisons(profiles, bulk, full_bulk, order):
    x,y,z,w = profiles[list(order)]
    a,b = (x+y)/2,(z+w)/2
    log = np.log2(profiles[list(order)]+MIN_RATE)
    lx,ly,lz,lw = log
    within_a,within_b = corr(lx,ly),corr(lz,lw)
    range_a = np.ptp((lx+ly)/2,axis=1)
    range_b = np.ptp((lz+lw)/2,axis=1)
    cross = np.stack([corr(i,j) for i in (x,y) for j in (z,w)])
    cross_log = np.stack([corr(i,j) for i in (lx,ly) for j in (lz,lw)])
    structure_a = (within_a>=.6)&(range_a>=.5)
    structure_b = (within_b>=.6)&(range_b>=.5)
    detectable = (profiles[list(order)]>=MIN_RATE).mean(axis=-1).min(axis=0)>=.7
    structure_a &= detectable
    structure_b &= detectable
    similar = np.abs(lfc(a,b))<=.5
    valid = ((a>np.quantile(a,.05,axis=1)[:,None])|(b>np.quantile(b,.05,axis=1)[:,None])) & (np.maximum(a,b)>=MIN_RATE)
    sim = np.divide((similar&valid).sum(1),valid.sum(1),out=np.full(len(a),np.nan),where=valid.sum(1)>0)
    ca,cb = bulk[list(order)[:2]],bulk[list(order)[2:]]
    fa,fb = full_bulk[list(order)[:2]],full_bulk[list(order)[2:]]
    bulk_all = np.stack([lfc(i,j) for i in ca for j in cb])
    full_all = np.stack([lfc(i,j) for i in fa for j in fb])
    # Same fold-change direction for both animals/slices and both opposite-group comparisons.
    n_end = max(1,profiles.shape[-1]//3)
    early = profiles[:,:,:n_end].mean(-1)
    late = profiles[:,:,-n_end:].mean(-1)
    first = np.stack([lfc(early[i],early[j]) for i in order[:2] for j in order[2:]])
    last = np.stack([lfc(late[i],late[j]) for i in order[:2] for j in order[2:]])
    min_rate = np.minimum(early.min(0),late.min(0))>=MIN_RATE
    signed = np.where((first.min(0)>=.5)&(last.max(0)<=-.5), 1,
                      np.where((first.max(0)<=-.5)&(last.min(0)>=.5),-1,0))
    interaction=last-first
    interaction_sign=np.where(interaction.min(0)>=1,1,np.where(interaction.max(0)<=-1,-1,0))
    crossover = (signed!=0)&(np.abs(full_all).max(0)<=.5)&min_rate&detectable
    hidden_interaction=(interaction_sign!=0)&(np.abs(full_all).max(0)<=.5)&min_rate&detectable
    return pd.DataFrame(dict(r_linear=corr(a,b),r_log=corr((lx+ly)/2,(lz+lw)/2),
                             min_cross_r=np.min(cross,0),max_cross_r=np.max(cross,0),
                             max_cross_log_r=np.max(cross_log,0),
                             rep_r_a=within_a,rep_r_b=within_b,range_a=range_a,range_b=range_b,
                             structured_a=structure_a,structured_b=structure_b,
                             both_structured=structure_a&structure_b,detectable=detectable,
                             similarity_05=sim,bulk_lfc=lfc(ca.mean(0),cb.mean(0)),
                             full_bulk_lfc=lfc(fa.mean(0),fb.mean(0)),
                             max_abs_full_lfc=np.abs(full_all).max(0),
                             mean_early_lfc=first.mean(0),mean_late_lfc=last.mean(0),
                             min_interaction=np.abs(last-first).min(0),crossover=crossover,
                             crossover_direction=signed,hidden_interaction=hidden_interaction,interaction_direction=interaction_sign,
                             reversal=structure_a&structure_b&(np.max(cross,0)<=-.3)&
                                (np.max(cross_log,0)<=-.3)&(corr(a,b)<=-.5),
                             attenuation=structure_a&(range_b<=range_a*.5),
                             gained=structure_b&(range_a<=range_b*.5)))


def variogram_null(x,y,rng,n_perm=299,grid=None):
    """Rank-remapped Gaussian surrogates on a nonperiodic axial grid.

    For each permutation, select a bandwidth by matching the short-lag
    variogram of the original (standardized) profile. Both null directions are
    evaluated; the larger two-tailed empirical p is reported. Small K limits
    estimation, so this is a diagnostic of spatial association only.
    """
    k = len(x)
    grid = np.arange(k) if grid is None else np.asarray(grid)/np.min(np.diff(grid))
    d = np.abs(grid[:,None]-grid[None,:])
    lag = np.arange(1,max(2,k//4)+1)
    lag_masks = [(d>=j-.1)&(d<=j+.1) for j in lag]
    lag_masks = [m for m in lag_masks if m.any()]
    sigmas = (.1,.5,1.,2.,4.,8.)
    kernels = [np.exp(-.5*(d/s)**2) for s in sigmas]
    kernels = [v/v.sum(1,keepdims=True) for v in kernels]
    def vg(a):
        return np.stack([np.mean((a[..., :, None]-a[..., None, :])[...,m]**2,axis=-1) for m in lag_masks],axis=-1)
    def normalize(a):
        a = a-a.mean(-1,keepdims=True)
        return a/np.maximum(a.std(-1,keepdims=True),1e-12)
    def direction(a,b):
        a = normalize(a)
        target = vg(a)
        perm = a[np.argsort(rng.random((n_perm,k)),axis=1)]
        values = np.sort(a)
        best = np.full(n_perm,np.inf)
        selected = np.zeros_like(perm)
        for kernel in kernels:
            smooth = perm@kernel.T
            rank = np.argsort(np.argsort(smooth,axis=1),axis=1)
            remapped = values[rank]
            error = ((vg(remapped)-target)**2).mean(1)
            choose = error<best
            selected[choose] = remapped[choose]
            best[choose] = error[choose]
        observed = abs(float(corr(a,b)))
        rr = np.abs(corr(selected,b))
        return (1+np.sum(rr>=observed-1e-12))/(n_perm+1),float(np.median(best))
    px,ex = direction(x,y)
    py,ey = direction(y,x)
    return max(px,py),max(ex,ey)


def make_scope(ps,x,genes,samples,scope,k,library=None):
    pt = ps.segment_class.isin(PT)&ps.t.notna()
    in_label = pt if scope=='whole' else pt&ps.segment_class.eq(scope)
    if scope=='whole':
        lo,hi=.1,.9
    else:
        qs = [np.quantile(ps.loc[in_label&ps['sample'].eq(s),'t'],[.1,.9]) for s in samples]
        lo,hi = max(v[0] for v in qs),min(v[1] for v in qs)
    if hi<=lo:
        return
    rates,bulk,full,cov = [],[],[],[]
    for s in samples:
        sec = in_label&ps['sample'].eq(s)
        selected = sec&ps.t.between(lo,hi)
        group = np.where(selected,np.clip(np.searchsorted(np.linspace(lo,hi,k+1),ps.t,side='right')-1,0,k-1),-1)
        r,n,_ = rate_profile(x,group,k,library)
        rates.append(r)
        cov.append(n)
        bulk.append(rate_profile(x,np.where(selected,0,-1),1,library)[0][:,0])
        # Include all units with this label, including units outside common support.
        full.append(rate_profile(x,np.where(sec,0,-1),1,library)[0][:,0])
    cov=np.stack(cov)
    keep=cov.min(0)>=10
    print(scope,'bounds',round(lo,3),round(hi,3),'coverage',cov.tolist(),'shared',keep.sum(),flush=True)
    if keep.sum()<max(5,k//2):
        return
    rates=np.stack(rates)[:,:,keep]
    bulk=np.stack(bulk)
    full=np.stack(full)
    core=comparisons(rates,bulk,full,[0,1,2,3])
    core.insert(0,'gene',genes)
    for i,order in enumerate(([0,2,1,3],[0,3,1,2]),1):
        swap=comparisons(rates,bulk,full,order)
        for metric in ('crossover','hidden_interaction','reversal','attenuation','gained'):
            core[f'swap{i}_{metric}']=swap[metric]
    grid=(np.linspace(lo,hi,k+1)[:-1]+np.linspace(lo,hi,k+1)[1:])/2
    grid=grid[keep]
    return core,rates,grid,cov


def main():
    _,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=type(results),default=results)
    p.add_argument('--permutations',type=int,default=299)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration/stcompare'
    out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(17)
    for kind,samples in [('aki',CTRL+AKI),('hvm',CTRL+HUMAN)]:
        ps,_,x,genes=load_run(args.results_root,kind,counts=True)
        # Only shared detected genes; all four samples must independently
        # have support in the comparisons below.
        for scope,k in [('whole',20),('PT-S1',10),('PT-S2',10),('PT-S3',10)]:
            result=make_scope(ps,x,genes,samples,scope,k)
            if result is None: continue
            df,rates,grid,cov=result
            name=f'{kind}_{scope}'
            # Apply profile null to every both-structured gene, rather than
            # selecting on observed cross-group correlation; BH within scope.
            df['p_spatial']=np.nan
            df['variogram_error']=np.nan
            a,b=rates[:2].mean(0),rates[2:].mean(0)
            for j in np.flatnonzero(df.both_structured) if args.permutations else []:
                df.loc[j,['p_spatial','variogram_error']]=variogram_null(a[j],b[j],rng,args.permutations,grid)
            mask=df.p_spatial.notna()
            df['q_spatial']=np.nan
            if mask.any():
                df.loc[mask,'q_spatial']=false_discovery_control(df.loc[mask,'p_spatial'].to_numpy())
            df.to_csv(out/f'{name}_screen.csv',index=False)
            np.savez_compressed(out/f'{name}_profiles.npz',genes=genes,profiles=rates,grid=grid,
                                samples=samples,coverage=cov)
            print(name,'n both structured',df.both_structured.sum(),dict((m,int(df[m].sum())) for m in
                ['crossover','swap1_crossover','swap2_crossover','hidden_interaction','swap1_hidden_interaction','swap2_hidden_interaction','reversal','swap1_reversal','swap2_reversal','attenuation','gained']),flush=True)
        del x


if __name__=='__main__':
    main()
