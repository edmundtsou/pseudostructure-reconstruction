"""Target-withheld COAST stability and public Visium sensitivity for candidates."""
from __future__ import annotations

import argparse
import json
import h5py
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

from common import roots, load_run, rate_profile, reference_quantile, CTRL, AKI, HUMAN, PT
from stcompare_axis import make_scope

PAPER_AKI = ['Gstm1','Cbr1','Psap','Acadl','Nop10','Ech1','Ndufs6','Mpc2',
             'Atp5l','Cox7b','Cox8a','Vamp8','Nceh1','Csad','Acsm2','Slc34a1','Nox4','Gpx1']
HVM_KNOWN=['Dcxr','Miox','Slc5a11','Mme','Slc5a1','Slc5a2','Slc36a2','Slc6a18','Slc34a1','Slc34a3']


def frozen_candidates(out,kind):
    selected={}
    for scope in ['whole','PT-S1','PT-S2','PT-S3']:
        table=pd.read_csv(out/f'{kind}_{scope}_screen.csv')
        mask=table.reversal|table.crossover|table.get('hidden_interaction',False)
        selected[scope]=table.loc[mask,'gene'].tolist()
    known=PAPER_AKI if kind=='aki' else HVM_KNOWN
    whole=pd.read_csv(out/f'{kind}_whole_screen.csv')
    crossover=whole.loc[whole.crossover,'gene'].tolist()
    for scope in selected:
        selected[scope]=sorted(set(selected[scope]+known+crossover))
    return selected


def heldout_audit(results,out):
    tables=[]
    for kind,secs in [('aki',CTRL+AKI),('hvm',CTRL+HUMAN)]:
        candidates=frozen_candidates(out/'stcompare',kind)
        ps,_,x,genes=load_run(results,kind,counts=True)
        library=np.asarray(x.sum(1)).ravel()
        nonmito=np.array([not g.lower().startswith('mt-') for g in genes])
        nonmito_library=np.asarray(x[:,nonmito].sum(1)).ravel()
        a=ad.read_h5ad(results/f'coast_runs/{kind}/02_qc/units_qc.h5ad',backed='r')
        pool=a.var_names[~a.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
        a.file.close()
        # Include a non-mitochondrial library sensitivity on the primary axis.
        for scope,wanted in candidates.items():
            mask=np.isin(genes,wanted)&nonmito
            if mask.any():
                rr=make_scope(ps,x[:,mask],genes[mask],secs,scope,20 if scope=='whole' else 10,nonmito_library)
                if rr is not None:
                    tables.append(rr[0].assign(run=kind,scope=scope,axis='primary_nonmito'))
        folder=results/f'paper_figures/fig3/robustness/{kind}/reruns'
        for seed in range(5):
            perm=np.random.default_rng([4,seed]).permutation(len(pool))
            cut=len(pool)//2
            for half,offered in [('A',perm[:cut]),('B',perm[cut:])]:
                path=folder/f'gene_half_s{seed}_{half}.parquet'
                info=json.loads(path.with_suffix('.json').read_text())
                if (len(pool),len(offered))!=(info['n_pool'],info['n_offered']):
                    raise ValueError(f'Gene pool does not match refit {path.name}')
                values=pd.read_parquet(path).t.reindex(ps.index).where(ps.segment_class.isin(PT))
                axis=reference_quantile(values,ps['sample'].isin(CTRL))
                valid=np.isfinite(axis)&ps.t.notna()
                agreement=pd.Series(axis[valid]).corr(pd.Series(ps.t.to_numpy()[valid]),method='spearman')
                if agreement<.5:
                    print('Skip discordant axis',kind,seed,half,agreement,flush=True)
                    continue
                frame=ps.assign(t=axis)
                included=set(pool[offered])
                for scope,wanted in candidates.items():
                    mask=np.isin(genes,[g for g in wanted if g not in included])&nonmito
                    if not mask.any(): continue
                    rr=make_scope(frame,x[:,mask],genes[mask],secs,scope,20 if scope=='whole' else 10,library)
                    if rr is not None:
                        tables.append(rr[0].assign(run=kind,scope=scope,axis=f'{seed}{half}',axis_agreement=agreement))
        del x
    pd.concat(tables,ignore_index=True).to_csv(out/'target_withheld.csv',index=False)


def read_external(data,section,kind):
    gh=data/'external/gharaie2023_iri_visium'
    if kind=='Gharaie':
        x=sparse.csr_matrix(mmread(gh/f'{section}_matrix.mtx.gz').T)
        names=pd.read_csv(gh/f'{section}_features.tsv.gz',sep='\t',header=None)[1].astype(str).to_numpy()
        bar=pd.read_csv(gh/f'{section}_barcodes.tsv.gz',header=None)[0].astype(str).to_numpy()
        path=gh/f'{section}_tissue_positions_list.csv.gz'
    else:
        with h5py.File(data/'external/cheung2022_iri_visium'/f'{section}_filtered_feature_bc_matrix.h5','r') as f:
            m=f['matrix']
            x=sparse.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:])).T.tocsr()
            bar=m['barcodes'][:].astype(str)
            names=m['features']['name'][:].astype(str)
        path=gh/'GSM7429786_NL1_tissue_positions_list.csv.gz'
    grid=pd.read_csv(path,header=None,names=['barcode','in_tissue','row','col','px_row','px_col']).set_index('barcode')
    coords=pd.MultiIndex.from_frame(grid.loc[bar,['row','col']])
    return x,names,coords


def external_audit(data,results,out):
    wanted=sorted(set(frozen_candidates(out/'stcompare','aki')['whole']+PAPER_AKI))
    pos_genes=pd.read_csv(results/'pt_external_spatial_iri/tables/positional_genes.csv').gene
    # Frozen external position is from the previous independent analysis.
    # Exclude any target used to calculate that position.
    wanted=[g for g in wanted if g not in set(pos_genes)]
    spots=pd.read_csv(results/'pt_external_spatial_iri/tables/spots.csv')
    outputs=[]
    for (kind,section),frame in spots.groupby(['dataset','section']):
        if kind not in ('Gharaie','Cheung'): continue
        x,genes,coord=read_external(data,section,kind)
        meta=frame.set_index(['row','col']).reindex(coord)
        lib=np.asarray(x.sum(1)).ravel()
        present=[g for g in wanted if g in set(genes)]
        gi=[np.flatnonzero(genes==g) for g in present]
        # Gene symbols can be repeated. Aggregate symbol columns before rates.
        mapping=sparse.csr_matrix((np.ones(sum(map(len,gi))),
                                   (np.concatenate(gi),np.repeat(np.arange(len(gi)),list(map(len,gi))))),
                                  shape=(len(genes),len(present)))
        sub=x@mapping
        for cutoff in (.6,.75):
            use=meta['pt rank'].ge(cutoff)&meta.x.notna()
            if use.sum()<40: continue
            for axis in ('x','depth'):
                # Depth is a coarse anatomical comparator; rank within the
                # selected spots so matched bins remain supported.
                t=meta.x if axis=='x' else meta.depth.where(use).rank(pct=True)
                idx=np.where(use&np.isfinite(t),np.clip(np.searchsorted(np.linspace(0,1,9),t,side='right')-1,0,7),-1)
                rate,n,_=rate_profile(sub,idx,8,lib)
                for k in range(8):
                    if n[k]<5: continue
                    outputs.append(pd.DataFrame(dict(dataset=kind,section=section,time=frame.time.iloc[0],
                        condition=frame.condition.iloc[0],pt_rank=cutoff,axis=axis,bin=k,n=n[k],
                        gene=present,cpm=rate[:,k])))
        print('external',kind,section,flush=True)
    pd.concat(outputs,ignore_index=True).to_csv(out/'external_profiles.csv',index=False)


def main():
    data,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=type(data),default=data)
    p.add_argument('--results-root',type=type(results),default=results)
    p.add_argument('--external-only',action='store_true')
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    if not args.external_only:
        heldout_audit(args.results_root,out)
    external_audit(args.data_root,args.results_root,out)


if __name__=='__main__':
    main()
