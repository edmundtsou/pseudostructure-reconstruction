"""Test selected axial expression changes in RNA assigned to PT cells."""
from __future__ import annotations

import argparse
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from common import roots, load_run, CTRL, AKI, PT
from stcompare_axis import make_scope
from candidate_audit import frozen_candidates


def main():
    data,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=type(data),default=data)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    wanted=frozen_candidates(out/'stcompare','aki')
    genes=np.array(sorted(set(g for a in wanted.values() for g in a)))
    ps,_,_,_=load_run(args.results_root,'aki')
    pt=ps.loc[ps.segment_class.isin(PT)&ps.t.notna()].copy()
    path=args.data_root/'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    ct=pd.read_parquet(path/'cell_to_tubule.parquet')
    ct['sample_norm']=ct['sample'].str.replace('_','',regex=False)
    frames=[]; matrices=[]; libraries=[]
    for sec in CTRL+AKI:
        suffix=sec[:4]+'_'+sec[4:] if sec.startswith('Ctrl') else sec[:2]+'_'+sec[2:]
        a=ad.read_h5ad(path/f'{suffix}_filtered.h5ad')
        valid=np.isin(genes,a.var_names)
        loc=pt[pt['sample'].eq(sec)]
        mapping=dict(zip(loc.feature_index,loc.index))
        cells=ct[ct.sample_norm.eq(sec)&ct.in_tubule&
                 ct.cell_type.isin(['PT_S1','PT_S2','PT_S3'])&
                 ct.feature_index.isin(mapping)]
        ix=a.obs_names.get_indexer(cells.cell_uid.str.rsplit('-',n=1).str[0])
        cells,ix=cells.loc[ix>=0],ix[ix>=0]
        raw=a.layers['counts'][ix]
        lib=np.asarray(raw.sum(1)).ravel()
        codes,ids=pd.factorize(cells.feature_index.astype(int),sort=True)
        agg=sparse.csr_matrix((np.ones(len(codes)),(codes,np.arange(len(codes)))),shape=(len(ids),len(codes)))
        lib=np.asarray(agg@lib).ravel()
        x=np.full((len(ids),len(genes)),0.)
        x[:,valid]=(agg@raw[:,a.var_names.get_indexer(genes[valid])]).toarray()
        ids=np.array([mapping[i] for i in ids])
        good=lib>=500
        frames.append(loc.loc[ids[good]])
        matrices.append(sparse.csr_matrix(x[good]))
        libraries.append(lib[good])
        print(sec,'PT-only',good.sum(),flush=True)
        del a
    frame=pd.concat(frames)
    x=sparse.vstack(matrices,format='csr')
    library=np.concatenate(libraries)
    pd.DataFrame(x.toarray(),columns=genes,index=frame.index).assign(library=library).to_parquet(out/'pt_cell_candidate_counts.parquet')
    rows=[]
    for scope,gs in wanted.items():
        keep=np.isin(genes,gs)
        if not keep.any(): continue
        result=make_scope(frame,x[:,keep],genes[keep],CTRL+AKI,scope,20 if scope=='whole' else 10,library)
        if result is not None:
            rows.append(result[0].assign(scope=scope))
    pd.concat(rows,ignore_index=True).to_csv(out/'pt_cell_audit.csv',index=False)


if __name__=='__main__':
    main()
