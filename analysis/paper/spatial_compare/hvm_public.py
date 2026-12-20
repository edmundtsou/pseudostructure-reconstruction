"""Segment-level validation of selected human–mouse candidates in public atlases."""
from __future__ import annotations

import argparse
import anndata as ad
import numpy as np
import pandas as pd
from common import roots


def donor_slopes(a, matrix, symbols, targets, mask, labels, source):
    names=np.asarray(symbols,str)
    matches=[np.flatnonzero(names==g) for g in targets]
    usable=np.array([len(v)==1 for v in matches])
    ix=np.array([v[0] for v in matches if len(v)==1],int)
    rows=[]
    for donor,d in a.obs[mask].groupby('donor_id',observed=True):
        vals=[]
        for label in ['PT-S1','PT-S3']:
            ids=np.sort(a.obs_names.get_indexer(d.index[labels.loc[d.index].eq(label)]))
            if len(ids)<30: break
            sub=matrix[ids,:]
            rate=1e6*np.asarray(sub[:,ix].sum(0)).ravel()/float(sub.sum())
            vals.append(rate)
        if len(vals)!=2: continue
        with np.errstate(divide='ignore',invalid='ignore'):
            fold=np.log2(vals[1]/vals[0])
        rows.append(pd.DataFrame(dict(source=source,donor=str(donor),symbol=np.asarray(targets)[usable],s3_vs_s1=fold)))
    return pd.concat(rows,ignore_index=True)


def main():
    data,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=type(data),default=data)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    summary=pd.read_csv(out/'candidate_summary.csv')
    q=summary.query("run=='hvm' and scope=='whole' and stable").drop_duplicates('gene')
    ortho=pd.read_csv(args.results_root/'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    q=q.merge(ortho[['mouse_symbol','human_symbol']].drop_duplicates(),left_on='gene',right_on='mouse_symbol')
    q=q.drop_duplicates('gene')
    m=q.mouse_symbol.to_numpy(str); h=q.human_symbol.to_numpy(str)
    tpm=pd.read_csv(args.data_root/'external/segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz',
                    sep='\t').groupby('Gene_symbol').sum().reindex(m)
    chen=[]
    for donor in sorted({col.split('_')[0] for col in tpm if '_PTS1_' in col}):
        early=tpm.filter(regex=f'^{donor}_PTS1_').mean(1)
        late=tpm.filter(regex=f'^{donor}_PTS3_').mean(1)
        with np.errstate(divide='ignore',invalid='ignore'):
            chen.append(pd.DataFrame(dict(source='Chen',donor=donor,symbol=m,s3_vs_s1=np.log2(late/early).to_numpy())))
    a=ad.read_h5ad(args.data_root/'external/census_pt_cells/mouse_pt_cells.h5ad')
    mask=a.obs.development_stage.eq('3-6 month-old mature stage')
    labels='PT-S'+a.obs.cell_type.astype(str).str.extract(r'segment (\d)$')[0]
    census=donor_slopes(a,a.X.tocsr(),a.var_names,m,mask,labels,'Census')
    del a
    a=ad.read_h5ad(args.data_root/'external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad',backed='r')
    mask=a.obs.disease.eq('normal')&a.obs.region.eq('C')
    lake=donor_slopes(a,a.raw.X,a.raw.var.feature_name,h,mask,a.obs['subclass.l2'],'Lake')
    a.file.close()
    lake['symbol']=lake.symbol.map(dict(zip(h,m)))
    donor=pd.concat([*chen,census,lake],ignore_index=True)
    donor.to_csv(out/'hvm_external_donor_slopes.csv',index=False)
    rows=[]
    for gene,g in donor.groupby('symbol'):
        if gene not in set(m): continue
        vals=[g.loc[g.source.eq(s),'s3_vs_s1'].replace([np.inf,-np.inf],np.nan).dropna().to_numpy()
              for s in ['Chen','Census','Lake']]
        a,b,c=vals
        direction=np.sign(float(q.loc[q.gene.eq(gene),'late_lfc'].iloc[0]-q.loc[q.gene.eq(gene),'early_lfc'].iloc[0]))
        if min(map(len,vals))<2: continue
        rows.append(dict(gene=gene,n_chen=len(a),n_census=len(b),n_lake=len(c),
            chen_s3_vs_s1=np.median(a),census_s3_vs_s1=np.median(b),lake_s3_vs_s1=np.median(c),
            chen_lake_all_interactions=np.all((c[:,None]-a[None,:])*direction>0),
            census_lake_all_interactions=np.all((c[:,None]-b[None,:])*direction>0)))
    pd.DataFrame(rows).to_csv(out/'hvm_public_segment_validation.csv',index=False)


if __name__=='__main__':
    main()
