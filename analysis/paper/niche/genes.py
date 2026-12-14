import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import numpy as np, pandas as pd, anndata as ad, statsmodels.formula.api as smf
from scipy import sparse
INJ=['Havcr1','Krt20','Krt8','Clu','Spp1','Lcn2','Cd44','Vcam1','Sox9','Hmox1','Tnfrsf12a']
df=pd.read_parquet(OUT+'cells.parquet'); out=[]
for s in ['Ctrl_1A2','Ctrl_1A4']:
    sn=s.replace('_',''); x=df[df['sample']==sn].copy(); x['tt']=x.pseudospace.rank(pct=True); x['b']=(x.tt*10).astype(int).clip(0,9)
    a=ad.read_h5ad(D+f'{s}_filtered.h5ad',backed='r'); sub=a[a.obs_names.get_indexer(x.cell_uid.str.rsplit('-',n=1).str[0])].to_memory()
    Xc=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(Xc.sum(1)).ravel()
    G=pd.DataFrame(np.log1p(Xc[:,[sub.var_names.get_loc(g) for g in INJ]].toarray()/tot[:,None]*1e4),columns=INJ,index=x.index)
    print(sn); print(G.groupby(x.b).mean().T.round(3).to_string())
    v=np.log1p(x.n_fibroblast); x['zf']=(v-v.mean())/v.std(); gg=pd.factorize(x.unit)[0]
    for g in INJ:
        x['y']=(G[g]-G[g].mean())/G[g].std()
        r={cn:smf.ols(f'y~zf+loglib{f}',x).fit(cov_type='cluster',cov_kwds={'groups':gg}).tvalues.zf for cn,f in {'none':'','label':'+C(segment_class)','coast':'+bs(tt,df=6)'}.items()}
        out.append(dict(sample=sn,gene=g,**r))
print(pd.DataFrame(out).round(2).to_string(index=False))
