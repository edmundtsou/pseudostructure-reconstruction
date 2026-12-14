"""Fibroblast-neighbour -> PT injury association: unadjusted, tubule label, COAST position (full and held-out-gene axes)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import re, numpy as np, pandas as pd, anndata as ad, statsmodels.formula.api as smf
from scipy import sparse
INJ=['Havcr1','Krt20','Krt8','Clu','Spp1','Lcn2','Cd44','Vcam1','Sox9','Hmox1','Tnfrsf12a']
df=pd.read_parquet(OUT+'cells.parquet')
qc=ad.read_h5ad(RES+'coast_runs/aki/02_qc/units_qc.h5ad',backed='r')
src=open(R+'analysis/paper/fig3_robustness.py').read(); EXC=re.search(r"EXCLUDE_COL\s*=\s*'([^']+)'",src).group(1)
pool=qc.var_names[~qc.var[EXC].to_numpy(bool)]
print('injury genes in axis pool:',[g for g in INJ if g in pool])
axes={'full':None}
for sd in range(5):
    perm=np.random.default_rng([4,sd]).permutation(len(pool)); cut=len(pool)//2
    for h,ix in (('A',perm[:cut]),('B',perm[cut:])): axes[f'{sd}{h}']=(set(pool[ix]),pd.read_parquet(RR+f'gene_half_s{sd}_{h}.parquet').t)
L={}
for s in ['Ctrl_1A2','Ctrl_1A4']:
    sn=s.replace('_',''); x=df[df['sample']==sn]
    a=ad.read_h5ad(D+f'{s}_filtered.h5ad',backed='r'); sub=a[a.obs_names.get_indexer(x.cell_uid.str.rsplit('-',n=1).str[0])].to_memory()
    Xc=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(Xc.sum(1)).ravel()
    L[sn]=pd.DataFrame(np.log1p(Xc[:,[sub.var_names.get_loc(g) for g in INJ]].toarray()/tot[:,None]*1e4),columns=INJ,index=x.index)
rows=[]
for sn in L:
    x0=df[df['sample']==sn].copy(); v=np.log1p(x0.n_fibroblast); x0['zf']=(v-v.mean())/v.std(); g=pd.factorize(x0.unit)[0]
    for name,ax in axes.items():
        x=x0.copy()
        if ax is None: genes=INJ; x['tt']=x.pseudospace.rank(pct=True)
        else:
            genes=[k for k in INJ if k not in ax[0]]; t=ax[1]; x['tt']=x.unit.map(t)
            if x.tt.isna().any(): x=x[x.tt.notna()]; x['tt']=x.tt.rank(pct=True)
            else: x['tt']=x.tt.rank(pct=True)
        y=L[sn].loc[x.index,genes].mean(1); x['inj']=(y-y.mean())/y.std(); gg=pd.factorize(x.unit)[0]
        if len(genes)<3: continue
        for cn,f in {'none':'','tubule label':'+C(segment_class)','COAST position':'+bs(tt,df=6)'}.items():
            fit=smf.ols(f'inj~zf+loglib{f}',x).fit(cov_type='cluster',cov_kwds={'groups':gg})
            rows.append(dict(sample=sn,axis=name,ngenes=len(genes),cov=cn,beta=fit.params.zf,t=fit.tvalues.zf))
R_=pd.DataFrame(rows); R_.to_csv(OUT+'example_fib_injury.csv',index=False)
pd.set_option('display.width',200)
print(R_[R_.axis=='full'].round(3).to_string(index=False))
print(R_[R_.axis!='full'].groupby(['sample','cov']).t.describe().round(2))
