import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import numpy as np, pandas as pd, anndata as ad
from scipy import sparse
from scipy.spatial import cKDTree
df=pd.read_parquet(OUT+'cells.parquet')
SETS={'boundary':['Cyp4a14','Pigr','Hpd'],'transporters':['Slco1a1','Cyp2e1','Ugt2b37'],'prolif':None,'injury':None,'acute':None,'loglib':None}
def moran(xy,r,k=10):
    _,j=cKDTree(xy).query(xy,k+1); z=r-r.mean(); return (z[:,None]*z[j[:,1:]]).mean()/(z**2).mean()
def lab(l,y): s=pd.Series(y); return (s-s.groupby(np.asarray(l)).transform('mean')).to_numpy()
def bins(x,y,n):
    e=np.quantile(x,np.linspace(0,1,n+1)); b=np.clip(np.digitize(x,e[1:-1]),0,n-1); return y-np.array([y[b==i].mean() for i in range(n)])[b]
rng=np.random.default_rng(0); rows=[]
for s,sn in [('Ctrl_1A2','Ctrl1A2'),('Ctrl_1A4','Ctrl1A4'),('IR_2A2','IR2A2'),('IR_2A4','IR2A4')]:
    x=df[df['sample']==sn].reset_index(drop=True); xy=x[['x_um','y_um']].to_numpy(); xq=x.pseudospace.rank(pct=True).to_numpy()
    a=ad.read_h5ad(D+f'{s}_filtered.h5ad',backed='r'); sub=a[a.obs_names.get_indexer(x.cell_uid.str.rsplit('-',n=1).str[0])].to_memory()
    Xc=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(Xc.sum(1)).ravel()
    for n,gs in SETS.items():
        if gs: y=np.log1p(Xc[:,[sub.var_names.get_loc(g) for g in gs]].toarray()/tot[:,None]*1e4).mean(1)
        else: y=x[n].to_numpy(float)
        xs=xq.copy()
        for l,ix in x.groupby('segment_class').indices.items(): xs[ix]=rng.permutation(xs[ix])
        rows.append(dict(sample=sn,set=n,raw=moran(xy,y),cell_type3=moran(xy,lab(x.cell_type,y)),tubule_label3=moran(xy,lab(x.segment_class,y)),
          fine_clusters=moran(xy,lab(x.leiden_harmony,y)),coast3=moran(xy,bins(xq,y,3)),coast20=moran(xy,bins(xq,y,20)),shuf20=moran(xy,bins(xs,y,20)),
          coast20_plus_cell=moran(xy,lab(x.cell_type,bins(xq,y,20)))))
    print(sn,flush=True)
print(df.groupby('sample').leiden_harmony.nunique())
