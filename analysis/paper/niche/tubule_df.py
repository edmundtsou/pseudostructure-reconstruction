import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import sys, numpy as np, pandas as pd, anndata as ad
from scipy.spatial import cKDTree
qc=ad.read_h5ad(RES+'coast_runs/aki/02_qc/units_qc.h5ad'); ps=pd.read_parquet(RES+'coast_runs/aki/04_pseudospace/pseudospace.parquet')
pt=ps[ps.coarse_class=='PT'].copy(); pt['xq']=fs.quantile_axis(pt.pseudospace.to_numpy(float),pt['sample'].isin(['Ctrl1A2','Ctrl1A4']).to_numpy())
o=qc.obs.loc[pt.index]; pt['x']=o.centroid_x.to_numpy(float); pt['y']=o.centroid_y.to_numpy(float)
X=qc[pt.index].layers['counts']; lib=np.asarray(X.sum(1)).ravel()
SETS={'boundary(Cyp4a14,Pigr,Hpd)':['Cyp4a14','Pigr','Hpd'],'transporters(Slco1a1,Cyp2e1,Ugt2b37)':['Slco1a1','Cyp2e1','Ugt2b37'],
 'prolif':['Mki67','Top2a','Pcna','Cdk1','Ccnb1','Ccnb2','Ube2c','Birc5','Mcm2','Mcm6','Rrm2','Aurkb'],
 'acute':['Fga','Fgb','Fgg','Serpina1a','Serpina1d','Serpina1f','Serpina10','Lrg1','C3','Apoa4'],'loglib':None}
def moran(xy,r,k=6):
    _,j=cKDTree(xy).query(xy,k+1); z=r-r.mean(); return (z[:,None]*z[j[:,1:]]).mean()/(z**2).mean()
def bins(x,y,n):
    e=np.quantile(x,np.linspace(0,1,n+1)); b=np.clip(np.digitize(x,e[1:-1]),0,n-1)
    return y-np.array([y[b==i].mean() for i in range(n)])[b]
def poly(x,y,d):
    A=np.vander(x,d+1); return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
def lab(l,y):
    s=pd.Series(y); return (s-s.groupby(l.values).transform('mean')).to_numpy()
rows=[]
for s in ['Ctrl1A2','Ctrl1A4','IR2A2','IR2A4']:
    k=(pt['sample']==s).to_numpy(); sub=pt[k]; xy=sub[['x','y']].to_numpy(); xq=sub.xq.to_numpy()
    for n,gs in SETS.items():
        if gs is None: y=np.log(lib[k])
        else:
            gi=[qc.var_names.get_loc(g) for g in gs if g in qc.var_names]
            y=np.log1p(X[k][:,gi].toarray()/lib[k,None]*1e4).mean(1)
        rows.append(dict(sample=s,set=n,ngenes=0 if gs is None else len(gi),raw=moran(xy,y),labels3=moran(xy,lab(sub.segment_class.reset_index(drop=True),y)),
            bins3=moran(xy,bins(xq,y,3)),poly2=moran(xy,poly(xq,y,2)),bins6=moran(xy,bins(xq,y,6)),bins20=moran(xy,bins(xq,y,20))))
pd.set_option('display.width',250); print(pd.DataFrame(rows).round(3).to_string(index=False))
