"""Systematic niche screen in healthy PT: every PT-expressed gene x every neighbour cell type (count within 50 um),
adjusted for tubule label, label + COAST position (held-out-gene axis), or label + shuffled-within-label position."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import re, numpy as np, pandas as pd, anndata as ad, patsy
from scipy import sparse, stats
from scipy.spatial import cKDTree
qc=ad.read_h5ad(RES+'coast_runs/aki/02_qc/units_qc.h5ad',backed='r')
src=open(R+'analysis/paper/fig3_robustness.py').read(); EXC=re.search(r"EXCLUDE_COL\s*=\s*'([^']+)'",src).group(1)
pool=qc.var_names[~qc.var[EXC].to_numpy(bool)]
perm=np.random.default_rng([4,0]).permutation(len(pool)); cut=len(pool)//2
inA=set(pool[perm[:cut]]); inB=set(pool[perm[cut:]])          # genes offered to axis A / axis B
AX={'A':pd.read_parquet(RR+'gene_half_s0_A.parquet').t,'B':pd.read_parquet(RR+'gene_half_s0_B.parquet').t}
meta=pd.read_parquet(D+'cell_metadata.parquet',columns=['cell_uid','sample','cell_type','x_um','y_um']).astype({'sample':str,'cell_type':str})
NB=[c for c in sorted(meta.cell_type.unique()) if not c.startswith('PT_')]
cells=pd.read_parquet(OUT+'cells.parquet'); rng=np.random.default_rng(0); rows=[]
for raw in ['Ctrl_1A2','Ctrl_1A4']:
    sn=raw.replace('_',''); x=cells[cells['sample']==sn].reset_index(drop=True)
    ms=meta[meta['sample']==raw]; tree=cKDTree(ms[['x_um','y_um']].to_numpy()); ct=ms.cell_type.to_numpy()
    nb=tree.query_ball_point(x[['x_um','y_um']].to_numpy(),r=50)
    N={k:np.array([(ct[i]==k).sum() for i in nb]) for k in NB}
    a=ad.read_h5ad(D+f'{raw}_filtered.h5ad',backed='r'); sub=a[a.obs_names.get_indexer(x.cell_uid.str.rsplit('-',n=1).str[0])].to_memory()
    Xc=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(Xc.sum(1)).ravel()
    det=np.asarray((Xc>0).mean(0)).ravel(); keep=np.flatnonzero(det>=0.05); genes=sub.var_names[keep]
    Y=np.log1p(Xc[:,keep].toarray()/tot[:,None]*1e4).astype(np.float64)
    cl=pd.factorize(x.unit)[0]; Cm=sparse.csr_matrix((np.ones(len(cl)),(np.arange(len(cl)),cl)))
    for axname,gset in (('A',[g for g in genes if g not in inA]),('B',[g for g in genes if g in inA])):
        # genes tested against an axis that was never offered them (pool-excluded genes go to axis A)
        gi=np.flatnonzero(np.isin(genes,gset)); t=x.unit.map(AX[axname]); ok=t.notna().to_numpy()
        tt=t.rank(pct=True).to_numpy(); ts=tt.copy()
        for l,ix in x.groupby('segment_class').indices.items(): ts[ix]=rng.permutation(ts[ix])
        base=patsy.dmatrix('C(segment_class)+loglib',x,return_type='dataframe').to_numpy()
        DES={'label':base,'label+COAST':np.c_[base,patsy.dmatrix('bs(v,df=6)-1',{'v':tt[ok] if False else np.nan_to_num(tt)},return_type='matrix')],
             'label+shuffled':np.c_[base,patsy.dmatrix('bs(v,df=6)-1',{'v':np.nan_to_num(ts)},return_type='matrix')]}
        Yg=Y[ok][:,gi]; Cg=Cm[ok]
        for dn,X in DES.items():
            X=X[ok]; Q,_=np.linalg.qr(X); Ry=Yg-Q@(Q.T@Yg)
            for k in NB:
                f=np.log1p(N[k][ok]).astype(float)
                if f.std()==0 or (N[k][ok]>0).mean()<0.01: continue
                rf=f-Q@(Q.T@f); ss=rf@rf; b=rf@Ry/ss; e=Ry-np.outer(rf,b)
                Sg=np.asarray(Cg.T@(rf[:,None]*e)); se=np.sqrt((Sg**2).sum(0))/ss
                for g,bb,tv in zip(genes[gi],b,b/se): rows.append((sn,axname,dn,k,g,bb,tv))
        print(sn,axname,len(gi),flush=True)
T=pd.DataFrame(rows,columns=['sample','axis','design','neighbour','gene','beta','t']); T.to_parquet(OUT+'screen.parquet'); print(T.shape)
