"""Per PT cell table: position (COAST, via containing tubule), labels, programme scores, neighbourhood counts."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import numpy as np, pandas as pd, anndata as ad
from scipy import sparse
from scipy.spatial import cKDTree
PROG={'injury':['Havcr1','Krt20','Krt8','Clu','Spp1','Lcn2','Cd44','Vcam1','Sox9','Hmox1','Tnfrsf12a'],
      'prolif':['Mki67','Top2a','Pcna','Cdk1','Ccnb1','Ccnb2','Ube2c','Birc5','Mcm2','Mcm6','Rrm2','Aurkb'],
      'acute':['Fga','Fgb','Fgg','Serpina1a','Serpina1d','Serpina1f','Serpina10','Lrg1','C3','Apoa4']}
NICHE={'neutrophil':['Neutrophil'],'fibroblast':['Fibroblast_stroma'],'capillary':['Plvap_positive_capillary_endothelium'],
       'smc':['Vascular_SMC'],'distal':['TAL','DCT','CNT','CD_principal','CD_intercalated_B','Ascending_thin_limb']}
m=pd.read_parquet(D+'cell_metadata.parquet'); t=pd.read_parquet(D+'cell_to_tubule.parquet')[['cell_uid','feature_index','in_tubule']]
m=m.merge(t,on='cell_uid')
ps=pd.read_parquet(RES+'coast_runs/aki/04_pseudospace/pseudospace.parquet')
rows=[]
for s in ['Ctrl_1A2','Ctrl_1A4','IR_2A2','IR_2A4']:
    ms=m[m['sample']==s].copy(); sn=s.replace('_','')
    ms['unit']=sn+'_unit_'+ms.feature_index.fillna(-1).astype(int).astype(str)
    xy=ms[['x_um','y_um']].to_numpy(); tree=cKDTree(xy)
    pt=ms[ms.cell_type.str.startswith('PT_')&ms.in_tubule].merge(ps[ps.coarse_class=='PT'][['segment_class','pseudospace']],left_on='unit',right_index=True)
    pidx=ms.index.get_indexer(pt.index) if False else None
    nb=tree.query_ball_point(pt[['x_um','y_um']].to_numpy(),r=50)
    ct=ms.cell_type.to_numpy(); unit=ms.unit.to_numpy()
    for k,types in NICHE.items():
        isk=np.isin(ct,types)
        pt['n_'+k]=[isk[i].sum() for i in nb]
    pt['n_all']=[len(i) for i in nb]
    a=ad.read_h5ad(D+f'{s}_filtered.h5ad',backed='r')
    ids=pt.cell_uid.str.rsplit('-',n=1).str[0]
    sub=a[a.obs_names.get_indexer(ids)].to_memory()
    X=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(X.sum(1)).ravel()
    for p,gs in PROG.items():
        gi=[sub.var_names.get_loc(g) for g in gs if g in sub.var_names]
        L=np.log1p(X[:,gi].toarray()/tot[:,None]*1e4); pt[p]=L.mean(1)
    pt['loglib']=np.log(tot); pt['sample']=sn
    rows.append(pt)
    print(s,len(pt),flush=True)
df=pd.concat(rows); df.to_parquet(OUT+OUT+'cells.parquet'); print(df.shape)
