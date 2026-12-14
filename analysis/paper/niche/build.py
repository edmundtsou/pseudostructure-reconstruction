"""Per PT cell table: position (COAST, via containing tubule), labels, programme scores, neighbourhood counts."""
import json
from pathlib import Path

import shapely
from _roots import RES, D, OUT, _a
import numpy as np, pandas as pd, anndata as ad
from scipy import sparse
from scipy.spatial import cKDTree
PROG={'injury':['Havcr1','Krt20','Krt8','Clu','Spp1','Lcn2','Cd44','Vcam1','Sox9','Hmox1','Tnfrsf12a'],
      'prolif':['Mki67','Top2a','Pcna','Cdk1','Ccnb1','Ccnb2','Ube2c','Birc5','Mcm2','Mcm6','Rrm2','Aurkb'],
      'acute':['Fga','Fgb','Fgg','Serpina1a','Serpina1d','Serpina1f','Serpina10','Lrg1','C3','Apoa4']}
NICHE={'neutrophil':['Neutrophil'],'fibroblast':['Fibroblast_stroma'],'capillary':['Plvap_positive_capillary_endothelium'],
       'smc':['Vascular_SMC'],'distal':['TAL','DCT','CNT','CD_principal','CD_intercalated_B','Ascending_thin_limb']}
m=pd.read_parquet(D+'cell_metadata.parquet'); t=pd.read_parquet(D+'cell_to_tubule.parquet')[['cell_uid','feature_index','in_tubule']]
m=m.merge(t,on='cell_uid',validate='one_to_one')
ps=pd.read_parquet(RES+'coast_runs/aki/04_pseudospace/pseudospace.parquet')
rows=[]
for s in ['Ctrl_1A2','Ctrl_1A4','IR_2A2','IR_2A4']:
    ms=m[m['sample']==s].copy(); sn=s.replace('_','')
    ms['unit']=sn+'_unit_'+ms.feature_index.fillna(-1).astype(int).astype(str)
    xy=ms[['x_um','y_um']].to_numpy(); tree=cKDTree(xy)
    pt=ms[ms.cell_type.str.startswith('PT_')&ms.in_tubule].merge(ps[ps.coarse_class=='PT'][['segment_class','pseudospace']],left_on='unit',right_index=True)
    # The bundle assigns nuclei, not expanded cell centroids, to v4fix masks.
    features = json.loads((Path(_a.data_root) / 'segmentations' / 'v4fix' /
                           f'{sn}_v4fix.geojson').read_text())['features']
    masks = {i: shapely.geometry.shape(features[i]['geometry']) for i in pt.feature_index.astype(int).unique()}
    if not shapely.intersects_xy(pt.feature_index.map(masks).to_numpy(),
                                 pt.nucleus_x_fullres_px, pt.nucleus_y_fullres_px).all():
        raise ValueError(f'{sn}: nucleus outside assigned v4fix polygon')
    nb=tree.query_ball_point(pt[['x_um','y_um']].to_numpy(),r=50)
    ct=ms.cell_type.to_numpy(); unit=ms.unit.to_numpy()
    for k,types in NICHE.items():
        isk=np.isin(ct,types)
        pt['n_'+k]=[isk[i].sum() for i in nb]
    pt['n_all']=[len(i) for i in nb]
    a=ad.read_h5ad(D+f'{s}_filtered.h5ad',backed='r')
    ids=pt.cell_uid.str.rsplit('-',n=1).str[0]
    ix = a.obs_names.get_indexer(ids)
    if (ix < 0).any() or not ids.is_unique:
        raise ValueError(f'{sn}: unresolved or duplicate cell identifiers')
    sub=a[ix].to_memory()
    a.file.close()
    X=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(X.sum(1)).ravel()
    for p,gs in PROG.items():
        gi=[sub.var_names.get_loc(g) for g in gs if g in sub.var_names]
        L=np.log1p(X[:,gi].toarray()/tot[:,None]*1e4); pt[p]=L.mean(1)
    pt['loglib']=np.log(tot); pt['sample']=sn
    rows.append(pt)
    print(s,len(pt),flush=True)
df=pd.concat(rows, ignore_index=True)
df.to_parquet(OUT+'cells.parquet')
print(df.shape)
