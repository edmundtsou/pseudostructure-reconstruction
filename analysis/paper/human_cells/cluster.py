import sys, json, numpy as np, pandas as pd, anndata as ad, scanpy as sc
sys.path.insert(0,'analysis/paper'); from fig4_sc import cell_qc
from shapely import STRtree, points
from shapely.geometry import shape
O=sys.argv[1]
ps=pd.read_parquet('results/coast_runs/hvm/04_pseudospace/pseudospace.parquet')
parts={}
for raw,s in {'HUK1_COR_1':'HUK1_COR1','HUK1_MED_1':'HUK1_MED1'}.items():
    h=ad.read_h5ad(f'results/bin2cell/{raw}/{raw}_bin2cell_cells_unfiltered.h5ad'); h.var_names_make_unique()
    h=h[h.obs.has_nucleus.to_numpy(bool)]; h=h[cell_qc(h)].copy()
    feats=json.load(open(f'data/{s}_v2.geojson'))['features']
    xy=h.obs[['nucleus_x_fullres_px','nucleus_y_fullres_px']].to_numpy(float)
    hit=STRtree([shape(f['geometry']) for f in feats]).query(points(xy),predicate='within')
    first=pd.Series(hit[1]).groupby(hit[0]).min()
    unit=np.full(h.n_obs,'',dtype=object); unit[first.index]=[f'{s}_unit_{i}' for i in first]
    h.obs['unit']=unit; h.obs['tubule_class']=pd.Series(unit).map(ps.coarse_class).fillna('none').values
    h.X=h.layers['counts'].copy()
    parts[s]=ad.AnnData(h.X,obs=h.obs[['unit','tubule_class','nucleus_x_fullres_px','nucleus_y_fullres_px']].copy(),var=h.var[[]])
a=ad.concat(parts,label='section',index_unique='_'); a.layers['counts']=a.X.copy()
print(a)
sc.pp.normalize_total(a,1e4); sc.pp.log1p(a)
sc.pp.highly_variable_genes(a,n_top_genes=2000,batch_key='section',flavor='seurat')
sc.pp.pca(a,n_comps=50,mask_var='highly_variable')
import harmonypy; Z=harmonypy.run_harmony(a.obsm['X_pca'],a.obs,'section',random_state=0).Z_corr; Z=np.asarray(Z); a.obsm['X_pca_harmony']=Z.T if Z.shape[0]!=a.n_obs else Z
sc.pp.neighbors(a,use_rep='X_pca_harmony',random_state=0); sc.tl.leiden(a,resolution=1.0,random_state=0,flavor='igraph',n_iterations=2)
sc.tl.umap(a,random_state=0)
a.write_h5ad(f'{O}/human_cells.h5ad')
