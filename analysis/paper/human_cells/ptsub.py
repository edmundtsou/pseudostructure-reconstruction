import sys, numpy as np, pandas as pd, anndata as ad, scanpy as sc, harmonypy
O=sys.argv[1]; a=ad.read_h5ad(O+'/human_cells.h5ad')
PT=['0','2','3','4','7','9','12','13','14','17','18','21','22']
p=a[a.obs.leiden.isin(PT)].copy(); p.X=p.layers['counts'].copy()
sc.pp.normalize_total(p,1e4); sc.pp.log1p(p)
sc.pp.highly_variable_genes(p,n_top_genes=2000,batch_key='section',flavor='seurat')
sc.pp.pca(p,n_comps=30,mask_var='highly_variable')
Z=np.asarray(harmonypy.run_harmony(p.obsm['X_pca'],p.obs,'section',random_state=0).Z_corr); p.obsm['H']=Z.T if Z.shape[0]!=p.n_obs else Z
sc.pp.neighbors(p,use_rep='H',random_state=0)
ps=pd.read_parquet('results/coast_runs/hvm/04_pseudospace/pseudospace.parquet'); ps=ps[ps.coarse_class=='PT'].copy(); ps['x']=ps.groupby('sample').pseudospace.rank(pct=True)
p.obs['x']=p.obs.unit.map(ps.x).astype(float)
M=['SLC5A2','SLC5A12','SLC22A6','SLC22A8','SLC13A3','SLC34A1','SLC5A1','SLC5A8','SLC7A13','SLC22A7','SLC6A19','SLC6A18','SLC7A9','SLC16A9','HAVCR1','VCAM1','SPP1','MT-CO3']
M=[g for g in M if g in p.var_names]
pd.set_option('display.width',300); pd.set_option('display.max_columns',40)
for r in [0.5,1.0]:
    sc.tl.leiden(p,resolution=r,random_state=0,flavor='igraph',n_iterations=2,key_added=f'sub{r}')
    df=pd.DataFrame(p[:,M].X.toarray(),columns=M,index=p.obs_names); k=p.obs[f'sub{r}']
    t=df.groupby(k).mean().round(1); t.insert(0,'n',k.value_counts()); t.insert(1,'COR',pd.crosstab(k,p.obs.section,normalize='index').iloc[:,0].round(2))
    t.insert(2,'x_med',p.obs.groupby(k).x.median().round(2)); t.insert(3,'inPT',p.obs.groupby(k).x.apply(lambda v:v.notna().mean()).round(2))
    print('res',r); print(t.sort_values('x_med').to_string())
sc.tl.rank_genes_groups(p,'sub0.5',method='wilcoxon')
for c in p.obs['sub0.5'].cat.categories: print(c, ', '.join(sc.get.rank_genes_groups_df(p,c).names[:10]))
p.write_h5ad(O+'/human_pt.h5ad')
