import sys, numpy as np, pandas as pd, anndata as ad, scanpy as sc
a=ad.read_h5ad(sys.argv[1]+'/human_cells.h5ad')
M=['LRP2','CUBN','SLC34A1','SLC5A2','SLC5A12','SLC22A6','SLC22A8','SLC22A7','SLC7A13','SLC5A8','SLC13A3','HAVCR1','VCAM1','UMOD','SLC12A1','CLDN16','SLC12A3','CALB1','SLC8A1','AQP2','SCNN1G','ATP6V1G3','SLC4A1','SLC26A4','NPHS1','PODXL','PECAM1','PLVAP','EMCN','PTPRC','CD68','CD3E','COL1A2','DCN','ACTA2','MYH11','REN']
M=[g for g in M if g in a.var_names]
df=pd.DataFrame(a[:,M].X.toarray(),columns=M,index=a.obs_names); df['cl']=a.obs.leiden.values
mean=df.groupby('cl').mean()
n=a.obs.leiden.value_counts().rename('n'); sec=pd.crosstab(a.obs.leiden,a.obs.section,normalize='index').round(2)
tub=pd.crosstab(a.obs.leiden,a.obs.tubule_class,normalize='index').round(2)
sc.tl.rank_genes_groups(a,'leiden',method='wilcoxon',use_raw=False)
top=pd.Series({c:', '.join(sc.get.rank_genes_groups_df(a,c).names[:8]) for c in a.obs.leiden.cat.categories})
out=pd.concat([n,sec,tub,mean.round(1)],axis=1); out['top']=top
pd.set_option('display.width',400); pd.set_option('display.max_columns',80)
out.to_csv(sys.argv[1]+'/cluster_markers.csv'); print(out.drop(columns='top').to_string()); print(top.to_string())
