import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy.spatial import cKDTree
df=pd.read_parquet(O+OUT+'cells.parquet')
df['leiden']=df.leiden_harmony.astype(str); df['seg']=df.segment_class.astype(str); df['cell']=df.cell_type.astype(str)
COV={'none':'loglib','cell_label(3)':'loglib+C(cell)','tubule_label(3)':'loglib+C(seg)','fine_clusters':'loglib+C(leiden)',
     'coast_poly2':'loglib+tt+I(tt**2)','coast_spline6':'loglib+bs(tt,df=6)','coast6+cell_label':'loglib+bs(tt,df=6)+C(cell)'}
NI=['neutrophil','fibroblast','capillary','smc','distal']; OUT=['injury','prolif','acute']
def moran(xy,r,k=10):
    d,j=cKDTree(xy).query(xy,k+1); j=j[:,1:]; z=r-r.mean(); return float((z[:,None]*z[j]).mean()/ (z**2).mean())
coef=[];mor=[];r2=[]
for s in ['Ctrl1A2','Ctrl1A4','IR2A2','IR2A4']:
    x=df[df['sample']==s].copy(); x['tt']=x.pseudospace.rank(pct=True)
    for o in OUT: x[o]=(x[o]-x[o].mean())/x[o].std()
    for n in NI: v=np.log1p(x['n_'+n]); x['z_'+n]=(v-v.mean())/v.std()
    xy=x[['x_um','y_um']].to_numpy()
    for o in OUT:
        for cn,f in COV.items():
            base=smf.ols(f'{o}~{f}',x).fit(); r2.append((s,o,cn,base.rsquared,base.df_model-1))
            mor.append((s,o,cn,moran(xy,base.resid.to_numpy())))
            for n in NI:
                fit=smf.ols(f'{o}~z_{n}+{f}',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.unit)[0]})
                coef.append((s,o,n,cn,fit.params[f'z_{n}'],fit.tvalues[f'z_{n}']))
    mor.append((s,'loglib','none',moran(xy,(x.loglib-x.loglib.mean()).to_numpy())))
    mor.append((s,'loglib','coast_spline6',moran(xy,smf.ols('loglib~bs(tt,df=6)',x).fit().resid.to_numpy())))
C=pd.DataFrame(coef,columns=['sample','outcome','niche','cov','beta','t']); M=pd.DataFrame(mor,columns=['sample','outcome','cov','moran']); Q=pd.DataFrame(r2,columns=['sample','outcome','cov','r2','df'])
C.to_csv(OUT+'coef.csv',index=False); M.to_csv(OUT+'moran.csv',index=False); Q.to_csv(OUT+'r2.csv',index=False)
pd.set_option('display.width',250)
print(Q.pivot_table(index=['outcome','cov'],columns='sample',values='r2').round(3))
print(M.pivot_table(index=['outcome','cov'],columns='sample',values='moran').round(3))
C['bt']=C.beta.round(3).astype(str)+' ('+C.t.round(1).astype(str)+')'
for o in OUT: print(o); print(C[C.outcome==o].pivot_table(index=['niche','cov'],columns='sample',values='bt',aggfunc='first'))
