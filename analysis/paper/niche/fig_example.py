"""Example: PT Spp1 vs fibroblast neighbours in healthy mouse, under no / tubule-label / COAST-position adjustment."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import re, numpy as np, pandas as pd, anndata as ad, statsmodels.formula.api as smf, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import sparse
from scipy.spatial import cKDTree
GENE='Spp1'; SEC=['Ctrl1A2','Ctrl1A4']
df=pd.read_parquet(OUT+'cells.parquet'); df=df[df['sample'].isin(SEC)].copy()
qc=ad.read_h5ad(RES+'coast_runs/aki/02_qc/units_qc.h5ad',backed='r')
src=open(R+'analysis/paper/fig3_robustness.py').read(); EXC=re.search(r"EXCLUDE_COL\s*=\s*'([^']+)'",src).group(1)
pool=qc.var_names[~qc.var[EXC].to_numpy(bool)]
held=[]
for sd in range(5):
    perm=np.random.default_rng([4,sd]).permutation(len(pool)); cut=len(pool)//2
    for h,ix in (('A',perm[:cut]),('B',perm[cut:])):
        if GENE not in set(pool[ix]): held.append(pd.read_parquet(RR+f'gene_half_s{sd}_{h}.parquet').t)
print('held-out axes without',GENE,':',len(held))
y=pd.Series(index=df.index,dtype=float)
for sn in SEC:
    x=df[df['sample']==sn]; a=ad.read_h5ad(D+f"{sn[:4]}_{sn[4:]}_filtered.h5ad",backed='r')
    sub=a[a.obs_names.get_indexer(x.cell_uid.str.rsplit('-',n=1).str[0])].to_memory()
    Xc=sparse.csr_matrix(sub.layers['counts']); tot=np.asarray(Xc.sum(1)).ravel()
    y[x.index]=np.log1p(Xc[:,sub.var_names.get_loc(GENE)].toarray().ravel()/tot*1e4)
df['g']=y
def moran(xy,r,k=10):
    _,j=cKDTree(xy).query(xy,k+1); z=r-r.mean(); return float((z[:,None]*z[j[:,1:]]).mean()/(z**2).mean())
COV={'none':'','tubule label':'+C(segment_class)','COAST':'+bs(tt,df=6)'}
rows=[]; prof=[]; maps={}
for sn in SEC:
    x0=df[df['sample']==sn].copy(); v=np.log1p(x0.n_fibroblast); x0['zf']=(v-v.mean())/v.std(); x0['yz']=(x0.g-x0.g.mean())/x0.g.std()
    for ai,t in enumerate([None]+held):
        x=x0.copy(); x['tt']=(x.pseudospace if t is None else x.unit.map(t)); x=x[x.tt.notna()]; x['tt']=x.tt.rank(pct=True)
        xy=x[['x_um','y_um']].to_numpy(); gg=pd.factorize(x.unit)[0]
        for cn,f in COV.items():
            fit=smf.ols(f'yz~zf+loglib{f}',x).fit(cov_type='cluster',cov_kwds={'groups':gg})
            base=smf.ols(f'yz~loglib{f}',x).fit()
            rows.append(dict(sample=sn,axis='full' if t is None else f'held{ai}',cov=cn,t=fit.tvalues.zf,moran=moran(xy,base.resid.to_numpy())))
            if t is None and cn!='none': maps[(sn,cn)]=(xy,base.resid.to_numpy())
        if t is None:
            x['b']=(x.tt*20).astype(int).clip(0,19)
            p=x.groupby('b').agg(g=('g','mean'),fib=('n_fibroblast','mean'),seg=('segment_class',lambda s:s.value_counts().index[0])); p['sample']=sn; prof.append(p)
T=pd.DataFrame(rows); T.to_csv(OUT+'example_spp1.csv',index=False); P=pd.concat(prof)
pd.set_option('display.width',200)
print(T[T.axis=='full'].round(3).to_string(index=False)); print(T[T.axis!='full'].groupby(['sample','cov'])[['t','moran']].agg(['median','min','max']).round(2))
SEGC={'PT-S1':'#deebf7','PT-S2':'#9ecae1','PT-S3':'#4292c6'}; SC={'Ctrl1A2':'k','Ctrl1A4':'#d95f0e'}
plt.rcParams.update({'font.size':7,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(7.2,4.6)); gs=fig.add_gridspec(2,6,hspace=0.55,wspace=0.9)
xc=(np.arange(20)+0.5)/20
for i,(col,lab) in enumerate([('g',f'{GENE} (log1p CP10k)'),('fib','fibroblasts within 50 µm')]):
    ax=fig.add_subplot(gs[0,2*i:2*i+2])
    pp=P[P['sample']=='Ctrl1A4']
    for b,sg in pp.seg.items(): ax.axvspan(b/20,(b+1)/20,color=SEGC[sg],lw=0,zorder=0)
    for sn in SEC: q=P[P['sample']==sn]; ax.plot(xc[q.index],q[col],'-o',ms=2,lw=1,color=SC[sn],label=sn)
    ax.set(xlim=(0,1),xlabel='PT position',ylabel=lab)
    if i==0: ax.legend(frameon=False,fontsize=6)
    ax.text(-0.3,1.05,'ab'[i],transform=ax.transAxes,fontsize=10,fontweight='bold')
for j,m in enumerate(['t','moran']):
    ax=fig.add_subplot(gs[0,4+j]) if False else fig.add_subplot(gs[0,4:6]) if j==0 else None
    if ax is None: break
    for k,sn in enumerate(SEC):
        for c,cn in enumerate(COV):
            h=T[(T['sample']==sn)&(T['cov']==cn)&(T.axis!='full')].t
            ax.scatter(c+(k-0.5)*0.25+np.zeros(len(h)),h,s=6,color=SC[sn],alpha=0.4,lw=0)
            ax.scatter(c+(k-0.5)*0.25,T[(T['sample']==sn)&(T['cov']==cn)&(T.axis=='full')].t,s=22,color=SC[sn],marker='D')
    ax.axhline(1.96,ls=':',c='0.5',lw=0.8); ax.axhline(0,c='0.7',lw=0.5)
    ax.set(xticks=range(3),ylabel='fibroblast coefficient, t'); ax.set_xticklabels(list(COV),rotation=30,ha='right')
    ax.text(-0.3,1.05,'c',transform=ax.transAxes,fontsize=10,fontweight='bold')
sn='Ctrl1A4'
xy,_=maps[(sn,'tubule label')]; lim=np.percentile(np.r_[*[np.abs(maps[(sn,c)][1]) for c in ['tubule label','COAST']]],97)
for j,cn in enumerate(['tubule label','COAST']):
    ax=fig.add_subplot(gs[1,3*j:3*j+3]); xy,r=maps[(sn,cn)]
    _,nn=cKDTree(xy).query(xy,30); sm=r[nn].mean(1)
    im=ax.scatter(xy[:,0],-xy[:,1],c=sm,s=0.3,cmap='RdBu_r',vmin=-0.6,vmax=0.6,lw=0,rasterized=True)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_title(f'residual after {cn}, Moran I = {T[(T["sample"]==sn)&(T["cov"]==cn)&(T.axis=="full")].moran.item():.2f}',fontsize=7)
    ax.text(-0.02,1.02,'de'[j],transform=ax.transAxes,fontsize=10,fontweight='bold')
fig.colorbar(im,ax=fig.axes[-2:],fraction=0.02,label=f'{GENE} residual (z, 30-cell mean)')
fig.savefig(OUT+'fig_example.png',dpi=200,bbox_inches='tight')
