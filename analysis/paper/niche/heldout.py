import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
exec(open(OUT_SRC+'tubule_df.py').read().split('rows=[]')[0])
import re
src=open(R+'analysis/paper/fig3_robustness.py').read(); EXC=re.search(r"EXCLUDE_COL\s*=\s*'([^']+)'",src).group(1)
pool=qc.var_names[~qc.var[EXC].to_numpy(bool)]
rng0=np.random.default_rng(1); rows=[]
for sd in range(5):
    perm=np.random.default_rng([4,sd]).permutation(len(pool)); cut=len(pool)//2
    off={'A':set(pool[perm[:cut]]),'B':set(pool[perm[cut:]])}
    for h in 'AB':
        ax=pd.read_parquet(RR+f'gene_half_s{sd}_{h}.parquet')
        P=pt.join(ax[['t']],how='inner')
        for s in ['Ctrl1A2','Ctrl1A4','IR2A2','IR2A4']:
            sub=P[P['sample']==s].reset_index(); xy=sub[['x','y']].to_numpy(); xq=sub.t.rank(pct=True).to_numpy()
            ii=pt.index.get_indexer(sub.obs_name if 'obs_name' in sub else sub['index'])
            for n,gs in SETS.items():
                if gs is None: continue
                held=[g for g in gs if g in qc.var_names and g not in off[h]]
                if not held: continue
                gi=[qc.var_names.get_loc(g) for g in held]
                y=np.log1p(X[ii][:,gi].toarray()/lib[ii,None]*1e4).mean(1)
                xs=xq.copy()
                for l,ix in sub.groupby('segment_class').indices.items(): xs[ix]=rng0.permutation(xs[ix])
                rows.append(dict(split=f'{sd}{h}',sample=s,set=n,held=','.join(held) if len(held)<4 else len(held),labels3=moran(xy,lab(sub.segment_class,y)),
                   bins3=moran(xy,bins(xq,y,3)),bins6=moran(xy,bins(xq,y,6)),bins20=moran(xy,bins(xq,y,20)),shuf20=moran(xy,bins(xs,y,20))))
print(D.groupby(['set','sample'])[['labels3','bins3','bins6','bins20','shuf20']].median().round(3).to_string())
print(D[D.set.str.startswith('boundary')|D.set.str.startswith('transp')].groupby(['set','held']).size())
