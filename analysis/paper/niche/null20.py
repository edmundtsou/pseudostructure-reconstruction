import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
exec(open(OUT_SRC+'tubule_df.py').read().split('rows=[]')[0])
rng=np.random.default_rng(0); rows=[]
for s in ['Ctrl1A2','Ctrl1A4','IR2A2','IR2A4']:
    k=(pt['sample']==s).to_numpy(); sub=pt[k].reset_index(); xy=sub[['x','y']].to_numpy(); xq=sub.xq.to_numpy()
    for n,gs in SETS.items():
        if gs is None: continue
        gi=[qc.var_names.get_loc(g) for g in gs if g in qc.var_names]
        y=np.log1p(X[k][:,gi].toarray()/lib[k,None]*1e4).mean(1)
        nul=[]
        for _ in range(20):
            xs=xq.copy()
            for l,ix in sub.groupby('segment_class').indices.items(): xs[ix]=rng.permutation(xs[ix])
            nul.append(moran(xy,bins(xs,y,20)))
        rows.append(dict(sample=s,set=n,labels3=moran(xy,lab(sub.segment_class,y)),coast20=moran(xy,bins(xq,y,20)),shuffled_within_label20=np.median(nul)))
print(pd.DataFrame(rows).round(3).to_string(index=False))
