import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); OUT_SRC = os.path.dirname(os.path.abspath(__file__)) + '/'
from _roots import R, RES, D, RR, OUT
import numpy as np, pandas as pd
from scipy import stats
T=pd.read_parquet(OUT+'screen.parquet')
W=T.pivot_table(index=['sample','neighbour','gene'],columns='design',values='t').dropna()
n=W.groupby('sample').size(); print('tests per section',n.to_dict())
thr={s:stats.norm.isf(0.05/2/n[s]) for s in n.index}; print('Bonferroni |t|',{k:round(v,2) for k,v in thr.items()})
W['thr']=W.index.get_level_values(0).map(thr)
sig=lambda c:(W[c].abs()>W.thr)
W['s_lab'],W['s_coast'],W['s_shuf']=sig('label'),sig('label+COAST'),sig('label+shuffled')
g=W.groupby('sample')
print(pd.DataFrame({'sig_label':g.s_lab.sum(),'still_sig_COAST':g.apply(lambda d:(d.s_lab&d.s_coast).sum()),
  'still_sig_shuffled':g.apply(lambda d:(d.s_lab&d.s_shuf).sum()),'new_after_COAST':g.apply(lambda d:(~d.s_lab&d.s_coast).sum())}))
L=W[W.s_lab]; print('median |t| ratio COAST/label',L.groupby('sample').apply(lambda d:(d['label+COAST'].abs()/d['label'].abs()).median()).round(2).to_dict(),
  ' shuffled/label',L.groupby('sample').apply(lambda d:(d['label+shuffled'].abs()/d['label'].abs()).median()).round(2).to_dict())
# replicated: significant after label in both sections, same sign
A=W.xs('Ctrl1A2'); B=W.xs('Ctrl1A4'); J=A.join(B,lsuffix='_2',rsuffix='_4',how='inner')
rep=J[J.s_lab_2&J.s_lab_4&(np.sign(J.label_2)==np.sign(J.label_4))]
print('replicated after label:',len(rep),' survive COAST in both:',(rep.s_coast_2&rep.s_coast_4).sum(),' survive shuffled in both:',(rep.s_shuf_2&rep.s_shuf_4).sum())
print('by neighbour (sig after label -> still after COAST), per section'); print(W.groupby(['sample','neighbour']).apply(lambda d:f'{d.s_lab.sum()}->{(d.s_lab&d.s_coast).sum()} (shuf {(d.s_lab&d.s_shuf).sum()})').unstack(0).to_string())
cols=['label_2','label+COAST_2','label_4','label+COAST_4']
print('replicated, collapsed:'); print(rep[~(rep.s_coast_2|rep.s_coast_4)][cols].round(1).sort_values('label_4',key=abs,ascending=False).head(15).to_string())
print('replicated, survived:'); print(rep[rep.s_coast_2&rep.s_coast_4][cols].round(1).sort_values('label_4',key=abs,ascending=False).head(15).to_string())
