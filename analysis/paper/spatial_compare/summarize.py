"""Summarize the exploratory spatial comparisons and render diagnostic figures."""
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import roots, CTRL, AKI, HUMAN
from stcompare_axis import variogram_null

METRICS=('crossover','hidden_interaction','reversal')


def external_support(out):
    ext=pd.read_csv(out/'external_profiles.csv')
    internal=pd.read_csv(out/'stcompare/aki_whole_screen.csv').set_index('gene')
    rows=[]
    for (dataset,axis,cutoff,gene),d in ext.groupby(['dataset','axis','pt_rank','gene']):
        for time in (['day 1','12 h'] if dataset=='Cheung' else ['24 h']):
            v=d[(d.condition.eq('control'))|d.time.eq(time)]
            w=v.pivot_table(index=['condition','section'],columns='bin',values='cpm').reindex(columns=range(8)).dropna()
            c=w.loc[w.index.get_level_values('condition')=='control'].to_numpy()
            a=w.loc[w.index.get_level_values('condition')!='control'].to_numpy()
            if len(c)<2 or len(a)<2: continue
            early_a,early_c=a[:,:2].mean(1),c[:,:2].mean(1)
            late_a,late_c=a[:,-2:].mean(1),c[:,-2:].mean(1)
            if min(early_a.min(),early_c.min(),late_a.min(),late_c.min())<=0: continue
            early=np.log2(early_a[:,None]/early_c[None,:])
            late=np.log2(late_a[:,None]/late_c[None,:])
            direction=np.sign(internal.loc[gene,'mean_late_lfc']-internal.loc[gene,'mean_early_lfc'])
            rows.append(dict(dataset=dataset,time=time,axis=axis,pt_rank=cutoff,gene=gene,
                             n_control=len(c),n_injury=len(a),early_lfc=early.mean(),
                             late_lfc=late.mean(),all_interactions_agree=bool(np.all((late-early)*direction>0)),
                             minimum_signed_interaction=np.min((late-early)*direction),
                             all_crossover=bool(np.all(late*direction>0)&np.all(early*direction<0))))
    d=pd.DataFrame(rows)
    d.to_csv(out/'external_support.csv',index=False)
    return d


def summaries(out):
    withheld=pd.read_csv(out/'target_withheld.csv')
    cell=pd.read_csv(out/'pt_cell_audit.csv')
    cv=pd.read_csv(out/'label_baseline.csv')
    ext=external_support(out)
    rows=[]; tally=[]
    for run in ('aki','hvm'):
        for scope in ('whole','PT-S1','PT-S2','PT-S3'):
            table=pd.read_csv(out/f'stcompare/{run}_{scope}_screen.csv').set_index('gene')
            w=withheld[(withheld.run==run)&(withheld.scope==scope)]
            baseline=w[w.axis.eq('primary_nonmito')].set_index('gene')
            for metric in METRICS:
                count=0
                for gene in table.index[table[metric]]:
                    v=w[(w.gene.eq(gene))&~w.axis.eq('primary_nonmito')]
                    primary=table.loc[gene]
                    col='crossover_direction' if metric=='crossover' else 'interaction_direction' if metric=='hidden_interaction' else None
                    agreement=v[metric] if col is None else v[metric]&(v[col]==primary[col])
                    nonmito=gene in baseline.index and bool(baseline.loc[gene,metric])
                    if col and nonmito:
                        nonmito=bool(baseline.loc[gene,col]==primary[col])
                    stable=agreement.sum()>=4 and agreement.mean()>=.8 and nonmito
                    count+=stable
                    cp=cell[(cell.scope.eq(scope))&cell.gene.eq(gene)]
                    pt_confirmed=bool(cp[metric].iloc[0]) if len(cp) and run=='aki' else False
                    if col and pt_confirmed:
                        pt_confirmed=bool(cp[col].iloc[0]==primary[col])
                    c=cv[(cv.run==run)&(cv.scope==scope)&cv.gene.eq(gene)]
                    other=ext[(ext.axis=='x')&(ext.pt_rank==.6)&ext.gene.eq(gene)]
                    gh=other[(other.dataset=='Gharaie')&other.time.eq('24 h')]
                    ch=other[(other.dataset=='Cheung')&other.time.eq('day 1')]
                    rows.append(dict(run=run,scope=scope,metric=metric,gene=gene,
                        n_withheld=len(v),n_agree=int(agreement.sum()),nonmito=nonmito,stable=stable,
                        pt_cell_confirmed=pt_confirmed,minimum_cv_gain=c.axis_gain.min(),
                        median_cv_gain=c.axis_gain.median(),median_depth_gain=c.depth_gain.median(),
                        gharaie_interaction=bool(gh.all_interactions_agree.iloc[0]) if len(gh) and run=='aki' else False,
                        gharaie_crossover=bool(gh.all_crossover.iloc[0]) if len(gh) and run=='aki' else False,
                        cheung_interaction=bool(ch.all_interactions_agree.iloc[0]) if len(ch) and run=='aki' else False,
                        cheung_crossover=bool(ch.all_crossover.iloc[0]) if len(ch) and run=='aki' else False,
                        r_linear=primary.r_linear,whole_lfc=primary.full_bulk_lfc,
                        early_lfc=primary.mean_early_lfc,late_lfc=primary.mean_late_lfc))
                tally.append(dict(run=run,scope=scope,metric=metric,initial=int(table[metric].sum()),
                    swap1=int(table[f'swap1_{metric}'].sum()),swap2=int(table[f'swap2_{metric}'].sum()),
                    stable=count,both_structured=int(table.both_structured.sum())))
    summary=pd.DataFrame(rows)
    summary.to_csv(out/'candidate_summary.csv',index=False)
    pd.DataFrame(tally).to_csv(out/'screen_summary.csv',index=False)
    ammoniagenesis=['Slc38a3','Pck1','Gls','Gls2','Glud1','Got1','Got2','G6pc','Fbp1','Slc4a4','Slc9a3','Glul','Slc7a8','Slc38a2','Slc38a1','Nfe2l2']
    context=[]
    for scope in ('whole','PT-S2'):
        data=pd.read_csv(out/f'stcompare/aki_{scope}_screen.csv')
        context.append(data.loc[data.gene.isin(ammoniagenesis)].assign(scope=scope))
    pd.concat(context,ignore_index=True).to_csv(out/'ammoniagenesis_context.csv',index=False)
    return summary



def plots(out):
    colors=['#557da2','#294b73','#d67a46','#a53e27']
    d=pd.read_csv(out/'anatomy/directional_trends.csv')
    q=d.query("run=='aki' and radius_um==100 and query=='PT-S3' and ref in ['PT-S2','S2_early','S2_mid','S2_late']")
    n=pd.read_csv(out/'niche/conditional_microenvironment.csv')
    f,axes=plt.subplots(2,3,figsize=(11,6.8),layout='constrained')
    for ax,name in zip(axes.flat[:4],['PT-S2','S2_early','S2_mid','S2_late']):
        for s,c in zip(CTRL+AKI,colors):
            v=q[q['sample'].eq(s)&q.ref.eq(name)].sort_values('tile_um')
            ax.plot(v.tile_um,v.enrichment,marker='o',ms=3,color=c,label=s)
        ax.axhline(1,color='.65',lw=.7)
        ax.set_title(name.replace('_',' ')+' near S3')
        ax.set(xlabel='Shuffle scale (µm)',ylabel='Observed / expected')
    axes[0,0].legend(frameon=False,fontsize=7)
    for ax,cell in zip(axes.flat[4:],['Myofib_2p','Plvap_EC']):
        for s,c in zip(CTRL+AKI,colors):
            v=n.query("segment=='PT-S2' and tile_um==500 and conditional and cell_type==@cell and section==@s").sort_values('radius_um')
            ax.plot(v.radius_um,100*v.excess,marker='o',ms=3,color=c)
        ax.axhline(0,color='.65',lw=.7)
        ax.set_title(cell+' near cycling vs secretory')
        ax.set(xlabel='Neighborhood radius (µm)',ylabel='Matched excess (percentage points)')
    f.savefig(out/'anatomy_and_niches.png',dpi=180)
    plt.close(f)

    data=np.load(out/'stcompare/aki_whole_profiles.npz')
    wanted=['Slc38a3','Cyp4a31','Aqp7','Selenbp1','Slc26a1','Pck1']
    f,axes=plt.subplots(2,3,figsize=(11,6),layout='constrained')
    for ax,g in zip(axes.flat,wanted):
        idx=np.where(data['genes']==g)[0][0]
        for s,c,rates in zip(data['samples'],colors,data['profiles'][:,idx,:]):
            ax.plot(data['grid'],rates,color=c,lw=1.5,label=s)
        ax.set(xlabel='COAST position',ylabel='Pseudobulk CPM',title=g)
    axes[0,0].legend(frameon=False,fontsize=7)
    f.savefig(out/'aki_crossover_profiles.png',dpi=180)
    plt.close(f)


def calibration(out):
    rng=np.random.default_rng(2026)
    rows=[]
    for k in (10,20):
        for ar in (.4,.85):
            cov=ar**np.abs(np.arange(k)[:,None]-np.arange(k)[None,:])
            x=rng.multivariate_normal(np.zeros(k),cov,100)
            y=rng.multivariate_normal(np.zeros(k),cov,100)
            p=[variogram_null(a,b,rng,199)[0] for a,b in zip(x,y)]
            alt=[variogram_null(a,-a+.2*b,rng,199)[0] for a,b in zip(x,y)]
            rows.append(dict(n_bins=k,ar1=ar,n=100,null_p05=np.mean(np.array(p)<=.05),
                             opposing_p05=np.mean(np.array(alt)<=.05)))
    pd.DataFrame(rows).to_csv(out/'surrogate_calibration.csv',index=False)


def main():
    _,results=roots()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=type(results),default=results)
    args=p.parse_args()
    out=args.results_root/'paper_figures/spatial_compare_exploration'
    summaries(out)
    plots(out)
    calibration(out)


if __name__=='__main__':
    main()
