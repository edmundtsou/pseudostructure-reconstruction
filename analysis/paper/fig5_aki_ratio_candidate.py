"""Render the alternative PT-S2 transporter-ratio result (discovery and validation).

Run fig5_aki_alternative_ideas.py, fig5_aki_cell_validation.py and
fig5_aki_ratio_validation.py first. The existing injury-programme row is kept
as a separate figure. This is a descriptive comparison of two kidneys per arm.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

import fig5_aki_last_row as row
from fig5_aki_ratio_validation import PAIR


def contrasts(table, name, window):
    v = table.set_index('name').loc[name]
    return np.array([v[f'{window}_{a}']-v[f'{window}_{b}'] for a in row.AKI for b in row.CTRL])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',row.REPO/'results')))
    p.add_argument('--audit-alignment',action='store_true')
    args=p.parse_args()
    out=args.results_root/'paper_figures/fig5_aki/alternative_ideas'
    name='/'.join(PAIR)
    screen=pd.read_csv(out/'family_ratio_windows_PT-S2.csv')
    screen=screen[screen.eligible]
    selected=screen[screen.name.eq(name)].iloc[0]
    if not selected.interaction or screen.interaction.sum()!=1:
        raise ValueError('The transporter screen no longer selects the unique candidate')
    prof=pd.read_csv(out/'ratio_validation/ratio_profiles.csv')
    models=pd.read_csv(out/'ratio_validation/count_model.csv').set_index(['axis','sample'])
    tubule=pd.read_csv(out/'matched_s2_family_ratios_withheld.csv')
    cells=pd.read_csv(out/'cell_validation/cell_ratios_withheld.csv')
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial'],
                         'font.size':6.,'pdf.fonttype':42,'svg.fonttype':'none','axes.linewidth':.6,
                         'xtick.major.width':.6,'ytick.major.width':.6})
    fig,ax=plt.subplots(1,4,figsize=(183/25.4,58/25.4),gridspec_kw={'wspace':.42})
    ctrl_color='#32699D'; aki_color='#B13A30'
    # a: one defined candidate among all covered family pairs in S2.
    a=ax[0]
    a.add_patch(Rectangle((0,1),.5,.3,facecolor='#EAF0F6',edgecolor='none',zorder=0))
    a.axvline(.5,color='#999999',ls=':',lw=.7); a.axhline(1,color='#999999',ls=':',lw=.7)
    a.scatter(screen.bulk_max_abs,screen.interaction_score,color='#BEBEBE',s=5,alpha=.7,lw=0,rasterized=True)
    a.scatter(selected.bulk_max_abs,selected.interaction_score,s=19,c=aki_color,zorder=4,lw=0)
    a.annotate('Slc6a13 / Slc6a19',(selected.bulk_max_abs,selected.interaction_score),xytext=(.88,1.19),
               fontsize=5.2,fontstyle='italic',ha='left',va='center',arrowprops={'arrowstyle':'-','lw':.55,'color':aki_color})
    a.set(xlim=(-.08,4.5),ylim=(-1.25,1.32),xlabel='Max |S2 mean contrast| (log₂)',ylabel='Min replicated interaction (log₂)',title=f'S2 family pairs (n={len(screen)})')
    # b,c: observed ratios on reference and independent integration feature pool.
    intercept=models.intercept_log2_ratio_at_mean_nuisance
    endpoints=intercept+models.slope_log2_ratio
    lo=min(prof.log2_ratio.min(),intercept.min(),endpoints.min())
    hi=max(prof.log2_ratio.max(),intercept.max(),endpoints.max())
    for a,axis,title in zip(ax[1:3],['reference','withheld'],['Reference position','Target-withheld position']):
        for sample,ls,mark in zip(row.ALL_SEC,['-','--','-','--'],['o','s','o','s']):
            d=prof[(prof.axis==axis)&(prof['sample']==sample)].sort_values('x')
            color=ctrl_color if sample in row.CTRL else aki_color
            fit=models.loc[(axis,sample)]
            a.scatter(d.x,d.log2_ratio,marker=mark,s=8,color=color,alpha=.55,lw=0)
            a.plot([0,1],fit.intercept_log2_ratio_at_mean_nuisance+np.array([0,1])*fit.slope_log2_ratio,
                   ls=ls,lw=1.25,color=color)
        a.axhline(0,color='#999999',ls=':',lw=.65)
        a.set(xlim=(0,1),ylim=(lo-.2,hi+.25),xticks=[0,.5,1],xlabel='S2 interior position',ylabel='log₂(Slc6a13 / Slc6a19)' if axis=='reference' else '',title=title)
    ax[1].legend(handles=[Line2D([],[],color=ctrl_color,label='Control'),Line2D([],[],color=aki_color,label='AKI')],
                 frameon=False,fontsize=5,loc='upper left')
    # d: all four cross-condition comparisons at the two interior windows and bulk S2.
    a=ax[3]
    a.axhline(0,color='#999999',lw=.65,ls=':')
    for i,w in enumerate(['early','late','bulk']):
        for j,(label,table,color,marker) in enumerate([('Tubule',tubule,'#777777','o'),('PT cells',cells,'#654987','s')]):
            v=contrasts(table,name,w); pos=i+(-.14 if j==0 else .14)
            # Individual contrasts share mice. Show their range and mean, without a significance interval.
            a.plot([pos,pos],[v.min(),v.max()],lw=1.1,color=color)
            a.scatter(pos,v.mean(),s=14,marker=marker,color=color,lw=0,label=label if i==0 else None,zorder=3)
    a.set(xlim=(-.45,2.45),xticks=[0,1,2],xticklabels=['Early','Late','S2 mean'],ylabel='AKI − control ratio (log₂)',title='PT-cell count check')
    a.legend(frameon=False,fontsize=5,loc='upper right')
    for i,a in enumerate(ax):
        a.spines[['top','right']].set_visible(False)
        a.tick_params(labelsize=5.5)
        a.xaxis.label.set_fontsize(5.5); a.yaxis.label.set_fontsize(5.5)
        a.title.set_fontsize(6.3); a.title.set_fontweight('bold')
        a.text(-.23,1.07,chr(ord('a')+i),transform=a.transAxes,fontsize=8.5,fontweight='bold')
    fig.subplots_adjust(left=.09,right=.985,top=.86,bottom=.23)
    if args.audit_alignment:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig,json_out=out/'fig5_aki_ratio_candidate.alignment.json',strict=True)
    fig.savefig(out/'fig5_aki_ratio_candidate.pdf',dpi=300)
    fig.savefig(out/'fig5_aki_ratio_candidate.svg',dpi=300)
    fig.savefig(out/'fig5_aki_ratio_candidate.png',dpi=300)
    plt.close(fig)


if __name__=='__main__':
    main()
