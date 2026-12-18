"""Visualize the explicit discrete-label comparison for the 61 HVM reversals."""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from fig5_hvm_inositol_audit import MODULE, REPO, SAMPLES, SECTIONS
from fig5_hvm_inositol_candidate import COLORS, style, label_panels


def opposite(table, threshold):
    m, h = table[list(SECTIONS['mouse'])], table[list(SECTIONS['human'])]
    return ((m >= threshold).all(1) & (h <= -threshold).all(1)) | ((m <= -threshold).all(1) & (h >= threshold).all(1))


def candidates(gradients, targets, subset, threshold):
    rhos, gains = {}, {}
    for axis in ('reference','withheld'):
        d = gradients[(gradients.axis == axis) & (gradients.subset == subset)]
        rhos[axis] = d.pivot(index='target',columns='sample',values='conditional_rho').reindex(targets)
        gains[axis] = d.pivot(index='target',columns='sample',values='heldout_sse_gain').reindex(targets)
    calls = (opposite(rhos['reference'],threshold) & opposite(rhos['withheld'],threshold)
             & (np.sign(rhos['reference'][SAMPLES[0]]) == np.sign(rhos['withheld'][SAMPLES[0]]))
             & (gains['reference'] > 0).all(1) & (gains['withheld'] > 0).all(1))
    return calls


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',REPO/'results')))
    p.add_argument('--audit-layout',action='store_true')
    args = p.parse_args()
    root = args.results_root/'paper_figures/fig5'
    out = root/'inositol_candidate'
    rev = pd.read_csv(root/'reversals_row/reversed_genes_summary.csv',index_col=0)
    discrete = pd.read_csv(out/'discrete_contrasts.csv').pivot(index='target',columns='sample',values='s3_minus_s1').loc[rev.index]
    g = pd.read_csv(out/'conditional_gradients.csv')
    all_pt = candidates(g,rev.index,'all_PT',.05)
    s2 = candidates(g,rev.index,'PT-S2_same_units',.05)
    report = pd.DataFrame({'discrete_direction':opposite(discrete,1e-9),'discrete_0.5_log2':opposite(discrete,.5),
                           'all_PT_continuous':all_pt,'S2_continuous':s2})
    report.to_csv(out/'reversal_discrete_audit.csv')
    style()
    # Keep the PDF/SVG typography contract explicit for standalone export checks.
    mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
                         'svg.fonttype': 'none', 'pdf.fonttype': 42})
    fig, ax = plt.subplots(1,4,figsize=(7.2047,2.6772),gridspec_kw={'wspace':.57})
    fig.subplots_adjust(left=.075,right=.985,bottom=.20,top=.77)
    a = ax[0]
    m,h = discrete[list(SECTIONS['mouse'])].mean(1),discrete[list(SECTIONS['human'])].mean(1)
    a.axhline(0,color='#AAA',lw=.6);a.axvline(0,color='#AAA',lw=.6)
    a.scatter(m,h,c='#9E9E9E',s=11,lw=0,label='Other reversals')
    a.scatter(m[all_pt],h[all_pt],c='#6B4B8B',s=18,lw=0,label='Continuous gain')
    a.set(xlabel='Mouse S3 − S1 (log₂)', ylabel='Human S3 − S1 (log₂)',title='Discrete S1/S3 contrasts')
    a.legend(loc='lower left', bbox_to_anchor=(-.03,1.18),fontsize=5.5,handletextpad=.2,borderaxespad=0)
    a = ax[1]
    labels = ['S1/S3\nsign','S1/S3\n≥0.5','PT +\npos.','S2 +\npos.']
    counts = report.sum(0).to_numpy()
    a.bar(range(4),counts,width=.62,color=['#888888','#B5B5B5','#6B4B8B','#6B4B8B'])
    for i,n in enumerate(counts):
        a.text(i,n+1.4,str(n),ha='center',va='bottom',fontsize=6)
    a.set(xticks=range(4),xticklabels=labels,ylim=(0,70),ylabel='Genes (of 61)',title='Resolution audit')
    a.tick_params(axis='x',length=0,labelsize=5.5)
    a = ax[2]
    module = g[(g.subset == 'PT-S2_same_units') & (g.target == 'module')]
    a.axhline(0,color='#AAA',lw=.6)
    for i,s in enumerate(SAMPLES):
        d = module[module['sample']==s].set_index('axis')
        v = d.loc[['reference','withheld'],'heldout_sse_gain'].to_numpy()*100
        color = COLORS['mouse' if s in SECTIONS['mouse'] else 'human']
        a.plot([i-.10,i+.10],v,color=color,lw=.7)
        a.scatter(i-.10,v[0],color=color,s=17,lw=0,zorder=3)
        a.scatter(i+.10,v[1],facecolor='white',edgecolor=color,s=17,lw=.9,zorder=3)
    a.set(xticks=range(4),xticklabels=['M1','M2','H1','H2'],xlim=(-.5,3.5),ylim=(0,20),
          ylabel='Held-out error reduction (%)',xlabel='Kidney / section',title='Inositol score within S2')
    a.legend(handles=[Line2D([],[],marker='o',color='#555',lw=0,ms=3,label='Reference'),
                      Line2D([],[],marker='o',color='#555',mfc='white',lw=0,ms=3,label='Withheld')],
             loc='lower left',bbox_to_anchor=(-.03,1.18),fontsize=5.5,borderaxespad=0,handletextpad=.2)
    a = ax[3]
    specificity = pd.read_csv(out/'same_direction_four_gene_groups.csv').set_index('genes')
    candidate = ';'.join(sorted(MODULE))
    metric = specificity.weakest_signed_rho
    a.hist(metric,bins=35,color='#B8B8B8',edgecolor='white',linewidth=.25)
    a.axvline(metric.loc[candidate],color='#6B4B8B',lw=1.2)
    a.set(xlabel='Weakest signed S2 ρ',ylabel='Four-gene sets',title=f'Candidate rank: {specificity.index.get_loc(candidate)+1} / {len(specificity):,}')
    label_panels(ax)
    if args.audit_layout:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig,json_out=out/'fig5_hvm_discrete_audit.alignment.json',strict=True)
    fig.savefig(out/'fig5_hvm_discrete_audit.pdf')
    fig.savefig(out/'fig5_hvm_discrete_audit.svg')
    fig.savefig(out/'fig5_hvm_discrete_audit.png',dpi=300)
    fig.savefig(out/'fig5_hvm_discrete_audit.tiff',dpi=600)
    plt.close(fig)


if __name__ == '__main__':
    main()
