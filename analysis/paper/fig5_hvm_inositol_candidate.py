"""Render a focused human–mouse reversal and its external validation.

Run fig5_hvm_inositol_audit.py and fig5_hvm_inositol_external.py first.
The two human sections are from one donor. The four genes were nominated
from the exploratory screen, and the displayed external contrasts are paired
within biological donors/mice. No significance intervals are shown.
"""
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

from fig5_hvm_inositol_audit import MODULE, SAMPLES, REPO

COLORS = {'mouse': '#2C6FAC', 'human': '#C0392B'}


def style():
    mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
                         'font.size': 6, 'axes.labelsize': 6, 'axes.titlesize': 6.5, 'xtick.labelsize': 5.5,
                         'ytick.labelsize': 5.5, 'axes.linewidth': .55, 'axes.spines.top': False,
                         'axes.spines.right': False, 'xtick.major.size': 2, 'ytick.major.size': 2,
                         'xtick.major.pad': 1.5, 'ytick.major.pad': 1.5, 'axes.labelpad': 2,
                         'legend.frameon': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})


def section_style(i):
    return COLORS['mouse' if i < 2 else 'human'], '-' if i % 2 == 0 else '--'


def profile(ax, data, axis, target, ylim=None):
    ax.axvspan(.38, .64, color='#EEEEEE', lw=0, zorder=0)
    ax.axhline(0, color='#AAAAAA', lw=.55, ls=':')
    for i, sample in enumerate(SAMPLES):
        d = data[(data.axis == axis) & (data['sample'] == sample) & (data.target == target)].sort_values('position')
        if len(d) != 10:
            raise ValueError(f'Incomplete profile for {axis}, {sample}, {target}')
        color, ls = section_style(i)
        ax.plot(d.position, d.log2_rate - d.log2_rate.mean(), color=color, ls=ls, lw=1.25,
                marker='o' if i % 2 == 0 else 's', ms=2.0, mew=0)
    ax.set(xlim=(.14, .91), xticks=[.15,.4,.65,.9], xlabel='COAST PT position', ylim=ylim)


def label_panels(axes):
    for i, ax in enumerate(axes):
        ax.text(-.23, 1.11, chr(ord('a')+i), fontsize=8.5, fontweight='bold', transform=ax.transAxes)
        ax.title.set_fontweight('bold')


def save(fig, out, name, audit):
    if audit:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig, json_out=out / f'{name}.alignment.json', strict=True)
    fig.savefig(out / f'{name}.pdf')
    fig.savefig(out / f'{name}.svg')
    fig.savefig(out / f'{name}.png', dpi=300)
    fig.savefig(out / f'{name}.tiff', dpi=600)
    plt.close(fig)


def render(out, audit):
    style()
    data = pd.read_csv(out / 'profiles.csv').query("subset == 'all'")
    conditional = pd.read_csv(out / 'conditional_gradients.csv').query("subset == 'PT-S2_same_units' and target == 'module'")
    human = pd.read_csv(out / 'lake_donor_contrasts.csv')
    mouse = pd.read_csv(out / 'chen_mouse_contrasts.csv')
    human_s2 = pd.read_csv(out / 'lake_external_position.csv')
    mouse_s2 = pd.read_csv(out / 'census_mouse_external_position.csv')
    fig, axes = plt.subplots(1, 4, figsize=(7.2047, 2.6772), gridspec_kw={'wspace': .67})
    fig.subplots_adjust(left=.075, right=.98, bottom=.20, top=.77)
    for ax, axis, title in zip(axes[:2], ['reference', 'withheld'], ['Reference COAST', 'COAST without 73 genes']):
        profile(ax, data, axis, 'module', ylim=(-1.65, 1.65))
        ax.set_title(title)
    axes[0].set_ylabel('Module, centered log₂ CPM')
    axes[0].legend(handles=[Line2D([], [], color=COLORS['mouse'], label='Mouse, 2 kidneys'),
                            Line2D([], [], color=COLORS['human'], label='Human, 1 donor (2 sections)')],
                   loc='lower left', bbox_to_anchor=(-.01, 1.18), fontsize=5.5, handlelength=1.4, borderaxespad=0)
    a = axes[2]
    a.axhline(0, color='#999999', ls=':', lw=.65)
    for i, sample in enumerate(SAMPLES):
        color, _ = section_style(i)
        d = conditional[conditional['sample'] == sample].set_index('axis')
        r = d.loc[['reference','withheld'], 'conditional_rho'].to_numpy()
        a.plot([i-.11, i+.11], r, lw=.75, color=color)
        a.scatter(i-.11, r[0], s=15, color=color, lw=0, zorder=3)
        a.scatter(i+.11, r[1], s=18, facecolor='white', edgecolor=color, lw=.8, zorder=3)
    a.set(xlim=(-.5,3.5), xticks=range(4), xticklabels=['M1','M2','H1','H2'], ylabel='Adjusted Spearman ρ',
          ylim=(-.46,.46), title='Matched S2 interior')
    a.legend(handles=[Line2D([],[],marker='o',color='#555555',lw=0,ms=3,label='Reference'),
                      Line2D([],[],marker='o',color='#555555',mfc='white',lw=0,ms=3,label='Withheld')],
             fontsize=5.5, loc='lower left', bbox_to_anchor=(-.01,1.18), borderaxespad=0, handletextpad=.2)
    a.set_xlabel('Kidney / section')
    a = axes[3]
    a.axhline(0, color='#999999', ls=':', lw=.65)
    for i, (d, color) in enumerate([(mouse_s2, COLORS['mouse']), (human_s2, COLORS['human'])]):
        v = d.rho.to_numpy()
        a.scatter(i+np.linspace(-.10,.10,len(v)), v, s=17,color=color,alpha=.75,lw=0)
        a.plot([i-.16,i+.16],[np.median(v)]*2,color=color,lw=1.3)
    a.set(xlim=(-.45,1.45),xticks=[0,1],xticklabels=[f'Mouse\n(n={len(mouse_s2)})',f'Human\n(n={len(human_s2)})'],
          ylabel='Adjusted Spearman ρ',ylim=(-.46,.46),title='External S2 marker score')
    a.set_xlabel('Independent donors / mice')
    label_panels(axes)
    save(fig, out, 'fig5_hvm_inositol_candidate', audit)
    # External discrete labels independently validate the full-PT directions.
    fig, axes = plt.subplots(1,2,figsize=(3.5039,2.6772),gridspec_kw={'wspace':.64})
    fig.subplots_adjust(left=.18,right=.97,bottom=.20,top=.77)
    a = axes[0]
    a.axvline(0,color='#999999',ls=':',lw=.65)
    for i,g in enumerate(MODULE):
        for d, color, shift in [(mouse, COLORS['mouse'], -.16), (human, COLORS['human'], .16)]:
            v = d.loc[d.gene == g, 'contrast'].to_numpy()
            a.scatter(v, i+shift+np.linspace(-.055,.055,len(v)), s=12, color=color, alpha=.65, lw=0)
            a.plot([np.median(v)]*2, [i+shift-.12,i+shift+.12], color=color, lw=1.4)
    a.set(yticks=range(len(MODULE)), yticklabels=MODULE, ylim=(3.5,-.5), xlim=(-4.05,6.05),
          xticks=[-4,0,4], xlabel='S3 − S1 (log₂)', title='Segment contrasts')
    a.tick_params(axis='y', length=0)
    for tick in a.get_yticklabels():
        tick.set_fontstyle('italic')
    a.legend(handles=[Line2D([],[],marker='o',color=COLORS['mouse'],lw=0,ms=3,label='Mouse, 3 mice'),
                      Line2D([],[],marker='o',color=COLORS['human'],lw=0,ms=3,label='Human, 13 donors')],
             fontsize=5.5, loc='lower left', bbox_to_anchor=(-.01,1.18), borderaxespad=0, handletextpad=.2)
    a = axes[1]
    a.axhline(0,color='#999999',ls=':',lw=.65)
    for i,(d,color) in enumerate([(mouse_s2,COLORS['mouse']), (human_s2,COLORS['human'])]):
        v=d.module_late_minus_early.to_numpy()
        a.scatter(i+np.linspace(-.10,.10,len(v)),v,s=16,color=color,alpha=.75,lw=0)
        a.plot([i-.16,i+.16],[np.median(v)]*2,color=color,lw=1.3)
    a.set(xlim=(-.45,1.45),xticks=[0,1],xticklabels=[f'Mouse\n(n={len(mouse_s2)})',f'Human\n(n={len(human_s2)})'],
          ylabel='Late − early score (log₂)',title='S2 marker-score thirds')
    label_panels(axes)
    save(fig,out,'fig5_hvm_inositol_external',audit)
    # Individual member profiles retain raw direction and per-section variation.
    fig, axes = plt.subplots(1,4,figsize=(7.2047,2.3622),gridspec_kw={'wspace':.48})
    fig.subplots_adjust(left=.075,right=.98,bottom=.20,top=.75)
    for ax,gene in zip(axes,MODULE):
        profile(ax, data, 'withheld', gene)
        ax.set_title(gene, fontstyle='italic')
    axes[0].set_ylabel('Centered log₂ CPM')
    axes[0].legend(handles=[Line2D([],[],color=COLORS['mouse'],label='Mouse, 2 kidneys'),
                            Line2D([],[],color=COLORS['human'],label='Human, 1 donor (2 sections)')],
                   fontsize=5.5,loc='lower left',bbox_to_anchor=(-.01,1.18),borderaxespad=0, handlelength=1.4)
    label_panels(axes)
    save(fig, out, 'fig5_hvm_inositol_members', audit)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    p.add_argument('--audit-layout', action='store_true', help='run with the figure layout auditor on PYTHONPATH')
    args = p.parse_args()
    render(args.results_root / 'paper_figures/fig5/inositol_candidate', args.audit_layout)


if __name__ == '__main__':
    main()
