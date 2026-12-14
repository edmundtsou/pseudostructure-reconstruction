"""Candidate extended data figure for the PT residual analysis. Run after residuals.py."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

from _roots import OUT

IR = ['IR2A2', 'IR2A4']
CTRL = ['Ctrl1A2', 'Ctrl1A4']
COLORS = ['#687889', '#687889', '#af4222', '#af4222']
MARKS = ['o', '^', 'o', '^']


def figure(out):
    d = pd.read_parquet(out / 'profiles.parquet')
    mouse = pd.read_csv(out / 'mouse.csv').query("target == 'Fibrinogen'")
    external = pd.read_csv(out / 'external.csv').query("model == 'adjusted'")
    public = external[external.target == 'Fibrinogen'].copy()
    public['lrg'] = public['sample'].map(external[external.target == 'Lrg1'].set_index('sample').cross_fib_delta)
    check = pd.read_csv(out / 'matched.csv').query("model == 'adjusted'").set_index('sample')
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 7, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none', 'axes.linewidth': .65, 'axes.spines.top': False,
                         'axes.spines.right': False, 'legend.frameon': False, 'lines.linewidth': 1.15,
                         'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.titlepad': 8})
    fig, axes = plt.subplots(2, 3, figsize=tuple(np.array([183, 129]) / 25.4))
    fig.subplots_adjust(left=.078, right=.982, top=.925, bottom=.125, wspace=.49, hspace=.64)
    a, b, c, e, f, g = axes.flat
    titles = ['Fibrinogen RNA along the PT', 'Residuals in injured mouse 1', 'Residuals in injured mouse 2',
              'Local similarity in PT profiles', 'Public Visium sections', 'Marker detection after injury']
    for ax, letter, title in zip(axes.flat, 'abcdef', titles):
        ax.text(-.23, 1.085, letter, transform=ax.transAxes, weight='bold', fontsize=9)
        ax.set_title(title, loc='left', fontsize=7.2, fontweight='bold')
    for i, s in enumerate(CTRL + IR):
        part = d[d['sample'] == s]
        means = part.groupby(pd.cut(part.pseudospace, np.linspace(0, 1, 21), include_lowest=True),
                             observed=True)[['pseudospace', 'Fibrinogen']].mean()
        a.plot(means.pseudospace, means.Fibrinogen, color=COLORS[i], ls=['-', '--'][i % 2],
               label=['Control 1', 'Control 2', 'Injured 1', 'Injured 2'][i])
    a.set(xlabel='COAST position', ylabel='Mean ln(1 + counts per 10,000)', xlim=(0, 1), ylim=(0, None))
    a.legend(loc='center left', fontsize=6, handlelength=1.6, borderaxespad=.3)
    cmap = LinearSegmentedColormap.from_list('residual', ['#155575', '#e2e5e5', '#bb3b1e'])
    for ax, s in zip([b, c], IR):
        part = d[d['sample'] == s]
        u, v = part.u / 1000., part.v / 1000.
        # Retain native tissue geometry and identical physical scale across both maps.
        box = ax.get_position()
        span = 7.2 * (box.width * 183) / (box.height * 129)
        ax.set(xlim=(-span/2, span/2), ylim=(3.6, -3.6))
        ax.scatter(u - (u.max()+u.min())/2, v - (v.max()+v.min())/2, s=1.7, linewidths=0,
                   c=part.Fibrinogen_resid, cmap=cmap, vmin=-1.8, vmax=1.8, rasterized=True)
        ax.axis('off')
        ax.plot([-span/2, 1-span/2], [3.45]*2, color='#202020', lw=1.1)
        ax.text(1.14-span/2, 3.45, '1 mm', va='center', fontsize=6)
    key = fig.add_axes([.568, .54, .225, .012])
    key.imshow(np.linspace(-1.8, 1.8, 256)[None, :], aspect='auto', cmap=cmap, extent=(-1.8, 1.8, 0, 1))
    key.set(yticks=[], xticks=[-1.8, 0, 1.8], xticklabels=['−1.8', '0', '+1.8'])
    key.tick_params(labelsize=6, pad=1)
    key.spines[:].set_visible(False)
    key.text(1.11, .5, 'Residual (s.d.)', transform=key.transAxes, va='center', fontsize=6.5)
    for ax in (e, f, g):
        ax.axhline(0, lw=.65, ls='--', color='.55', zorder=0)
    for i, s in enumerate(CTRL + IR):
        row = mouse[mouse['sample'] == s].set_index('model')
        values = [row.at['adjusted', 'delta'], row.at['blind', 'delta'], row.at['core', 'delta'],
                  check.at[s, 'matched_delta']]
        e.scatter(np.arange(4) + (i - 1.5)*.13, values, c=COLORS[i], marker=MARKS[i], s=14)
    e.set(xticks=range(4), xticklabels=['Full', 'Blind', 'Core', 'Matched'],
          ylabel='Near − far similarity', xlim=(-.5, 3.5))
    e.tick_params(axis='x', labelsize=6.3)
    groups = [('Cheung', 'quiescent'), ('Cheung', '12 h'), ('Cheung', 'day 1'),
              ('Gharaie', 'control'), ('Gharaie', '24 h')]
    for i, (dataset, time) in enumerate(groups):
        group = public[(public.dataset == dataset) & (public.time == time)]
        x = i + np.linspace(-.18, .18, len(group))
        color = COLORS[0 if i in (0, 3) else 2]
        f.vlines(x, group.lrg, group.delta, color='#c3cace', lw=.65)
        f.scatter(x, group.delta, c=color, s=12, zorder=3)
        f.scatter(x, group.lrg, facecolors='white', edgecolors=color, linewidths=.8, s=11, zorder=4)
    for face, label in [('#4e5359', 'FIB × FIB'), ('white', 'FIB × Lrg1')]:
        f.scatter([], [], facecolors=face, edgecolors='#4e5359', s=10, label=label)
    f.legend(loc='upper left', fontsize=6, borderaxespad=.15, handletextpad=.08, ncol=2, columnspacing=.6)
    f.set_ylim(-.085, .42)
    f.set(xticks=range(5), xticklabels=['Ctrl', '12 h', '24 h', 'Ctrl', '24 h'],
          ylabel='Near − far similarity', xlim=(-.5, 4.5))
    f.tick_params(axis='x', labelsize=6.2)
    f.axvline(2.5, ymax=.84, lw=.5, color='.8')
    for xpos, label in [(.30, 'Cheung'), (.80, 'Gharaie')]:
        f.text(xpos, -.21, label, ha='center', transform=f.transAxes, fontsize=6.5)
    for i, s in enumerate(IR):
        g.scatter(np.arange(3) + (i-.5)*.19, check.loc[s, ['Lrg1_adj_pp', 'Havcr1_adj_pp', 'mitotic_adj_pp']],
                  marker=MARKS[i+2], color=COLORS[i+2], label=f'Mouse {i+1}', s=18)
    g.set(xticks=range(3), xticklabels=['Lrg1', 'Havcr1', 'Mki67 or\nTop2a'], xlim=(-.5, 2.5),
          ylabel='High − low (percentage points)', ylim=(-17, 32))
    g.tick_params(axis='x', labelsize=6.5)
    g.legend(loc='upper right', fontsize=6.2, handletextpad=.1)
    fig.canvas.draw()
    name = out / 'pt_residuals'
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        print('Optional publication alignment audit unavailable')
    else:
        require_matplotlib_panel_alignment(fig, json_out=name.with_suffix('.alignment.json'), exclude_axes=[key], strict=True)
    fig.savefig(name.with_suffix('.pdf'), dpi=600)
    fig.savefig(name.with_suffix('.svg'), dpi=600)
    fig.savefig(name.with_suffix('.png'), dpi=300)
    fig.savefig(name.with_suffix('.tiff'), dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


if __name__ == '__main__':
    figure(Path(OUT))
