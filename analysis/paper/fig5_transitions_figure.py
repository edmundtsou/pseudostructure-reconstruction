"""Mouse-human figure, final row (panels f-h of Fig. 5 in draft 2): where the two PTs change, and which genes carry it.

  f  squared log2 change per step along the PT over all screened orthologs, per section (cross-validated, so a stretch
     without change reads 0); arrowheads, the species' two peaks; S2 band from the mouse segment labels
  g  change of every ortholog at the first and the second transition, mouse against human; filled, genes called in a
     species (|log2| >= 0.5 in both sections on the shared axis, on axes fitted without the gene, and after matching
     library size and mitochondrial share)
  h  one gene per pattern: position-binned means with the fitted NB curves

Inputs: <results-root>/paper_figures/fig5/transitions (fig5_transitions.py) and .../fig5/screen/all_curves.npz.

  python analysis/paper/fig5_transitions_figure.py   # writes <results-root>/paper_figures/fig5/transitions/row.{pdf,png,svg}
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SECTIONS = {'mouse': ('Ctrl1A2', 'Ctrl1A4'), 'human': ('HUK1_COR1', 'HUK1_MED1')}
COLOR = {'mouse': '#2C6FAC', 'human': '#C0392B', 'both': '#222222'}
GREY, BAND, WINDOW = '#C9C9C9', '#F1F1F1', (0.15, 0.9)
LABELS = {'first': {'Slc5a12': (-5, 9), 'Dpp4': (-34, -14), 'Vnn1': (8, -6), 'Lgmn': (4, -5), 'Slc22a12': (-6, 12), 'Slc5a10': (-2, 5),
                    'Slc22a7': (-24, 8), 'Acsm3': (-4, -9)},
          'second': {'Slc7a13': (4, -1), 'Slc6a18': (4, -1), 'Slc22a7': (-14, 5), 'Slc22a8': (4, -3), 'Pah': (-3, -8),
                     'Alpl': (-6, 6), 'Dcxr': (-24, 8), 'Slc7a7': (9, -5), 'Slc22a6': (-6, -9)}}
EXAMPLES = ('Alpl', 'Dpp4', 'Slc22a12', 'Slc6a18')
W_MM, H_MM = 183.0, 58.0


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    r5 = Path(p.parse_args().results_root) / 'paper_figures/fig5'
    out = r5 / 'transitions'
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'], 'font.size': 6,
        'axes.labelsize': 6, 'axes.titlesize': 6, 'xtick.labelsize': 5.5, 'ytick.labelsize': 5.5, 'axes.linewidth': 0.5,
        'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2, 'ytick.major.size': 2,
        'xtick.major.pad': 1.5, 'ytick.major.pad': 1.5, 'axes.labelpad': 2, 'axes.titlepad': 3, 'axes.spines.top': False,
        'axes.spines.right': False, 'legend.frameon': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'mathtext.default': 'regular'})
    R = pd.read_csv(out / 'rates.csv', index_col=['variant', 'position']).loc['shared axis']
    G = pd.read_csv(out / 'genes.csv', index_col='gene')
    peak = json.loads((out / 'summary.json').read_text())['peaks_shared_axis']
    info = pd.read_csv(r5 / 'screen/genes.csv', index_col='gene')
    s2 = float(info['b12'].iloc[0]), float(info['b23'].iloc[0])
    z = np.load(r5 / 'screen/all_curves.npz', allow_pickle=True)
    row = {g: i for i, g in enumerate(z['genes'].astype(str))}

    fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
    at = lambda x, top, w, h: fig.add_axes([x / W_MM, 1 - (top + h) / H_MM, w / W_MM, h / H_MM])  # noqa: E731
    letter = lambda x, s: fig.text(x / W_MM, 1 - 1 / H_MM, s, fontsize=9, fontweight='bold', va='top')  # noqa: E731

    def position_axis(ax, labels):
        ax.axvspan(*s2, color=BAND, lw=0, zorder=0)
        ax.set(xlim=WINDOW, xticks=[0.25, 0.5, 0.75])
        ax.set_xticklabels(['0.25', '0.50', '0.75'] if labels else [])

    letter(1, 'f')
    for i, (sp, secs) in enumerate(SECTIONS.items()):
        ax = at(11, 8 + 21.5 * i, 43, 18.5)
        position_axis(ax, i == 1)
        for s, ls in zip(secs, ('-', '--')):
            ax.plot(R.index, R[s], color=COLOR[sp], ls=ls, lw=1.1)
        top = R[list(secs)].max(axis=1)
        for x in peak[sp].values():
            ax.plot(x, top[x] + 0.1 * top.max(), marker='v', ms=3, color='#222222', mew=0, clip_on=False)
        ax.set_ylim(0, 1.22 * top.max())
        ax.text(0.02, 0.97, sp, transform=ax.transAxes, va='top', fontsize=6, fontweight='bold', color='#222222')
        if i == 0:
            for lab, x in zip(('S1', 'S2', 'S3'), (np.mean([WINDOW[0], s2[0]]), np.mean(s2), np.mean([s2[1], WINDOW[1]]))):
                ax.text(x, 1.02, lab, transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=5.5)
            ax.legend(handles=[Line2D([], [], color='#222222', lw=1, ls=ls, label=f'section {n}') for n, ls in ((1, '-'), (2, '--'))],
                      loc='upper left', bbox_to_anchor=(0.2, 0.88), fontsize=5.5, handlelength=1.8, borderpad=0, labelspacing=0.2)
    ax.set_xlabel('position along PT')
    fig.text(1.2 / W_MM, 1 - 28 / H_MM, 'change per step (log$_2$ squared, all genes)', rotation=90, va='center', ha='left')

    letter(56, 'g')
    for i, b in enumerate(('first', 'second')):
        ax = at(64.5 + 35 * i, 8, 32, 40)
        m, h = G[f'mouse {b}'], G[f'human {b}']
        cm, ch = G[f'mouse {b} call'] != 0, G[f'human {b} call'] != 0
        ax.axhline(0, color='#9A9A9A', lw=0.4, zorder=0)
        ax.axvline(0, color='#9A9A9A', lw=0.4, zorder=0)
        ax.plot([-5, 5], [-5, 5], color='#9A9A9A', lw=0.4, ls=':', zorder=0)
        ax.scatter(m[~cm & ~ch], h[~cm & ~ch], s=1.5, color=GREY, lw=0, rasterized=True)
        for k, c in ((cm & ~ch, 'mouse'), (ch & ~cm, 'human'), (cm & ch, 'both')):
            ax.scatter(m[k], h[k], s=8, color=COLOR[c], ec='white', lw=0.25, zorder=3,
                       label={'mouse': 'mouse only', 'human': 'human only', 'both': 'both'}[c])
        for g, off in LABELS[b].items():
            ax.annotate(g, (m[g], h[g]), xytext=off, textcoords='offset points', fontsize=5, fontstyle='italic', zorder=4,
                        arrowprops=dict(arrowstyle='-', lw=0.35, color='#777777', shrinkA=0, shrinkB=1.5) if np.hypot(*off) > 9 else None)
        ax.set(xlim=(-5, 3.8), ylim=(-3.8, 3.8), xticks=[-4, -2, 0, 2], yticks=[-2, 0, 2], title=f'{b} transition',
               xlabel='mouse change (log$_2$)')
        if i == 0:
            ax.set_ylabel('human change (log$_2$)', labelpad=0)
            ax.legend(loc='upper left', fontsize=5.5, handletextpad=0.1, borderpad=0, labelspacing=0.25, borderaxespad=0.2)
        else:
            ax.set_yticklabels([])

    letter(135, 'h')
    grid = z['grid']
    for i, g in enumerate(EXAMPLES):
        ax = at(144 + 20.5 * (i % 2), 8 + 22.5 * (i // 2), 16, 17.5)
        position_axis(ax, i > 1)
        for sp, secs in SECTIONS.items():
            for s, ls, fill in zip(secs, ('-', '--'), (True, False)):
                k = (grid >= WINDOW[0]) & (grid <= WINDOW[1])
                ax.plot(grid[k], z[f'curve|{s}'][row[g]][k], color=COLOR[sp], ls=ls, lw=0.9)
                bx, by = z[f'bin_x|{s}'][row[g]], z[f'bins|{s}'][row[g]]
                k = np.isfinite(by) & (bx >= WINDOW[0]) & (bx <= WINDOW[1])
                ax.plot(bx[k], by[k], 'o', ms=1.6, mfc=COLOR[sp] if fill else 'white', mec=COLOR[sp], mew=0.4, zorder=3)
        ax.set_title(g, fontstyle='italic', pad=2)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4, integer=True))
    fig.text(136.5 / W_MM, 1 - 28 / H_MM, 'expression (log$_2$ CP10K)', rotation=90, va='center', ha='left')
    fig.text((144 + 18.25) / W_MM, 1 - 53.3 / H_MM, 'position along PT', ha='center', va='center')

    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(out / f'row.{ext}', dpi=400)


if __name__ == '__main__':
    main()
