#!/usr/bin/env python3
"""Supplementary Fig. 9 | Cell-level, gene-withheld, and spatial validation of
the HAAO-ACMSD de novo NAD+ branch (Fig. 5e-g).

Four panels:
  a, PT-assigned Bin2Cell single-cell expression profiles (fraction of section
     peak across 20 PT bins) for SLC6A19, QPRT, HAAO, and ACMSD on the shared
     COAST axis (2 mouse kidneys in blue, 2 human cortical sections in red).
  b, Robustness across 5 gene-withheld COAST refits (left: cross-species profile
     correlation r in PT-assigned cells) and tubule neighborhood contamination
     filters (right: late-minus-early log2 fold change across all tubules,
     cleanest half per bin, and late tubules with <=10% early-PT neighbors).
  c, Whole-section spatial maps of ACMSD log2(CPM + 1) across PT cross-sections
     in representative mouse (Ctrl1A2) and human cortex (HUK1_COR1) sections.
  d, Mouse AKI segment-level expression (CPM) of the kynurenine/NAD+ branch
     enzymes (Haao, Aldh8a1, Aspdh, Acmsd) in control vs AKI kidneys, showing
     marked late-PT (S3) vulnerability of Haao, Aldh8a1, and Aspdh.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis/paper'))
sys.path.insert(0, str(REPO / 'analysis/paper/spatial_compare'))

from common import PT, load_run

WIDTH_MM, HEIGHT_MM = 183.0, 152.0
MOUSE = '#235B85'
HUMAN = '#C0302B'
HAAO_COL = '#1B7F79'
ACMSD_COL = '#C0302B'
GREY = '#CCCCCC'
S1_BG, S2_BG, S3_BG = '#EBF2FA', '#EEF6EE', '#FBF1E7'
ACMSD_CMAP = LinearSegmentedColormap.from_list('acmsd_spatial', ['#F3EEEA', '#E8A598', '#C0302B', '#6E0D0A'])


def axes_at(fig, x: float, top: float, w: float, h: float):
    return fig.add_axes([x / WIDTH_MM, 1.0 - (top + h) / HEIGHT_MM, w / WIDTH_MM, h / HEIGHT_MM])


def heading(fig, letter: str, title: str, x: float, top: float):
    fig.text(x / WIDTH_MM, 1.0 - top / HEIGHT_MM, letter, fontsize=9.0, weight='bold', va='top')
    fig.text((x + 4.2) / WIDTH_MM, 1.0 - top / HEIGHT_MM, title, fontsize=6.6, weight='bold', va='top')


def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
        'font.size': 5.8,
        'axes.labelsize': 5.8,
        'axes.titlesize': 6.0,
        'xtick.labelsize': 5.2,
        'ytick.labelsize': 5.2,
        'axes.linewidth': 0.55,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'xtick.major.size': 2.0,
        'ytick.major.size': 2.0,
        'xtick.major.pad': 1.5,
        'ytick.major.pad': 1.5,
        'axes.labelpad': 2.0,
        'legend.frameon': False,
        'pdf.fonttype': 42,
        'svg.fonttype': 'none',
        'mathtext.default': 'regular',
    })


def smooth_edge(v: np.ndarray) -> np.ndarray:
    k = np.array([0.25, 0.5, 0.25])
    return np.convolve(np.pad(v, 1, 'edge'), k, 'valid')


def make_figure(results_root: Path, out_dir: Path) -> None:
    style()
    nad_dir = results_root / 'paper_figures/fig5/nad_acmsd_expansion'
    prof = pd.read_csv(nad_dir / 'branch_pt_cells_profiles.csv')
    met = pd.read_csv(nad_dir / 'branch_pt_cells_metrics.csv')
    clean = pd.read_csv(nad_dir / 'branch_clean_neighborhood.csv')
    aki_seg = pd.read_csv(nad_dir / 'aki_pathway_segment_cpm.csv')

    # Load spatial coordinates and ACMSD CPM for panel c
    ps, _, x, gg = load_run(results_root, 'hvm', counts=True)
    gg = pd.Index(gg)
    lib = np.asarray(x.sum(1)).ravel().astype(float)
    acmsd_idx = int(gg.get_loc('Acmsd'))
    acmsd_cnt = np.asarray(x[:, acmsd_idx].todense()).ravel().astype(float)
    ps['acmsd_log2cpm'] = np.log2(1.0 + acmsd_cnt / np.maximum(lib, 1.0) * 1e6)

    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), dpi=300)

    # ------------------------------------------------------------------
    # Panel a: PT-assigned single-cell profiles (2x2 mini-grid on top-left)
    heading(fig, 'a', 'PT-assigned single-cell profiles along COAST axis', 3.0, 2.5)
    genes_a = [('Slc6a19', 'SLC6A19'), ('Qprt', 'QPRT'), ('Haao', 'HAAO'), ('Acmsd', 'ACMSD')]
    ref_prof = prof[prof['axis'] == 'reference']
    ref_met = met[met['axis'] == 'reference'].set_index('gene')

    sub_coords = [(12.0, 12.0), (50.0, 12.0), (12.0, 41.0), (50.0, 41.0)]
    for (g, lab), (x0, y0) in zip(genes_a, sub_coords):
        ax = axes_at(fig, x0, y0, 33.0, 22.0)
        ax.axvspan(0.10, 0.325, color=S1_BG, lw=0, zorder=0)
        ax.axvspan(0.325, 0.693, color=S2_BG, lw=0, zorder=0)
        ax.axvspan(0.693, 0.90, color=S3_BG, lw=0, zorder=0)
        for sec, col, ls in [('Ctrl1A2', MOUSE, '-'), ('Ctrl1A4', MOUSE, '--'),
                             ('HUK1_COR1', HUMAN, '-'), ('HUK1_MED1', HUMAN, '--')]:
            sub = ref_prof[(ref_prof['gene'] == g) & (ref_prof['sample'] == sec)].sort_values('position')
            y = smooth_edge(sub['cpm'].to_numpy(float))
            y = y / max(float(y.max()), 1e-6)
            ax.plot(sub['position'].to_numpy(float), y, color=col, ls=ls, lw=1.0)
        r_val = float(ref_met.loc[g, 'mh']) if g in ref_met.index else np.nan
        ax.set_title(f'{lab} (r = {r_val:+.2f})', fontsize=5.8, fontweight='bold', pad=1.5)
        ax.set_xlim(0.10, 0.90)
        ax.set_ylim(0.0, 1.08)
        ax.set_xticks([0.2, 0.5, 0.8])
        ax.set_yticks([0.0, 0.5, 1.0])
        if x0 > 20:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel('Fraction of peak')
        if y0 < 30:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel('PT position')

    fig.legend(handles=[
        Line2D([0], [0], color=MOUSE, lw=1.1, label='Mouse (2 kidneys)'),
        Line2D([0], [0], color=HUMAN, lw=1.1, label='Human cortex (2 sections)'),
    ], loc='upper left', bbox_to_anchor=(0.06, 0.538), ncol=2, fontsize=5.0, frameon=False)

    # ------------------------------------------------------------------
    # Panel b: Gene-withheld refits (left) + clean-neighborhood filters (right)
    heading(fig, 'b', 'Gene-withheld refits and contamination-filter checks', 93.0, 2.5)
    ax_b1 = axes_at(fig, 102.0, 13.0, 32.0, 48.0)
    genes_b = [('Slc6a19', 'SLC6A19'), ('Haao', 'HAAO'), ('Acmsd', 'ACMSD')]
    xb = np.arange(len(genes_b))
    for i, (g, lab) in enumerate(genes_b):
        wh = met[(met['gene'] == g) & (met['axis'] != 'reference')]['mh'].to_numpy(float)
        rf = float(ref_met.loc[g, 'mh'])
        col = ACMSD_COL if g == 'Acmsd' else HAAO_COL
        ax_b1.scatter(np.full_like(wh, i) + np.linspace(-0.14, 0.14, len(wh)), wh,
                      s=14, color=col, alpha=0.85, zorder=4, label='5 gene-withheld axes' if i == 1 else None)
        ax_b1.scatter(i, rf, s=26, facecolors='white', edgecolors='#222222', lw=0.9, marker='D', zorder=5,
                      label='Reference axis' if i == 1 else None)
        ax_b1.plot([i - 0.22, i + 0.22], [np.median(wh), np.median(wh)], color='#222222', lw=1.0, zorder=3)
    ax_b1.axhline(0, color='#666666', lw=0.5, ls=':')
    ax_b1.set_xticks(xb)
    ax_b1.set_xticklabels([g[1] for g in genes_b])
    ax_b1.set_ylim(-1.05, 1.08)
    ax_b1.set_ylabel('Human–mouse profile r (PT cells)')
    ax_b1.set_title('Gene-withheld axes', fontsize=5.8, pad=2)
    ax_b1.legend(loc='lower left', fontsize=4.6, handletextpad=0.3)

    ax_b2 = axes_at(fig, 145.0, 13.0, 34.0, 48.0)
    scopes = [('all', 'All\ntubules'), ('clean_half', 'Cleanest\nhalf'), ('no_early_neighbor_late', 'Low early\nneighbor')]
    xs = np.arange(len(scopes))
    for i, (sc, lab) in enumerate(scopes):
        for sp_name, secs, col, off in [('Mouse', ['Ctrl1A2', 'Ctrl1A4'], MOUSE, -0.15),
                                        ('Human', ['HUK1_COR1', 'HUK1_MED1'], HUMAN, 0.15)]:
            vals = clean[(clean['gene'] == 'Acmsd') & (clean['scope'] == sc) & (clean['sample'].isin(secs))]['lfc'].to_numpy(float)
            ax_b2.bar(i + off, vals.mean(), width=0.26, color=col, alpha=0.25, edgecolor=col, lw=0.7)
            for j, v in enumerate(vals):
                ax_b2.scatter(i + off + (-0.04 if j == 0 else 0.04), v, s=14, color=col,
                              marker=('o' if j == 0 else 's'), zorder=4)
    ax_b2.axhline(0, color='#444444', lw=0.6)
    ax_b2.set_xticks(xs)
    ax_b2.set_xticklabels([s[1] for s in scopes])
    ax_b2.set_ylabel('ACMSD late − early log₂ FC')
    ax_b2.set_title('Contamination filters', fontsize=5.8, pad=2)
    ax_b2.set_ylim(-4.8, 1.8)

    # ------------------------------------------------------------------
    # Panel c: Spatial maps of ACMSD in Mouse (Ctrl1A2) and Human (HUK1_COR1)
    heading(fig, 'c', 'Spatial maps of ACMSD along PT cross-sections', 3.0, 77.0)
    sp_panels = [
        ('Ctrl1A2', 'Mouse control (Ctrl1A2)', 5.0, 86.0),
        ('HUK1_COR1', 'Human cortex (HUK1_COR1)', 48.0, 86.0),
    ]
    for sec, title, x0, y0 in sp_panels:
        ax = axes_at(fig, x0, y0, 40.0, 52.0)
        sub = ps[ps['sample'] == sec]
        non_pt = sub[~sub['segment_class'].isin(PT)]
        pt_sub = sub[sub['segment_class'].isin(PT)].sort_values('acmsd_log2cpm')
        ax.scatter(non_pt['x_um'], non_pt['y_um'], s=1.0, c='#E2E2E2', lw=0, rasterized=True)
        vmin = float(np.quantile(pt_sub['acmsd_log2cpm'], 0.05))
        vmax = float(np.quantile(pt_sub['acmsd_log2cpm'], 0.98))
        sc_m = ax.scatter(pt_sub['x_um'], pt_sub['y_um'], s=1.6, c=pt_sub['acmsd_log2cpm'],
                          cmap=ACMSD_CMAP, vmin=vmin, vmax=max(vmax, vmin + 1.0), lw=0, rasterized=True)
        ax.set_aspect('equal')
        ax.axis('off')
        ax.set_title(title, fontsize=5.8, pad=1.5)
        # 1-mm scale bar
        xmin, xmax = ax.get_xlim()
        ymin, ymax = ax.get_ylim()
        sb_x0 = xmin + 0.05 * (xmax - xmin)
        sb_y = ymin + 0.04 * (ymax - ymin)
        ax.plot([sb_x0, sb_x0 + 1000.0], [sb_y, sb_y], color='#222222', lw=1.2)
        ax.text(sb_x0 + 500.0, sb_y + 0.025 * (ymax - ymin), '1 mm', ha='center', va='bottom', fontsize=4.8)
        # Mini horizontal colorbar under each map
        cax = axes_at(fig, x0 + 6.0, y0 + 54.0, 28.0, 2.4)
        cb = fig.colorbar(sc_m, cax=cax, orientation='horizontal')
        cb.ax.tick_params(labelsize=4.6, length=1.5, pad=1.0)
        cb.set_label('ACMSD log₂(CPM + 1)', fontsize=4.8, labelpad=1.0)

    # ------------------------------------------------------------------
    # Panel d: Mouse AKI late-PT vulnerability of the kynurenine/NAD+ branch
    heading(fig, 'd', r'Mouse AKI suppression of late-PT kynurenine/NAD$^+$ enzymes', 93.0, 77.0)
    ax_d = axes_at(fig, 105.0, 88.0, 73.0, 50.0)
    genes_d = [('Haao', 'Haao\n(PT-S3)'), ('Aldh8a1', 'Aldh8a1\n(PT-S3)'),
               ('Aspdh', 'Aspdh\n(PT-S3)'), ('Acmsd', 'Acmsd\n(PT-S1)')]
    segs_d = {'Haao': 'PT-S3', 'Aldh8a1': 'PT-S3', 'Aspdh': 'PT-S3', 'Acmsd': 'PT-S1'}
    xd = np.arange(len(genes_d))
    aki_stats = []
    for i, (g, lab) in enumerate(genes_d):
        seg = segs_d[g]
        ctrl_v = aki_seg[(aki_seg['gene'] == g) & (aki_seg['segment'] == seg) & (aki_seg['sample'].isin(['Ctrl1A2', 'Ctrl1A4']))]['cpm'].to_numpy(float)
        aki_v = aki_seg[(aki_seg['gene'] == g) & (aki_seg['segment'] == seg) & (aki_seg['sample'].isin(['IR2A2', 'IR2A4']))]['cpm'].to_numpy(float)
        aki_stats.append({'gene': g, 'segment': seg, 'ctrl': ctrl_v.tolist(), 'aki': aki_v.tolist()})
        for vals, col, off in ((ctrl_v, MOUSE, -0.17), (aki_v, HUMAN, 0.17)):
            ax_d.bar(i + off, vals.mean(), width=0.30, color=col, alpha=0.28, edgecolor=col, lw=0.7)
            for j, v in enumerate(vals):
                ax_d.scatter(i + off + (-0.05 if j == 0 else 0.05), v, s=16, color=col,
                             marker=('o' if j == 0 else 's'), zorder=4)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([g[1] for g in genes_d])
    ax_d.set_ylabel('Segment pseudobulk CPM')
    ax_d.set_ylim(0, 680)
    ax_d.legend(handles=[
        mpl.patches.Patch(fc=MOUSE, alpha=0.35, ec=MOUSE, label='Control mouse (2 kidneys)'),
        mpl.patches.Patch(fc=HUMAN, alpha=0.35, ec=HUMAN, label='AKI mouse (2 kidneys)'),
    ], loc='upper right', fontsize=5.0)

    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'svg'):
        fig.savefig(out_dir / f'supp_fig9_nad_controls.{ext}', dpi=300)
    plt.close(fig)

    summary = {
        'pt_cell_ref_r': {g: float(ref_met.loc[g, 'mh']) for g in ['Slc6a19', 'Qprt', 'Haao', 'Acmsd']},
        'pt_cell_withheld_median_r': {
            g: float(np.median(met[(met['gene'] == g) & (met['axis'] != 'reference')]['mh']))
            for g in ['Slc6a19', 'Haao', 'Acmsd']
        },
        'aki_segment_cpm': aki_stats,
    }
    (out_dir / 'supp_fig9_nad_controls_stats.json').write_text(json.dumps(summary, indent=2))
    print('Wrote', out_dir / 'supp_fig9_nad_controls.pdf')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    p.add_argument('--out-dir', type=Path, default=None)
    args = p.parse_args()
    out_dir = args.out_dir or (args.results_root / 'paper_figures/supplementary')
    make_figure(args.results_root, out_dir)


if __name__ == '__main__':
    main()
