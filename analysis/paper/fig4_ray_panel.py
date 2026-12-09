"""Append Panel f (1D-to-2D cortical labyrinth -> medullary-ray transition) to Main Fig. 4.

Reads results/paper_figures/fig5/mouse_human/fig4_mouse_human.png (panels a-e) and
results/paper_figures/fig5/medullary_ray/{pt_ray_distances.parquet,ray_curves.csv,ray_summary.json},
and renders the complete 6-panel Main Fig. 4 to results/paper_figures/main/fig4_mouse_human.{pdf,png}.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
PX_UM = 0.44068


def build_fig4_with_ray(root: Path):
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
        'xtick.labelsize': 6, 'ytick.labelsize': 6, 'axes.linewidth': 0.5,
        'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    })
    top_img = mpimg.imread(root / 'paper_figures' / 'fig5' / 'mouse_human' / 'fig4_mouse_human.png')
    ray_dir = root / 'paper_figures' / 'fig5' / 'medullary_ray'
    pt_ray = pd.read_parquet(ray_dir / 'pt_ray_distances.parquet')
    curves = pd.read_csv(ray_dir / 'ray_curves.csv')
    summ = json.loads((ray_dir / 'ray_summary.json').read_text())

    # Load AL/CD positions for HUK1_COR1 spatial map
    p2 = ad.read_h5ad(root / 'coast_runs' / 'hvm' / '03_integration' / 'pass2.h5ad')
    ps = pd.read_parquet(root / 'coast_runs' / 'hvm' / '04_pseudospace' / 'pseudospace.parquet').loc[p2.obs_names]
    cor_ray = p2.obs.loc[(ps['sample'] == 'HUK1_COR1') & (ps['coarse_class'].isin(['AL', 'CD']))]
    cor_pt = pt_ray[pt_ray['sample'] == 'HUK1_COR1']

    h_top, w_top = top_img.shape[:2]
    fig_w = 7.2
    top_h = fig_w * (h_top / w_top)
    bot_h = 2.35
    fig = plt.figure(figsize=(fig_w, top_h + bot_h + 0.2), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[top_h, bot_h], hspace=0.06, left=0.01, right=0.99, top=0.995, bottom=0.04)

    ax_top = fig.add_subplot(gs[0])
    ax_top.imshow(top_img)
    ax_top.axis('off')

    bot = gs[1].subgridspec(1, 2, width_ratios=[1.05, 1.25], wspace=0.28)
    ax_map = fig.add_subplot(bot[0])
    ax_map.scatter(cor_ray['centroid_x'].to_numpy(float) * PX_UM / 1000.0,
                   cor_ray['centroid_y'].to_numpy(float) * PX_UM / 1000.0,
                   c='#333333', s=3.5, alpha=0.55, linewidths=0, label='TAL / CCD (medullary rays)')
    sc = ax_map.scatter(cor_pt['x_px'].to_numpy(float) * PX_UM / 1000.0,
                        cor_pt['y_px'].to_numpy(float) * PX_UM / 1000.0,
                        c=cor_pt['xq'].to_numpy(float), cmap='plasma', vmin=0, vmax=1, s=2.2, linewidths=0)
    ax_map.set_aspect('equal')
    ax_map.invert_yaxis()
    ax_map.set_xlabel('Human cortex x (mm)')
    ax_map.set_ylabel('y (mm)')
    ax_map.set_title('Human cortex (HUK1_COR1): late PT in medullary rays', fontsize=7.0, pad=3)
    ax_map.legend(fontsize=5.2, loc='lower right', markerscale=1.8)
    cbar = fig.colorbar(sc, ax=ax_map, fraction=0.04, pad=0.02)
    cbar.set_label('COAST position', fontsize=5.5)
    cbar.ax.tick_params(labelsize=5.5)
    ax_map.text(-0.08, 1.05, 'f', transform=ax_map.transAxes, fontsize=10, fontweight='bold')

    ax_cur = fig.add_subplot(bot[1])
    ax_cur.axvspan(0.324, 0.677, color='0.94', zorder=0)
    styles = [
        ('Ctrl1A2', '#275D83', '-', 'Mouse Ctrl1A2'),
        ('Ctrl1A4', '#275D83', '--', 'Mouse Ctrl1A4'),
        ('HUK1_COR1', '#d0352b', '-', 'Human COR1'),
        ('HUK1_MED1', '#d0352b', '--', 'Human MED1'),
    ]
    for sec, col, ls, lbl in styles:
        sub = curves[curves['sample'] == sec]
        ax_cur.plot(sub['xq'], sub['median_dist_um'], color=col, ls=ls, lw=1.25, label=lbl)
    ax_cur.axvline(0.36, color='#275D83', lw=0.7, ls=':')
    ax_cur.axvline(0.65, color='#d0352b', lw=0.7, ls=':')
    ax_cur.text(0.37, 152, 'Mouse wave 1\n(in labyrinth)', fontsize=5.2, color='#275D83', va='top')
    ax_cur.text(0.66, 152, 'Human switch\n(ray entry, 0.65)', fontsize=5.2, color='#d0352b', va='top')
    ax_cur.set_xlabel('COAST position (pooled-mouse quantile)')
    ax_cur.set_ylabel('Distance to nearest TAL/CCD (µm)')
    ax_cur.set_title('1D switch vs 2D medullary-ray entry', fontsize=7.0, pad=3)
    ax_cur.legend(fontsize=5.2, loc='lower left', ncol=2)

    out_main = root / 'paper_figures' / 'main'
    out_main.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_main / 'fig4_mouse_human.pdf')
    fig.savefig(out_main / 'fig4_mouse_human.png', dpi=300)
    plt.close(fig)
    print('Rendered 6-panel Fig. 4 with medullary-ray Panel f:', summ['HUK1_COR1']['drop_xq'], summ['HUK1_MED1']['drop_xq'])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    build_fig4_with_ray(Path(args.results_root))


if __name__ == '__main__':
    main()
