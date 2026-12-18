"""COAST on cleanly segmented MERFISH mouse liver hepatocytes (Figshare 19310672).

Tests the boundary condition recorded in docs/knowledge.json (X-002): Visium HD
square grid tiles of human liver failed (Spearman 0.01-0.47 vs PC1 0.60), whereas
cleanly cell-segmented pure hepatocytes recover repeating hepatic lobule zonation
without using spatial coordinates, vascular labels, or hepatocyte zone annotations.

Independent physical ground truth:
  For each hepatocyte, d_portal / (d_portal + d_central) using ONLY non-hepatocyte
  landmark cells (periportal endothelial + bile duct epithelial vs pericentral
  endothelial cells).

Outputs (under <out-dir>, default results/other_tissues/liver_merfish/):
  - summary.json
  - fig_liver_merfish.{pdf,png}
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import coast
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[3]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--data-dir',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')) / 'external' / 'other_tissues' / 'liver_merfish',
    )
    parser.add_argument(
        '--out-dir',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')) / 'other_tissues' / 'liver_merfish',
    )
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(args.data_dir / 'MERFISH_liver_object.h5ad')
    xy = np.asarray(a.obsm['spatial'], dtype=float)

    pp_mask = a.obs['free_annotation'].isin(['periportal endothelial cell', 'bile duct epithelial cell']).to_numpy()
    pc_mask = (a.obs['free_annotation'] == 'pericentral endothelial cell').to_numpy()
    hep_mask = a.obs['free_annotation'].isin(['periportal hepatocyte', 'pericentral hepatocyte']).to_numpy()

    xy_hep = xy[hep_mask]
    d_pp = cKDTree(xy[pp_mask]).query(xy_hep, k=5)[0].mean(axis=1)
    d_pc = cKDTree(xy[pc_mask]).query(xy_hep, k=5)[0].mean(axis=1)
    phys_lobule = d_pp / (d_pp + d_pc + 1e-8)

    hep = ad.AnnData(
        X=a.layers['counts'][hep_mask].copy(),
        obs=a.obs.loc[hep_mask, ['fov', 'free_annotation']].copy(),
        var=a.var.copy(),
    )
    hep.obs['phys_lobule'] = phys_lobule
    hep.obs['x'] = xy_hep[:, 0]
    hep.obs['y'] = xy_hep[:, 1]

    hep.obs['sample'] = 'liver_merfish'
    hep = coast.pp.filter_units(hep, min_counts=50).copy()
    coast.pp.normalize(hep)
    sc.pp.pca(hep, n_comps=20)
    coast.tl.pseudostructure(hep, use_rep='X_pca', n_starts=5, n_jobs=5)

    t = hep.obs['pseudostructure'].to_numpy(float)
    truth = hep.obs['phys_lobule'].to_numpy(float)
    r_coast = float(spearmanr(t, truth).statistic)
    if r_coast < 0:
        t = 1.0 - t
        r_coast = -r_coast
    hep.obs['coast_oriented'] = t

    r_pc1 = float(abs(spearmanr(hep.obsm['X_pca'][:, 0], truth).statistic))
    r_pc2 = float(abs(spearmanr(hep.obsm['X_pca'][:, 1], truth).statistic))
    zone_bin = (hep.obs['free_annotation'] == 'pericentral hepatocyte').astype(int).to_numpy()
    r_zone = float(spearmanr(t, zone_bin).statistic)

    rng = np.random.default_rng(0)
    null_max = float(max(abs(spearmanr(t, rng.permutation(truth)).statistic) for _ in range(50)))

    markers = [g for g in ['cyp2f2', 'pck1', 'hal', 'oat', 'glul'] if g in hep.var_names]
    marker_stats = {}
    marker_curves = {}
    bins = np.linspace(0.0, 1.0, 16)
    bin_c = 0.5 * (bins[:-1] + bins[1:])
    idx = np.clip(np.digitize(t, bins) - 1, 0, len(bin_c) - 1)
    for g in markers:
        v = hep[:, g].X
        v = v.toarray().ravel() if hasattr(v, 'toarray') else np.asarray(v).ravel()
        marker_stats[g] = float(spearmanr(t, v).statistic)
        means = np.array([v[idx == k].mean() if np.any(idx == k) else np.nan for k in range(len(bin_c))])
        # Z-score curve for shared display
        marker_curves[g] = ((means - np.nanmean(means)) / (np.nanstd(means) + 1e-8)).tolist()

    # --- 3-panel Nature Methods figure (183 mm x 62 mm) ---
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'font.size': 6.5,
        'axes.linewidth': 0.6,
    })
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 62 / 25.4), gridspec_kw={'width_ratios': [1.05, 1.0, 1.05], 'wspace': 0.50})

    # Panel a: 2D spatial tissue map colored by COAST (x/y never seen by COAST)
    ax = axes[0]
    sc_plot = ax.scatter(hep.obs['x'], hep.obs['y'], c=t, cmap='viridis', s=0.35, alpha=0.85, lw=0, rasterized=True)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f'Mouse liver MERFISH (n={hep.n_obs:,} hepatocytes)', fontsize=6.8, fontweight='bold', pad=4)
    cb = plt.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label('COAST (portal → central)', fontsize=5.5)
    cb.ax.tick_params(labelsize=5.5)
    ax.spines[['top', 'right', 'left', 'bottom']].set_visible(False)
    ax.text(-0.26, 1.06, 'a', transform=ax.transAxes, fontsize=9, fontweight='bold')

    # Panel b: COAST vs independent vascular-landmark physical lobule coordinate
    ax = axes[1]
    sub_i = rng.choice(len(t), size=min(4000, len(t)), replace=False)
    ax.scatter(truth[sub_i], t[sub_i], s=1.5, color='#2C6FAC', alpha=0.15, lw=0, rasterized=True)
    q_edges = np.linspace(0.05, 0.95, 13)
    qx, qm, q25, q75 = [], [], [], []
    for k in range(len(q_edges) - 1):
        mk = (truth >= q_edges[k]) & (truth < q_edges[k + 1])
        if mk.sum() >= 20:
            qx.append(float(np.median(truth[mk])))
            qm.append(float(np.median(t[mk])))
            q25.append(float(np.percentile(t[mk], 25)))
            q75.append(float(np.percentile(t[mk], 75)))
    ax.fill_between(qx, q25, q75, color='#2C6FAC', alpha=0.22, lw=0)
    ax.plot(qx, qm, color='#1B4F72', lw=1.5)
    ax.set_xlabel('Physical portal→central distance ratio\n(non-hepatocyte vascular landmarks)')
    ax.set_ylabel('COAST coordinate (expression only)')
    ax.set_title(f'COAST ρ={r_coast:.2f} (PC1 {r_pc1:.2f}, PC2 {r_pc2:.2f})', fontsize=6.5, fontweight='bold', pad=4)
    ax.text(0.04, 0.92, f'Zone class ρ = {r_zone:.2f}\nNull max |ρ| = {null_max:.3f}',
            transform=ax.transAxes, fontsize=5.2, va='top',
            bbox=dict(fc='white', ec='#CCCCCC', lw=0.4, pad=1.5))
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.20, 1.06, 'b', transform=ax.transAxes, fontsize=9, fontweight='bold')

    # Panel c: Canonical hepatic zonation markers along COAST
    ax = axes[2]
    colors = {'cyp2f2': '#1B4F72', 'pck1': '#2E86C1', 'hal': '#5DADE2', 'oat': '#E67E22', 'glul': '#C0392B'}
    for g in markers:
        ax.plot(bin_c, marker_curves[g], lw=1.3, color=colors.get(g, '#333333'),
                label=f'{g.capitalize()} ({marker_stats[g]:+.2f})')
    ax.axhline(0, color='#CCCCCC', lw=0.5, ls=':')
    ax.set_xlabel('COAST coordinate (portal → central)')
    ax.set_ylabel('Standardized expression (z-score)')
    ax.set_title('Canonical lobule zonation markers', fontsize=6.8, fontweight='bold', pad=4)
    ax.legend(frameon=False, fontsize=5.2, loc='lower right')
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.18, 1.06, 'c', transform=ax.transAxes, fontsize=9, fontweight='bold')

    fig.subplots_adjust(left=0.05, right=0.985, top=0.86, bottom=0.22)
    fig.savefig(args.out_dir / 'fig_liver_merfish.pdf', dpi=300)
    fig.savefig(args.out_dir / 'fig_liver_merfish.png', dpi=300)
    plt.close(fig)

    summary = {
        'dataset': 'MERFISH mouse liver (Figshare 19310672)',
        'n_hepatocytes': int(hep.n_obs),
        'n_genes': int(hep.n_vars),
        'rho_coast_vs_vascular_landmarks': r_coast,
        'rho_pc1_vs_vascular_landmarks': r_pc1,
        'rho_pc2_vs_vascular_landmarks': r_pc2,
        'rho_coast_vs_zone_annotation': r_zone,
        'null_max_abs_rho_50shuffles': null_max,
        'marker_rho_coast': marker_stats,
    }
    (args.out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))
    print(f'Wrote {args.out_dir / "fig_liver_merfish.png"}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
