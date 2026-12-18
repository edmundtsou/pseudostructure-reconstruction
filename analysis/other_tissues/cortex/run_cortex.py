"""COAST on segmented mouse brain cortex excitatory neurons (Figshare 29318465).

Tests whether COAST recovers the continuous cortical laminar axis
(L2/3 IT -> L4 -> L5 IT -> L6 IT -> L6 CT -> L6b) from excitatory neuron
expression alone (no spatial coordinates, no layer annotations).

Outputs (under <out-dir>, default results/other_tissues/cortex/):
  - summary.json
  - fig_cortex.{pdf,png}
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
from scipy.stats import spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[3]
EXC_LAYERS = ['L2/3 IT', 'L4', 'L5 IT', 'L6 IT', 'L6 CT', 'L6b']
LAYER_RANK = {'L2/3 IT': 0.0, 'L4': 1.0, 'L5 IT': 2.0, 'L6 IT': 3.0, 'L6 CT': 3.5, 'L6b': 4.0}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--data-dir',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')) / 'external' / 'other_tissues' / 'cortex',
    )
    parser.add_argument(
        '--out-dir',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')) / 'other_tissues' / 'cortex',
    )
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    c = ad.read_h5ad(args.data_dir / 'cortex.h5ad')
    cm = c.obs['celltype'].isin(EXC_LAYERS).to_numpy()
    cx = c[cm].copy()
    cx.obs['layer_rank'] = cx.obs['celltype'].map(LAYER_RANK).astype(float)
    xy = np.asarray(cx.obsm['spatial'], dtype=float)
    cx.obs['x'] = xy[:, 0]
    cx.obs['y'] = xy[:, 1]

    cx.obs['sample'] = 'cortex'
    cx = coast.pp.filter_units(cx, min_counts=50).copy()
    coast.pp.normalize(cx)
    sc.pp.pca(cx, n_comps=20)
    coast.tl.pseudostructure(cx, use_rep='X_pca', n_starts=5, n_jobs=5)

    t = cx.obs['pseudostructure'].to_numpy(float)
    lr = cx.obs['layer_rank'].to_numpy(float)
    r_layer = float(spearmanr(t, lr).statistic)
    if r_layer < 0:
        t = 1.0 - t
        r_layer = -r_layer
    cx.obs['coast_oriented'] = t

    r_pc1 = float(abs(spearmanr(cx.obsm['X_pca'][:, 0], lr).statistic))
    rng = np.random.default_rng(0)
    null_max = float(max(abs(spearmanr(t, rng.permutation(lr)).statistic) for _ in range(100)))

    medians = cx.obs.groupby('celltype', observed=True)['coast_oriented'].median().reindex(EXC_LAYERS)
    is_monotone = bool(np.all(np.diff(medians.to_numpy()) > 0))

    # Top superficial- and deep-graded genes along COAST
    X = cx.X.toarray() if hasattr(cx.X, 'toarray') else np.asarray(cx.X)
    gene_rhos = np.array([spearmanr(t, X[:, j]).statistic for j in range(X.shape[1])])
    gene_rhos = np.nan_to_num(gene_rhos, 0.0)
    top_neg = [str(cx.var_names[i]) for i in np.argsort(gene_rhos)[:3]]
    top_pos = [str(cx.var_names[i]) for i in np.argsort(gene_rhos)[-3:][::-1]]
    top_genes = top_neg + top_pos

    bins = np.linspace(0.0, 1.0, 12)
    bin_c = 0.5 * (bins[:-1] + bins[1:])
    idx = np.clip(np.digitize(t, bins) - 1, 0, len(bin_c) - 1)

    # --- 3-panel Nature Methods figure (183 mm x 62 mm) ---
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'font.size': 6.5,
        'axes.linewidth': 0.6,
    })
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 62 / 25.4), gridspec_kw={'width_ratios': [1.05, 1.05, 1.05], 'wspace': 0.50})

    # Panel a: 2D spatial map colored by COAST
    ax = axes[0]
    sc_plot = ax.scatter(cx.obs['x'], cx.obs['y'], c=t, cmap='viridis', s=6, alpha=0.9, lw=0)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f'Mouse cortex (n={cx.n_obs} excitatory neurons)', fontsize=6.8, fontweight='bold', pad=4)
    cb = plt.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label('COAST (L2/3 → L6b)', fontsize=5.5)
    cb.ax.tick_params(labelsize=5.5)
    ax.spines[['top', 'right', 'left', 'bottom']].set_visible(False)
    ax.text(-0.26, 1.06, 'a', transform=ax.transAxes, fontsize=9, fontweight='bold')

    # Panel b: Box/violin of COAST across anatomical layers
    ax = axes[1]
    data_by_layer = [cx.obs.loc[cx.obs['celltype'] == l, 'coast_oriented'].to_numpy() for l in EXC_LAYERS]
    bp = ax.boxplot(data_by_layer, positions=np.arange(len(EXC_LAYERS)), widths=0.55, patch_artist=True,
                    showfliers=False, medianprops=dict(color='#111111', lw=1.2))
    cmap = plt.cm.viridis(np.linspace(0.15, 0.9, len(EXC_LAYERS)))
    for patch, col in zip(bp['boxes'], cmap):
        patch.set_facecolor(col)
        patch.set_alpha(0.8)
    ax.set_xticks(np.arange(len(EXC_LAYERS)))
    ax.set_xticklabels(EXC_LAYERS, rotation=25, ha='right', fontsize=5.8)
    ax.set_ylabel('COAST coordinate (expression only)')
    ax.set_title(f'Layer order ρ={r_layer:.2f} (PC1 {r_pc1:.2f})', fontsize=6.8, fontweight='bold', pad=4)
    ax.text(0.04, 0.92, f'Strict monotonic: {is_monotone}\nNull max |ρ| = {null_max:.3f}',
            transform=ax.transAxes, fontsize=5.2, va='top',
            bbox=dict(fc='white', ec='#CCCCCC', lw=0.4, pad=1.5))
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.20, 1.06, 'b', transform=ax.transAxes, fontsize=9, fontweight='bold')

    # Panel c: Top superficial & deep laminar markers along COAST
    ax = axes[2]
    pal = ['#1B4F72', '#2E86C1', '#5DADE2', '#E67E22', '#D35400', '#C0392B']
    for g, col in zip(top_genes, pal):
        j = int(np.where(cx.var_names == g)[0][0])
        v = X[:, j]
        means = np.array([v[idx == k].mean() if np.any(idx == k) else np.nan for k in range(len(bin_c))])
        z = (means - np.nanmean(means)) / (np.nanstd(means) + 1e-8)
        ax.plot(bin_c, z, lw=1.2, color=col, label=f'{g} ({gene_rhos[j]:+.2f})')
    ax.axhline(0, color='#CCCCCC', lw=0.5, ls=':')
    ax.set_xlabel('COAST coordinate (superficial → deep)')
    ax.set_ylabel('Standardized expression (z-score)')
    ax.set_title('Top laminar-graded genes', fontsize=6.8, fontweight='bold', pad=4)
    ax.legend(frameon=False, fontsize=5.0, loc='lower right', ncol=2)
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.18, 1.06, 'c', transform=ax.transAxes, fontsize=9, fontweight='bold')

    fig.subplots_adjust(left=0.05, right=0.985, top=0.86, bottom=0.22)
    fig.savefig(args.out_dir / 'fig_cortex.pdf', dpi=300)
    fig.savefig(args.out_dir / 'fig_cortex.png', dpi=300)
    plt.close(fig)

    summary = {
        'dataset': 'Mouse brain cortex segmented spatial (Figshare 29318465)',
        'n_neurons': int(cx.n_obs),
        'n_genes': int(cx.n_vars),
        'rho_coast_vs_layer_order': r_layer,
        'rho_pc1_vs_layer_order': r_pc1,
        'strictly_monotonic_layers': is_monotone,
        'null_max_abs_rho_100shuffles': null_max,
        'layer_medians': {k: float(v) for k, v in medians.items()},
        'top_superficial_genes': top_neg,
        'top_deep_genes': top_pos,
    }
    (args.out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))
    print(f'Wrote {args.out_dir / "fig_cortex.png"}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
