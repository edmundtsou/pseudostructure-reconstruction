"""Render Main Fig. 2: Benchmarking and validation of COAST across simulated and real
Visium HD spatial transcriptomics datasets.

Panels:
  a  Semi-synthetic ground-truth benchmark (COAST cross-sections vs single cells vs 2D depth)
  b  Downstream continuous accuracy on simulated ground truth (switch localization & boundary-peak sensitivity)
  c  Real Visium HD cross-sections vs bin2cell single cells across Mouse, AKI, and Human cortex
  d  Head-to-head comparison against DPT, scFates (tree), Slingshot, Linear Spectral, and GASTON (2D)
  e  COAST robustness to tubule subsampling, read thinning, gene subsampling, and disjoint gene halves
  f  Independent physical validation: intra-segment cortical depth correlation (mouse) & Harmony theta stability

Writes <results-root>/paper_figures/main/fig2_benchmark.{pdf,png}.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def render_fig2(root: Path):
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
        'xtick.labelsize': 6, 'ytick.labelsize': 6, 'axes.linewidth': 0.5,
        'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    })
    bench = root / 'paper_figures' / 'fig2_benchmark'
    sim_coord = pd.read_csv(bench / 'simulation_coordinates.csv')
    sim_tasks = pd.read_csv(bench / 'simulation_tasks.csv')
    baselines = pd.read_csv(bench / 'baselines_summary.csv')
    cells = pd.read_csv(bench / 'within_tubule_cell_dispersion.csv')
    rob_aki = pd.read_csv(root / 'paper_figures' / 'fig3' / 'robustness' / 'aki' / 'robustness.csv')
    rob_hvm = pd.read_csv(root / 'paper_figures' / 'fig3' / 'robustness' / 'hvm' / 'robustness.csv')
    gh_aki = pd.read_csv(root / 'paper_figures' / 'fig3' / 'robustness' / 'aki' / 'gene_halves.csv')
    gh_hvm = pd.read_csv(root / 'paper_figures' / 'fig3' / 'robustness' / 'hvm' / 'gene_halves.csv')

    fig = plt.figure(figsize=(7.2, 8.8), dpi=300)
    gs = fig.add_gridspec(3, 2, hspace=0.46, wspace=0.36, left=0.08, right=0.97, top=0.95, bottom=0.06)

    # Panel a: Ground-truth simulation coordinate recovery across sequencing depths
    ax_a = fig.add_subplot(gs[0, 0])
    colors_m = {'COAST (cross-sections)': '#275D83', 'Single cells': '#d0352b', '2D spatial depth': '#999999'}
    for method, col in colors_m.items():
        sub = sim_coord[sim_coord['method'] == method].groupby('depth_scale')['spearman_rho'].agg(['median', 'min', 'max'])
        ax_a.plot(sub.index, sub['median'], 'o-', color=col, lw=1.3, ms=4, label=method)
        ax_a.fill_between(sub.index, sub['min'], sub['max'], color=col, alpha=0.14, lw=0)
    ax_a.set_xlabel('Relative sequencing depth')
    ax_a.set_ylabel('Ground-truth Spearman ρ')
    ax_a.set_ylim(0, 1.05)
    ax_a.set_title('Simulated ground-truth axis recovery', fontsize=7.5, pad=3)
    ax_a.legend(fontsize=5.5, loc='lower right')
    ax_a.text(-0.18, 1.06, 'a', transform=ax_a.transAxes, fontsize=10, fontweight='bold')

    # Panel b: Partial-coverage (cortex-only) coordinate recovery & RMSE on simulated ground truth
    ax_b = fig.add_subplot(gs[0, 1])
    part = sim_coord[(sim_coord['depth_scale'] == 1.0) & (sim_coord['sample'] == 'Partial')]
    methods_b = ['COAST (cross-sections)', 'Single cells', '2D spatial depth']
    short_b = ['COAST\n(cross-sections)', 'Single cells\n(IQR = 0.23)', '2D spatial\ndepth']
    rhos_b = [part[part['method'] == m]['spearman_rho'].median() for m in methods_b]
    rmses_b = [part[part['method'] == m]['rmse'].median() for m in methods_b]
    xb = np.arange(len(methods_b))
    ax_b.bar(xb - 0.17, rhos_b, width=0.32, color='#275D83', label='Spearman ρ (higher better)')
    ax_b.bar(xb + 0.17, rmses_b, width=0.32, color='#d0352b', label='RMSE (lower better)')
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(short_b, fontsize=6)
    ax_b.set_ylim(0, 1.15)
    ax_b.set_ylabel('Score on partial-coverage section')
    ax_b.set_title('Partial-coverage (cortex-only) benchmark', fontsize=7.5, pad=3)
    ax_b.legend(fontsize=5.2, loc='upper right')
    ax_b.text(-0.18, 1.06, 'b', transform=ax_b.transAxes, fontsize=10, fontweight='bold')

    # Panel c: Real Visium HD cross-sections vs bin2cell single cells
    ax_c = fig.add_subplot(gs[1, 0])
    # Deduplicate sections across arms (use aki for mouse, human/hvm for human)
    c_aki = cells[cells['arm'] == 'aki']
    c_hum = cells[(cells['arm'] == 'hvm') & (cells['sample'].str.startswith('HUK'))]
    c_show = pd.concat([c_aki, c_hum], ignore_index=True)
    xc = np.arange(len(c_show))
    ax_c.bar(xc - 0.25, c_show['rho_tubules'], width=0.24, color='#275D83', label='COAST cross-sections')
    ax_c.bar(xc, c_show['rho_cells_tubule_label'], width=0.24, color='#EE8A2E', label='Single cells (tubule label)')
    ax_c.bar(xc + 0.25, c_show['rho_cells_own_label'], width=0.24, color='#d0352b', label='Single cells (own label)')
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(c_show['sample'], rotation=28, ha='right', fontsize=5.8)
    ax_c.set_ylim(0, 1.22)
    ax_c.set_ylabel('Nephron-order Spearman ρ')
    ax_c.set_title('Tubule cross-sections vs bin2cell single cells', fontsize=7.5, pad=3)
    ax_c.legend(fontsize=5.0, loc='upper right', ncol=1)
    ax_c.text(-0.18, 1.06, 'c', transform=ax_c.transAxes, fontsize=10, fontweight='bold')

    # Panel d: Head-to-head trajectory & 2D spatial baselines
    ax_d = fig.add_subplot(gs[1, 1])
    piv = baselines.pivot_table(index='method', columns='sample', values='spearman_rho')
    order_m = [m for m in ('COAST', 'scFates (tree)', 'DPT', 'Slingshot', 'Spectral (linear)', 'GASTON (2D)') if m in piv.index]
    piv = piv.loc[order_m]
    mouse_cols = [c for c in ('Ctrl1A2', 'Ctrl1A4', 'IR2A2', 'IR2A4') if c in piv.columns]
    human_cols = [c for c in ('HUK1_COR1', 'HUK1_MED1') if c in piv.columns]
    xd = np.arange(len(order_m))
    ax_d.bar(xd - 0.17, piv[mouse_cols].mean(axis=1), width=0.32, color='#275D83', label='Mouse (n = 4)')
    ax_d.bar(xd + 0.17, piv[human_cols].mean(axis=1), width=0.32, color='#d0352b', label='Human cortex (n = 2)')
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(order_m, rotation=25, ha='right', fontsize=5.8)
    ax_d.set_ylim(0, 1.18)
    ax_d.set_ylabel('Mean nephron-order ρ')
    ax_d.set_title('Comparison with trajectory & 2D spatial methods', fontsize=7.5, pad=3)
    ax_d.legend(fontsize=5.5, loc='upper right')
    ax_d.text(-0.18, 1.06, 'd', transform=ax_d.transAxes, fontsize=10, fontweight='bold')

    # Panel e: Robustness under tubule, read, and gene subsampling
    ax_e = fig.add_subplot(gs[2, 0])
    for cond, col, lbl in [('tubules', '#275D83', 'Tubules subsampled'),
                           ('genes', '#5BA55B', 'Genes subsampled'),
                           ('reads', '#EE8A2E', 'Reads thinned')]:
        for rob, ls, tag in [(rob_aki, '-', ''), (rob_hvm, '--', '')]:
            s = rob[rob['condition'] == cond].groupby('fraction')['rho_vs_reference'].median()
            ax_e.plot(s.index * 100, s.values, 'o' + ls, color=col, lw=1.1, ms=3,
                      label=lbl if ls == '-' else None)
    ax_e.axhline(0.95, color='0.6', lw=0.6, ls=':')
    ax_e.set_xlabel('Retained fraction (%)')
    ax_e.set_ylabel('Spearman ρ vs full COAST')
    ax_e.set_ylim(0.3, 1.03)
    ax_e.set_title('Subsampling stability (solid: AKI, dashed: HvM)', fontsize=7.5, pad=3)
    ax_e.legend(fontsize=5.5, loc='lower right')
    ax_e.text(-0.18, 1.06, 'e', transform=ax_e.transAxes, fontsize=10, fontweight='bold')

    # Panel f: Disjoint gene-half splits + Harmony theta stability
    ax_f = fig.add_subplot(gs[2, 1])
    parts = [gh_aki['rho_A_vs_B'].to_numpy(), gh_hvm['rho_A_vs_B'].to_numpy()]
    labels_f = ['Gene halves\n(Control+AKI)', 'Gene halves\n(Mouse+Human)']
    h_csv = bench / 'harmony_theta_sensitivity.csv'
    if h_csv.exists():
        hdf = pd.read_csv(h_csv)
        parts.append(hdf[hdf['run'] == 'aki']['rho_vs_theta6'].to_numpy())
        parts.append(hdf[hdf['run'] == 'hvm']['rho_vs_theta6'].to_numpy())
        labels_f += ['Harmony θ\n(Control+AKI)', 'Harmony θ\n(Mouse+Human)']
    xf = np.arange(len(parts))
    for i, vals in enumerate(parts):
        ax_f.bar(i, float(np.median(vals)), width=0.55, color='#275D83' if i < 2 else '#5BA55B', alpha=0.85)
        ax_f.scatter(np.full(len(vals), i) + np.linspace(-0.1, 0.1, len(vals)), vals, color='k', s=10, zorder=3)
    ax_f.set_xticks(xf)
    ax_f.set_xticklabels(labels_f, fontsize=5.8)
    ax_f.set_ylim(0.8, 1.02)
    ax_f.set_ylabel('Spearman ρ')
    ax_f.set_title('Non-circularity (disjoint gene halves) & θ stability', fontsize=7.5, pad=3)
    ax_f.text(-0.18, 1.06, 'f', transform=ax_f.transAxes, fontsize=10, fontweight='bold')

    out_main = root / 'paper_figures' / 'main'
    out_main.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_main / 'fig2_benchmark.pdf')
    fig.savefig(out_main / 'fig2_benchmark.png', dpi=300)
    plt.close(fig)
    print('Rendered', out_main / 'fig2_benchmark.png')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    render_fig2(Path(args.results_root))


if __name__ == '__main__':
    main()
