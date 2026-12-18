"""Mouse-human figure, final row (Fig. 5e-g, biology-first): directional inversions along the shared COAST PT axis.

  e  Mouse vs Human PT slope (log2 per PT length) across all 3,912 screened orthologs,
     highlighting the 61 audited reversed-direction genes (33 Mouse up / Human down,
     28 Mouse down / Human up; 0 calls in balanced species swaps).
  f  Mirror heatmap of all 61 reversed genes along COAST [0.15, 0.90] (Mouse PT vs
     Human PT, standardized per gene per species on the shared grid).
  g  Four translational examples showing opposite directional trajectories in both
     replicates of each species: Mme (neprilysin, sacubitril target), Hpgd
     (prostaglandin catabolism), Slc17a3 (urate efflux), and Slc5a11 (myo-inositol).

Companion Extended Data / Supplementary row:
  analysis/paper/fig5_transitions_figure.py (label-free two-burst PT architecture).

Inputs:
  - <results-root>/paper_figures/fig5/screen/genes.csv
  - <results-root>/paper_figures/fig5/screen/all_curves.npz

Outputs (under <results-root>/paper_figures/fig5/reversals_row/):
  - fig5_reversals_row.{pdf,svg,png}
  - reversed_genes_summary.csv
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SECTIONS = {'mouse': ('Ctrl1A2', 'Ctrl1A4'), 'human': ('HUK1_COR1', 'HUK1_MED1')}
COLOR = {'mouse': '#2C6FAC', 'human': '#C0392B'}
GREY, BAND, WINDOW = '#D0D0D0', '#F1F1F1', (0.15, 0.90)
W_MM, H_MM = 183.0, 58.0

EXAMPLES = [
    ('Mme', 'Neprilysin (sacubitril)'),
    ('Hpgd', 'Prostaglandin catab.'),
    ('Slc17a3', 'Urate efflux (NPT4)'),
    ('Slc5a11', 'Inositol (SMIT2)'),
]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    r5 = Path(p.parse_args().results_root) / 'paper_figures/fig5'
    out = r5 / 'reversals_row'
    out.mkdir(parents=True, exist_ok=True)

    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'], 'font.size': 6,
        'axes.labelsize': 6, 'axes.titlesize': 6.2, 'xtick.labelsize': 5.5, 'ytick.labelsize': 5.5, 'axes.linewidth': 0.5,
        'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2, 'ytick.major.size': 2,
        'xtick.major.pad': 1.5, 'ytick.major.pad': 1.5, 'axes.labelpad': 2, 'axes.titlepad': 3, 'axes.spines.top': False,
        'axes.spines.right': False, 'legend.frameon': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'mathtext.default': 'regular',
    })

    info = pd.read_csv(r5 / 'screen/genes.csv', index_col='gene')
    scr = info[info['screened']].copy()
    em = 0.5 * (scr['E_Ctrl1A2'] + scr['E_Ctrl1A4'])
    eh = 0.5 * (scr['E_HUK1_COR1'] + scr['E_HUK1_MED1'])
    rev_mask = scr['catR'].astype(bool)
    s2 = float(info['b12'].iloc[0]), float(info['b23'].iloc[0])

    z = np.load(r5 / 'screen/all_curves.npz', allow_pickle=True)
    grid = z['grid']
    row = {g: i for i, g in enumerate(z['genes'].astype(str))}
    k_grid = (grid >= WINDOW[0]) & (grid <= WINDOW[1])

    # Order reversed genes: Mouse up / Human down (strongest at top), then Mouse down / Human up (strongest at top of block)
    rev_df = pd.DataFrame({'mouse_slope': em[rev_mask], 'human_slope': eh[rev_mask]})
    rev_df['block'] = np.where(rev_df['mouse_slope'] > 0, 0, 1)
    rev_df['mag'] = (rev_df['mouse_slope'] - rev_df['human_slope']).abs()
    rev_df = rev_df.sort_values(['block', 'mag'], ascending=[True, False])
    rev_df.to_csv(out / 'reversed_genes_summary.csv')

    rev_genes = [g for g in rev_df.index if g in row]
    n_rev = len(rev_genes)
    m_up = rev_mask & (em > 0)
    m_dn = rev_mask & (em < 0)

    # Build 61-gene mirror heatmap (Mouse PT vs Human PT, binned onto 12 uniform bins on [0.15, 0.90])
    n_bins = 12
    edges = np.linspace(WINDOW[0], WINDOW[1], n_bins + 1)
    g_sub = grid[k_grid]
    m_hm = np.zeros((n_rev, n_bins))
    h_hm = np.zeros((n_rev, n_bins))
    for gi, g in enumerate(rev_genes):
        idx = row[g]
        mc = 0.5 * (z['curve|Ctrl1A2'][idx][k_grid] + z['curve|Ctrl1A4'][idx][k_grid])
        hc = 0.5 * (z['curve|HUK1_COR1'][idx][k_grid] + z['curve|HUK1_MED1'][idx][k_grid])
        # Z-score each species independently on [0.15, 0.90] so mirror shape inversion is directly comparable
        mc_z = (mc - np.mean(mc)) / (np.std(mc) + 1e-6)
        hc_z = (hc - np.mean(hc)) / (np.std(hc) + 1e-6)
        for bi in range(n_bins):
            in_b = (g_sub >= edges[bi]) & (g_sub <= edges[bi + 1] if bi == n_bins - 1 else g_sub < edges[bi + 1])
            m_hm[gi, bi] = float(np.mean(mc_z[in_b]))
            h_hm[gi, bi] = float(np.mean(hc_z[in_b]))

    fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
    at = lambda x, top, w, h: fig.add_axes([x / W_MM, 1 - (top + h) / H_MM, w / W_MM, h / H_MM])  # noqa: E731
    letter = lambda x, s: fig.text(x / W_MM, 1 - 1.2 / H_MM, s, fontsize=9, fontweight='bold', va='top')  # noqa: E731

    def position_axis(ax, labels):
        ax.axvspan(*s2, color=BAND, lw=0, zorder=0)
        ax.set(xlim=WINDOW, xticks=[0.25, 0.5, 0.75])
        ax.set_xticklabels(['0.25', '0.50', '0.75'] if labels else [])

    # Panel e: Slope scatter of all 61 reversed genes
    letter(1, 'e')
    ax = at(11.5, 8.5, 48, 39)
    ax.axvspan(0, 5.2, ymin=0, ymax=5.5 / 10.0, color='#EEF4FA', alpha=0.55, zorder=0)
    ax.axvspan(-6.2, 0, ymin=5.5 / 10.0, ymax=1.0, color='#FBF0EE', alpha=0.55, zorder=0)
    ax.axhline(0, color='#888888', lw=0.45, zorder=1)
    ax.axvline(0, color='#888888', lw=0.45, zorder=1)
    ax.scatter(em[~rev_mask], eh[~rev_mask], s=2.0, color=GREY, alpha=0.55, lw=0, rasterized=True, zorder=2)
    ax.scatter(em[m_up], eh[m_up], s=11, color=COLOR['mouse'], ec='white', lw=0.25, zorder=3,
               label=f'Mouse↑ / Human↓ ({int(m_up.sum())})')
    ax.scatter(em[m_dn], eh[m_dn], s=11, color=COLOR['human'], ec='white', lw=0.25, zorder=3,
               label=f'Mouse↓ / Human↑ ({int(m_dn.sum())})')
    ann_genes = {
        'Mme': (5, -2),
        'Hpgd': (6, -3),
        'Slc17a3': (-25, -14),
        'Slc10a2': (5, 3),
        'Slc5a11': (-34, 6),
        'Dcxr': (-24, -2),
        'Miox': (-6, -12),
    }
    for g, off in ann_genes.items():
        if g in em.index:
            ax.annotate(g, (em.loc[g], eh.loc[g]), xytext=off, textcoords='offset points',
                        fontsize=5.0, fontstyle='italic', zorder=4,
                        arrowprops=dict(arrowstyle='-', lw=0.35, color='#777777', shrinkA=0, shrinkB=1.5) if np.hypot(*off) > 7 else None)
    ax.set_xlim(-6.2, 5.2)
    ax.set_ylim(-5.5, 4.5)
    ax.set_xlabel('Mouse PT slope (log$_2$ / PT)')
    ax.set_ylabel('Human PT slope (log$_2$ / PT)', labelpad=1)
    ax.set_title(f'{n_rev} reversed genes (0 swap nulls)', fontweight='bold')
    ax.legend(loc='upper right', fontsize=4.7, handletextpad=0.15, borderpad=0, labelspacing=0.22)

    # Panel f: Mirror heatmap of all 61 reversed genes (Mouse PT vs Human PT)
    letter(62.5, 'f')
    ax = at(73.5, 8.5, 37, 39)
    hm = np.hstack([m_hm, np.full((n_rev, 1), np.nan), h_hm])
    im = ax.imshow(hm, aspect='auto', cmap='RdBu_r', vmin=-1.8, vmax=1.8, interpolation='nearest')
    ax.axvline(n_bins, color='white', lw=2.2)
    n_up = int((rev_df['block'] == 0).sum())
    ax.axhline(n_up - 0.5, color='white', lw=1.0)
    ax.set_xticks([n_bins / 2 - 0.5, n_bins + 1 + n_bins / 2 - 0.5])
    ax.set_xticklabels(['Mouse PT\n(S1 → S3)', 'Human PT\n(S1 → S3)'], fontsize=5.3)
    # Keep only well-spaced hallmark gene ticks (>= 3 rows apart) so labels never collide
    key_priority = ['Mme', 'Slc17a3', 'Slc10a2', 'Hpgd', 'Slc5a11', 'Dcxr', 'Miox']
    yt, ytl = [], []
    for idx_g, g in enumerate(rev_genes):
        if g in key_priority and all(abs(idx_g - prev) >= 4 for prev in yt):
            yt.append(idx_g)
            ytl.append(g)
    ax.set_yticks(yt)
    ax.set_yticklabels(ytl, fontsize=4.9, style='italic')
    ax.set_title(f'All {n_rev} reversed profiles', fontweight='bold')
    for sp_side in ('top', 'right', 'left', 'bottom'):
        ax.spines[sp_side].set_visible(True)
        ax.spines[sp_side].set_linewidth(0.45)
    cax = at(112.0, 17, 1.8, 22)
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks([-1.5, 0, 1.5])
    cb.ax.tick_params(labelsize=4.5, length=1.5, pad=1.2)
    cb.ax.set_title('z', fontsize=5.0, pad=2.5)

    # Panel g: Four translational reversed examples
    letter(124, 'g')
    for i, (g, sub_lbl) in enumerate(EXAMPLES):
        ax = at(134 + 25.0 * (i % 2), 8.5 + 22.5 * (i // 2), 21.0, 16.5)
        position_axis(ax, i > 1)
        for sp, secs in SECTIONS.items():
            for s, ls, fill in zip(secs, ('-', '--'), (True, False)):
                ax.plot(grid[k_grid], z[f'curve|{s}'][row[g]][k_grid], color=COLOR[sp], ls=ls, lw=0.95)
                bx, by = z[f'bin_x|{s}'][row[g]], z[f'bins|{s}'][row[g]]
                in_w = np.isfinite(by) & (bx >= WINDOW[0]) & (bx <= WINDOW[1])
                ax.plot(bx[in_w], by[in_w], 'o', ms=1.5, mfc=COLOR[sp] if fill else 'white', mec=COLOR[sp], mew=0.4, zorder=3)
        ax.set_title(f'$\\it{{{g}}}$', pad=2, fontsize=6.0)
        ax.text(0.5, 0.96, sub_lbl, transform=ax.transAxes, ha='center', va='top', fontsize=4.3, color='#444444')
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4, integer=True))
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0, y1 + 0.18 * (y1 - y0))

    fig.text(125.5 / W_MM, 1 - 28 / H_MM, 'expression (log$_2$ CP10K)', rotation=90, va='center', ha='left')
    fig.text((134 + 23.0) / W_MM, 1 - 53.8 / H_MM, 'COAST PT position', ha='center', va='center')

    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(out / f'fig5_reversals_row.{ext}', dpi=400)
    print(f'Wrote {out / "fig5_reversals_row.png"} ({n_rev} reversed genes)')


if __name__ == '__main__':
    main()
