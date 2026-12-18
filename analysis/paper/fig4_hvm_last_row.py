"""Final row for Fig. 4 (Mouse vs Human PT): COAST-specific intra-segment divergence.

Superseded on 2026-12-18 by fig5_transitions.py and fig5_transitions_figure.py. The within-label contrasts below compare
different stretches of the PT in the two species; the OAT3 inversion disappears at matched position. See
docs/results/hvm-final-row-audit.md. Kept because fig5_last_row_audit.py reuses its functions.

Mirrors the beyond-labels analysis of Fig. 5 (AKI) on the cross-species arm,
testing what COAST resolves inside discrete PT-S1, PT-S2, and PT-S3 segments
after removing segment labels, library size, 2D cortical depth, and mitochondrial
fraction (nuclear genes only):
  a  Within-segment nuclear gradient categories across PT-S1, PT-S2, and PT-S3
     (mouse-only, human-only, conserved, and inverted) calibrated against
     balanced mixed-species section swaps.
  b  Per-gene within-S1 partial Spearman rho (Mouse mean vs Human mean) after
     covarying library size, 2D cortical depth, and mitochondrial fraction,
     highlighting mouse-only early-PT ramps (Slc27a2, Slc22a6/OAT1, Slc5a12),
     human-only intra-S1 metabolic gradients (Pdk4, Psat1, Aldob, Ctsh), and
     intra-S1 inversion of Slc22a8 (OAT3).
  c  Continuous intra-segment inversion exemplars (residualized for depth,
     library size, and mito fraction; segment mean = 0 by construction):
     Slc22a8 (OAT3) inside S1 and Pck1 (PEPCK) inside S2 run in opposite
     directions in mouse vs human.

Caveat: Two mouse kidneys vs two cortical sections from one human donor;
all cross-species contrasts are descriptive and calibrated against balanced
mixed-species swaps.

Inputs:
  - <results-root>/coast_runs/hvm/02_qc/units_qc.h5ad
  - <results-root>/coast_runs/hvm/04_pseudospace/pseudospace.parquet

Outputs (under <results-root>/paper_figures/fig5/last_row/):
  - hvm_last_row_summary.json
  - within_segment_gradients.csv
  - fig4_hvm_last_row.{pdf,png}
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.spatial import ConvexHull, cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
MOUSE = ('Ctrl1A2', 'Ctrl1A4')
HUMAN = ('HUK1_COR1', 'HUK1_MED1')
ALL_SEC = MOUSE + HUMAN
PT_SEGS = ('PT-S1', 'PT-S2', 'PT-S3')
MOUSE_C, HUMAN_C = '#2C6FAC', '#C0392B'


def _radial_boundary_depth(xy: np.ndarray) -> np.ndarray:
    hull = ConvexHull(xy)
    verts = xy[hull.vertices]
    pts = []
    for i in range(len(verts)):
        a, b = verts[i], verts[(i + 1) % len(verts)]
        t = np.linspace(0, 1, 20, endpoint=False)[:, None]
        pts.append(a * (1 - t) + b * t)
    boundary = np.vstack(pts)
    dist, _ = cKDTree(boundary).query(xy, k=1)
    return dist.astype(float)


def _poly_design(x: np.ndarray, deg: int = 3) -> np.ndarray:
    z = (x - np.mean(x)) / (np.std(x) + 1e-8)
    return np.column_stack([z ** k for k in range(1, deg + 1)])


def _residualize(Y: np.ndarray, X: np.ndarray) -> np.ndarray:
    Xd = np.column_stack([np.ones(X.shape[0]), X])
    beta, _, _, _ = np.linalg.lstsq(Xd, Y, rcond=None)
    return Y - Xd @ beta


def _rank_matrix(M: np.ndarray) -> np.ndarray:
    order = np.argsort(M, axis=0)
    ranks = np.empty_like(M, dtype=float)
    rows = np.arange(M.shape[0])[:, None]
    ranks[order, np.arange(M.shape[1])[None, :]] = rows
    ranks -= ranks.mean(axis=0, keepdims=True)
    norms = np.linalg.norm(ranks, axis=0, keepdims=True)
    norms[norms == 0] = 1.0
    return ranks / norms


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--results-root',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')),
    )
    args = parser.parse_args(argv)
    root = args.results_root
    out_dir = root / 'paper_figures' / 'fig5' / 'last_row'
    out_dir.mkdir(parents=True, exist_ok=True)

    ps = pd.read_parquet(root / 'coast_runs' / 'hvm' / '04_pseudospace' / 'pseudospace.parquet')
    ps = ps[ps['segment_class'].isin(PT_SEGS)].copy()
    lo, hi = np.nanpercentile(ps.loc[ps['sample'].isin(MOUSE), 'pseudospace'], [1.0, 99.0])
    ps['t'] = np.clip((ps['pseudospace'].to_numpy(float) - lo) / (hi - lo), 0.0, 1.0)

    adata = ad.read_h5ad(root / 'coast_runs' / 'hvm' / '02_qc' / 'units_qc.h5ad')
    adata = adata[ps.index].copy()

    counts = adata.layers['counts']
    X_log = adata.layers['lognorm'].tocsc() if sparse.issparse(adata.layers['lognorm']) else adata.layers['lognorm']
    genes = np.asarray(adata.var_names, dtype=str)
    is_mt = np.array([g.lower().startswith('mt-') for g in genes], dtype=bool)
    total_counts = np.asarray(counts.sum(axis=1)).ravel() if sparse.issparse(counts) else counts.sum(axis=1)
    mt_counts = np.asarray(counts[:, is_mt].sum(axis=1)).ravel() if sparse.issparse(counts) else counts[:, is_mt].sum(axis=1)
    ps['log_lib'] = np.log1p(total_counts)
    ps['mito_frac'] = mt_counts / np.maximum(total_counts, 1.0)

    ps['depth'] = np.nan
    for sec in ALL_SEC:
        m = (ps['sample'] == sec).to_numpy()
        xy = adata.obs.loc[ps.index[m], ['x_centroid', 'y_centroid']].to_numpy(float)
        ps.loc[ps.index[m], 'depth'] = _radial_boundary_depth(xy)

    # Nuclear genes detected in >=5% of mouse PT AND >=5% of human PT
    m_mask = ps['sample'].isin(MOUSE).to_numpy()
    h_mask = ps['sample'].isin(HUMAN).to_numpy()
    det_m = np.asarray((counts[m_mask] > 0).mean(axis=0)).ravel()
    det_h = np.asarray((counts[h_mask] > 0).mean(axis=0)).ravel()
    keep_idx = np.where((det_m >= 0.05) & (det_h >= 0.05) & (~is_mt))[0]
    keep_genes = genes[keep_idx]
    Xd = X_log[:, keep_idx].toarray() if sparse.issparse(X_log) else np.asarray(X_log[:, keep_idx])
    gene_to_local = {g: i for i, g in enumerate(keep_genes)}

    rng = np.random.default_rng(123)
    n_perm = 100
    all_rows = []
    seg_summary = {}

    for seg in PT_SEGS:
        rhos = {}
        pvals = {}
        for sec in ALL_SEC:
            m = ((ps['sample'] == sec) & (ps['segment_class'] == seg)).to_numpy()
            cov = np.column_stack([
                ps.loc[m, 'log_lib'].to_numpy(),
                ps.loc[m, 'mito_frac'].to_numpy(),
                _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3),
            ])
            t_res = _residualize(ps.loc[m, 't'].to_numpy()[:, None], cov).ravel()
            Y_res = _residualize(Xd[m], cov)
            t_rk = _rank_matrix(t_res[:, None]).ravel()
            Y_rk = _rank_matrix(Y_res)
            rho = Y_rk.T @ t_rk
            rhos[sec] = rho

            exceed = np.zeros(len(keep_genes), dtype=int)
            for _ in range(n_perm):
                r_null = Y_rk.T @ rng.permutation(t_rk)
                exceed += (np.abs(r_null) >= np.abs(rho))
            pvals[sec] = (exceed + 1) / (n_perm + 1)

        df = pd.DataFrame({'segment': seg, 'gene': keep_genes})
        for sec in ALL_SEC:
            df[f'rho_{sec}'] = rhos[sec]
            df[f'perm_p_{sec}'] = pvals[sec]
        df['rho_mouse'] = 0.5 * (df['rho_Ctrl1A2'] + df['rho_Ctrl1A4'])
        df['rho_human'] = 0.5 * (df['rho_HUK1_COR1'] + df['rho_HUK1_MED1'])
        df['delta_rho'] = df['rho_human'] - df['rho_mouse']

        def _classify(d, a1, a2, b1, b2):
            a_agree = (np.sign(d[f'rho_{a1}']) == np.sign(d[f'rho_{a2}']))
            b_agree = (np.sign(d[f'rho_{b1}']) == np.sign(d[f'rho_{b2}']))
            a_min = np.minimum(np.abs(d[f'rho_{a1}']), np.abs(d[f'rho_{a2}']))
            b_min = np.minimum(np.abs(d[f'rho_{b1}']), np.abs(d[f'rho_{b2}']))
            a_max = np.maximum(np.abs(d[f'rho_{a1}']), np.abs(d[f'rho_{a2}']))
            b_max = np.maximum(np.abs(d[f'rho_{b1}']), np.abs(d[f'rho_{b2}']))
            a_sig = (d[f'perm_p_{a1}'] <= 0.01) & (d[f'perm_p_{a2}'] <= 0.01)
            b_sig = (d[f'perm_p_{b1}'] <= 0.01) & (d[f'perm_p_{b2}'] <= 0.01)

            cons = a_agree & b_agree & (np.sign(d[f'rho_{a1}']) == np.sign(d[f'rho_{b1}'])) & (a_min >= 0.15) & (b_min >= 0.15) & a_sig & b_sig
            inv = a_agree & b_agree & (np.sign(d[f'rho_{a1}']) != np.sign(d[f'rho_{b1}'])) & (a_min >= 0.15) & (b_min >= 0.15) & a_sig & b_sig
            a_only = a_agree & (a_min >= 0.20) & (b_max < 0.10) & a_sig
            b_only = b_agree & (b_min >= 0.20) & (a_max < 0.10) & b_sig
            return cons, inv, a_only, b_only

        cons, inv, m_only, h_only = _classify(df, MOUSE[0], MOUSE[1], HUMAN[0], HUMAN[1])
        df['category'] = 'none'
        df.loc[cons, 'category'] = 'conserved'
        df.loc[m_only, 'category'] = 'mouse_only'
        df.loc[h_only, 'category'] = 'human_only'
        df.loc[inv, 'category'] = 'inverted'

        # Balanced mixed-species swap nulls
        swaps = [((MOUSE[0], HUMAN[1]), (MOUSE[1], HUMAN[0])), ((MOUSE[0], HUMAN[0]), (MOUSE[1], HUMAN[1]))]
        null_counts = {'inverted': [], 'mouse_only': [], 'human_only': []}
        for (a1, a2), (b1, b2) in swaps:
            _, n_inv, n_a, n_b = _classify(df, a1, a2, b1, b2)
            null_counts['inverted'].append(int(n_inv.sum()))
            null_counts['mouse_only'].append(int(n_a.sum()))
            null_counts['human_only'].append(int(n_b.sum()))

        seg_summary[seg] = {
            'conserved': int(cons.sum()),
            'mouse_only': int(m_only.sum()),
            'human_only': int(h_only.sum()),
            'inverted': int(inv.sum()),
            'null_swaps': null_counts,
            'top_inverted': df[inv].sort_values('delta_rho', key=np.abs, ascending=False)[['gene', 'rho_mouse', 'rho_human']].head(8).to_dict('records'),
            'top_human_only': df[h_only].sort_values('rho_human', key=np.abs, ascending=False)[['gene', 'rho_mouse', 'rho_human']].head(8).to_dict('records'),
            'top_mouse_only': df[m_only].sort_values('rho_mouse', key=np.abs, ascending=False)[['gene', 'rho_mouse', 'rho_human']].head(8).to_dict('records'),
        }
        all_rows.append(df)

    full_df = pd.concat(all_rows, ignore_index=True)
    full_df.to_csv(out_dir / 'within_segment_gradients.csv', index=False)

    # Compute binned residual curves for intra-segment inversion exemplars:
    # Slc22a8 (OAT3) in PT-S1 and Pck1 (PEPCK) in PT-S2
    def _binned_seg_curves(gene: str, seg: str, n_bins: int = 7):
        gidx = gene_to_local[gene]
        curves = {}
        stats = {}
        qs = np.linspace(0.0, 1.0, n_bins + 1)
        for sec in ALL_SEC:
            m = ((ps['sample'] == sec) & (ps['segment_class'] == seg)).to_numpy()
            cov = np.column_stack([
                ps.loc[m, 'log_lib'].to_numpy(),
                ps.loc[m, 'mito_frac'].to_numpy(),
                _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3),
            ])
            t_seg = ps.loc[m, 't'].to_numpy()
            t_res = _residualize(t_seg[:, None], cov).ravel()
            y_res = _residualize(Xd[m, gidx:gidx + 1], cov).ravel()
            stats[sec] = float(spearmanr(t_res, y_res).statistic)
            edges = np.quantile(t_seg, qs)
            xs, ys = [], []
            for k in range(n_bins):
                bk = (t_seg >= edges[k]) & (t_seg <= edges[k + 1] if k == n_bins - 1 else t_seg < edges[k + 1])
                if bk.sum() >= 10:
                    xs.append(float(np.median(t_seg[bk])))
                    ys.append(float(np.mean(y_res[bk])))
            curves[sec] = {'x': xs, 'y': ys}
        return curves, stats

    oat3_curves, oat3_stats = _binned_seg_curves('Slc22a8', 'PT-S1')
    oat2_curves, oat2_stats = _binned_seg_curves('Slc22a7', 'PT-S1')
    pdk4_curves, pdk4_stats = _binned_seg_curves('Pdk4', 'PT-S2')
    mme_curves, mme_stats = _binned_seg_curves('Mme', 'PT-S2')

    # Compute continuous functional-pair axial correlation flips from fig5/screen/all_curves.npz
    pair_flips = []
    screen_npz = root / 'paper_figures' / 'fig5' / 'screen' / 'all_curves.npz'
    if screen_npz.exists():
        z = np.load(screen_npz, allow_pickle=True)
        gn = np.asarray(z['genes']).astype(str)
        grid = z['grid'].astype(float)
        win = (grid >= 0.19) & (grid <= 0.875)
        g2i_s = {g: i for i, g in enumerate(gn)}
        curated_pairs = [
            ('MME vs AGT', 'Mme', 'Agt'),
            ('MME vs ACE', 'Mme', 'Ace'),
            ('MCT1 vs MCT5', 'Slc16a1', 'Slc16a4'),
            ('MCT1 vs MCT9', 'Slc16a1', 'Slc16a9'),
            ('MCT1 vs MCT12', 'Slc16a1', 'Slc16a12'),
            ('NPT4 vs URAT1', 'Slc17a3', 'Slc22a12'),
            ('OAT3 vs MRP2', 'Slc22a8', 'Abcc2'),
            ('SGLT2 vs SGLT1', 'Slc5a2', 'Slc5a1'),
        ]
        for label, g1, g2 in curated_pairs:
            if g1 in g2i_s and g2 in g2i_s:
                rs = {s: float(np.corrcoef(z[f'curve|{s}'][g2i_s[g1], win], z[f'curve|{s}'][g2i_s[g2], win])[0, 1]) for s in ALL_SEC}
                pair_flips.append({'pair': label, 'g1': g1, 'g2': g2, **rs})

    # --- Build 4-panel Nature Methods figure row (183 mm x 62 mm) ---
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'font.size': 6.0,
        'axes.linewidth': 0.6,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
    })
    fig = plt.figure(figsize=(183 / 25.4, 62 / 25.4))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.95, 1.05, 1.05, 1.05], wspace=0.40, left=0.065, right=0.985, top=0.86, bottom=0.19)

    # Panel a: Grouped bar chart of within-segment nuclear gradients across S1, S2, S3
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(PT_SEGS))
    w = 0.24
    m_vals = [seg_summary[s]['mouse_only'] for s in PT_SEGS]
    h_vals = [seg_summary[s]['human_only'] for s in PT_SEGS]
    c_vals = [seg_summary[s]['conserved'] for s in PT_SEGS]
    ax.bar(x - w, m_vals, width=w, color=MOUSE_C, label='Mouse-only')
    ax.bar(x, c_vals, width=w, color='#666666', label='Conserved')
    ax.bar(x + w, h_vals, width=w, color=HUMAN_C, label='Human-only')
    for xi, mv, cv, hv in zip(x, m_vals, c_vals, h_vals):
        ax.text(xi - w, mv + 1.2, str(mv), ha='center', va='bottom', fontsize=4.8, color=MOUSE_C)
        ax.text(xi, cv + 1.2, str(cv), ha='center', va='bottom', fontsize=4.8, color='#444444')
        ax.text(xi + w, hv + 1.2, str(hv), ha='center', va='bottom', fontsize=4.8, color=HUMAN_C)
    ax.set_xticks(x)
    ax.set_xticklabels(['S1', 'S2', 'S3'])
    ax.set_ylabel('Nuclear genes (beyond labels/mito)', fontsize=5.6)
    ax.set_ylim(0, max(m_vals + c_vals + h_vals) * 1.22)
    ax.set_title('Within-seg. (S1/S3 null=0)', fontsize=6.2, fontweight='bold', pad=4)
    ax.legend(frameon=False, fontsize=4.6, loc='upper right')
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.28, 1.08, 'a', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel b: Within-S1 partial Spearman rho (Mouse vs Human)
    ax = fig.add_subplot(gs[0, 1])
    s1 = full_df[full_df['segment'] == 'PT-S1']
    ax.axhline(0, color='#CCCCCC', lw=0.5, zorder=0)
    ax.axvline(0, color='#CCCCCC', lw=0.5, zorder=0)
    ax.plot([-0.65, 0.72], [-0.65, 0.72], color='#DDDDDD', lw=0.6, ls='--', zorder=0)
    cat_colors = {'none': '#D0D0D0', 'mouse_only': MOUSE_C, 'human_only': HUMAN_C, 'conserved': '#444444', 'inverted': '#8E44AD'}
    for cat, size, alpha in [('none', 2.0, 0.4), ('conserved', 4.5, 0.65), ('mouse_only', 5.5, 0.8), ('human_only', 5.5, 0.85), ('inverted', 10, 0.95)]:
        sub = s1[s1['category'] == cat]
        ax.scatter(sub['rho_mouse'], sub['rho_human'], s=size, color=cat_colors[cat], alpha=alpha, lw=0, rasterized=(cat == 'none'))

    s1_highlights = {
        'Slc27a2': (-0.03, 0.05, 'right'),
        'Slc22a6': (-0.03, -0.05, 'right'),
        'Slc5a12': (0.03, 0.05, 'left'),
        'Slc22a8': (0.03, -0.02, 'left'),
        'Slc22a7': (0.03, 0.04, 'left'),
        'Agt': (-0.03, 0.04, 'right'),
        'Pdk4': (0.03, -0.02, 'left'),
        'Psat1': (-0.03, -0.04, 'right'),
        'Mme': (0.03, -0.03, 'left'),
    }
    for g, (dx, dy, ha) in s1_highlights.items():
        sub = s1[s1['gene'] == g]
        if len(sub) == 1:
            gx, gy = float(sub['rho_mouse'].iloc[0]), float(sub['rho_human'].iloc[0])
            ax.scatter([gx], [gy], s=11, color='#111111', zorder=4)
            ax.text(gx + dx, gy + dy, g, fontsize=4.8, style='italic', va='center', ha=ha, zorder=5)
    ax.set_xlim(-0.55, 0.74)
    ax.set_ylim(-0.55, 0.55)
    ax.set_xlabel('Mouse within-S1 ρ', fontsize=5.8)
    ax.set_ylabel('Human within-S1 ρ', fontsize=5.8)
    ax.set_title('Intra-S1 rewiring', fontsize=6.2, fontweight='bold', pad=4)
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.24, 1.08, 'b', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel c: Complete functional pair axial correlation flips (MME/AGT, MME/ACE, SLC16 family, Urate, OAT3/MRP2)
    ax = fig.add_subplot(gs[0, 2])
    if pair_flips:
        pf = pd.DataFrame(pair_flips)
        yp = np.arange(len(pf))
        ax.axvline(0.0, color='#888888', lw=0.6, ls=':')
        for i, r in pf.iterrows():
            rm = 0.5 * (r['Ctrl1A2'] + r['Ctrl1A4'])
            rh = 0.5 * (r['HUK1_COR1'] + r['HUK1_MED1'])
            ax.plot([rm, rh], [i, i], color='#CCCCCC', lw=1.0, zorder=1)
            ax.scatter([r['Ctrl1A2'], r['Ctrl1A4']], [i, i], color=MOUSE_C, s=13, zorder=3, label='Mouse' if i == 0 else None)
            ax.scatter([r['HUK1_COR1'], r['HUK1_MED1']], [i, i], color=HUMAN_C, s=13, marker='s', zorder=3, label='Human' if i == 0 else None)
        ax.set_yticks(yp)
        ax.set_yticklabels(pf['pair'], fontsize=5.0)
        ax.invert_yaxis()
        ax.set_xlim(-1.08, 1.08)
        ax.set_xticks([-1, 0, 1])
        ax.set_xlabel('Axial curve Pearson r', fontsize=5.8)
        ax.set_title('Coupled-pair flips', fontsize=6.2, fontweight='bold', pad=4)
        ax.legend(frameon=False, fontsize=4.6, loc='lower left')
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.34, 1.08, 'c', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel d: Split stacked sub-panels for novel intra-segment discoveries:
    sub_gs = gs[0, 3].subgridspec(2, 1, hspace=0.52)

    # d1: Human intra-S1 OAT3 -> OAT2 handoff
    ax = fig.add_subplot(sub_gs[0, 0])
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':')
    for sec, ls in zip(HUMAN, ['-', '--']):
        ax.plot(oat3_curves[sec]['x'], oat3_curves[sec]['y'], color=HUMAN_C, lw=1.2, ls=ls, label='H OAT3' if ls == '-' else None)
        ax.plot(oat2_curves[sec]['x'], oat2_curves[sec]['y'], color='#E08A1E', lw=1.2, ls=ls, label='H OAT2' if ls == '-' else None)
    for sec, ls in zip(MOUSE, ['-', '--']):
        ax.plot(oat3_curves[sec]['x'], oat3_curves[sec]['y'], color=MOUSE_C, lw=0.9, ls=ls, alpha=0.75, label='M OAT3' if ls == '-' else None)
    ax.set_title('Intra-S1 OAT3→OAT2', fontsize=5.6, fontweight='bold', pad=2)
    ax.set_ylabel('Resid.', fontsize=5.2)
    ax.legend(frameon=False, fontsize=4.2, loc='lower left', ncol=2)
    ax.text(-0.26, 1.24, 'd', transform=ax.transAxes, fontsize=8.5, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)

    # d2: Species-inverted PDK4 inside PT-S2 (MME similar)
    ax = fig.add_subplot(sub_gs[1, 0])
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':')
    for sec, ls in zip(MOUSE, ['-', '--']):
        ax.plot(pdk4_curves[sec]['x'], pdk4_curves[sec]['y'], color=MOUSE_C, lw=1.2, ls=ls)
    for sec, ls in zip(HUMAN, ['-', '--']):
        ax.plot(pdk4_curves[sec]['x'], pdk4_curves[sec]['y'], color=HUMAN_C, lw=1.2, ls=ls)
    ax.set_title('Inverted PDK4 in S2', fontsize=5.6, fontweight='bold', pad=2)
    ax.set_ylabel('Resid.', fontsize=5.2)
    ax.set_xlabel('COAST pos. in seg.', fontsize=5.6)
    ax.text(
        0.03, 0.06,
        f"M {pdk4_stats['Ctrl1A2']:+.2f}/{pdk4_stats['Ctrl1A4']:+.2f} | H {pdk4_stats['HUK1_COR1']:+.2f}/{pdk4_stats['HUK1_MED1']:+.2f}",
        transform=ax.transAxes, fontsize=4.4,
        bbox=dict(fc='white', ec='#CCCCCC', lw=0.35, pad=0.8),
    )
    ax.spines[['top', 'right']].set_visible(False)

    fig.savefig(out_dir / 'fig4_hvm_last_row.pdf', dpi=300)
    fig.savefig(out_dir / 'fig4_hvm_last_row.png', dpi=300)
    plt.close(fig)

    summary = {
        'n_screened_shared_nuclear_genes': int(len(keep_genes)),
        'segment_summary': seg_summary,
        'functional_pair_flips': pair_flips,
        'exemplars': {
            'Slc22a8_PT-S1': oat3_stats,
            'Slc22a7_PT-S1': oat2_stats,
            'Pdk4_PT-S2': pdk4_stats,
            'Mme_PT-S2': mme_stats,
        },
    }
    (out_dir / 'hvm_last_row_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({
        'n_screened_shared_nuclear_genes': summary['n_screened_shared_nuclear_genes'],
        'counts': {s: {k: v for k, v in seg_summary[s].items() if k in ('conserved', 'mouse_only', 'human_only', 'inverted', 'null_swaps')} for s in PT_SEGS},
        'exemplars': summary['exemplars'],
    }, indent=2))
    print(f'Wrote {out_dir / "fig4_hvm_last_row.png"}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
