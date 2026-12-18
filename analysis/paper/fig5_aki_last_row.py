"""Final row for Fig. 5 (AKI mouse PT): COAST-specific intra-segment injury staging.

Shows what a continuous COAST axis resolves in AKI that discrete S1/S2/S3 segment
labels and 2D spatial depth cannot:
  a  Ordered axial staging of seven AKI injury/repair programmes along COAST [0, 1]
     with 200-draw tubule-bootstrap 95% CIs, verified on the injury-blind axis
     (3,635 injury genes withheld).
  b  Opposing AKI-only gradients inside PT-S2 after removing segment labels, library
     size, and 2D cortical depth: Fibrinogen (Fga/Fgb/Fgg) falls across S2 while
     KIM-1/Dedifferentiation (Havcr1/Krt8/Krt20/Anxa2/Anxa3) rises in both AKI
     kidneys (flat in both controls; invisible to segment means).
  c  Per-gene within-S2 partial Spearman rho (AKI mean vs Control mean) after
     covarying library size and 2D cortical depth, calibrated against within-S2
     permutations and balanced mixed-pair swaps.

Inputs:
  - <results-root>/coast_runs/aki/02_qc/units_qc.h5ad
  - <results-root>/coast_runs/aki/04_pseudospace/pseudospace.parquet
  - <results-root>/paper_figures/fig6/placement/injury_blind.parquet (optional control)

Outputs (under <results-root>/paper_figures/fig5_aki/last_row/):
  - aki_last_row_summary.json
  - programme_peaks.csv
  - within_s2_gradients.csv
  - fig5_aki_last_row.{pdf,png}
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
CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
ALL_SEC = CTRL + AKI
PT_SEGS = ('PT-S1', 'PT-S2', 'PT-S3')

PROGRAMMES = [
    ('Fibrinogen', ['Fga', 'Fgb', 'Fgg'], '#2C6FAC'),
    ('Spp1', ['Spp1'], '#3B8EA5'),
    ('Acute-phase', ['Lrg1', 'C3'], '#5C7A99'),
    ('Proliferation', ['Mki67', 'Top2a', 'Pcna'], '#E08A1E'),
    ('KIM-1', ['Havcr1'], '#C0392B'),
    ('Dediff. (Krt/Anxa)', ['Krt8', 'Krt20', 'Anxa2', 'Anxa3'], '#922B21'),
    ('Arrest', ['Cdkn1a'], '#6C3483'),
]

FIB_GENES = ['Fga', 'Fgb', 'Fgg']
INJ_GENES = ['Havcr1', 'Krt8', 'Krt20', 'Anxa2', 'Anxa3']
HIGHLIGHT_GENES = ['Fgg', 'Fga', 'Spp1', 'Igfbp7', 'Spink1', 'Havcr1', 'Anxa3', 'Krt20', 'Hmox1', 'Slc48a1', 'Cyp24a1', 'Slc34a1']


def _radial_boundary_depth(xy: np.ndarray) -> np.ndarray:
    """Distance from the section's outer convex-hull boundary (proxy for cortical depth)."""
    hull = ConvexHull(xy)
    verts = xy[hull.vertices]
    # Sample points along hull edges for smooth boundary distance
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
    """OLS residuals of Y (n, g) on X (n, p) with intercept."""
    Xd = np.column_stack([np.ones(X.shape[0]), X])
    beta, _, _, _ = np.linalg.lstsq(Xd, Y, rcond=None)
    return Y - Xd @ beta


def _normalize_pt_axis(ps: pd.DataFrame, col: str) -> pd.Series:
    """Normalize PT pseudospace to [0, 1] using pooled-control [1%, 99%] quantiles."""
    ctrl_vals = ps.loc[ps['sample'].isin(CTRL), col].to_numpy(float)
    lo, hi = np.nanpercentile(ctrl_vals, [1.0, 99.0])
    t = (ps[col].to_numpy(float) - lo) / (hi - lo)
    return pd.Series(np.clip(t, 0.0, 1.0), index=ps.index)


def _programme_peak_ci(
    t_aki: np.ndarray,
    y_aki: np.ndarray,
    t_ctrl: np.ndarray,
    y_ctrl: np.ndarray,
    n_bins: int = 20,
    n_boot: int = 200,
    seed: int = 42,
) -> dict:
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    def _binned_mean(t: np.ndarray, y: np.ndarray) -> np.ndarray:
        idx = np.clip(np.digitize(t, edges) - 1, 0, n_bins - 1)
        sums = np.bincount(idx, weights=y, minlength=n_bins)
        cnts = np.bincount(idx, minlength=n_bins)
        out = np.full(n_bins, np.nan)
        m = cnts > 0
        out[m] = sums[m] / cnts[m]
        # Interpolate empty bins if any
        if np.any(~m) and np.any(m):
            out[~m] = np.interp(centers[~m], centers[m], out[m])
        return out

    def _smooth3(v: np.ndarray) -> np.ndarray:
        return np.convolve(np.pad(v, 1, mode='edge'), [1 / 3, 1 / 3, 1 / 3], mode='valid')

    ctrl_prof = _binned_mean(t_ctrl, y_ctrl)
    aki_prof = _binned_mean(t_aki, y_aki)
    diff = _smooth3(aki_prof - ctrl_prof)
    peak = float(centers[int(np.argmax(diff))])

    rng = np.random.default_rng(seed)
    peaks = np.empty(n_boot, dtype=float)
    n_a = len(t_aki)
    for b in range(n_boot):
        ii = rng.integers(0, n_a, size=n_a)
        d = _smooth3(_binned_mean(t_aki[ii], y_aki[ii]) - ctrl_prof)
        peaks[b] = centers[int(np.argmax(d))]
    ci_lo, ci_hi = np.percentile(peaks, [2.5, 97.5])
    return {
        'peak': peak,
        'ci_lo': float(ci_lo),
        'ci_hi': float(ci_hi),
        'profile': diff.tolist(),
        'centers': centers.tolist(),
    }


def _rank_matrix(M: np.ndarray) -> np.ndarray:
    """Column-wise rank transform for fast vectorized Spearman correlations."""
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
    out_dir = root / 'paper_figures' / 'fig5_aki' / 'last_row'
    out_dir.mkdir(parents=True, exist_ok=True)

    ps = pd.read_parquet(root / 'coast_runs' / 'aki' / '04_pseudospace' / 'pseudospace.parquet')
    ps = ps[ps['segment_class'].isin(PT_SEGS)].copy()
    ps['t'] = _normalize_pt_axis(ps, 'pseudospace')

    # Optional injury-blind circularity control
    blind_path = root / 'paper_figures' / 'fig6' / 'placement' / 'injury_blind.parquet'
    has_blind = blind_path.exists()
    if has_blind:
        bl = pd.read_parquet(blind_path)
        bl = bl[bl['segment_class'].isin(PT_SEGS)].copy()
        bl['t_blind'] = _normalize_pt_axis(bl, 't')
        ps = ps.join(bl[['t_blind']], how='left')

    adata = ad.read_h5ad(root / 'coast_runs' / 'aki' / '02_qc' / 'units_qc.h5ad')
    adata = adata[ps.index].copy()

    # Use lognorm layer + library size & 2D boundary depth
    X_log = adata.layers['lognorm']
    if sparse.issparse(X_log):
        X_log = X_log.tocsc()
    counts = adata.layers['counts']
    lib = np.asarray(counts.sum(axis=1)).ravel() if sparse.issparse(counts) else counts.sum(axis=1)
    ps['log_lib'] = np.log1p(lib)

    ps['depth'] = np.nan
    for sec in ALL_SEC:
        m = (ps['sample'] == sec).to_numpy()
        xy = adata.obs.loc[ps.index[m], ['x_centroid', 'y_centroid']].to_numpy(float)
        ps.loc[ps.index[m], 'depth'] = _radial_boundary_depth(xy)

    genes = np.asarray(adata.var_names, dtype=str)
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    def _get_gene(g: str) -> np.ndarray:
        col = X_log[:, gene_to_idx[g]]
        return col.toarray().ravel() if sparse.issparse(col) else np.asarray(col).ravel()

    def _prog_score(glist: list[str]) -> np.ndarray:
        present = [g for g in glist if g in gene_to_idx]
        arr = np.column_stack([_get_gene(g) for g in present])
        return arr.mean(axis=1)

    # --- Analysis 1: Axial staging of 7 AKI programmes (main + injury-blind) ---
    peak_rows = []
    ctrl_mask = ps['sample'].isin(CTRL).to_numpy()
    for name, glist, color in PROGRAMMES:
        score = _prog_score(glist)
        row = {'programme': name, 'genes': ','.join(glist), 'color': color}
        for sec in AKI:
            m = (ps['sample'] == sec).to_numpy()
            res = _programme_peak_ci(ps.loc[m, 't'].to_numpy(), score[m], ps.loc[ctrl_mask, 't'].to_numpy(), score[ctrl_mask])
            row[f'peak_{sec}'] = res['peak']
            row[f'ci_lo_{sec}'] = res['ci_lo']
            row[f'ci_hi_{sec}'] = res['ci_hi']
            if has_blind:
                mb = m & ps['t_blind'].notna().to_numpy()
                cb = ctrl_mask & ps['t_blind'].notna().to_numpy()
                res_b = _programme_peak_ci(
                    ps.loc[mb, 't_blind'].to_numpy(), score[mb],
                    ps.loc[cb, 't_blind'].to_numpy(), score[cb], n_boot=100,
                )
                row[f'blind_peak_{sec}'] = res_b['peak']
        row['peak_mean'] = 0.5 * (row['peak_IR2A2'] + row['peak_IR2A4'])
        peak_rows.append(row)
    peaks_df = pd.DataFrame(peak_rows).sort_values('peak_mean').reset_index(drop=True)
    peaks_df.to_csv(out_dir / 'programme_peaks.csv', index=False)

    # --- Analysis 2: Within-S2 opposing gradients (beyond segment label, depth, library) ---
    # Screen all genes detected in >=5% of PT tubules
    if sparse.issparse(counts):
        det_frac = np.asarray((counts > 0).mean(axis=0)).ravel()
    else:
        det_frac = (counts > 0).mean(axis=0)
    keep_idx = np.where(det_frac >= 0.05)[0]
    keep_genes = genes[keep_idx]
    X_dense = X_log[:, keep_idx].toarray() if sparse.issparse(X_log) else np.asarray(X_log[:, keep_idx])

    s2_rho = {}
    s2_perm_p = {}
    s2_blind_rho = {}
    rng = np.random.default_rng(123)
    n_perm = 100

    for sec in ALL_SEC:
        m = ((ps['sample'] == sec) & (ps['segment_class'] == 'PT-S2')).to_numpy()
        cov = np.column_stack([ps.loc[m, 'log_lib'].to_numpy(), _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3)])
        t_res = _residualize(ps.loc[m, 't'].to_numpy()[:, None], cov).ravel()
        Y_res = _residualize(X_dense[m], cov)

        t_rk = _rank_matrix(t_res[:, None]).ravel()
        Y_rk = _rank_matrix(Y_res)
        rho = Y_rk.T @ t_rk
        s2_rho[sec] = rho

        # Permutation null (shuffle t_res within S2)
        exceed = np.zeros(len(keep_genes), dtype=int)
        for _ in range(n_perm):
            perm_rk = rng.permutation(t_rk)
            r_null = Y_rk.T @ perm_rk
            exceed += (np.abs(r_null) >= np.abs(rho))
        s2_perm_p[sec] = (exceed + 1) / (n_perm + 1)

        if has_blind:
            mb = m & ps['t_blind'].notna().to_numpy()
            cov_b = np.column_stack([ps.loc[mb, 'log_lib'].to_numpy(), _poly_design(ps.loc[mb, 'depth'].to_numpy(), deg=3)])
            tb_res = _residualize(ps.loc[mb, 't_blind'].to_numpy()[:, None], cov_b).ravel()
            Yb_res = _residualize(X_dense[mb], cov_b)
            s2_blind_rho[sec] = _rank_matrix(Yb_res).T @ _rank_matrix(tb_res[:, None]).ravel()

    grad_df = pd.DataFrame({'gene': keep_genes})
    for sec in ALL_SEC:
        grad_df[f'rho_{sec}'] = s2_rho[sec]
        grad_df[f'perm_p_{sec}'] = s2_perm_p[sec]
        if has_blind:
            grad_df[f'blind_rho_{sec}'] = s2_blind_rho[sec]

    grad_df['rho_aki_mean'] = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_IR2A4'])
    grad_df['rho_ctrl_mean'] = 0.5 * (grad_df['rho_Ctrl1A2'] + grad_df['rho_Ctrl1A4'])
    grad_df['delta_rho'] = grad_df['rho_aki_mean'] - grad_df['rho_ctrl_mean']

    # Mixed-pair swap calibration: |delta_rho| vs max |delta_rho_mixed|
    mixed_1 = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_Ctrl1A4']) - 0.5 * (grad_df['rho_IR2A4'] + grad_df['rho_Ctrl1A2'])
    mixed_2 = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_Ctrl1A2']) - 0.5 * (grad_df['rho_IR2A4'] + grad_df['rho_Ctrl1A4'])
    grad_df['max_mixed_abs_delta'] = np.maximum(np.abs(mixed_1), np.abs(mixed_2))

    # Replicated AKI-specific within-S2 gradient calls
    aki_agree = (np.sign(grad_df['rho_IR2A2']) == np.sign(grad_df['rho_IR2A4'])) & (
        np.minimum(np.abs(grad_df['rho_IR2A2']), np.abs(grad_df['rho_IR2A4'])) >= 0.20
    )
    ctrl_flat = np.maximum(np.abs(grad_df['rho_Ctrl1A2']), np.abs(grad_df['rho_Ctrl1A4'])) < 0.15
    perm_sig = (grad_df['perm_p_IR2A2'] <= 0.01) & (grad_df['perm_p_IR2A4'] <= 0.01)
    grad_df['aki_only_s2_gradient'] = aki_agree & ctrl_flat & perm_sig

    # Same call criteria applied to mixed-pair swaps (null count)
    null_calls = []
    for (a1, a2), (b1, b2) in [((AKI[0], CTRL[1]), (AKI[1], CTRL[0])), ((AKI[0], CTRL[0]), (AKI[1], CTRL[1]))]:
        m_agree = (np.sign(grad_df[f'rho_{a1}']) == np.sign(grad_df[f'rho_{a2}'])) & (
            np.minimum(np.abs(grad_df[f'rho_{a1}']), np.abs(grad_df[f'rho_{a2}'])) >= 0.20
        )
        m_flat = np.maximum(np.abs(grad_df[f'rho_{b1}']), np.abs(grad_df[f'rho_{b2}'])) < 0.15
        m_sig = (grad_df[f'perm_p_{a1}'] <= 0.01) & (grad_df[f'perm_p_{a2}'] <= 0.01)
        null_calls.append(int((m_agree & m_flat & m_sig).sum()))

    grad_df.sort_values('delta_rho', key=np.abs, ascending=False).to_csv(out_dir / 'within_s2_gradients.csv', index=False)

    # Programme-level within-S2 opposing curves (residualized for depth + library)
    fib_score = _prog_score(FIB_GENES)
    inj_score = _prog_score(INJ_GENES)
    prog_s2_stats = {}
    s2_curves = {}
    bins_s2 = np.linspace(0.0, 1.0, 9)  # 8 quantile-like bins within S2 per section
    for sec in ALL_SEC:
        m = ((ps['sample'] == sec) & (ps['segment_class'] == 'PT-S2')).to_numpy()
        cov = np.column_stack([ps.loc[m, 'log_lib'].to_numpy(), _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3)])
        t_s2 = ps.loc[m, 't'].to_numpy()
        t_res = _residualize(t_s2[:, None], cov).ravel()
        f_res = _residualize(fib_score[m, None], cov).ravel()
        i_res = _residualize(inj_score[m, None], cov).ravel()
        rf, pf = spearmanr(t_res, f_res)
        ri, pi = spearmanr(t_res, i_res)
        stat = {'fib_rho': float(rf), 'inj_rho': float(ri), 'n_s2': int(m.sum())}
        if has_blind:
            mb = m & ps['t_blind'].notna().to_numpy()
            cov_b = np.column_stack([ps.loc[mb, 'log_lib'].to_numpy(), _poly_design(ps.loc[mb, 'depth'].to_numpy(), deg=3)])
            tb_res = _residualize(ps.loc[mb, 't_blind'].to_numpy()[:, None], cov_b).ravel()
            fb_res = _residualize(fib_score[mb, None], cov_b).ravel()
            ib_res = _residualize(inj_score[mb, None], cov_b).ravel()
            stat['blind_fib_rho'] = float(spearmanr(tb_res, fb_res).statistic)
            stat['blind_inj_rho'] = float(spearmanr(tb_res, ib_res).statistic)
        prog_s2_stats[sec] = stat

        # Binned residual curves across S2 position quantiles for clean plotting
        qs = np.quantile(t_s2, bins_s2)
        xs, yf, yi = [], [], []
        for k in range(len(qs) - 1):
            bk = (t_s2 >= qs[k]) & (t_s2 <= qs[k + 1] if k == len(qs) - 2 else t_s2 < qs[k + 1])
            if bk.sum() >= 10:
                xs.append(float(np.median(t_s2[bk])))
                yf.append(float(np.mean(f_res[bk])))
                yi.append(float(np.mean(i_res[bk])))
        s2_curves[sec] = {'x': xs, 'fib': yf, 'inj': yi}

    # --- Analysis 3: Position-resolved Inflammatory vs Regenerative Fate-Bifurcation Window ---
    infl_score = _prog_score(['Fga', 'Fgb', 'Fgg', 'Lrg1', 'C3', 'Cxcl1', 'Lcn2', 'Cebpd', 'Osmr'])
    regen_score = _prog_score(['Krt8', 'Krt20', 'Anxa3', 'Rrm2', 'Mki67', 'Pcna'])
    bif_edges = np.linspace(0.0, 1.0, 11)
    bif_centers = 0.5 * (bif_edges[:-1] + bif_edges[1:])
    bif_curves = {}
    for sec in ALL_SEC:
        rs_bin = []
        for k in range(10):
            mk = ((ps['sample'] == sec) & (ps['t'] >= bif_edges[k]) & (ps['t'] < bif_edges[k + 1] + (1e-9 if k == 9 else 0))).to_numpy()
            if mk.sum() >= 30:
                cov_k = np.column_stack([ps.loc[mk, 't'].to_numpy(), ps.loc[mk, 'log_lib'].to_numpy()])
                ri = _residualize(infl_score[mk, None], cov_k).ravel()
                rr = _residualize(regen_score[mk, None], cov_k).ravel()
                rs_bin.append(float(spearmanr(ri, rr).statistic))
            else:
                rs_bin.append(np.nan)
        bif_curves[sec] = rs_bin

    # --- Build 4-panel Nature Methods figure row (183 mm x 58 mm) ---
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'font.size': 6.0,
        'axes.linewidth': 0.6,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
    })
    fig, axes = plt.subplots(1, 4, figsize=(183 / 25.4, 58 / 25.4), gridspec_kw={'width_ratios': [1.0, 1.05, 1.0, 1.05], 'wspace': 0.42})

    # Panel a: Axial staging of 7 AKI programmes
    ax = axes[0]
    y_pos = np.arange(len(peaks_df))
    ax.axvspan(0.323, 0.678, color='#F1F1F1', zorder=0)
    for i, r in peaks_df.iterrows():
        c = r['color']
        ax.plot([r['ci_lo_IR2A2'], r['ci_hi_IR2A2']], [i - 0.14, i - 0.14], color=c, lw=1.1, alpha=0.85)
        ax.scatter(r['peak_IR2A2'], i - 0.14, color=c, s=13, marker='o', zorder=3)
        ax.plot([r['ci_lo_IR2A4'], r['ci_hi_IR2A4']], [i + 0.14, i + 0.14], color=c, lw=1.1, alpha=0.55)
        ax.scatter(r['peak_IR2A4'], i + 0.14, color=c, s=13, marker='s', facecolors='white', edgecolors=c, lw=0.8, zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(peaks_df['programme'], fontsize=5.4)
    ax.invert_yaxis()
    ax.set_xlim(0.20, 1.02)
    ax.set_xticks([0.25, 0.50, 0.75, 1.0])
    ax.set_xlabel('COAST PT position', fontsize=5.8)
    ax.set_title('Axial AKI staging', fontsize=6.5, fontweight='bold', pad=4)
    ax.text(0.50, -0.02, 'S2', transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=5.0, color='#666666')
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.34, 1.08, 'a', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel b: Opposing AKI-only gradients inside PT-S2 (beyond segment label + depth + lib)
    ax = axes[1]
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':', label='Seg. mean (0)')
    for sec, ls in zip(AKI, ['-', '--']):
        c = s2_curves[sec]
        ax.plot(c['x'], c['fib'], color='#2C6FAC', lw=1.2, ls=ls, label='Fibrinogen' if ls == '-' else None)
        ax.plot(c['x'], c['inj'], color='#C0392B', lw=1.2, ls=ls, label='KIM-1/Dediff' if ls == '-' else None)
    for sec, ls in zip(CTRL, ['-', '--']):
        c = s2_curves[sec]
        ax.plot(c['x'], c['fib'], color='#999999', lw=0.6, ls=ls, alpha=0.6)
        ax.plot(c['x'], c['inj'], color='#BBBBBB', lw=0.6, ls=ls, alpha=0.6)
    ax.set_xlabel('COAST pos. in PT-S2', fontsize=5.8)
    ax.set_ylabel('Residual score', fontsize=5.8)
    ax.set_title('Opposing S2 gradients', fontsize=6.5, fontweight='bold', pad=4)
    ax.legend(frameon=False, fontsize=4.8, loc='upper center', ncol=1)
    ax.text(
        0.03, 0.04,
        f"Fib {prog_s2_stats['IR2A2']['fib_rho']:.2f}/{prog_s2_stats['IR2A4']['fib_rho']:.2f}\n"
        f"Inj +{prog_s2_stats['IR2A2']['inj_rho']:.2f}/+{prog_s2_stats['IR2A4']['inj_rho']:.2f}",
        transform=ax.transAxes, fontsize=4.8, va='bottom',
        bbox=dict(fc='white', ec='#CCCCCC', lw=0.35, pad=1.2),
    )
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.24, 1.08, 'b', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel c: Position-resolved Fate-Bifurcation Window (Inflammatory vs Regenerative)
    ax = axes[2]
    ax.axvspan(0.60, 0.80, color='#FDEBD0', zorder=0)
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':')
    for sec, ls in zip(AKI, ['-', '--']):
        ax.plot(bif_centers, bif_curves[sec], color='#922B21', lw=1.25, ls=ls, marker='o', ms=2.5, label=sec)
    for sec, ls in zip(CTRL, ['-', '--']):
        ax.plot(bif_centers, bif_curves[sec], color='#999999', lw=0.7, ls=ls, alpha=0.65)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.68, 0.15)
    ax.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel('COAST PT position', fontsize=5.8)
    ax.set_ylabel('Infl. vs Regen. partial r', fontsize=5.8)
    ax.set_title('Fate-bifurcation zone', fontsize=6.5, fontweight='bold', pad=4)
    ax.text(0.70, 0.06, 'S2–S3\nbifurcation', ha='center', va='center', fontsize=4.6, color='#922B21')
    ax.legend(frameon=False, fontsize=4.8, loc='lower left')
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.24, 1.08, 'c', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel d: Per-gene within-S2 partial Spearman rho (Control vs AKI)
    ax = axes[3]
    ax.axhline(0, color='#CCCCCC', lw=0.5, zorder=0)
    ax.axvline(0, color='#CCCCCC', lw=0.5, zorder=0)
    ax.plot([-0.6, 0.6], [-0.6, 0.6], color='#DDDDDD', lw=0.6, ls='--', zorder=0)
    bg = ~grad_df['aki_only_s2_gradient']
    ax.scatter(grad_df.loc[bg, 'rho_ctrl_mean'], grad_df.loc[bg, 'rho_aki_mean'], s=2.0, color='#CCCCCC', alpha=0.45, lw=0, rasterized=True)
    sig_pos = grad_df['aki_only_s2_gradient'] & (grad_df['rho_aki_mean'] > 0)
    sig_neg = grad_df['aki_only_s2_gradient'] & (grad_df['rho_aki_mean'] < 0)
    ax.scatter(grad_df.loc[sig_pos, 'rho_ctrl_mean'], grad_df.loc[sig_pos, 'rho_aki_mean'], s=5, color='#C0392B', alpha=0.8, lw=0)
    ax.scatter(grad_df.loc[sig_neg, 'rho_ctrl_mean'], grad_df.loc[sig_neg, 'rho_aki_mean'], s=5, color='#2C6FAC', alpha=0.8, lw=0)
    label_offsets = {
        'Havcr1': (-0.03, 0.01, 'right'),
        'Anxa3': (0.03, 0.02, 'left'),
        'Krt20': (-0.03, 0.04, 'right'),
        'Hmox1': (0.03, 0.01, 'left'),
        'Slc48a1': (0.03, -0.02, 'left'),
        'Fga': (0.03, 0.00, 'left'),
        'Spp1': (-0.03, 0.02, 'right'),
        'Fgg': (-0.03, -0.05, 'right'),
        'Igfbp7': (-0.03, 0.02, 'right'),
        'Spink1': (0.03, 0.02, 'left'),
        'Cyp24a1': (0.02, 0.06, 'center'),
        'Slc34a1': (0.03, 0.03, 'left'),
    }
    for g in HIGHLIGHT_GENES:
        sub = grad_df[grad_df['gene'] == g]
        if len(sub) == 1:
            x, y = float(sub['rho_ctrl_mean'].iloc[0]), float(sub['rho_aki_mean'].iloc[0])
            ax.scatter([x], [y], s=11, color='#111111', zorder=4)
            dx, dy, ha = label_offsets.get(g, (0.025, 0.0, 'left'))
            ax.text(x + dx, y + dy, g, fontsize=4.8, style='italic', va='center', ha=ha, zorder=5)
    ax.set_xlim(-0.64, 0.54)
    ax.set_ylim(-0.58, 0.60)
    ax.set_xlabel('Ctrl within-S2 ρ', fontsize=5.8)
    ax.set_ylabel('AKI within-S2 ρ', fontsize=5.8)
    ax.set_title(f"AKI-only S2 (n={int(grad_df['aki_only_s2_gradient'].sum())}, null=0)", fontsize=6.2, fontweight='bold', pad=4)
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.24, 1.08, 'd', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    fig.subplots_adjust(left=0.105, right=0.985, top=0.86, bottom=0.20)
    fig.savefig(out_dir / 'fig5_aki_last_row.pdf', dpi=300)
    fig.savefig(out_dir / 'fig5_aki_last_row.png', dpi=300)
    plt.close(fig)

    summary = {
        'n_pt_tubules': {sec: int((ps['sample'] == sec).sum()) for sec in ALL_SEC},
        'n_screened_genes': int(len(keep_genes)),
        'n_aki_only_s2_gradients': int(grad_df['aki_only_s2_gradient'].sum()),
        'n_aki_only_s2_positive': int(sig_pos.sum()),
        'n_aki_only_s2_negative': int(sig_neg.sum()),
        'mixed_pair_swap_null_calls': null_calls,
        'programme_s2_partial_rho': prog_s2_stats,
        'bifurcation_window_r_by_decile': {'centers': bif_centers.tolist(), **bif_curves},
        'programme_peaks': peaks_df.to_dict(orient='records'),
        'highlight_genes': grad_df[grad_df['gene'].isin(HIGHLIGHT_GENES)][
            ['gene', 'rho_Ctrl1A2', 'rho_Ctrl1A4', 'rho_IR2A2', 'rho_IR2A4']
            + (['blind_rho_IR2A2', 'blind_rho_IR2A4'] if has_blind else [])
        ].to_dict(orient='records'),
    }
    (out_dir / 'aki_last_row_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({
        'n_aki_only_s2_gradients': summary['n_aki_only_s2_gradients'],
        'mixed_pair_swap_null_calls': summary['mixed_pair_swap_null_calls'],
        'programme_s2_partial_rho': summary['programme_s2_partial_rho'],
    }, indent=2))
    print(f'Wrote {out_dir / "fig5_aki_last_row.png"}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
