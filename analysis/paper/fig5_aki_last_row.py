"""Final row for Fig. 4 (AKI mouse PT): COAST-specific intra-segment injury staging.

Biological 4-panel row (Fig. 4e-h, matching pseudonephron_draft2.docx):
  e  Ordered axial staging of seven AKI injury/repair programmes along COAST [0, 1]
     with conditional 200-draw tubule-bootstrap intervals.
  f  Individual opposing genes inside PT-S2 grouped by panel-e programme
     (KIM-1/Dediff. rising: Havcr1, Krt20, Anxa3; Fibrinogen/Spp1 falling:
     Fgg, Fga, Spp1) after removing library size and hull-boundary depth,
     with Control S2 on the shared AKI SD scale.
  g  All 31 audited AKI-only within-S2 gradient genes (Control S2 vs AKI S2,
     [0, 0, 0, 0] mixed-pair swap null).
  h  Raw vs COAST-adjusted 2D spatial Moran's I separating focal 2D niches
     (Spp1, Fgg, Fga) from 1D axial vulnerability programmes (Havcr1, Krt20, Mki67).

Companion Extended Data validation figure (fig5_aki_last_row_validation.{pdf,png}):
  - Spatially held-out interior S2 prediction improvement (reference vs target-withheld).
  - Genome-wide within-S2 residual Spearman rho (AKI mean vs Control mean).

Inputs:
  - <results-root>/coast_runs/aki/02_qc/units_qc.h5ad
  - <results-root>/coast_runs/aki/04_pseudospace/pseudospace.parquet
  - <results-root>/paper_figures/fig5_aki/last_row/validation/ (run fig5_aki_sensitivity.py first)

Outputs (under <results-root>/paper_figures/fig5_aki/last_row/):
  - aki_last_row_summary.json
  - programme_peaks.csv
  - within_s2_gradients.csv
  - fig5_aki_last_row.{pdf,svg,png}
  - fig5_aki_last_row_validation.{pdf,png}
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
from scipy.stats import rankdata, spearmanr  # noqa: E402

from fig4_screen import boundary, quantile_axis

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
INFL_GENES = ['Fga', 'Fgb', 'Fgg', 'Lrg1', 'C3', 'Cxcl1', 'Lcn2', 'Cebpd', 'Osmr']
REGEN_GENES = ['Krt8', 'Krt20', 'Anxa3', 'Rrm2', 'Mki67', 'Pcna']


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
    """Use the same control-referenced quantile coordinate as the main AKI panels."""
    values = ps[col].to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError(f'Nonfinite position in {col}')
    return pd.Series(quantile_axis(values, ps['sample'].isin(CTRL).to_numpy()), index=ps.index)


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
    ranks = rankdata(M, axis=0, method='average')
    ranks[:, np.ptp(M, axis=0) <= 1e-10] = 0.
    ranks -= ranks.mean(axis=0, keepdims=True)
    norms = np.linalg.norm(ranks, axis=0, keepdims=True)
    norms[norms == 0] = 1.0
    return ranks / norms


def _gradient_calls(rho, perm_p, positive, negative):
    """Directional, replicated effect-size screen for one specified 2-vs-2 split."""
    a, b = (rho[s] for s in positive)
    return ((np.sign(a) == np.sign(b)) & (np.minimum(np.abs(a), np.abs(b)) >= .20)
            & (np.maximum(*(np.abs(rho[s]) for s in negative)) < .15)
            & (np.maximum(*(perm_p[s] for s in positive)) <= .01))


def _mixed_counts(rho, perm_p):
    """Both orientations of each mixed split, since the screen is directional."""
    splits = [((AKI[0], CTRL[1]), (AKI[1], CTRL[0])), ((AKI[0], CTRL[0]), (AKI[1], CTRL[1]))]
    return [int(_gradient_calls(rho, perm_p, a, b).sum())
            for pair in splits for a, b in (pair, pair[::-1])]


def _tile_screen(t, y, cov, tiles, seed=731, n_perm=499):
    """Conditional within-section reference: remove tile means and shuffle within tiles.

    The maximum across genes calibrates the screen under the shuffle model;
    fine-scale spatial dependence may remain, so these are diagnostic values.
    """
    tile_cov = np.column_stack([cov, pd.get_dummies(tiles, drop_first=True).to_numpy(float)])
    t_rank = _rank_matrix(_residualize(t[:, None], tile_cov)).ravel().astype(np.float32)
    y_rank = _rank_matrix(_residualize(y, tile_cov)).astype(np.float32)
    rho = y_rank.T @ t_rank
    rng = np.random.default_rng(seed)
    shuffled = np.repeat(t_rank[:, None], n_perm, axis=1)
    for tile in np.unique(tiles):
        idx = np.flatnonzero(tiles == tile)
        for j in range(n_perm):
            shuffled[idx, j] = rng.permutation(t_rank[idx])
    maximum = np.abs(y_rank.T @ shuffled).max(axis=0)
    p_max = (1 + (maximum[None, :] >= np.abs(rho[:, None])).sum(axis=1)) / (n_perm + 1)
    return rho, p_max


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--results-root',
        type=Path,
        default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')),
    )
    parser.add_argument('--audit-alignment', action='store_true', help='run the optional nature-figure layout auditor')
    args = parser.parse_args(argv)
    root = args.results_root
    out_dir = root / 'paper_figures' / 'fig5_aki' / 'last_row'
    out_dir.mkdir(parents=True, exist_ok=True)

    ps = pd.read_parquet(root / 'coast_runs' / 'aki' / '04_pseudospace' / 'pseudospace.parquet')
    ps = ps[ps['segment_class'].isin(PT_SEGS)].copy()
    ps['t'] = _normalize_pt_axis(ps, 'pseudospace')
    control = ps['sample'].isin(CTRL)
    labels = ps.loc[control, 'segment_class'].map(dict(zip(PT_SEGS, range(3)))).to_numpy(int)
    b12, b23 = (boundary(ps.loc[control, 't'].to_numpy(), labels, i) for i in (0, 1))

    # Current target-withheld integration sensitivity
    validation = out_dir / 'validation'
    blind_path = validation / 'injury_blind_current.parquet'
    from fig5_aki_sensitivity import input_fingerprints
    matched_summary = validation / 'matched_summary.json'
    if (not blind_path.exists() or not matched_summary.exists()
            or json.loads(matched_summary.read_text())['inputs'] != input_fingerprints(root, validation)):
        raise ValueError('Run fig5_aki_sensitivity.py on the current inputs before generating this row')
    matched = pd.read_csv(validation / 'matched_gradients.csv')
    bl = pd.read_parquet(blind_path)
    # Keep the reference cohort and labels fixed for the sensitivity analysis.
    # Coordinate availability and label agreement are reported separately.
    bl = ps[['sample', 'segment_class']].join(bl[['t', 'sample', 'segment_class']].rename(
        columns={'sample': 'blind_sample', 'segment_class': 'blind_label', 't': 'raw_blind'}), how='inner')
    if not (bl['sample'].astype(str) == bl['blind_sample'].astype(str)).all():
        raise ValueError('Injury-withheld fit has mismatched section identifiers')
    meta = json.loads(blind_path.with_suffix('.json').read_text())
    targets = set(HIGHLIGHT_GENES + INFL_GENES + REGEN_GENES + [g for _, gs, _ in PROGRAMMES for g in gs])
    if not targets.issubset(meta['genes']):
        raise ValueError('Injury-withheld run must withdraw all plotted target genes')
    bl['t_blind'] = _normalize_pt_axis(bl, 'raw_blind')
    ps = ps.join(bl[['t_blind', 'blind_label']], how='left')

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
    s2_tile_rho = {}
    s2_tile_pmax = {}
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

        obs = adata.obs.loc[ps.index[m]]
        mpp = np.sqrt(obs.area_um2 / obs.polygon_area_px).to_numpy(float)
        xy = obs[['x_centroid', 'y_centroid']].to_numpy(float) * mpp[:, None]
        _, tiles = np.unique(np.floor(xy / 500).astype(int), axis=0, return_inverse=True)
        s2_tile_rho[sec], s2_tile_pmax[sec] = _tile_screen(ps.loc[m, 't'].to_numpy(), X_dense[m], cov, tiles)

        mb = m & ps['t_blind'].notna().to_numpy()
        cov_b = np.column_stack([ps.loc[mb, 'log_lib'].to_numpy(), _poly_design(ps.loc[mb, 'depth'].to_numpy(), deg=3)])
        tb_res = _residualize(ps.loc[mb, 't_blind'].to_numpy()[:, None], cov_b).ravel()
        Yb_res = _residualize(X_dense[mb], cov_b)
        s2_blind_rho[sec] = _rank_matrix(Yb_res).T @ _rank_matrix(tb_res[:, None]).ravel()

    grad_df = pd.DataFrame({'gene': keep_genes})
    for sec in ALL_SEC:
        grad_df[f'rho_{sec}'] = s2_rho[sec]
        grad_df[f'perm_p_{sec}'] = s2_perm_p[sec]
        grad_df[f'tile_rho_{sec}'] = s2_tile_rho[sec]
        grad_df[f'tile_max_p_{sec}'] = s2_tile_pmax[sec]
        grad_df[f'blind_rho_{sec}'] = s2_blind_rho[sec]

    grad_df['rho_aki_mean'] = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_IR2A4'])
    grad_df['rho_ctrl_mean'] = 0.5 * (grad_df['rho_Ctrl1A2'] + grad_df['rho_Ctrl1A4'])
    grad_df['delta_rho'] = grad_df['rho_aki_mean'] - grad_df['rho_ctrl_mean']

    # Mixed-pair swap calibration: |delta_rho| vs max |delta_rho_mixed|
    mixed_1 = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_Ctrl1A4']) - 0.5 * (grad_df['rho_IR2A4'] + grad_df['rho_Ctrl1A2'])
    mixed_2 = 0.5 * (grad_df['rho_IR2A2'] + grad_df['rho_Ctrl1A2']) - 0.5 * (grad_df['rho_IR2A4'] + grad_df['rho_Ctrl1A4'])
    grad_df['max_mixed_abs_delta'] = np.maximum(np.abs(mixed_1), np.abs(mixed_2))

    # A descriptive screen, using conditional tubule permutations as a reference.
    grad_df['aki_only_s2_gradient'] = _gradient_calls(s2_rho, s2_perm_p, AKI, CTRL)
    null_calls = _mixed_counts(s2_rho, s2_perm_p)
    grad_df['tile_screen_call'] = _gradient_calls(s2_tile_rho, s2_tile_pmax, AKI, CTRL)
    tile_null_calls = _mixed_counts(s2_tile_rho, s2_tile_pmax)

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
    infl_score = _prog_score(INFL_GENES)
    regen_score = _prog_score(REGEN_GENES)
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

    # --- Build 4-panel Nature Methods biological row (Fig. 4e-h, 183 mm x 58 mm) ---
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'font.size': 6.0,
        'pdf.fonttype': 42,
        'svg.fonttype': 'none',
        'axes.linewidth': 0.6,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
    })

    # Precompute 31-gene S2 heatmap (Control vs AKI, depth + library residualized)
    sig_genes = grad_df[grad_df['aki_only_s2_gradient']].sort_values('rho_aki_mean', ascending=False)['gene'].tolist()
    n_bins = 8
    qs_hm = np.linspace(0.0, 1.0, n_bins + 1)
    ctrl_hm = np.zeros((len(sig_genes), n_bins))
    aki_hm = np.zeros((len(sig_genes), n_bins))
    for gi, g in enumerate(sig_genes):
        y_all = _get_gene(g)
        for group, target in [(CTRL, ctrl_hm), (AKI, aki_hm)]:
            mats = []
            for sec in group:
                m = ((ps['sample'] == sec) & (ps['segment_class'] == 'PT-S2')).to_numpy()
                cov = np.column_stack([ps.loc[m, 'log_lib'].to_numpy(), _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3)])
                t_s = ps.loc[m, 't'].to_numpy()
                y_r = _residualize(y_all[m, None], cov).ravel()
                edges = np.quantile(t_s, qs_hm)
                mats.append([float(np.mean(y_r[(t_s >= edges[k]) & (t_s <= edges[k + 1] if k == n_bins - 1 else t_s < edges[k + 1])])) for k in range(n_bins)])
            target[gi] = np.mean(mats, axis=0)
    joint_sd = np.std(np.hstack([ctrl_hm, aki_hm]), axis=1, keepdims=True) + 1e-6
    ctrl_z, aki_z = ctrl_hm / joint_sd, aki_hm / joint_sd

    # Precompute raw vs COAST-adjusted 2D spatial Moran's I (k=6 neighbors) for focal vs 1D-axial genes
    moran_genes = ['Spp1', 'Fgg', 'Fga', 'Havcr1', 'Krt20', 'Mki67']
    moran_raw, moran_adj = {g: [] for g in moran_genes}, {g: [] for g in moran_genes}
    for sec in AKI:
        m = (ps['sample'] == sec).to_numpy()
        xy_sec = adata.obs.loc[ps.index[m], ['x_centroid', 'y_centroid']].to_numpy(float)
        _, nbrs = cKDTree(xy_sec).query(xy_sec, k=7)
        nbrs = nbrs[:, 1:]
        n_s = int(m.sum())
        W = sparse.csr_matrix((np.full(n_s * 6, 1.0 / 6.0), (np.repeat(np.arange(n_s), 6), nbrs.ravel())), shape=(n_s, n_s))
        t_s = ps.loc[m, 't'].to_numpy()
        segs = pd.get_dummies(ps.loc[m, 'segment_class'], drop_first=True).to_numpy(float)
        D_m = np.column_stack([np.ones(n_s), t_s, t_s**2, t_s**3, t_s**4, t_s**5, ps.loc[m, 'log_lib'].to_numpy(), segs])
        for g in moran_genes:
            y = _get_gene(g)[m]
            yr = y - y.mean()
            moran_raw[g].append(float((yr @ (W @ yr)) / max(float(yr @ yr), 1e-12)))
            ya = y - D_m @ np.linalg.lstsq(D_m, y, rcond=None)[0]
            ya -= ya.mean()
            moran_adj[g].append(float((ya @ (W @ ya)) / max(float(ya @ ya), 1e-12)))

    fig, axes = plt.subplots(1, 4, figsize=(183 / 25.4, 58 / 25.4), gridspec_kw={'width_ratios': [1.0, 1.2, 1.0, 1.05], 'wspace': 0.42})

    # Panel e: Axial staging of 7 AKI programmes
    ax = axes[0]
    y_pos = np.arange(len(peaks_df))
    ax.axvspan(b12, b23, color='#F1F1F1', zorder=0)
    for i, r in peaks_df.iterrows():
        c = r['color']
        ax.plot([r['ci_lo_IR2A2'], r['ci_hi_IR2A2']], [i - 0.14, i - 0.14], color=c, lw=1.1, alpha=0.85)
        ax.scatter(r['peak_IR2A2'], i - 0.14, color=c, s=13, marker='o', zorder=3)
        ax.plot([r['ci_lo_IR2A4'], r['ci_hi_IR2A4']], [i + 0.14, i + 0.14], color=c, lw=1.1, alpha=0.55)
        ax.scatter(r['peak_IR2A4'], i + 0.14, color=c, s=13, marker='s', facecolors='white', edgecolors=c, lw=0.8, zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(peaks_df['programme'], fontsize=5.3)
    ax.invert_yaxis()
    ax.set_xlim(0.20, 1.02)
    ax.set_xticks([0.25, 0.50, 0.75, 1.0])
    ax.set_xlabel('COAST PT position', fontsize=5.8)
    ax.set_title('Axial AKI staging', fontsize=6.4, fontweight='bold', pad=4)
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.34, 1.08, 'e', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel f: Individual opposing genes inside PT-S2, aligned 1-to-1 with panels e & h (controls scaled by AKI SD so flat at 0)
    ax = axes[1]
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':')
    indiv_rising = [('Havcr1', '#B03A2E', '-'), ('Krt20', '#E67E22', '-'), ('Anxa3', '#C0392B', '--')]
    indiv_falling = [('Fgg', '#1B4F72', '-'), ('Fga', '#2E86C1', '--'), ('Spp1', '#3B8EA5', '-')]
    for glist in (indiv_rising, indiv_falling):
        for g, col, ls in glist:
            y_g = _get_gene(g)
            # Compute AKI SD as common scale so flat controls stay on the exact same units
            aki_res_list, a_xs, a_ys = [], [], []
            for sec in AKI:
                m = ((ps['sample'] == sec) & (ps['segment_class'] == 'PT-S2')).to_numpy()
                cov = np.column_stack([ps.loc[m, 'log_lib'].to_numpy(), _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3)])
                t_s = ps.loc[m, 't'].to_numpy()
                yr = _residualize(y_g[m, None], cov).ravel()
                aki_res_list.append(yr)
                edges = np.quantile(t_s, qs_hm)
                a_xs.append([np.median(t_s[(t_s >= edges[k]) & (t_s <= edges[k + 1] if k == n_bins - 1 else t_s < edges[k + 1])]) for k in range(n_bins)])
                a_ys.append([np.mean(yr[(t_s >= edges[k]) & (t_s <= edges[k + 1] if k == n_bins - 1 else t_s < edges[k + 1])]) for k in range(n_bins)])
            common_sd = float(np.std(np.concatenate(aki_res_list))) + 1e-6

            c_xs, c_ys = [], []
            for sec in CTRL:
                m = ((ps['sample'] == sec) & (ps['segment_class'] == 'PT-S2')).to_numpy()
                cov = np.column_stack([ps.loc[m, 'log_lib'].to_numpy(), _poly_design(ps.loc[m, 'depth'].to_numpy(), deg=3)])
                t_s = ps.loc[m, 't'].to_numpy()
                yr = _residualize(y_g[m, None], cov).ravel() / common_sd
                edges = np.quantile(t_s, qs_hm)
                c_xs.append([np.median(t_s[(t_s >= edges[k]) & (t_s <= edges[k + 1] if k == n_bins - 1 else t_s < edges[k + 1])]) for k in range(n_bins)])
                c_ys.append([np.mean(yr[(t_s >= edges[k]) & (t_s <= edges[k + 1] if k == n_bins - 1 else t_s < edges[k + 1])]) for k in range(n_bins)])
            ax.plot(np.mean(c_xs, 0), np.mean(c_ys, 0), color='#BDBDBD', lw=0.65, alpha=0.75, zorder=1)
            ax.plot(np.mean(a_xs, 0), np.mean(a_ys, 0) / common_sd, color=col, lw=1.2, ls=ls, zorder=3)
    ax.set_ylim(-1.50, 1.00)
    ax.set_xlabel('COAST pos. in PT-S2', fontsize=5.8)
    ax.set_ylabel('Std. S2 residual (AKI SD)', fontsize=5.6)
    ax.set_title('Opposing genes inside S2', fontsize=6.4, fontweight='bold', pad=4)
    # Grouped programme legend in clean lower band + Control S2 swatch in clean upper-center band
    from matplotlib.lines import Line2D
    blank = Line2D([], [], color='none', lw=0)
    prog_handles = [
        blank,
        Line2D([], [], color='#B03A2E', lw=1.2, ls='-'),
        Line2D([], [], color='#E67E22', lw=1.2, ls='-'),
        Line2D([], [], color='#C0392B', lw=1.2, ls='--'),
        blank,
        Line2D([], [], color='#1B4F72', lw=1.2, ls='-'),
        Line2D([], [], color='#2E86C1', lw=1.2, ls='--'),
        Line2D([], [], color='#3B8EA5', lw=1.2, ls='-'),
    ]
    prog_labels = [
        'KIM-1 / Dediff.', r'$\it{Havcr1}$', r'$\it{Krt20}$', r'$\it{Anxa3}$',
        'Fibrinogen / Spp1', r'$\it{Fgg}$', r'$\it{Fga}$', r'$\it{Spp1}$',
    ]
    leg_prog = ax.legend(
        prog_handles, prog_labels, frameon=False, fontsize=4.3, ncol=2,
        loc='lower center', bbox_to_anchor=(0.55, -0.02),
        handlelength=1.3, handletextpad=0.4, columnspacing=0.8, labelspacing=0.18,
    )
    for txt in (leg_prog.get_texts()[0], leg_prog.get_texts()[4]):
        txt.set_fontweight('bold')
    leg_prog.get_texts()[0].set_color('#922B21')
    leg_prog.get_texts()[4].set_color('#1B4F72')
    ax.add_artist(leg_prog)
    ctrl_handle = Line2D([], [], color='#BDBDBD', lw=0.9)
    ax.legend(
        [ctrl_handle], ['Control S2 (same 6 genes)'], frameon=False, fontsize=4.3,
        loc='upper center', bbox_to_anchor=(0.56, 1.02), handlelength=1.3, handletextpad=0.4,
    )
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.24, 1.08, 'f', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel g: All 31 audited AKI-only S2 genes heatmap (Control S2 vs AKI S2)
    ax = axes[2]
    hm = np.hstack([ctrl_z, np.full((len(sig_genes), 1), np.nan), aki_z])
    ax.imshow(hm, aspect='auto', cmap='RdBu_r', vmin=-2.2, vmax=2.2, interpolation='nearest')
    ax.axvline(n_bins, color='white', lw=2.0)
    ax.set_xticks([3.5, n_bins + 1 + 3.5])
    ax.set_xticklabels(['Ctrl S2', 'AKI S2'], fontsize=5.5)
    key_labels = ['Havcr1', 'Anxa3', 'Krt20', 'Rrm2', 'Igfbp7', 'Slc13a1', 'Fgg']
    yt, ytl = [], []
    for idx_g, g in enumerate(sig_genes):
        if g in key_labels:
            yt.append(idx_g)
            ytl.append(g)
    ax.set_yticks(yt)
    ax.set_yticklabels(ytl, fontsize=4.9, style='italic')
    ax.set_title(f'{len(sig_genes)} AKI-only S2 genes', fontsize=6.4, fontweight='bold', pad=4)
    ax.text(-0.30, 1.08, 'g', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    # Panel h: Raw vs COAST-adjusted 2D spatial Moran's I (focal 2D niches vs 1D axial genes)
    ax = axes[3]
    yp = np.arange(len(moran_genes))
    for i, g in enumerate(moran_genes):
        rm = float(np.mean(moran_raw[g]))
        ra = float(np.mean(moran_adj[g]))
        ax.plot([rm, ra], [i, i], color='#BBBBBB', lw=1.0, zorder=1)
        ax.scatter(moran_raw[g], [i, i], color='#888888', s=14, marker='o', zorder=3, label='Raw 2D' if i == 0 else None)
        col = '#2C6FAC' if i < 3 else '#C0392B'
        lbl = 'COAST-adj (2D niche)' if i == 0 else ('COAST-adj (1D axial)' if i == 3 else None)
        ax.scatter(moran_adj[g], [i, i], color=col, s=16, marker='s', zorder=4, label=lbl)
    ax.set_yticks(yp)
    ax.set_yticklabels(moran_genes, fontsize=5.3, style='italic')
    ax.invert_yaxis()
    ax.set_xlim(-0.02, 0.46)
    ax.set_xlabel("2D spatial Moran's I", fontsize=5.8)
    ax.set_title('2D niches vs 1D axial', fontsize=6.4, fontweight='bold', pad=4)
    ax.legend(frameon=False, fontsize=4.3, loc='lower right', handletextpad=0.3, labelspacing=0.22)
    ax.spines[['top', 'right']].set_visible(False)
    ax.text(-0.26, 1.08, 'h', transform=ax.transAxes, fontsize=8.5, fontweight='bold')

    fig.subplots_adjust(left=0.105, right=0.985, top=0.86, bottom=0.20)
    if args.audit_alignment:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig, json_out=out_dir / 'fig5_aki_last_row.alignment.json', strict=True)
    fig.savefig(out_dir / 'fig5_aki_last_row.pdf', dpi=300)
    fig.savefig(out_dir / 'fig5_aki_last_row.svg', dpi=300)
    fig.savefig(out_dir / 'fig5_aki_last_row.png', dpi=300)
    plt.close(fig)

    # --- Companion Extended Data validation figure (held-out S2 prediction + genome-wide scatter) ---
    sig_pos = grad_df['aki_only_s2_gradient'] & (grad_df['rho_aki_mean'] > 0)
    sig_neg = grad_df['aki_only_s2_gradient'] & (grad_df['rho_aki_mean'] < 0)
    fig_v, axes_v = plt.subplots(1, 2, figsize=(110 / 25.4, 58 / 25.4), gridspec_kw={'wspace': 0.38})
    ax = axes_v[0]
    ax.axhline(0.0, color='#888888', lw=0.6, ls=':')
    select = matched[(matched['segment'] == 'PT-S2') & (matched['subset'] == 'interior_agree')]
    for j, (target, color) in enumerate([('Fibrinogen', '#2C6FAC'), ('KIM1/dediff', '#C0392B')]):
        for i, axis in enumerate(['reference', 'withheld']):
            v = select[(select['target'] == target) & (select['axis'] == axis)].set_index('sample')
            for sec, dx, marker in zip(ALL_SEC, [-.18, -.06, .06, .18], ['o', 's', 'o', 's']):
                ax.scatter(2 * j + i + dx, 100 * v.loc[sec, 'heldout_sse_gain'], s=14, marker=marker,
                           color=color if sec in AKI else '#AAAAAA', linewidths=0.6, zorder=3)
    ax.set_xlim(-.45, 3.45)
    ax.set_xticks(range(4), ['Ref.', 'Withheld', 'Ref.', 'Withheld'], fontsize=5)
    ax.set_ylabel('Held-out error reduction (%)', fontsize=5.8)
    ax.set_title('Interior S2 prediction', fontsize=6.5, fontweight='bold', pad=4)
    ax.text(.5, -.16, 'Fibrinogen', color='#2C6FAC', ha='center', transform=ax.get_xaxis_transform(), fontsize=5)
    ax.text(2.5, -.16, 'KIM-1/Dediff', color='#C0392B', ha='center', transform=ax.get_xaxis_transform(), fontsize=5)
    ax.spines[['top', 'right']].set_visible(False)

    ax = axes_v[1]
    ax.axhline(0, color='#CCCCCC', lw=0.5, zorder=0)
    ax.axvline(0, color='#CCCCCC', lw=0.5, zorder=0)
    bg = ~grad_df['aki_only_s2_gradient']
    ax.scatter(grad_df.loc[bg, 'rho_ctrl_mean'], grad_df.loc[bg, 'rho_aki_mean'], s=2.0, color='#CCCCCC', alpha=0.45, lw=0, rasterized=True)
    ax.scatter(grad_df.loc[sig_pos, 'rho_ctrl_mean'], grad_df.loc[sig_pos, 'rho_aki_mean'], s=5, color='#C0392B', alpha=0.8, lw=0, rasterized=True)
    ax.scatter(grad_df.loc[sig_neg, 'rho_ctrl_mean'], grad_df.loc[sig_neg, 'rho_aki_mean'], s=5, color='#2C6FAC', alpha=0.8, lw=0, rasterized=True)
    ax.set_xlim(-0.64, 0.54)
    ax.set_ylim(-0.58, 0.60)
    ax.set_xlabel('Ctrl within-S2 ρ', fontsize=5.8)
    ax.set_ylabel('AKI within-S2 ρ', fontsize=5.8)
    ax.set_title(f"S2 genes: {int(grad_df['aki_only_s2_gradient'].sum())} / {max(null_calls)} mixed", fontsize=6.2, fontweight='bold', pad=4)
    ax.spines[['top', 'right']].set_visible(False)
    fig_v.subplots_adjust(left=0.12, right=0.97, top=0.86, bottom=0.20)
    fig_v.savefig(out_dir / 'fig5_aki_last_row_validation.pdf', dpi=300)
    fig_v.savefig(out_dir / 'fig5_aki_last_row_validation.png', dpi=300)
    plt.close(fig_v)

    summary = {
        'axis': 'control PT quantile',
        'control_boundaries': [b12, b23],
        'n_pt_tubules': {sec: int((ps['sample'] == sec).sum()) for sec in ALL_SEC},
        'n_screened_genes': int(len(keep_genes)),
        'n_aki_only_s2_gradients': int(grad_df['aki_only_s2_gradient'].sum()),
        'n_aki_only_s2_positive': int(sig_pos.sum()),
        'n_aki_only_s2_negative': int(sig_neg.sum()),
        'mixed_pair_swap_null_calls': null_calls,
        'n_tile_screen_calls': int(grad_df['tile_screen_call'].sum()),
        'tile_mixed_pair_swap_calls': tile_null_calls,
        'blind_coverage': {s: {'n_reference_pt': int((ps['sample'] == s).sum()),
                                'n_available': int(((ps['sample'] == s) & ps['t_blind'].notna()).sum()),
                                'n_same_label': int(((ps['sample'] == s) & (ps['segment_class'].astype(str) == ps['blind_label'].astype(str))).sum())}
                             for s in ALL_SEC},
        'programme_s2_partial_rho': prog_s2_stats,
        'programme_s2_binned_residuals': s2_curves,
        'bifurcation_window_r_by_decile': {'centers': bif_centers.tolist(), **bif_curves},
        'programme_peaks': peaks_df.to_dict(orient='records'),
        'highlight_genes': grad_df[grad_df['gene'].isin(HIGHLIGHT_GENES)][
            ['gene', 'rho_Ctrl1A2', 'rho_Ctrl1A4', 'rho_IR2A2', 'rho_IR2A4']
            + ['blind_rho_IR2A2', 'blind_rho_IR2A4']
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
