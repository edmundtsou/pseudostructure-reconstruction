"""Semi-synthetic Visium HD repeating-tubule ground-truth benchmark for Fig. 2.

Simulates 2D tissue sections cutting repeating 3D tubules at random unknown axial positions
t* in [0, 1] with realistic Visium HD negative-binomial count sparsity, batch offsets,
partial cortical coverage, and planted continuous biological features (boundary peaks,
isoform switch shifts, and intra-segment ramps). Benchmarks:
  1. COAST (cross-section aggregation + Harmony + elastic principal curve + NB-GAM)
  2. Single-cell ordering (same pipeline on single cells drawn from the same cross-sections)
  3. Discrete 3-segment clustering (S1 / S2 / S3 means)
  4. 2D spatial coordinate proxy (noisy cortical depth in a convoluted labyrinth)

Writes CSV/JSON summaries under <results-root>/paper_figures/fig2_benchmark/.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.stats import spearmanr
from sklearn.metrics import mean_squared_error

REPO = Path(__file__).resolve().parents[2]


def _nb_counts(mu: np.ndarray, alpha: float, rng: np.random.Generator) -> np.ndarray:
    """Sample Negative Binomial counts with mean mu and dispersion alpha (var = mu + alpha * mu^2)."""
    r = 1.0 / max(alpha, 1e-6)
    p = r / (r + np.maximum(mu, 1e-8))
    return rng.negative_binomial(r, p)


def simulate_tubule_cohort(
    seed: int = 0,
    n_tubules_per_section: int = 350,
    cells_per_tubule: int = 8,
    depth_scale: float = 1.0,
    alpha: float = 0.25,
) -> dict:
    """Generate a 4-section semi-synthetic cohort with known ground-truth position t*."""
    rng = np.random.default_rng(seed)
    sections = [
        ('Ref1', 'Ref', 0.0, 1.0, 0.0),
        ('Ref2', 'Ref', 0.0, 1.0, 0.25),
        ('Partial', 'Partial', 0.0, 0.72, -0.20),
        ('Perturbed', 'Perturbed', 0.0, 1.0, 0.15),
    ]
    n_genes = 600
    gene_names = np.array([f'G{i:03d}' for i in range(n_genes)])
    # Gene groups:
    # 0..39: smooth monotonic/graded backbone genes (20 early->late, 20 late->early)
    # 40..59: boundary-peak genes peaking at t* = 0.65 (sigma = 0.08)
    # 60..79: switch-shift genes (switch at 0.35 in Ref, 0.60 in Perturbed)
    # 80..99: intra-S2/S3 ramp genes (flat in Ref, ramping 0.45->0.80 in Perturbed)
    # 100..599: flat noise genes
    base_expr = rng.uniform(-2.0, 0.8, size=n_genes)
    switch_centers = rng.uniform(0.18, 0.82, size=40)
    batch_gene_shift = rng.normal(0.0, 0.22, size=(len(sections), n_genes))

    def log_rate_matrix(t: np.ndarray, cond: str, sec_idx: int) -> np.ndarray:
        n = len(t)
        eta = np.broadcast_to(base_expr + batch_gene_shift[sec_idx], (n, n_genes)).copy()
        # 0..19 rising, 20..39 falling
        for j in range(20):
            eta[:, j] += 2.2 / (1.0 + np.exp(-(t - switch_centers[j]) / 0.08))
        for j in range(20, 40):
            eta[:, j] += 2.2 / (1.0 + np.exp((t - switch_centers[j]) / 0.08))
        # 40..59 boundary-peak at 0.65 (hidden by S2/S3 means)
        peak_prof = np.exp(-0.5 * ((t - 0.65) / 0.075) ** 2)
        eta[:, 40:60] += 1.9 * peak_prof[:, None]
        # 60..79 switch-shift (0.35 in Ref/Partial, 0.60 in Perturbed)
        sw = 0.60 if cond == 'Perturbed' else 0.35
        eta[:, 60:80] += 2.1 / (1.0 + np.exp((t - sw) / 0.06))[:, None]
        # 80..99 intra-segment ramp in Perturbed (0.45 -> 0.80)
        if cond == 'Perturbed':
            ramp = np.clip((t - 0.45) / 0.35, 0.0, 1.0)
            eta[:, 80:100] += 1.6 * ramp[:, None]
        return eta

    tub_counts, tub_obs = [], []
    cell_counts, cell_obs = [], []
    for s_idx, (sec, cond, lo, hi, _) in enumerate(sections):
        t_true = rng.uniform(lo, hi, size=n_tubules_per_section)
        # Simulated 2D cortical depth: convoluted labyrinth adds strong non-axial jitter
        depth_2d = np.clip(0.35 * t_true + rng.normal(0.0, 0.28, size=n_tubules_per_section), 0.0, 1.0)
        if cond == 'Partial':
            # Cortex-only cut without capsule/medulla: 2D spatial proxy is uninformative
            depth_2d = rng.uniform(0.0, 1.0, size=n_tubules_per_section)
        eta_tub = log_rate_matrix(t_true, cond, s_idx)
        # Simulate cells inside each tubule, then aggregate to form the cross-section
        lib_cell = rng.lognormal(np.log(240.0 * depth_scale), 0.35, size=(n_tubules_per_section, cells_per_tubule))
        probs_tub = np.exp(eta_tub - eta_tub.max(axis=1, keepdims=True))
        probs_tub /= probs_tub.sum(axis=1, keepdims=True)
        # Cell-level transcriptional noise (cell state / burstiness independent of position)
        sec_cell_counts = np.zeros((n_tubules_per_section * cells_per_tubule, n_genes), dtype=np.int32)
        sec_tub_counts = np.zeros((n_tubules_per_section, n_genes), dtype=np.int32)
        for i in range(n_tubules_per_section):
            cell_noise = np.exp(rng.normal(0.0, 0.65, size=(cells_per_tubule, n_genes)))
            p_c = probs_tub[i][None, :] * cell_noise
            p_c /= p_c.sum(axis=1, keepdims=True)
            mu_c = lib_cell[i][:, None] * p_c
            c_mat = _nb_counts(mu_c, alpha=alpha * 2.5, rng=rng)
            sec_cell_counts[i * cells_per_tubule:(i + 1) * cells_per_tubule] = c_mat
            sec_tub_counts[i] = c_mat.sum(axis=0)
        seg_true = np.where(t_true < 1 / 3, 'S1', np.where(t_true < 2 / 3, 'S2', 'S3'))
        tub_ids = [f'{sec}_T{i:04d}' for i in range(n_tubules_per_section)]
        tub_counts.append(sec_tub_counts)
        tub_obs.append(pd.DataFrame({
            'sample': sec, 'condition': cond, 't_true': t_true,
            'seg_true': seg_true, 'depth_2d': depth_2d,
        }, index=tub_ids))
        cell_counts.append(sec_cell_counts)
        cell_obs.append(pd.DataFrame({
            'sample': sec, 'condition': cond,
            'tubule_id': np.repeat(tub_ids, cells_per_tubule),
            't_true': np.repeat(t_true, cells_per_tubule),
            'seg_true': np.repeat(seg_true, cells_per_tubule),
        }, index=[f'{sec}_C{k:05d}' for k in range(n_tubules_per_section * cells_per_tubule)]))

    adata_tub = ad.AnnData(
        X=np.vstack(tub_counts).astype(np.float32),
        obs=pd.concat(tub_obs),
        var=pd.DataFrame(index=gene_names),
    )
    adata_cell = ad.AnnData(
        X=np.vstack(cell_counts).astype(np.float32),
        obs=pd.concat(cell_obs),
        var=pd.DataFrame(index=gene_names),
    )
    return {
        'tubules': adata_tub,
        'cells': adata_cell,
        'early_markers': list(gene_names[20:26]),
        'late_markers': list(gene_names[0:6]),
        'peak_genes': list(gene_names[40:60]),
        'switch_genes': list(gene_names[60:80]),
        'ramp_genes': list(gene_names[80:100]),
        'null_genes': list(gene_names[100:160]),
    }


def run_coast_ordering(adata: ad.AnnData, early_markers: list[str], late_markers: list[str], seed: int = 0) -> np.ndarray:
    """Run COAST normalization, Harmony integration, and elastic principal curve."""
    import coast

    a = adata.copy()
    coast.pp.normalize(a)
    coast.pp.integrate(a, batch_key='sample', n_pcs=15, random_state=seed)
    coast.tl.pseudostructure(a, early_genes=early_markers, late_genes=late_markers, n_nodes=25, seed=seed)
    return a.obs['pseudostructure'].to_numpy(float)


def _smooth_curve_and_switch(t: np.ndarray, y: np.ndarray, grid: np.ndarray) -> tuple[np.ndarray, float]:
    """Fit a regularized cubic B-spline curve and locate its half-max switch position."""
    knots = np.quantile(t, np.linspace(0, 1, 7))
    knots[0], knots[-1] = min(t.min(), grid.min()) - 1e-6, max(t.max(), grid.max()) + 1e-6
    t_aug = np.concatenate([np.repeat(knots[0], 3), knots, np.repeat(knots[-1], 3)])
    B = BSpline.design_matrix(t, t_aug, 3).toarray()
    Bg = BSpline.design_matrix(grid, t_aug, 3).toarray()
    D2 = np.diff(np.eye(B.shape[1]), n=2, axis=0)
    coef = np.linalg.solve(B.T @ B + 1.5 * (D2.T @ D2), B.T @ y)
    pred = Bg @ coef
    rng_p = np.ptp(pred)
    if rng_p < 1e-6:
        return pred, np.nan
    s = (pred - pred.min()) / rng_p
    # Falling switch (first crossing below 0.5)
    idx = np.argmax(s <= 0.5)
    return pred, float(grid[idx])


def evaluate_benchmark(seeds=(0, 1, 2), depths=(0.25, 0.5, 1.0)) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Run the full simulation grid and return coordinate and downstream task metrics."""
    coord_rows = []
    task_rows = []
    grid = np.linspace(0.05, 0.95, 91)

    for depth in depths:
        for seed in seeds:
            sim = simulate_tubule_cohort(seed=seed, depth_scale=depth)
            tub, cells = sim['tubules'], sim['cells']
            t_coast = run_coast_ordering(tub, sim['early_markers'], sim['late_markers'], seed=seed)
            t_cells = run_coast_ordering(cells, sim['early_markers'], sim['late_markers'], seed=seed)
            tub.obs['t_coast'] = t_coast
            cells.obs['t_cell'] = t_cells

            # Within-tubule dispersion of single cells sharing one exact true position t*
            cell_iqr = cells.obs.groupby('tubule_id')['t_cell'].apply(
                lambda s: float(np.percentile(s, 75) - np.percentile(s, 25))
            ).median()

            for sec, g in tub.obs.groupby('sample'):
                t_true = g['t_true'].to_numpy(float)
                c_sub = cells.obs[cells.obs['sample'] == sec]
                for method, pred, truth in [
                    ('COAST (cross-sections)', g['t_coast'].to_numpy(float), t_true),
                    ('Single cells', c_sub['t_cell'].to_numpy(float), c_sub['t_true'].to_numpy(float)),
                    ('2D spatial depth', g['depth_2d'].to_numpy(float), t_true),
                ]:
                    rho = float(abs(spearmanr(pred, truth).statistic))
                    # Rank-aligned RMSE on [0, 1]
                    pr = (pred - pred.min()) / max(np.ptp(pred), 1e-8)
                    tr = (truth - truth.min()) / max(np.ptp(truth), 1e-8)
                    if spearmanr(pr, tr).statistic < 0:
                        pr = 1.0 - pr
                    rmse = float(np.sqrt(mean_squared_error(tr, pr)))
                    coord_rows.append({
                        'depth_scale': depth, 'seed': seed, 'sample': sec,
                        'method': method, 'spearman_rho': rho, 'rmse': rmse,
                        'within_tubule_iqr': 0.0 if method != 'Single cells' else float(cell_iqr),
                    })

            # Downstream task evaluation at each depth/seed (on Ref1 + Perturbed), using reference quantile axis
            X_log = np.log2(tub.X / np.maximum(tub.X.sum(1, keepdims=True), 1.0) * 1e4 + 0.5)
            ref_mask = (tub.obs['sample'] == 'Ref1').to_numpy()
            pert_mask = (tub.obs['sample'] == 'Perturbed').to_numpy()
            t_all = tub.obs['t_coast'].to_numpy(float)
            if spearmanr(t_all[ref_mask], tub.obs.loc[ref_mask, 't_true'].to_numpy(float)).statistic < 0:
                t_all = 1.0 - t_all
            # Map onto Ref1 quantile scale [0, 1] (matching fig4_screen.quantile_axis)
            t_ref_raw = np.sort(t_all[ref_mask])
            t_ref = np.interp(t_all[ref_mask], t_ref_raw, (np.arange(len(t_ref_raw)) + 0.5) / len(t_ref_raw))
            t_pert = np.interp(t_all[pert_mask], t_ref_raw, (np.arange(len(t_ref_raw)) + 0.5) / len(t_ref_raw))

            # 1) Switch-shift error on switch_genes (true shift = 0.25)
            sw_errs_coast, sw_errs_seg = [], []
            for j in range(60, 80):
                _, s_ref = _smooth_curve_and_switch(t_ref, X_log[ref_mask, j], grid)
                _, s_pert = _smooth_curve_and_switch(t_pert, X_log[pert_mask, j], grid)
                sw_errs_coast.append(abs((s_pert - s_ref) - 0.25))
                # Discrete 3-segment midpoint estimate can only place switches at 1/3 or 2/3
                m_ref = [X_log[ref_mask & (tub.obs['seg_true'].to_numpy() == s), j].mean() for s in ('S1', 'S2', 'S3')]
                m_pert = [X_log[pert_mask & (tub.obs['seg_true'].to_numpy() == s), j].mean() for s in ('S1', 'S2', 'S3')]
                seg_s_ref = 1 / 3 if m_ref[1] < 0.5 * (m_ref[0] + m_ref[2]) else 2 / 3
                seg_s_pert = 1 / 3 if m_pert[1] < 0.5 * (m_pert[0] + m_pert[2]) else 2 / 3
                sw_errs_seg.append(abs((seg_s_pert - seg_s_ref) - 0.25))

            # 2) Boundary-peak recovery (genes 40..59 vs null 100..159)
            coast_peak_scores, seg_peak_scores = [], []
            for j in list(range(40, 60)) + list(range(100, 160)):
                pred, _ = _smooth_curve_and_switch(t_ref, X_log[ref_mask, j], grid)
                # Interior peak score: max in [0.40, 0.85] minus max of flanks
                mid = pred[(grid >= 0.40) & (grid <= 0.85)].max()
                flank = max(pred[grid <= 0.25].mean(), pred[grid >= 0.88].mean())
                coast_peak_scores.append(mid - flank)
                # Discrete segment mean cannot see a peak straddling S2/S3 boundary
                s1m = X_log[ref_mask & (tub.obs['seg_true'].to_numpy() == 'S1'), j].mean()
                s2m = X_log[ref_mask & (tub.obs['seg_true'].to_numpy() == 'S2'), j].mean()
                s3m = X_log[ref_mask & (tub.obs['seg_true'].to_numpy() == 'S3'), j].mean()
                seg_peak_scores.append(s2m - max(s1m, s3m))
            coast_peak_scores = np.array(coast_peak_scores)
            seg_peak_scores = np.array(seg_peak_scores)
            thr_c = np.percentile(coast_peak_scores[20:], 95)
            thr_s = np.percentile(seg_peak_scores[20:], 95)

            task_rows.append({
                'depth_scale': depth, 'seed': seed,
                'switch_mae_coast': float(np.nanmean(sw_errs_coast)),
                'switch_mae_discrete': float(np.nanmean(sw_errs_seg)),
                'peak_sensitivity_coast': float((coast_peak_scores[:20] > thr_c).mean()),
                'peak_sensitivity_discrete': float((seg_peak_scores[:20] > thr_s).mean()),
                'within_tubule_cell_iqr': float(cell_iqr),
            })

    coord_df = pd.DataFrame(coord_rows)
    task_df = pd.DataFrame(task_rows)
    summary = {
        'full_depth_coord_median': coord_df[coord_df['depth_scale'] == 1.0].groupby('method')[['spearman_rho', 'rmse']].median().round(4).to_dict(),
        'partial_section_median': coord_df[(coord_df['depth_scale'] == 1.0) & (coord_df['sample'] == 'Partial')].groupby('method')[['spearman_rho', 'rmse']].median().round(4).to_dict(),
        'full_depth_tasks_mean': task_df[task_df['depth_scale'] == 1.0].drop(columns=['depth_scale', 'seed']).mean().round(4).to_dict(),
    }
    return coord_df, task_df, summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    out = Path(args.results_root) / 'paper_figures' / 'fig2_benchmark'
    out.mkdir(parents=True, exist_ok=True)
    coord_df, task_df, summary = evaluate_benchmark()
    coord_df.to_csv(out / 'simulation_coordinates.csv', index=False)
    task_df.to_csv(out / 'simulation_tasks.csv', index=False)
    (out / 'simulation_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
