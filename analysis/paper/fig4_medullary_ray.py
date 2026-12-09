"""1D-to-2D medullary-ray proximity analysis for Mouse vs Human PT (Fig. 4f & Extended Data Fig. 7).

Projects COAST's expression-derived PT pseudostructure coordinate (xq, pooled-mouse PT quantile)
back onto the 2D histology centroids of all four sections (Ctrl1A2, Ctrl1A4, HUK1_COR1, HUK1_MED1)
and computes each PT cross-section's physical distance to the nearest medullary-ray/straight-segment
tubule (AL/TAL or CD/CCD). Estimates the drop position (where running median distance stays below
halfway between cortical-labyrinth plateau and medullary-ray floor) with 200 tubule bootstraps.

Writes CSV/JSON outputs under <results-root>/paper_figures/fig5/medullary_ray/.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_screen as fs  # noqa: E402

SECTIONS = ('Ctrl1A2', 'Ctrl1A4', 'HUK1_COR1', 'HUK1_MED1')
MOUSE = ('Ctrl1A2', 'Ctrl1A4')
PX_UM = {'Ctrl1A2': 0.44068, 'Ctrl1A4': 0.44068, 'HUK1_COR1': 0.44068, 'HUK1_MED1': 0.44068}


def running_median_profile(xq: np.ndarray, dist: np.ndarray, grid: np.ndarray, half_win: float = 0.05) -> np.ndarray:
    """Running median distance along xq on a fixed grid."""
    out = np.full(len(grid), np.nan)
    for i, x0 in enumerate(grid):
        m = np.abs(xq - x0) <= half_win
        if m.sum() >= 10:
            out[i] = np.median(dist[m])
    return out


def drop_position(grid: np.ndarray, med: np.ndarray) -> tuple[float, float, float]:
    """Position after which running median stays below halfway between early plateau and late floor."""
    ok = np.isfinite(med)
    g, m = grid[ok], med[ok]
    if len(g) < 10:
        return np.nan, np.nan, np.nan
    plateau = float(np.median(m[g <= 0.30])) if (g <= 0.30).any() else float(m[0])
    floor = float(np.median(m[g >= 0.80])) if (g >= 0.80).any() else float(m[-1])
    mid = 0.5 * (plateau + floor)
    above = np.flatnonzero(m > mid)
    if len(above) == 0:
        return float(g[0]), plateau, floor
    last_above = int(above[-1])
    if last_above >= len(g) - 1:
        return float(g[-1]), plateau, floor
    return float(g[last_above + 1]), plateau, floor


def compute_medullary_ray_distances(root: Path, n_boot: int = 200, seed: int = 0) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Compute PT-to-nearest-(AL/CD) distances and bootstrapped drop positions per section."""
    p2 = ad.read_h5ad(root / 'coast_runs' / 'hvm' / '03_integration' / 'pass2.h5ad')
    ps = pd.read_parquet(root / 'coast_runs' / 'hvm' / '04_pseudospace' / 'pseudospace.parquet').loc[p2.obs_names]
    df = ps[['sample', 'condition', 'segment_class', 'coarse_class', 'pseudospace']].copy()
    df['x_px'] = p2.obs['centroid_x'].to_numpy(float)
    df['y_px'] = p2.obs['centroid_y'].to_numpy(float)

    pt_mask = df['coarse_class'] == 'PT'
    pt = df[pt_mask].copy()
    pt['xq'] = fs.quantile_axis(pt['pseudospace'].to_numpy(float), pt['sample'].isin(MOUSE).to_numpy())

    grid = np.linspace(0.05, 0.95, 91)
    rng = np.random.default_rng(seed)
    unit_parts = []
    curve_rows = []
    summary = {}

    for sec in SECTIONS:
        sec_all = df[df['sample'] == sec]
        ray_ref = sec_all[sec_all['coarse_class'].isin(['AL', 'CD'])][['x_px', 'y_px']].to_numpy(float)
        sec_pt = pt[pt['sample'] == sec].copy()
        tree = cKDTree(ray_ref)
        d_px, _ = tree.query(sec_pt[['x_px', 'y_px']].to_numpy(float), k=1)
        sec_pt['dist_ray_px'] = d_px
        sec_pt['dist_ray_um'] = d_px * PX_UM[sec]
        unit_parts.append(sec_pt)

        xq_v = sec_pt['xq'].to_numpy(float)
        d_v = sec_pt['dist_ray_um'].to_numpy(float)
        med = running_median_profile(xq_v, d_v, grid)
        dp, plat, flr = drop_position(grid, med)

        boots = []
        n = len(xq_v)
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            bm = running_median_profile(xq_v[idx], d_v[idx], grid)
            bdp, _, _ = drop_position(grid, bm)
            boots.append(bdp)
        boots = np.asarray(boots, dtype=float)
        lo, hi = np.nanpercentile(boots, [2.5, 97.5])

        for gx, mv in zip(grid, med):
            curve_rows.append({'sample': sec, 'xq': round(float(gx), 4), 'median_dist_um': float(mv) if np.isfinite(mv) else np.nan})
        summary[sec] = {
            'n_pt': int(n),
            'n_ray_ref': int(len(ray_ref)),
            'drop_xq': round(float(dp), 3),
            'drop_ci95': [round(float(lo), 3), round(float(hi), 3)],
            'plateau_um': round(float(plat), 1),
            'floor_um': round(float(flr), 1),
        }

    return pd.concat(unit_parts), pd.DataFrame(curve_rows), summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    root = Path(args.results_root)
    out = root / 'paper_figures' / 'fig5' / 'medullary_ray'
    out.mkdir(parents=True, exist_ok=True)
    units, curves, summary = compute_medullary_ray_distances(root)
    units.to_parquet(out / 'pt_ray_distances.parquet')
    curves.to_csv(out / 'ray_curves.csv', index=False)
    (out / 'ray_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
