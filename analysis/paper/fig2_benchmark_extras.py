"""Additional Fig. 2 benchmark metrics on pinned COAST e2bd1d0 fits.

Computes:
  1. Open-axis linear spectral (Laplacian Fiedler) baseline on pass-2 Harmony embeddings,
     merged with existing DPT, scFates, Slingshot, and GASTON baselines.
  2. Harmony theta sensitivity (theta in {0, 2, 4, 6, 8}) on pass-2 tubule cross-sections.
  3. Within-tubule single-cell positional dispersion (IQR of cell coordinates sharing the
     exact same physical tubule cross-section) from bin2cell reconstructions.

Writes CSV/JSON outputs under <results-root>/paper_figures/fig2_benchmark/.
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
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import eigsh
from scipy.stats import spearmanr
from sklearn.neighbors import kneighbors_graph

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig3_common import GROUP_ORDER, section_rho  # noqa: E402


def spectral_linear_order(X: np.ndarray, ref_t: np.ndarray, n_neighbors: int = 25) -> np.ndarray:
    """1D open-axis spectral seriation via the Fiedler vector of the symmetric kNN Laplacian."""
    A = kneighbors_graph(X, n_neighbors=n_neighbors, mode='connectivity', include_self=False)
    A = 0.5 * (A + A.T)
    L = laplacian(A, normed=True)
    _, vecs = eigsh(L, k=2, which='SM')
    fiedler = vecs[:, 1].astype(float)
    if spearmanr(fiedler, ref_t).statistic < 0:
        fiedler = -fiedler
    return (fiedler - fiedler.min()) / max(np.ptp(fiedler), 1e-12)


def run_spectral_and_merge_baselines(root: Path, out: Path) -> pd.DataFrame:
    """Compute linear spectral baseline on coast_runs/{aki,hvm} and merge with saved baselines."""
    rows = []
    for run, secs in [('aki', ['Ctrl1A2', 'Ctrl1A4', 'IR2A2', 'IR2A4']),
                      ('hvm', ['HUK1_COR1', 'HUK1_MED1'])]:
        p2 = ad.read_h5ad(root / 'coast_runs' / run / '03_integration' / 'pass2.h5ad')
        ps = pd.read_parquet(root / 'coast_runs' / run / '04_pseudospace' / 'pseudospace.parquet')
        ps = ps.loc[p2.obs_names]
        t_coast = ps['pseudospace'].to_numpy(float)
        t_spec = spectral_linear_order(np.asarray(p2.obsm['X_harmony'], dtype=float), t_coast)
        df_eval = ps[['sample', 'segment_class']].copy()
        df_eval['group'] = df_eval['segment_class'].map({
            'PT-S1': 'PTS1', 'PT-S2': 'PTS2', 'PT-S3': 'PTS3',
            'DTL': 'TL', 'ATL': 'TL', 'mTAL': 'AL', 'cTAL': 'AL', 'TAL': 'AL',
            'DCT': 'DCT', 'DCT1': 'DCT', 'DCT2': 'DCT', 'CNT': 'CNT', 'CCD': 'CD', 'IMCD': 'CD', 'CD': 'CD',
        })
        df_eval['coast'] = t_coast
        df_eval['spectral_linear'] = t_spec
        rank_map = {g: i for i, g in enumerate(GROUP_ORDER)}
        df_eval['rank'] = df_eval['group'].map(rank_map)
        for sec in secs:
            sub = df_eval[(df_eval['sample'] == sec) & df_eval['rank'].notna()]
            for method, col in [('COAST', 'coast'), ('Spectral (linear)', 'spectral_linear')]:
                rho = float(spearmanr(sub[col].to_numpy(), sub['rank'].to_numpy()).statistic)
                rows.append({'run': run, 'sample': sec, 'method': method, 'spearman_rho': round(rho, 4)})

    # Merge existing DPT, scFates, Slingshot, GASTON baselines
    base_csv = root / 'paper_figures' / 'fig3' / 'baselines' / 'baseline_rho.csv'
    if base_csv.exists():
        b = pd.read_csv(base_csv)
        name_map = {'dpt': 'DPT', 'scfates': 'scFates (tree)', 'slingshot': 'Slingshot', 'gaston': 'GASTON (2D)'}
        for _, r in b.iterrows():
            if r['method'] in name_map:
                rows.append({
                    'run': r['run'], 'sample': r['sample'],
                    'method': name_map[r['method']], 'spearman_rho': round(float(r['rho']), 4),
                })

    df = pd.DataFrame(rows)
    df.to_csv(out / 'baselines_summary.csv', index=False)
    return df


def run_harmony_theta_sensitivity(root: Path, out: Path, thetas=(0, 2, 4, 6, 8)) -> pd.DataFrame:
    """Evaluate COAST pass-2 stability across Harmony diversity penalties theta."""
    import coast

    rows = []
    for run in ('aki', 'hvm'):
        p2 = ad.read_h5ad(root / 'coast_runs' / run / '03_integration' / 'pass2.h5ad')
        ps = pd.read_parquet(root / 'coast_runs' / run / '04_pseudospace' / 'pseudospace.parquet').loc[p2.obs_names]
        ref_t = ps['pseudospace'].to_numpy(float)
        # Use same early/late anchors as coast_fit
        early = ['Cyp2e1', 'Gatm', 'Slc13a3', 'Slc22a6', 'Slc5a12', 'Slc5a2']
        late = ['Aqp2', 'Aqp4', 'Atp6v0d2', 'Rhcg', 'Slc14a2', 'Wnt7b']
        for th in thetas:
            a = p2.copy()
            a.X = a.layers['counts'].copy() if 'counts' in a.layers else a.X.copy()
            coast.pp.normalize(a)
            coast.pp.integrate(a, batch_key='sample', group_key='condition', theta=th, random_state=0)
            coast.tl.pseudostructure(a, early_genes=early, late_genes=late, seed=0)
            t_new = a.obs['pseudostructure'].to_numpy(float)
            rho_ref = float(spearmanr(t_new, ref_t).statistic)
            rows.append({'run': run, 'theta': th, 'rho_vs_theta6': round(rho_ref, 4)})
    df = pd.DataFrame(rows)
    df.to_csv(out / 'harmony_theta_sensitivity.csv', index=False)
    return df


def run_within_tubule_cell_dispersion(root: Path, out: Path) -> pd.DataFrame:
    """Quantify positional scatter of single cells residing inside the exact same tubule."""
    rows = []
    for arm in ('mouse', 'human', 'aki', 'hvm'):
        p = root / 'paper_figures' / 'fig4' / 'cells' / arm / 'cells.parquet'
        s_path = root / 'paper_figures' / 'fig4' / 'cells' / arm / 'summary.json'
        if not p.exists():
            continue
        df = pd.read_parquet(p)
        summ = json.loads(s_path.read_text()) if s_path.exists() else {}
        tub_col = next((c for c in ('tubule_id', 'unit', 'unit_id', 'tubule') if c in df.columns), None)
        t_col = next((c for c in ('t', 'pseudostructure', 'pseudospace') if c in df.columns), None)
        if tub_col and t_col:
            sub = df.dropna(subset=[tub_col, t_col])
            grp = sub.groupby(['sample', tub_col])[t_col]
            counts = grp.size()
            multi = counts[counts >= 5].index
            iqrs = grp.apply(lambda x: float(np.percentile(x, 75) - np.percentile(x, 25))).loc[multi]
            spans = grp.apply(lambda x: float(x.max() - x.min())).loc[multi]
            for sec in sub['sample'].unique():
                s_iqr = iqrs.loc[sec] if sec in iqrs.index.get_level_values(0) else pd.Series(dtype=float)
                s_span = spans.loc[sec] if sec in spans.index.get_level_values(0) else pd.Series(dtype=float)
                rows.append({
                    'arm': arm, 'sample': sec,
                    'n_tubules_ge5_cells': int(len(s_iqr)),
                    'median_within_tubule_iqr': round(float(s_iqr.median()), 4) if len(s_iqr) else np.nan,
                    'median_within_tubule_span': round(float(s_span.median()), 4) if len(s_span) else np.nan,
                    'rho_cells_own_label': summ.get('rho_cells_own_label', {}).get(sec, np.nan),
                    'rho_cells_tubule_label': summ.get('rho_cells_tubule_label', {}).get(sec, np.nan),
                    'rho_tubules': summ.get('rho_tubules', {}).get(sec, np.nan),
                })
        else:
            for sec, rho_own in summ.get('rho_cells_own_label', {}).items():
                rows.append({
                    'arm': arm, 'sample': sec, 'n_tubules_ge5_cells': 0,
                    'median_within_tubule_iqr': np.nan, 'median_within_tubule_span': np.nan,
                    'rho_cells_own_label': rho_own,
                    'rho_cells_tubule_label': summ.get('rho_cells_tubule_label', {}).get(sec, np.nan),
                    'rho_tubules': summ.get('rho_tubules', {}).get(sec, np.nan),
                })
    res = pd.DataFrame(rows)
    res.to_csv(out / 'within_tubule_cell_dispersion.csv', index=False)
    return res


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    root = Path(args.results_root)
    out = root / 'paper_figures' / 'fig2_benchmark'
    out.mkdir(parents=True, exist_ok=True)
    b = run_spectral_and_merge_baselines(root, out)
    print('=== Baselines ===\n', b.pivot(index='method', columns='sample', values='spearman_rho').round(3).to_string())
    c = run_within_tubule_cell_dispersion(root, out)
    print('\n=== Cell Dispersion ===\n', c.to_string(index=False))
    h = run_harmony_theta_sensitivity(root, out)
    print('\n=== Harmony theta ===\n', h.to_string(index=False))


if __name__ == '__main__':
    main()
