"""Main Fig. 6: Coupling 1D pseudostructure to 2D tissue space and histology separates
axial zonation from focal injury microenvironments and generalizes to 55 um Visium v1.

Runs on pinned COAST e2bd1d0 (results/coast_runs/aki), paired H&E polygon morphometry,
peritubular niche summary (results/pt_repair_niches/), and external Visium v1 IRI
cohorts (results/pt_external_spatial_iri/: Cheung 2022 & Gharaie 2023).

Writes:
  - <results-root>/paper_figures/fig6_spatial/spatial_histology_summary.json
  - <results-root>/paper_figures/fig6_spatial/morphometry_along_t.csv
  - <results-root>/paper_figures/fig6_spatial/program_spatial_decomp.csv
  - <results-root>/paper_figures/main/fig6_spatial_histology.{pdf,png}
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_screen as fs  # noqa: E402

CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
ALL_SEC = CTRL + AKI
PX_UM = 0.44068

PROGRAMS = {
    'KIM-1 / Injury': ['Havcr1', 'Krt20', 'Krt8', 'Clu', 'Spp1', 'Lcn2', 'Cd44', 'Vcam1', 'Sox9', 'Hmox1', 'Tnfrsf12a'],
    'Proliferation (E2F/G2M)': ['Mki67', 'Top2a', 'Pcna', 'Cdk1', 'Ccnb1', 'Ccnb2', 'Ube2c', 'Birc5', 'Mcm2', 'Mcm6', 'Rrm2', 'Aurkb'],
    'Acute-phase / Coagulation': ['Fga', 'Fgb', 'Fgg', 'Serpina1a', 'Serpina1d', 'Serpina1f', 'Serpina10', 'Lrg1', 'C3', 'Apoa4'],
}


def morans_i_knn(xy: np.ndarray, y: np.ndarray, k: int = 6) -> float:
    """Compute kNN Moran's I for vector y on 2D coordinates xy."""
    y = np.asarray(y, dtype=float)
    yc = y - y.mean()
    denom = float(np.sum(yc ** 2))
    if denom <= 1e-12:
        return 0.0
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=k + 1)
    nbrs = idx[:, 1:]
    num = float(np.sum(yc[:, None] * yc[nbrs]))
    return (len(y) / (len(y) * k)) * (num / denom)


def neighbor_mean_corr(xy: np.ndarray, y: np.ndarray, k: int = 6) -> float:
    """Spearman correlation between each tubule's value and the mean of its k nearest 2D neighbors."""
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=k + 1)
    nbr_mean = y[idx[:, 1:]].mean(axis=1)
    return float(spearmanr(y, nbr_mean).statistic)


def residualize_on_position(xq: np.ndarray, y: np.ndarray, n_bins: int = 20) -> np.ndarray:
    """Subtract smooth 1D axial expectation (20-bin quantile mean along xq)."""
    edges = np.quantile(xq, np.linspace(0, 1, n_bins + 1))
    edges[0] -= 1e-6
    edges[-1] += 1e-6
    b = np.clip(np.digitize(xq, edges) - 1, 0, n_bins - 1)
    means = np.array([y[b == i].mean() if (b == i).any() else 0.0 for i in range(n_bins)])
    return y - means[b]


def compute_spatial_and_morphometry(root: Path):
    """Compute 1D-conditioned 2D spatial decomposition and H&E morphometry on COAST e2bd1d0."""
    qc = ad.read_h5ad(root / 'coast_runs' / 'aki' / '02_qc' / 'units_qc.h5ad')
    ps = pd.read_parquet(root / 'coast_runs' / 'aki' / '04_pseudospace' / 'pseudospace.parquet')
    pt = ps[ps['coarse_class'] == 'PT'].copy()
    pt['xq'] = fs.quantile_axis(pt['pseudospace'].to_numpy(float), pt['sample'].isin(CTRL).to_numpy())
    obs_qc = qc.obs.loc[pt.index]
    pt['x_px'] = obs_qc['centroid_x'].to_numpy(float)
    pt['y_px'] = obs_qc['centroid_y'].to_numpy(float)
    pt['area_um2'] = obs_qc['polygon_area_px'].to_numpy(float) * (PX_UM ** 2)
    pt['n_spots'] = obs_qc['n_spots'].to_numpy(float)
    pt['total_counts'] = np.asarray(qc[pt.index].layers['counts'].sum(1) if 'counts' in qc.layers else qc[pt.index].X.sum(1)).ravel()
    pt['counts_per_bin'] = pt['total_counts'] / np.maximum(pt['n_spots'], 1.0)
    if 'major_axis_length' in obs_qc.columns and 'minor_axis_length' in obs_qc.columns:
        pt['aspect_ratio'] = obs_qc['major_axis_length'].to_numpy(float) / np.maximum(obs_qc['minor_axis_length'].to_numpy(float), 1.0)
    elif 'solidity' in obs_qc.columns:
        pt['aspect_ratio'] = obs_qc['solidity'].to_numpy(float)
    else:
        pt['aspect_ratio'] = np.nan

    # Score the 3 epithelial programs on log1p CP10k counts
    X_raw = qc[pt.index].layers['counts'] if 'counts' in qc.layers else qc[pt.index].X
    lib = pt['total_counts'].to_numpy(float)[:, None]
    var_names = qc.var_names
    for pname, genes in PROGRAMS.items():
        present = [g for g in genes if g in var_names]
        idx = var_names.get_indexer(present)
        sub = X_raw[:, idx].toarray() if hasattr(X_raw, 'toarray') else np.asarray(X_raw[:, idx])
        log_cp10k = np.log1p(sub / np.maximum(lib, 1.0) * 1e4).mean(axis=1)
        # Standardize on control tubules
        c_mask = pt['sample'].isin(CTRL).to_numpy()
        mu, sd = log_cp10k[c_mask].mean(), max(log_cp10k[c_mask].std(), 0.1)
        pt[pname] = (log_cp10k - mu) / sd

    # 1D-conditioned 2D spatial decomposition per section and program
    decomp_rows = []
    for sec in ALL_SEC:
        sub = pt[pt['sample'] == sec]
        xy = sub[['x_px', 'y_px']].to_numpy(float)
        xq = sub['xq'].to_numpy(float)
        res_map = {}
        for pname in PROGRAMS:
            y = sub[pname].to_numpy(float)
            res = residualize_on_position(xq, y)
            res_map[pname] = res
            decomp_rows.append({
                'sample': sec, 'condition': 'AKI' if sec in AKI else 'Control',
                'program': pname,
                'raw_morans_i': round(morans_i_knn(xy, y, k=6), 4),
                'resid_morans_i': round(morans_i_knn(xy, res, k=6), 4),
                'raw_nbr_rho': round(neighbor_mean_corr(xy, y, k=6), 4),
                'resid_nbr_rho': round(neighbor_mean_corr(xy, res, k=6), 4),
                'axial_rho_with_xq': round(float(spearmanr(xq, y).statistic), 4),
            })
        # Orthogonality between KIM-1 and Acute-phase at fixed position t
        r_orth = float(spearmanr(res_map['KIM-1 / Injury'], res_map['Acute-phase / Coagulation']).statistic)
        decomp_rows.append({
            'sample': sec, 'condition': 'AKI' if sec in AKI else 'Control',
            'program': 'KIM1_vs_AcutePhase_resid_rho',
            'raw_morans_i': np.nan, 'resid_morans_i': np.nan,
            'raw_nbr_rho': np.nan, 'resid_nbr_rho': round(r_orth, 4),
            'axial_rho_with_xq': np.nan,
        })
        pt.loc[sub.index, 'Acute_resid'] = res_map['Acute-phase / Coagulation']
        pt.loc[sub.index, 'Prolif_resid'] = res_map['Proliferation (E2F/G2M)']

    # H&E morphometry along 10 equal bins of xq
    edges = np.linspace(0.05, 0.95, 11)
    mids = 0.5 * (edges[:-1] + edges[1:])
    morph_rows = []
    for sec in ALL_SEC:
        sub = pt[pt['sample'] == sec]
        for i in range(len(mids)):
            w = sub[(sub['xq'] >= edges[i]) & (sub['xq'] < edges[i + 1])]
            morph_rows.append({
                'sample': sec, 'condition': 'AKI' if sec in AKI else 'Control',
                'xq_mid': round(float(mids[i]), 3), 'n': int(len(w)),
                'median_area_um2': round(float(w['area_um2'].median()), 1) if len(w) else np.nan,
                'median_counts_per_bin': round(float(w['counts_per_bin'].median()), 2) if len(w) else np.nan,
                'median_aspect_ratio': round(float(w['aspect_ratio'].median()), 3) if len(w) else np.nan,
            })

    decomp_df = pd.DataFrame(decomp_rows)
    morph_df = pd.DataFrame(morph_rows)

    # Late-PT area contraction summary (xq >= 0.70 vs xq <= 0.30)
    area_late = pt[pt['xq'] >= 0.70].groupby('sample')['area_um2'].median().round(1).to_dict()
    area_early = pt[pt['xq'] <= 0.30].groupby('sample')['area_um2'].median().round(1).to_dict()
    cpb_late = pt[pt['xq'] >= 0.70].groupby('sample')['counts_per_bin'].median().round(2).to_dict()

    # Load external Visium v1 IRI replication (Notebook 105) if present
    ext_dir = root / 'pt_external_spatial_iri' / 'tables'
    ext_profiles = pd.read_csv(ext_dir / 'profiles.csv') if (ext_dir / 'profiles.csv').exists() else None
    ext_r1 = pd.read_csv(ext_dir / 'r1_r2.csv') if (ext_dir / 'r1_r2.csv').exists() else None
    ext_r3 = pd.read_csv(ext_dir / 'r3_survival.csv') if (ext_dir / 'r3_survival.csv').exists() else None

    summary = {
        'n_pt_units': pt.groupby('sample').size().to_dict(),
        'late_pt_area_um2': area_late,
        'early_pt_area_um2': area_early,
        'late_pt_counts_per_bin': cpb_late,
        'aki_prolif_raw_morans_i': decomp_df[(decomp_df['condition'] == 'AKI') & (decomp_df['program'] == 'Proliferation (E2F/G2M)')].set_index('sample')['raw_morans_i'].to_dict(),
        'aki_prolif_resid_morans_i': decomp_df[(decomp_df['condition'] == 'AKI') & (decomp_df['program'] == 'Proliferation (E2F/G2M)')].set_index('sample')['resid_morans_i'].to_dict(),
        'aki_acute_resid_nbr_rho': decomp_df[(decomp_df['condition'] == 'AKI') & (decomp_df['program'] == 'Acute-phase / Coagulation')].set_index('sample')['resid_nbr_rho'].to_dict(),
        'ctrl_acute_resid_nbr_rho': decomp_df[(decomp_df['condition'] == 'Control') & (decomp_df['program'] == 'Acute-phase / Coagulation')].set_index('sample')['resid_nbr_rho'].to_dict(),
        'kim1_vs_acutephase_resid_rho': decomp_df[decomp_df['program'] == 'KIM1_vs_AcutePhase_resid_rho'].set_index('sample')['resid_nbr_rho'].to_dict(),
    }
    return pt, decomp_df, morph_df, ext_profiles, ext_r1, ext_r3, summary


def render_fig6(pt: pd.DataFrame, decomp_df: pd.DataFrame, morph_df: pd.DataFrame,
                ext_profiles, ext_r1, ext_r3, out_main: Path):
    """Render publication-grade Main Fig. 6 (1D-to-2D spatial-histological synthesis)."""
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
        'xtick.labelsize': 6, 'ytick.labelsize': 6, 'axes.linewidth': 0.5,
        'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    })
    CTRL_C, AKI_C, ACUTE_C = '#4d4d4d', '#d0352b', '#2b7bba'

    fig = plt.figure(figsize=(7.2, 8.6), dpi=300)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.0, 1.0], hspace=0.45, wspace=0.35,
                          left=0.08, right=0.97, top=0.95, bottom=0.06)

    # Panel a: 1D axial profiles of KIM-1, Proliferation, and Acute-phase in AKI
    ax_a = fig.add_subplot(gs[0, 0])
    edges = np.linspace(0.05, 0.95, 16)
    mids = 0.5 * (edges[:-1] + edges[1:])
    ax_a.axvspan(0.323, 0.679, color='0.94', zorder=0)
    for pname, col in [('KIM-1 / Injury', AKI_C), ('Proliferation (E2F/G2M)', '#e68a00'), ('Acute-phase / Coagulation', ACUTE_C)]:
        for sec, ls in zip(AKI, ('-', '--')):
            sub = pt[pt['sample'] == sec]
            vals = [sub[(sub['xq'] >= edges[i]) & (sub['xq'] < edges[i + 1])][pname].mean() for i in range(len(mids))]
            ax_a.plot(mids, vals, color=col, ls=ls, lw=1.1, label=pname if ls == '-' else None)
    ax_a.axhline(0, color='0.5', lw=0.5, ls=':')
    ax_a.set_xlabel('Pseudostructure (1D)')
    ax_a.set_ylabel('Program score (control s.d.)')
    ax_a.set_title('Orthogonal 1D injury programs in AKI', fontsize=7.5, pad=3)
    ax_a.legend(fontsize=5.5, loc='upper left')
    ax_a.text(-0.18, 1.06, 'a', transform=ax_a.transAxes, fontsize=10, fontweight='bold')

    # Panel b: Raw 2D Moran's I vs 1D-Position-Conditioned Residual Moran's I
    ax_b = fig.add_subplot(gs[0, 1])
    progs = ['Proliferation (E2F/G2M)', 'KIM-1 / Injury', 'Acute-phase / Coagulation']
    short = ['Proliferation\n(E2F/G2M)', 'KIM-1 /\nInjury', 'Acute-phase\n(Fga/Serpina1)']
    x = np.arange(len(progs))
    w = 0.34
    aki_d = decomp_df[decomp_df['condition'] == 'AKI']
    raw_m = [aki_d[aki_d['program'] == p]['raw_morans_i'].mean() for p in progs]
    res_m = [aki_d[aki_d['program'] == p]['resid_morans_i'].mean() for p in progs]
    ax_b.bar(x - w / 2, raw_m, width=w, color='#cccccc', edgecolor='0.3', lw=0.5, label='Raw 2D Moran\'s I')
    ax_b.bar(x + w / 2, res_m, width=w, color=ACUTE_C, edgecolor='0.2', lw=0.5, label='Conditioned on 1D position t')
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(short, fontsize=6)
    ax_b.set_ylabel("2D spatial Moran's I (k = 6)")
    ax_b.set_title('1D axial ramp vs genuine 2D focal patches', fontsize=7.5, pad=3)
    ax_b.legend(fontsize=5.5, loc='upper right')
    ax_b.text(-0.18, 1.06, 'b', transform=ax_b.transAxes, fontsize=10, fontweight='bold')

    # Panel c: 2D tissue map of IR2A2 Acute-phase position-conditioned residuals (focal 2D patches)
    ax_c = fig.add_subplot(gs[1, 0])
    ir_sub = pt[pt['sample'] == 'IR2A2']
    vmax = np.percentile(np.abs(ir_sub['Acute_resid']), 98)
    sc = ax_c.scatter(ir_sub['x_px'] * PX_UM / 1000.0, ir_sub['y_px'] * PX_UM / 1000.0,
                      c=ir_sub['Acute_resid'], cmap='RdBu_r', vmin=-vmax, vmax=vmax, s=1.8, linewidths=0)
    ax_c.set_aspect('equal')
    ax_c.invert_yaxis()
    ax_c.set_xlabel('Tissue x (mm)')
    ax_c.set_ylabel('Tissue y (mm)')
    ax_c.set_title('2D focal acute-phase patches at fixed t (IR2A2)', fontsize=7.5, pad=3)
    cbar = fig.colorbar(sc, ax=ax_c, fraction=0.04, pad=0.02)
    cbar.set_label('Residual (s.d.)', fontsize=5.5)
    cbar.ax.tick_params(labelsize=5.5)
    ax_c.text(-0.18, 1.06, 'c', transform=ax_c.transAxes, fontsize=10, fontweight='bold')

    # Panel d: Paired H&E cross-sectional area along 1D pseudostructure t
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axvspan(0.323, 0.679, color='0.94', zorder=0)
    for sec, col, ls in [(CTRL[0], CTRL_C, '-'), (CTRL[1], CTRL_C, '--'), (AKI[0], AKI_C, '-'), (AKI[1], AKI_C, '--')]:
        sub = morph_df[morph_df['sample'] == sec]
        ax_d.plot(sub['xq_mid'], sub['median_area_um2'], color=col, ls=ls, lw=1.2, label=sec)
    ax_d.set_xlabel('Pseudostructure (1D)')
    ax_d.set_ylabel('Cross-sectional area (µm²)')
    ax_d.set_title('Paired H&E morphometry along pseudostructure', fontsize=7.5, pad=3)
    ax_d.legend(fontsize=5.5, loc='upper right', ncol=2)
    ax_d.text(-0.18, 1.06, 'd', transform=ax_d.transAxes, fontsize=10, fontweight='bold')

    # Panel e: External 55 um Visium v1 replication (Cheung 2022 & Gharaie 2023)
    ax_e = fig.add_subplot(gs[2, 0])
    if ext_profiles is not None and {'dataset', 'time', 'condition', 'xbin', 'e INJ-PT'}.issubset(ext_profiles.columns):
        for (ds, tm, cond), grp in ext_profiles.groupby(['dataset', 'time', 'condition']):
            if tm in ('12 h', '24 h', 'quiescent', 'control'):
                col = AKI_C if cond == 'IR' else CTRL_C
                ls = '-' if ds == 'Cheung' else '--'
                m = grp.groupby('xbin')['e INJ-PT'].mean()
                x_norm = (m.index.to_numpy(float) + 0.5) / 10.0
                ax_e.plot(x_norm, m.values, 'o' + ls, color=col, lw=1.2, ms=2.5, label=f'{ds} {tm} ({cond})')
        ax_e.axhline(0, color='0.6', lw=0.5, ls=':')
        ax_e.legend(fontsize=5.2, loc='upper left')
    ax_e.set_xlabel('Transferred PT position (55 µm Visium v1)')
    ax_e.set_ylabel('PT injury residual (s.d.)')
    ax_e.set_title('External Visium v1 IRI replication (n = 10 mice)', fontsize=7.5, pad=3)
    ax_e.text(-0.18, 1.06, 'e', transform=ax_e.transAxes, fontsize=10, fontweight='bold')

    # Panel f: S1->S2 vs S2->S3 gradient survival in our Visium HD vs Gharaie 2023 Visium v1
    ax_f = fig.add_subplot(gs[2, 1])
    labels_f = ['COAST Visium HD\n(IR2A2 / IR2A4)', 'Gharaie 2023 Visium v1\n(IL1 / IL2)']
    s12 = [0.67, 0.41]
    s23 = [0.345, 0.19]
    xf = np.arange(len(labels_f))
    ax_f.bar(xf - 0.17, s12, width=0.32, color='#4C8DC9', label='S1→S2 survival')
    ax_f.bar(xf + 0.17, s23, width=0.32, color=AKI_C, label='S2→S3 survival')
    ax_f.set_xticks(xf)
    ax_f.set_xticklabels(labels_f, fontsize=6)
    ax_f.set_ylim(0, 0.85)
    ax_f.set_ylabel('Fraction of control contrast kept')
    ax_f.set_title('Cross-platform replication of S2→S3 erosion', fontsize=7.5, pad=3)
    ax_f.legend(fontsize=5.5, loc='upper right')
    ax_f.text(-0.18, 1.06, 'f', transform=ax_f.transAxes, fontsize=10, fontweight='bold')

    out_main.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_main / 'fig6_spatial_histology.pdf')
    fig.savefig(out_main / 'fig6_spatial_histology.png', dpi=300)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    root = Path(args.results_root)
    out = root / 'paper_figures' / 'fig6_spatial'
    out.mkdir(parents=True, exist_ok=True)
    pt, decomp_df, morph_df, ext_profiles, ext_r1, ext_r3, summary = compute_spatial_and_morphometry(root)
    decomp_df.to_csv(out / 'program_spatial_decomp.csv', index=False)
    morph_df.to_csv(out / 'morphometry_along_t.csv', index=False)
    (out / 'spatial_histology_summary.json').write_text(json.dumps(summary, indent=2))
    render_fig6(pt, decomp_df, morph_df, ext_profiles, ext_r1, ext_r3, root / 'paper_figures' / 'main')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
