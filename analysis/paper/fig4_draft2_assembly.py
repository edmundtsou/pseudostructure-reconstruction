"""Assemble full-page Draft 2 manuscript Fig. 4 (Mouse AKI) from Draft 2 panels a–d
and the new audited final row e–h ("Two Geometries & Pan-PT Continuum").

Extracts panels a–d and their shared legend verbatim from page 7 of the supplied
Draft 2 figure PDF (`pseudonephron_supplementary_draft2 2.pdf`), then draws panels
e–h directly underneath in the exact Draft 2 typography, pastel S1/S2/S3 shading,
and 183 mm Nature full-page geometry (matching `fig5_draft2_assembly.py`).
"""
from __future__ import annotations

import argparse
import io
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from PIL import Image
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))
sys.path.insert(0, str(REPO / 'results' / 'paper_figures' / 'fig5_aki' / 'parallel_explore' / 'round9_aki_microenv'))

import fig5_aki_last_row as row
import run_round9_microenv as r9

WIDTH_MM, HEIGHT_MM = 183.0, 226.0
CTRL, AKI, ALL_SEC, PT_SEGS = r9.CTRL, r9.AKI, r9.ALL_SEC, r9.PT_SEGS
S1_BG, S2_BG, S3_BG = '#EBF2FA', '#EEF6EE', '#FBF1E7'

PROG_DEFS = {
    'Fibrinogen': ['Fga', 'Fgb', 'Fgg'], 'Spp1': ['Spp1'], 'Acute_phase': ['Lrg1', 'C3'],
    'FAO': ['Acox1', 'Cpt1a', 'Acadl', 'Acadm', 'Hadha', 'Hadhb', 'Ehhadh', 'Ppara', 'Slc27a2'],
    'Arrest': ['Cdkn1a'], 'KIM1': ['Havcr1'],
    'Proliferation': ['Mki67', 'Top2a', 'Pcna'],
    'E2F': ['Rrm2', 'Uhrf1', 'Top2a', 'Mki67', 'Pcna', 'Mcm2', 'Mcm3', 'Mcm5', 'Mcm6', 'Birc5', 'Cdk1', 'Tyms'],
    'Dediff': ['Krt8', 'Krt20', 'Anxa2', 'Anxa3'],
}
BUSE_STC = ['Krt18', 'Lgals3', 'S100a6', 'Sfn']
NON_PT_EXCLUDE = {
    'Ren1', 'Col1a1', 'Col1a2', 'Col3a1', 'Acta2', 'Pdgfrb', 'Tagln', 'Myh11',
    'Hba-a1', 'Hba-a2', 'Hbb-bs', 'Hbb-bt', 'Umod', 'Slc12a1', 'Slc12a3', 'Aqp2',
    'Calb1', 'Klk1', 'Nphs1', 'Nphs2', 'Podxl', 'Pecam1', 'Emcn', 'Kdr', 'Cdh5',
    'Cd68', 'Lyz2', 'C1qa', 'C1qb', 'C1qc', 'Ptprc', 'S100a8', 'S100a9',
}


def axes_at(fig, x: float, top: float, width: float, height: float):
    return fig.add_axes([x / WIDTH_MM, 1.0 - (top + height) / HEIGHT_MM,
                         width / WIDTH_MM, height / HEIGHT_MM])


def heading(fig, letter: str, title: str, x: float, top: float):
    fig.text(x / WIDTH_MM, 1.0 - top / HEIGHT_MM, letter, fontsize=9.0, weight='bold', va='top')
    fig.text((x + 4.5) / WIDTH_MM, 1.0 - top / HEIGHT_MM, title, fontsize=7.0, weight='bold', va='top')


def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
        'font.size': 5.8,
        'axes.labelsize': 5.8,
        'axes.titlesize': 6.0,
        'xtick.labelsize': 5.2,
        'ytick.labelsize': 5.2,
        'axes.linewidth': 0.55,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'xtick.major.size': 2.0,
        'ytick.major.size': 2.0,
        'xtick.major.pad': 1.5,
        'ytick.major.pad': 1.5,
        'axes.labelpad': 2.0,
        'legend.frameon': False,
        'pdf.fonttype': 42,
        'svg.fonttype': 'none',
        'mathtext.default': 'regular',
    })


def resid(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    Xd = np.column_stack([np.ones(len(X)), X])
    return Y - Xd @ np.linalg.lstsq(Xd, Y, rcond=None)[0]


def zscore(M: np.ndarray) -> np.ndarray:
    return (M - M.mean(0)) / np.maximum(M.std(0, ddof=1), 1e-8)


def morans_i_k6(xy: np.ndarray, Y: np.ndarray) -> np.ndarray:
    _, nb = cKDTree(xy).query(xy, k=7)
    nb = nb[:, 1:]
    Yc = Y - Y.mean(0, keepdims=True)
    denom = np.sum(Yc ** 2, axis=0)
    num = np.sum(Yc * Yc[nb].mean(axis=1), axis=0)
    out = np.full(Y.shape[1], np.nan)
    ok = denom > 1e-12
    out[ok] = num[ok] / denom[ok]
    return out


def source_image_fig4(pdf_path: Path) -> np.ndarray:
    """Extract the embedded raster for Fig. 4 (page 7) from the Draft 2 figure PDF."""
    with pymupdf.open(pdf_path) as doc:
        pages = [p for p in doc if 'Fig. 4 COAST compares the proximal tubule between healthy and injured kidneys' in p.get_text()]
        if len(pages) != 1:
            raise ValueError(f'Expected 1 Draft 2 Fig. 4 page, found {len(pages)}')
        imgs = pages[0].get_images(full=True)
        if len(imgs) != 1:
            raise ValueError(f'Expected 1 embedded image on Fig. 4 page, found {len(imgs)}')
        raw = doc.extract_image(imgs[0][0])
        rgb = np.asarray(Image.open(io.BytesIO(raw['image'])).convert('RGB'))
    if rgb.shape[:2] != (2866, 2881):
        raise ValueError(f'Unexpected Fig. 4 raster dimensions: {rgb.shape}')
    return rgb


def plot_source_ad(fig, rgb: np.ndarray) -> float:
    """Place panels a–d (rows 40..2598) and a tightly cropped shared legend (rows 2750..2824)."""
    top = 1.0
    for sl, pad in ((slice(40, 2598), 0.3), (slice(2750, 2824), 0.0)):
        data = rgb[sl]
        h = WIDTH_MM * data.shape[0] / data.shape[1]
        ax = axes_at(fig, 0.0, top, WIDTH_MM, h)
        ax.imshow(data, interpolation='nearest')
        ax.set_axis_off()
        top += h + pad
    return top


def compute_row_data(results_root: Path):
    """Compute all data for panels e, f, g, h from current pinned v4fix COAST + bin2cell PT_cell_only."""
    ps_all = pd.read_parquet(results_root / 'coast_runs/aki/04_pseudospace/pseudospace.parquet')
    qc_full = ad.read_h5ad(results_root / 'coast_runs/aki/02_qc/units_qc.h5ad')
    qc = qc_full[ps_all.index].copy()
    del qc_full
    mpp = np.sqrt(qc.obs['area_um2'].to_numpy(float) / qc.obs['polygon_area_px'].to_numpy(float))
    xy = qc.obs[['x_centroid', 'y_centroid']].to_numpy(float) * mpp[:, None]
    ps_all = ps_all.copy()
    ps_all['x_um'], ps_all['y_um'], ps_all['mpp'] = xy[:, 0], xy[:, 1], mpp
    ps_all['feature_index'] = qc.obs['feature_index'].astype(int).to_numpy()
    ps_all['log_area'] = np.log(qc.obs['area_um2'].to_numpy(float))
    ps_all['log_lib'] = np.log1p(np.asarray(qc.layers['counts'].sum(1)).ravel())
    ps_all['depth'] = np.nan
    for s in ALL_SEC:
        m = ps_all['sample'].eq(s).to_numpy()
        ps_all.loc[m, 'depth'] = row._radial_boundary_depth(xy[m])

    pt_m = ps_all['segment_class'].isin(PT_SEGS)
    ps_all['t_blind6'] = np.nan
    ps_all.loc[pt_m, 't_blind6'] = row._normalize_pt_axis(ps_all.loc[pt_m], 'pseudospace')

    pt_idx = np.where(pt_m.to_numpy())[0]
    pt_df = ps_all.iloc[pt_idx].copy()
    var_names = np.array(qc.var_names)
    X_pt_cnt = qc.layers['counts'][pt_idx].tocsr()
    X_pt_log = qc.layers['lognorm'][pt_idx].tocsr()
    del qc

    pnames = list(PROG_DEFS.keys())
    import json
    _data_root = Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data')))
    _hm = json.loads((_data_root / 'mouse_vs_human/pathway_gene_sets/MSigDB_Hallmark_2020.json').read_text())
    _e2f_key = next(k for k in _hm if 'E2F' in k.upper())
    _orth = pd.read_csv(results_root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    hallmark_e2f = sorted(set(_orth.loc[_orth['human_symbol'].isin(_hm[_e2f_key]), 'mouse_symbol']) & set(var_names))
    all_pg = sorted({g for gs in PROG_DEFS.values() for g in gs} | set(BUSE_STC) | set(hallmark_e2f))
    pg_idx = [np.where(var_names == g)[0][0] for g in all_pg]
    expr_pg = pd.DataFrame(X_pt_log[:, pg_idx].toarray() / np.log(2.0), index=pt_df.index, columns=all_pg)
    prog_df = pd.DataFrame({k: expr_pg[gs].mean(1) for k, gs in PROG_DEFS.items()}, index=pt_df.index)
    prog_df['Buse_STC'] = expr_pg[BUSE_STC].mean(1)
    prog_df['E2F_hallmark'] = expr_pg[hallmark_e2f].mean(1)

    # Panel e curves (reference PT axis + Hallmark E2F + position-matched AKI - control)
    b_s12 = float(0.5 * (pt_df.loc[pt_df['segment_class'].eq('PT-S1'), 't_blind6'].quantile(0.90) +
                         pt_df.loc[pt_df['segment_class'].eq('PT-S2'), 't_blind6'].quantile(0.10)))
    b_s23 = float(0.5 * (pt_df.loc[pt_df['segment_class'].eq('PT-S2'), 't_blind6'].quantile(0.90) +
                         pt_df.loc[pt_df['segment_class'].eq('PT-S3'), 't_blind6'].quantile(0.10)))
    bins = np.linspace(0.05, 0.95, 19)
    bin_c = 0.5 * (bins[:-1] + bins[1:])
    e_progs = ['Fibrinogen', 'Spp1', 'KIM1', 'Dediff', 'Buse_STC', 'E2F']
    e_curves = {p: {} for p in e_progs}
    for p in e_progs:
        col_p = 'E2F_hallmark' if p == 'E2F' else p
        raw_aki, raw_ctrl = [], []
        for secs, lst in [(AKI, raw_aki), (CTRL, raw_ctrl)]:
            for sec in secs:
                ms = pt_df['sample'].eq(sec).to_numpy()
                ts = pt_df.loc[ms, 't_blind6'].to_numpy(float)
                vs = prog_df[col_p].iloc[ms].to_numpy(float)
                lst.append([np.nanmean(vs[(ts >= bins[i]) & (ts < bins[i + 1])]) for i in range(len(bin_c))])
        ctrl_arr = np.array(raw_ctrl)
        ctrl_bin_mean = np.nanmean(ctrl_arr, axis=0)
        aki_arr = np.array(raw_aki) - ctrl_bin_mean[None, :]
        ctrl_diff = ctrl_arr - ctrl_bin_mean[None, :]
        peak = max(float(np.nanmax(np.nanmean(aki_arr, axis=0))), 1e-6)
        e_curves[p]['aki'] = aki_arr / peak
        e_curves[p]['ctrl'] = ctrl_diff / peak

    # Panel f pan-PT PC1 loadings in strict PT_cell_only
    ct = pd.read_parquet(r9.B2C_DIR / 'cell_to_tubule.parquet')
    ct['sample_norm'] = ct['sample'].str.replace('_', '', regex=False)
    ptc_prog = {}
    for sec, b2n in [('IR2A2', 'IR_2A2'), ('IR2A4', 'IR_2A4')]:
        ac = ad.read_h5ad(r9.B2C_DIR / f'{b2n}_filtered.h5ad')
        avail = [g for g in all_pg if g in ac.var_names]
        sec_pt = pt_df[pt_df['sample'].eq(sec)]
        f_to_uid = dict(zip(sec_pt['feature_index'].astype(int), sec_pt.index))
        cs = ct[(ct['sample_norm'].eq(sec)) & (ct['in_tubule']) & (ct['cell_type'].isin(['PT_S1', 'PT_S2', 'PT_S3']))]
        cs = cs[cs['feature_index'].astype(int).isin(f_to_uid)]
        ic = ac.obs_names.get_indexer(cs['cell_uid'].str.rsplit('-', n=1).str[0])
        cs, ic = cs.loc[ic >= 0], ic[ic >= 0]
        lib = np.asarray(ac.layers['counts'][ic].sum(1)).ravel().astype(float)
        raw = ac.layers['counts'][ic][:, ac.var_names.get_indexer(avail)].toarray().astype(float)
        del ac
        df_a = pd.DataFrame(raw, columns=avail)
        df_a['fidx'] = cs['feature_index'].astype(int).to_numpy()
        df_a['lib'] = lib
        gsum = df_a.groupby('fidx').sum()
        gsum = gsum[gsum['lib'] >= 500.0]
        lt = np.log2(1.0 + gsum[avail].div(gsum['lib'], axis=0) * 1e4)
        lt.index = [f_to_uid[int(f)] for f in lt.index]
        lt['ptc_log_lib'] = np.log1p(gsum['lib'].to_numpy(float))
        ptc_prog[sec] = pd.DataFrame({k: lt[PROG_DEFS[k]].mean(1) for k in pnames}, index=lt.index)
        ptc_prog[sec]['ptc_log_lib'] = lt['ptc_log_lib']

    f_loads = {seg: [] for seg in PT_SEGS}
    for seg in PT_SEGS:
        for sec in AKI:
            sub = pt_df[pt_df['sample'].eq(sec) & pt_df['segment_class'].eq(seg)]
            sub = sub.loc[sub.index.intersection(ptc_prog[sec].index)]
            pf = ptc_prog[sec].loc[sub.index]
            tx = np.floor(sub['x_um'].to_numpy(float) / 500.0).astype(int)
            ty = np.floor(sub['y_um'].to_numpy(float) / 500.0).astype(int)
            tdum = pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in zip(tx, ty)]), drop_first=True).to_numpy(float)
            cov = np.column_stack([pf['ptc_log_lib'].to_numpy(float), r9.bs_design(sub['depth'].to_numpy(float), 5),
                                   row._poly_design(sub['t_blind6'].to_numpy(float), 5), tdum])
            _, _, vt = np.linalg.svd(zscore(resid(cov, pf[pnames].to_numpy(float))), full_matrices=False)
            v = vt[0].copy()
            if v[pnames.index('Dediff')] < 0:
                v = -v
            f_loads[seg].append(v)
        f_loads[seg] = np.array(f_loads[seg])

    # Panel g: self-contained 0-600 um spatial correlogram in PT-S2 (controlling t_blind6 + depth + log_lib)
    dist_bins = [(0.0, 60.0), (60.0, 120.0), (120.0, 200.0), (200.0, 300.0), (300.0, 450.0), (450.0, 600.0)]
    g_targets = ['Fibrinogen', 'Spp1', 'Dediff', 'E2F', 'KIM1']
    corr_rows = []
    for sec in ALL_SEC:
        m2 = (pt_df['sample'].eq(sec) & pt_df['segment_class'].eq('PT-S2')).to_numpy()
        sub2 = pt_df.iloc[m2]
        xy2 = sub2[['x_um', 'y_um']].to_numpy(float)
        cov2 = np.column_stack([sub2['log_lib'].to_numpy(float), r9.bs_design(sub2['depth'].to_numpy(float), 5),
                                row._poly_design(sub2['t_blind6'].to_numpy(float), 5)])
        R2 = resid(cov2, prog_df.iloc[m2][g_targets].to_numpy(float))
        R2 = (R2 - R2.mean(0)) / np.maximum(R2.std(0, ddof=1), 1e-8)
        tr2 = cKDTree(xy2)
        pairs_hi = {hi: tr2.query_pairs(hi, output_type='ndarray') for _, hi in dist_bins}
        for lo, hi in dist_bins:
            p_arr = pairs_hi[hi]
            if len(p_arr) == 0:
                continue
            d = np.linalg.norm(xy2[p_arr[:, 0]] - xy2[p_arr[:, 1]], axis=1)
            mk = (d > lo) & (d <= hi)
            if mk.sum() < 30:
                continue
            ia, ib = p_arr[mk, 0], p_arr[mk, 1]
            r_mid = 0.5 * (lo + hi)
            for j, tgt in enumerate(g_targets):
                corr_rows.append({'sample': sec, 'r_mid_um': r_mid, 'target': tgt,
                                  'r': float(np.mean(R2[ia, j] * R2[ib, j]))})
    corr_df = pd.DataFrame(corr_rows)

    # Panel h F-073 scatter
    cpm_sec = {}
    for sec in ALL_SEC:
        m = pt_df['sample'].eq(sec).to_numpy()
        c = np.asarray(X_pt_cnt[m].sum(0)).ravel().astype(float)
        cpm_sec[sec] = 1e6 * c / c.sum()
    cpm_ctrl = 0.5 * (cpm_sec['Ctrl1A2'] + cpm_sec['Ctrl1A4'])
    lfc2 = np.log2((cpm_sec['IR2A2'] + 1.0) / (cpm_ctrl + 1.0))
    lfc4 = np.log2((cpm_sec['IR2A4'] + 1.0) / (cpm_ctrl + 1.0))
    det2 = np.asarray((X_pt_cnt[pt_df['sample'].eq('IR2A2').to_numpy()] > 0).mean(0)).ravel()
    det4 = np.asarray((X_pt_cnt[pt_df['sample'].eq('IR2A4').to_numpy()] > 0).mean(0)).ravel()
    h_idx = np.where((lfc2 >= 1.0) & (lfc4 >= 1.0) & (det2 >= 0.10) & (det4 >= 0.10) & (~np.isin(var_names, list(NON_PT_EXCLUDE))))[0]
    h_genes = var_names[h_idx]

    v1_tub = {}
    for sec in AKI:
        m = (pt_df['sample'].eq(sec) & pt_df['segment_class'].eq('PT-S2')).to_numpy()
        sub = pt_df.iloc[m]
        cov = np.column_stack([sub['log_lib'].to_numpy(float), r9.bs_design(sub['depth'].to_numpy(float), 5),
                               row._poly_design(sub['t_blind6'].to_numpy(float), 5)])
        _, _, vt = np.linalg.svd(zscore(resid(cov, prog_df.iloc[m][pnames].to_numpy(float))), full_matrices=False)
        v = vt[0].copy()
        if v[pnames.index('Dediff')] < 0:
            v = -v
        v1_tub[sec] = v

    pr2_aki, mi_aki, rpc1_aki = [], [], []
    for sec in AKI:
        m = pt_df['sample'].eq(sec).to_numpy()
        sub = pt_df.iloc[m]
        seg_d = pd.get_dummies(sub['segment_class'], drop_first=True).to_numpy(float)
        cov_no = np.column_stack([sub['log_lib'].to_numpy(float), sub['log_area'].to_numpy(float),
                                  r9.bs_design(sub['depth'].to_numpy(float), 5), seg_d])
        cov_fu = np.column_stack([cov_no, r9.bs_design(sub['t_blind6'].to_numpy(float), 6)])
        Yh = X_pt_log[m][:, h_idx].toarray() / np.log(2.0)
        R_no, R_fu = resid(cov_no, Yh), resid(cov_fu, Yh)
        pr2_aki.append(1.0 - np.sum(R_fu ** 2, axis=0) / np.maximum(np.sum(R_no ** 2, axis=0), 1e-12))
        mi_aki.append(morans_i_k6(sub[['x_um', 'y_um']].to_numpy(float), R_fu))

        m2 = (pt_df['sample'].eq(sec) & pt_df['segment_class'].eq('PT-S2')).to_numpy()
        sub2 = pt_df.iloc[m2]
        tx = np.floor(sub2['x_um'].to_numpy(float) / 500.0).astype(int)
        ty = np.floor(sub2['y_um'].to_numpy(float) / 500.0).astype(int)
        tdum = pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in zip(tx, ty)]), drop_first=True).to_numpy(float)
        cov2 = np.column_stack([sub2['log_lib'].to_numpy(float), r9.bs_design(sub2['depth'].to_numpy(float), 5),
                                row._poly_design(sub2['t_blind6'].to_numpy(float), 5), tdum])
        v_u = v1_tub['IR2A4'] if sec == 'IR2A2' else v1_tub['IR2A2']
        pc1 = zscore(resid(cov2, prog_df.iloc[m2][pnames].to_numpy(float))) @ v_u
        R2 = resid(cov2, X_pt_log[m2][:, h_idx].toarray() / np.log(2.0))
        pc1_n = (pc1 - pc1.mean()) / max(np.linalg.norm(pc1 - pc1.mean()), 1e-12)
        rn = np.linalg.norm(R2, axis=0)
        rpc1_aki.append(np.where(rn > 1e-12, (pc1_n @ R2) / np.maximum(rn, 1e-12), 0.0))

    h_df = pd.DataFrame({
        'gene': h_genes,
        'pr2': 0.5 * (pr2_aki[0] + pr2_aki[1]),
        'mi': 0.5 * (mi_aki[0] + mi_aki[1]),
        'rpc1': 0.5 * (rpc1_aki[0] + rpc1_aki[1]),
    })
    return b_s12, b_s23, bin_c, e_curves, pnames, f_loads, corr_df, h_df


def draw_row_eh(fig, row_top: float, data):
    b_s12, b_s23, bin_c, e_curves, pnames, f_loads, corr_df, h_df = data

    # Geometry for 4 crisp panels across 183 mm width
    head_y = row_top + 0.5
    plot_top = row_top + 7.5
    plot_h = 41.0

    # --- Panel e: Continuous injury waves along COAST (pastel S1/S2/S3 matching b & d!) ---
    heading(fig, 'e', 'Continuous injury waves', 1.5, head_y)
    ax_e = axes_at(fig, 11.0, plot_top, 35.5, plot_h)
    ax_e.axvspan(0.05, b_s12, color=S1_BG, alpha=0.9, zorder=0)
    ax_e.axvspan(b_s12, b_s23, color=S2_BG, alpha=0.9, zorder=0)
    ax_e.axvspan(b_s23, 0.95, color=S3_BG, alpha=0.9, zorder=0)
    ax_e.axvline(b_s12, color='#B8C0C8', ls='--', lw=0.5)
    ax_e.axvline(b_s23, color='#B8C0C8', ls='--', lw=0.5)
    e_styles = [
        ('Fibrinogen', '#2C6FAC', '-', 'Fibrinogen'),
        ('Spp1', '#3B8EA5', '-', 'Spp1'),
        ('KIM1', '#C0392B', '-', 'KIM-1'),
        ('Dediff', '#922B21', '--', 'Dediff.'),
        ('Buse_STC', '#D48623', '-', 'Buse STC'),
        ('E2F', '#6F3785', '-', 'E2F'),
    ]
    for p, col, ls, lbl in e_styles:
        aki_m = np.nanmean(e_curves[p]['aki'], axis=0)
        aki_lo, aki_hi = np.nanmin(e_curves[p]['aki'], axis=0), np.nanmax(e_curves[p]['aki'], axis=0)
        ctrl_m = np.nanmean(e_curves[p]['ctrl'], axis=0)
        ax_e.fill_between(bin_c, aki_lo, aki_hi, color=col, alpha=0.13, lw=0)
        ax_e.plot(bin_c, aki_m, color=col, ls=ls, lw=1.1, label=lbl)
        if p in ('Fibrinogen', 'KIM1'):
            ax_e.plot(bin_c, ctrl_m, color='#B0B0B0', ls='--', lw=0.6, zorder=1)
    ax_e.axhline(0, color='#888888', lw=0.5, ls=':')
    ax_e.text(0.20, 1.03, 'S1', ha='center', fontsize=5.0, color='#3B6998', weight='bold')
    ax_e.text(0.5 * (b_s12 + b_s23), 1.03, 'S2', ha='center', fontsize=5.0, color='#3B7A4B', weight='bold')
    ax_e.text(0.84, 1.03, 'S3', ha='center', fontsize=5.0, color='#A8652B', weight='bold')
    ax_e.set(xlim=(0.05, 0.95), ylim=(-0.06, 1.28), xticks=[0.2, 0.5, 0.8], yticks=[0.0, 0.5, 1.0],
             xlabel='PT position', ylabel='AKI − control (frac. peak)')
    ax_e.legend(loc='upper center', bbox_to_anchor=(0.50, 1.01), ncol=3,
                columnspacing=0.4, handlelength=0.9, handletextpad=0.25, labelspacing=0.14, fontsize=4.4)

    # --- Panel f: Same trade-off at fixed position (PC1 across S1, S2, S3 in PT cells) ---
    heading(fig, 'f', 'Same trade-off at fixed position', 52.0, head_y)
    ax_f = axes_at(fig, 65.5, plot_top, 31.5, plot_h)
    order = np.argsort(f_loads['PT-S2'].mean(0))
    y_pos = np.arange(len(pnames))
    seg_cols = {'PT-S1': '#2C6FAC', 'PT-S2': '#1D1D1D', 'PT-S3': '#C0392B'}
    seg_off = {'PT-S1': -0.22, 'PT-S2': 0.0, 'PT-S3': 0.22}
    seg_mk = {'PT-S1': 's', 'PT-S2': 'o', 'PT-S3': '^'}
    ax_f.axvline(0, color='#666666', lw=0.55)
    ax_f.axvspan(-0.56, 0, color='#EBF2FA', alpha=0.55, zorder=0)
    ax_f.axvspan(0, 0.56, color='#FCEEEB', alpha=0.55, zorder=0)
    s2_mean = f_loads['PT-S2'].mean(0)[order]
    ax_f.barh(y_pos, s2_mean, height=0.56, color=['#2C6FAC' if v < 0 else '#C0392B' for v in s2_mean], alpha=0.22, zorder=1)
    for seg in PT_SEGS:
        vals = f_loads[seg][:, order]
        ax_f.scatter(vals[0], y_pos + seg_off[seg], s=9, color=seg_cols[seg], marker=seg_mk[seg], edgecolor='white', lw=0.25, zorder=3, label=seg)
        ax_f.scatter(vals[1], y_pos + seg_off[seg], s=9, color=seg_cols[seg], marker=seg_mk[seg], edgecolor='white', lw=0.25, zorder=3)
    pretty_p = {'Fibrinogen': 'Fibrinogen', 'Spp1': 'Spp1', 'Acute_phase': 'Acute-phase', 'FAO': 'FAO',
                'Arrest': 'Arrest', 'KIM1': 'KIM-1', 'Proliferation': 'Proliferation',
                'E2F': 'E2F targets', 'Dediff': 'Dediff.'}
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels([pretty_p[pnames[i]] for i in order], fontsize=5.1)
    ax_f.set(xlim=(-0.56, 0.56), ylim=(-0.65, 9.05), xticks=[-0.4, 0.0, 0.4], xlabel='PC1 loading (PT cells)')
    ax_f.text(-0.52, 8.5, '← Secretory', color='#2C6FAC', fontsize=4.7, weight='bold')
    ax_f.text(0.52, 8.5, 'Dediff./cyc. →', color='#C0392B', fontsize=4.7, weight='bold', ha='right')
    ax_f.legend(loc='lower right', handletextpad=0.2, labelspacing=0.18, fontsize=4.7)

    # --- Panel g: Multi-scale 2D spatial decay in PT-S2 ---
    heading(fig, 'g', 'Multi-scale 2D decay', 101.5, head_y)
    ax_g = axes_at(fig, 109.5, plot_top, 31.0, plot_h)
    g_progs = [
        ('Fibrinogen', '#2C6FAC', 'Fibrinogen'),
        ('Spp1', '#3B8EA5', 'Spp1'),
        ('Dediff', '#922B21', 'Dediff.'),
        ('E2F', '#6F3785', 'E2F'),
        ('KIM1', '#C0392B', 'KIM-1'),
    ]
    ax_g.axhline(0, color='#888888', lw=0.5, ls=':')
    for p, col, lbl in g_progs:
        sub_a = corr_df[(corr_df['sample'].isin(AKI)) & (corr_df['target'] == p)].groupby('r_mid_um')['r'].agg(['mean', 'min', 'max']).reset_index()
        ax_g.fill_between(sub_a['r_mid_um'], sub_a['min'], sub_a['max'], color=col, alpha=0.14, lw=0)
        ax_g.plot(sub_a['r_mid_um'], sub_a['mean'], color=col, lw=1.1, marker='o', ms=1.7, label=lbl)
        if p == 'Fibrinogen':
            sub_c = corr_df[(corr_df['sample'].isin(CTRL)) & (corr_df['target'] == p)].groupby('r_mid_um')['r'].mean().reset_index()
            ax_g.plot(sub_c['r_mid_um'], sub_c['r'], color='#8C96A0', lw=0.8, ls='--', label='Ctrl (Fib)')
    ax_g.set(xlim=(35, 555), ylim=(-0.04, 0.42), xticks=[100, 300, 500], yticks=[0.0, 0.2, 0.4],
             xlabel='Distance in PT-S2 (µm)', ylabel='Spatial correlation (r)')
    ax_g.legend(loc='upper right', handlelength=1.0, handletextpad=0.25, labelspacing=0.18, fontsize=4.6)

    # --- Panel h: Genome-wide 2D patchiness across the PC1 continuum (Secretory <- 0 -> Dediff./cyc.) ---
    heading(fig, 'h', '2D patchiness along the axis', 143.5, head_y)
    ax_h = axes_at(fig, 151.5, plot_top, 29.0, plot_h)
    ax_h.axvline(0.0, color='#666666', lw=0.55)
    ax_h.axhline(0.10, color='#C0C5CE', ls=':', lw=0.5)
    ax_h.axvspan(-0.78, 0.0, color='#EBF2FA', alpha=0.50, zorder=0)
    ax_h.axvspan(0.0, 0.55, color='#FCEEEB', alpha=0.50, zorder=0)

    # Color directly by side of the continuum (matching Panel f!)
    h_plot = h_df.reindex(h_df['mi'].sort_values().index)
    pt_cols = np.where(h_plot['rpc1'] <= -0.05, '#2C6FAC',
              np.where(h_plot['rpc1'] >= 0.05, '#C0392B', '#A8B0B8'))
    ax_h.scatter(h_plot['rpc1'], h_plot['mi'], c=pt_cols, s=7.0, alpha=0.78,
                 edgecolors='white', linewidths=0.18, zorder=2)

    ann_offsets = {
        'Spp1': (0.11, -0.022), 'Fgg': (0.10, 0.014), 'Fga': (-0.09, 0.022),
        'Clu': (-0.18, 0.020), 'Mt1': (-0.22, 0.010), 'Mt2': (-0.23, -0.016),
        'Havcr1': (-0.06, 0.026), 'Krt20': (0.04, 0.020), 'Anxa3': (0.03, 0.018),
        'Mki67': (0.01, -0.020), 'Cdkn1a': (-0.05, -0.022),
    }
    for g, (dx, dy) in ann_offsets.items():
        r_g = h_df[h_df['gene'] == g]
        if len(r_g) == 1:
            gx, gy, gc = float(r_g['rpc1'].iloc[0]), float(r_g['mi'].iloc[0]), float(r_g['rpc1'].iloc[0])
            tcol = '#124E78' if gc < -0.05 else ('#922B21' if gc > 0.05 else '#333333')
            ax_h.annotate(g, (gx, gy), xytext=(gx + dx, gy + dy), fontsize=4.6, weight='bold', color=tcol,
                          style='italic', zorder=5,
                          arrowprops=dict(arrowstyle='-', color='#888888', lw=0.35, shrinkA=0, shrinkB=1.5))
    ax_h.set(xlim=(-0.76, 0.50), ylim=(-0.02, 0.365),
             xticks=[-0.6, -0.3, 0.0, 0.3], yticks=[0.0, 0.1, 0.2, 0.3],
             xlabel='PT-S2 PC1 correlation (r)', ylabel="Residual 2D Moran's I")
    ax_h.text(-0.72, 0.345, '← Secretory', color='#2C6FAC', fontsize=4.7, weight='bold', va='top')
    ax_h.text(0.47, 0.345, 'Dediff./cyc. →', color='#C0392B', fontsize=4.7, weight='bold', va='top', ha='right')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draft-figures', default=str(REPO / 'pseudonephron_supplementary_draft2 2.pdf'))
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args()

    results_root = Path(args.results_root)
    out_dir = results_root / 'paper_figures/fig4/draft2_assembly'
    out_dir.mkdir(parents=True, exist_ok=True)

    style()
    print('[1] Extracting Draft 2 Fig. 4 panels a–d...')
    rgb = source_image_fig4(Path(args.draft_figures))
    print('[2] Computing audited e–h panels from current COAST v4fix + bin2cell PT_cell_only...')
    data = compute_row_data(results_root)

    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), dpi=300, facecolor='white')
    row_top = plot_source_ad(fig, rgb)
    print(f'[3] Drawing e–h row at top={row_top:.1f} mm on {WIDTH_MM:.0f}x{HEIGHT_MM:.0f} mm page...')
    draw_row_eh(fig, row_top + 1.5, data)

    out_png = out_dir / 'fig4_draft2_complete.png'
    out_pdf = out_dir / 'fig4_draft2_complete.pdf'
    fig.savefig(out_png, dpi=300, facecolor='white')
    fig.savefig(out_pdf, facecolor='white')
    plt.close(fig)
    print(f'Saved {out_png} and {out_pdf}')


if __name__ == '__main__':
    main()
