"""Assemble full-page Draft 2 manuscript Fig. 4 (Mouse AKI) from Draft 2 panels a–d
and the new audited final row e–h ("Two Geometries & Pan-PT Continuum").

Takes panels a–d and their shared legend from page 7 of the supplied Draft 2 figure
PDF (`pseudonephron_supplementary_draft2 2.pdf`), without the BCAA and E2F rows of
panel d, then draws panels e–h directly underneath in the exact Draft 2 typography, pastel S1/S2/S3 shading,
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
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
from PIL import Image
from scipy.interpolate import BSpline
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))

import fig5_aki_last_row as row

WIDTH_MM, HEIGHT_MM = 183.0, 221.0
D_SHIFT = 29     # raster rows between the headings of panels c and d
CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
ALL_SEC = CTRL + AKI
PT_SEGS = ('PT-S1', 'PT-S2', 'PT-S3')
DATA_ROOT = Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data')))
B2C_DIR = DATA_ROOT / 'bin2cell' / 'mouse_bundle' / '02_qc_integration_annotation_composition' / 'checkpoints'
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


def bs_design(x: np.ndarray, df: int = 5) -> np.ndarray:
    """Cubic B-spline basis with quantile knots (intercept dropped)."""
    x = np.asarray(x, dtype=float)
    n_int = max(1, df - 3)
    knots_int = np.quantile(x, np.linspace(0, 1, n_int + 2)[1:-1])
    lo, hi = float(x.min()), float(x.max())
    knots = np.r_[np.repeat(lo, 4), knots_int, np.repeat(hi, 4)]
    return BSpline.design_matrix(x, knots, 3).toarray()[:, 1:]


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


def drop_aki_only_rows(rgb: np.ndarray) -> np.ndarray:
    """Panel d with its six healthy programs only: the BCAA and E2F rows go (E2F targets are in panel e),
    the x-axis labels move up under the sixth row, and the panel drops to the height of panel c."""
    out = rgb.copy()
    out[2075:2602, 1338:] = 255
    out[2075:2157, 1338:] = rgb[2519:2601, 1338:]
    for rows, col in ((slice(1040, 2160), 1378), (slice(966, 1040), 1364)):
        block = out[rows, col:].copy()
        out[rows, col:] = 255
        out[rows.start + D_SHIFT:rows.stop + D_SHIFT, col:] = block
    out[2788:, 1630:] = 255     # legend entry used only by the removed rows
    return out


AD_ROWS, AD_LEGEND_ROWS, AD_COLS = 2250, 74, 2881   # rows of panels a–d and of the legend kept from the 2881-px-wide raster


def ad_height_mm() -> float:
    """Height of the a–d block that plot_source_ad places (its two images and the 0.6 mm pad, from top = 1 mm)."""
    return 1.0 + WIDTH_MM * AD_ROWS / AD_COLS + .6 + WIDTH_MM * AD_LEGEND_ROWS / AD_COLS


def plot_previous_ad(fig, png: Path) -> float:
    """Reuse panels a–d exactly as a previous run of this script placed them: the full-width strip above the e–h headings."""
    rgb = np.asarray(Image.open(png).convert('RGB'))
    if abs(rgb.shape[0] / rgb.shape[1] - HEIGHT_MM / WIDTH_MM) > 1e-3:
        raise ValueError(f'{png} is not a {WIDTH_MM:.0f} x {HEIGHT_MM:.0f} mm assembly of this script')
    top = ad_height_mm(); rows = int(round(top / HEIGHT_MM * rgb.shape[0]))
    ax = axes_at(fig, 0.0, 0.0, WIDTH_MM, rows / rgb.shape[0] * HEIGHT_MM)
    ax.imshow(rgb[:rows], interpolation='nearest', aspect='auto'); ax.set_axis_off()
    return top


def plot_source_ad(fig, rgb: np.ndarray) -> float:
    """Place panels a–d and a tightly cropped shared legend from the draft raster."""
    rgb = drop_aki_only_rows(rgb)
    top = 1.0
    for sl, pad in ((slice(40, 40 + AD_ROWS), 0.6), (slice(2750, 2750 + AD_LEGEND_ROWS), 0.0)):
        data = rgb[sl]
        h = WIDTH_MM * data.shape[0] / data.shape[1]
        ax = axes_at(fig, 0.0, top, WIDTH_MM, h)
        ax.imshow(data, interpolation='nearest')
        ax.set_axis_off()
        if sl.start == 40:
            # Original raster positions below the transporter gene labels in panel c.
            for y, label in zip((1335, 1497, 1659, 1821, 1983, 2145),
                                ('Monocarboxylates', 'Glucose', 'Cystine', 'Neutral amino acids',
                                 'Organic anions', 'Organic anions')):
                ax.text(344, y-sl.start, label, ha='right', va='top', fontsize=5.2, color='#464646')
        top += h + pad
    return top


def injury_program_curves(pt_df, counts, genes, hallmark_e2f):
    """Fit the six panel-e programs on the original COAST PT coordinate."""
    import coast

    programs = {p: PROG_DEFS[p] for p in ('Fibrinogen', 'Spp1', 'KIM1', 'Dediff')}
    programs.update(Buse_STC=BUSE_STC, E2F=hallmark_e2f)
    selected = sorted(set().union(*map(set, programs.values())))
    indices = pd.Index(genes).get_indexer(selected)
    if (indices < 0).any():
        raise ValueError('A required injury-program gene is absent from the counts')
    obs = pt_df[['sample', 't_ref']].copy()
    obs['library'] = np.asarray(counts.sum(1)).ravel()
    a = ad.AnnData(counts[:, indices].astype(np.float32), obs=obs,
                   var=pd.DataFrame(index=selected))
    a.layers['counts'] = a.X
    limits = np.percentile(obs['t_ref'], [5, 95])
    section_ranges = obs.groupby('sample', observed=True)['t_ref'].agg(['min', 'max'])
    lo = max(.05, limits[0], section_ranges['min'].max())
    hi = min(.95, limits[1], section_ranges['max'].min())
    fitted = coast.tl.fit_curves(a, selected, x='t_ref', sample_key='sample',
                                 library='library', limits=(lo, hi), n_points=201,
                                 n_jobs=6)
    # fit_curves returns log2 fitted counts per 10,000. Keep the same +1
    # transform as the per-tubule log-normalized scores used in panels f–h.
    fitted = np.logaddexp(0, fitted * np.log(2)) / np.log(2)
    grid = fitted.columns.to_numpy(float)
    curves = {}
    for program, members in programs.items():
        profiles = np.stack([fitted.loc[s].loc[members].to_numpy(float) for s in ALL_SEC])
        complete = np.isfinite(profiles).all(axis=(0, 2))
        if not complete.any():
            raise ValueError(f'No complete GAM profiles for {program}')
        if not complete.all():
            dropped = np.asarray(members)[~complete]
            print(f'[Fig 4e] {program}: incomplete GAMs for {", ".join(dropped)}')
        profiles = profiles[:, complete].mean(1)
        reference = profiles[:2].mean(0)
        induction = profiles - reference
        peak = float(induction[2:].mean(0).max())
        if peak <= 0:
            raise ValueError(f'No positive mean induction for {program}')
        curves[program] = {'ctrl': induction[:2] / peak, 'aki': induction[2:] / peak}
        position = float(grid[np.argmax(induction[2:].mean(0))])
        print(f'[Fig 4e] {program}: {int(complete.sum())}/{len(members)} genes, mean AKI peak {position:.4f}')
    return grid, curves


def compute_row_data(results_root: Path, axis_path: Path | None = None):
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
    ps_all['t_ref'] = np.nan
    ps_all.loc[pt_m, 't_ref'] = row._normalize_pt_axis(ps_all.loc[pt_m], 'pseudospace')

    pt_idx = np.where(pt_m.to_numpy())[0]
    pt_df = ps_all.iloc[pt_idx].copy()
    var_names = np.array(qc.var_names)
    X_pt_cnt = qc.layers['counts'][pt_idx].tocsr()
    X_pt_log = qc.layers['lognorm'][pt_idx].tocsr()
    del qc

    pnames = list(PROG_DEFS.keys())
    # Match Fig. 4d's MSigDB Hallmark E2F Targets gene set for Panel e
    import json
    _hm = json.loads((DATA_ROOT / 'mouse_vs_human/pathway_gene_sets/MSigDB_Hallmark_2020.json').read_text())
    _e2f_key = next(k for k in _hm if 'E2F' in k.upper())
    _orth = pd.read_csv(results_root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    hallmark_e2f = sorted(set(_orth.loc[_orth['human_symbol'].isin(_hm[_e2f_key]), 'mouse_symbol']) & set(var_names))

    all_pg = sorted({g for gs in PROG_DEFS.values() for g in gs})
    pg_idx = [np.where(var_names == g)[0][0] for g in all_pg]
    expr_pg = pd.DataFrame(X_pt_log[:, pg_idx].toarray() / np.log(2.0), index=pt_df.index, columns=all_pg)
    prog_df = pd.DataFrame({k: expr_pg[gs].mean(1) for k, gs in PROG_DEFS.items()}, index=pt_df.index)
    # Match the control-referenced segment boundaries of panels a–d.
    b_s12, b_s23 = 0.331, 0.664
    bin_c, e_curves = injury_program_curves(pt_df, X_pt_cnt, var_names, hallmark_e2f)

    # Panel f pan-PT PC1 loadings in strict PT_cell_only
    ct = pd.read_parquet(B2C_DIR / 'cell_to_tubule.parquet')
    ct['sample_norm'] = ct['sample'].str.replace('_', '', regex=False)
    ptc_prog = {}
    for sec, b2n in [('IR2A2', 'IR_2A2'), ('IR2A4', 'IR_2A4')]:
        ac = ad.read_h5ad(B2C_DIR / f'{b2n}_filtered.h5ad')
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
            cov = np.column_stack([pf['ptc_log_lib'].to_numpy(float), bs_design(sub['depth'].to_numpy(float), 5),
                                   row._poly_design(sub['t_ref'].to_numpy(float), 5), tdum])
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
        cov2 = np.column_stack([sub2['log_lib'].to_numpy(float), bs_design(sub2['depth'].to_numpy(float), 5),
                                row._poly_design(sub2['t_ref'].to_numpy(float), 5)])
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
        cov = np.column_stack([sub['log_lib'].to_numpy(float), bs_design(sub['depth'].to_numpy(float), 5),
                               row._poly_design(sub['t_ref'].to_numpy(float), 5)])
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
                                  bs_design(sub['depth'].to_numpy(float), 5), seg_d])
        cov_fu = np.column_stack([cov_no, bs_design(sub['t_ref'].to_numpy(float), 6)])
        Yh = X_pt_log[m][:, h_idx].toarray() / np.log(2.0)
        R_no, R_fu = resid(cov_no, Yh), resid(cov_fu, Yh)
        pr2_aki.append(1.0 - np.sum(R_fu ** 2, axis=0) / np.maximum(np.sum(R_no ** 2, axis=0), 1e-12))
        mi_aki.append(morans_i_k6(sub[['x_um', 'y_um']].to_numpy(float), R_fu))

        m2 = (pt_df['sample'].eq(sec) & pt_df['segment_class'].eq('PT-S2')).to_numpy()
        sub2 = pt_df.iloc[m2]
        tx = np.floor(sub2['x_um'].to_numpy(float) / 500.0).astype(int)
        ty = np.floor(sub2['y_um'].to_numpy(float) / 500.0).astype(int)
        tdum = pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in zip(tx, ty)]), drop_first=True).to_numpy(float)
        cov2 = np.column_stack([sub2['log_lib'].to_numpy(float), bs_design(sub2['depth'].to_numpy(float), 5),
                                row._poly_design(sub2['t_ref'].to_numpy(float), 5), tdum])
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


# Distinct hue families for the two injury programmes; blue/red in a–d denote condition.
SECRETORY, CYCLING = '#167C78', '#76479B'
PROG_STYLES = {
    'Fibrinogen': (SECRETORY, '-', 'Fga/b/g (fibrinogen)'),
    'Spp1': ('#48A09A', '--', 'Spp1'),
    'KIM1': (CYCLING, '-', 'Havcr1 (KIM-1)'),
    'Dediff': ('#4D2E75', '--', 'Dediff.'),
    'Buse_STC': ('#B17DBA', '-.', 'STC markers'),
    'E2F': ('#A084C6', ':', 'E2F'),
}
CTRL_STYLE = ('#83898D', ':', 'Control')


def injury_axis_labels(fig, left, width, top):
    fig.text(left/WIDTH_MM, 1-top/HEIGHT_MM, 'Fibrinogen-rich', fontsize=5.3,
             color=SECRETORY, weight='bold', va='top')
    fig.text((left+width)/WIDTH_MM, 1-top/HEIGHT_MM, 'Dediff./cycling', fontsize=5.3,
             color=CYCLING, weight='bold', ha='right', va='top')


def draw_programs(fig, plot_top, plot_h, b_s12, b_s23, bin_c, e_curves):
    """e — one track per program, both kidneys of each condition, ordered by mean AKI peak."""
    x, w, gap = 14.5, 32.0, .8
    strip = (plot_h - 5 * gap) / 6
    values = np.concatenate([a.ravel() for v in e_curves.values() for a in v.values()])
    ylim = (min(-.18, np.nanmin(values) - .015), max(1.25, np.nanmax(values) + .035))
    mean = {p: np.nanmean(v['aki'], axis=0) for p, v in e_curves.items()}
    fig.text((x + w / 2) / WIDTH_MM, 1 - (plot_top - 7.0) / HEIGHT_MM, 'Induction (fraction of AKI peak)',
             fontsize=5.4, ha='center', va='top')
    regions = ((.05, b_s12, S1_BG, 'S1', '#3B6998'), (b_s12, b_s23, S2_BG, 'S2', '#3B7A4B'),
               (b_s23, .95, S3_BG, 'S3', '#A8652B'))
    for lo, hi, _, lab, col in regions:
        fig.text((x + w * ((lo + hi) / 2 - .05) / .9) / WIDTH_MM, 1 - (plot_top - 2.8) / HEIGHT_MM, lab,
                 fontsize=5.4, color=col, ha='center', va='top')
    axes, peaks = [], []
    for i, p in enumerate(sorted(e_curves, key=lambda k: np.nanargmax(mean[k]))):
        ax = axes_at(fig, x, plot_top + i * (strip + gap), w, strip)
        for lo, hi, bg, *_ in regions:
            ax.axvspan(lo, hi, color=bg, alpha=.85, lw=0, zorder=0)
        ax.axhline(0, c='#AAAAAA', lw=.4, ls=':')
        for cond, col in (('ctrl', '#235B82'), ('aki', '#CC3024')):
            for curve, ls in zip(e_curves[p][cond], ('-', '--')):
                ax.plot(bin_c, curve, c=col, ls=ls, lw=.8)
        k = int(np.nanargmax(mean[p]))
        peaks.append((bin_c[k], mean[p][k]))
        ax.plot(*peaks[-1], marker='o', ms=3.1, mfc='white', mec='#222222', mew=.65,
                ls='none', zorder=6, clip_on=False)
        ax.set(xlim=(.05, .95), ylim=ylim, yticks=[0, 1], xticks=[.2, .5, .8])
        ax.tick_params(labelsize=5, length=1.3)
        ax.tick_params(axis='y', pad=1)
        if i < 5:
            ax.tick_params(axis='x', labelbottom=False, bottom=False)
        else:
            ax.set_xlabel('PT position')
        lab = {'E2F': 'E2F targets', 'KIM1': 'Havcr1\n(KIM-1)', 'Fibrinogen': 'Fga/b/g\n(fibrinogen)'}.get(p, PROG_STYLES[p][2])
        fig.text((x - 3.1) / WIDTH_MM, 1 - (plot_top + i * (strip + gap) + strip / 2) / HEIGHT_MM, lab,
                 fontsize=5.4, ha='right', va='center', linespacing=1.0, color=SECRETORY if p in ('Fibrinogen', 'Spp1') else CYCLING)
        axes.append(ax)
    link = dict(color='#777777', ls=':', lw=.65)
    for up, low, pa, pb in zip(axes[:-1], axes[1:], peaks[:-1], peaks[1:]):
        fig.add_artist(ConnectionPatch(pa, pb, coordsA='data', coordsB='data', axesA=up, axesB=low,
                                       arrowstyle='-', shrinkA=2, shrinkB=2, clip_on=False, zorder=5, **link))
    fig.legend([Line2D([0], [0], marker='o', mfc='white', mec='#222222', ms=3.1, mew=.65, **link)],
               ['Mean AKI peak'], loc='upper center', bbox_transform=fig.transFigure,
               bbox_to_anchor=((x + w / 2) / WIDTH_MM, 1 - (plot_top + plot_h + 7.2) / HEIGHT_MM),
               fontsize=5.2, borderaxespad=0, handlelength=1.7, handletextpad=.35)
    return axes


def draw_row_eh(fig, row_top: float, data):
    b_s12, b_s23, bin_c, e_curves, pnames, f_loads, corr_df, h_df = data
    plot_top, plot_h = row_top + 13.5, 43.5
    heading(fig, 'e', 'Injury programs\nalong the PT', 1.5, row_top)
    heading(fig, 'f', 'Shared injury response\nacross PT segments', 51.0, row_top)
    heading(fig, 'g', 'Spatial extent of injury\nprograms within S2', 101.5, row_top)
    heading(fig, 'h', f'Spatial clustering across\n{len(h_df):,} AKI-induced genes', 143.5, row_top)
    axes_e = draw_programs(fig, plot_top, plot_h, b_s12, b_s23, bin_c, e_curves)

    # f — PC1 loadings; shapes encode anatomical segments, hue encodes sign.
    ax_f = axes_at(fig, 65.5, plot_top, 31.5, plot_h)
    order = np.argsort(f_loads['PT-S2'].mean(0))
    ypos, means = np.arange(len(order)), f_loads['PT-S2'].mean(0)[order]
    bound = max(.56, max(float(np.abs(a).max()) for a in f_loads.values()) + .025)
    ax_f.axvspan(-bound, 0, color=SECRETORY, alpha=.06, lw=0)
    ax_f.axvspan(0, bound, color=CYCLING, alpha=.06, lw=0)
    ax_f.axvline(0, color='#777777', lw=.55)
    ax_f.barh(ypos, means, height=.56, color=[SECRETORY if v < 0 else CYCLING for v in means], alpha=.20)
    markers = ['s', 'o', '^']
    for i, seg in enumerate(PT_SEGS):
        for vals in f_loads[seg][:, order]:
            ax_f.scatter(vals, ypos + (i - 1) * .22, s=10, marker=markers[i],
                         c=[SECRETORY if v < 0 else CYCLING for v in vals], edgecolor='white', lw=.25, zorder=3)
    pretty = {'Acute_phase': 'Acute phase', 'KIM1': 'Havcr1 (KIM-1)', 'E2F': 'E2F targets', 'Dediff': 'Dediff.',
              'Fibrinogen': 'Fga/b/g (fibrinogen)', 'Arrest': 'Cdkn1a (p21)'}
    ax_f.set_yticks(ypos, [pretty.get(pnames[i], pnames[i]) for i in order], fontsize=5.4)
    ax_f.set(xlim=(-bound, bound), ylim=(-.65, 8.65), xticks=[-.4, 0, .4], xlabel='Injury-axis loading (PC1)')
    ax_f.legend(handles=[Line2D([0], [0], marker=m, color='#555555', lw=0, ms=3, label=seg.replace('PT-', ''))
                         for m, seg in zip(markers, PT_SEGS)], loc='lower right', fontsize=5.2,
                handletextpad=.28, labelspacing=.12, borderpad=.25)
    injury_axis_labels(fig, 65.5, 31.5, plot_top - 3.4)

    # g — all six distance bins, including the first (0–60 µm).
    ax_g = axes_at(fig, 110.0, plot_top, 31.0, plot_h)
    ax_g.axhline(0, color='#AAAAAA', ls=':', lw=.5)
    for p in ('Fibrinogen', 'Spp1', 'KIM1', 'Dediff', 'E2F'):
        col, ls, lab = PROG_STYLES[p]
        sub = corr_df[corr_df['sample'].isin(AKI) & corr_df.target.eq(p)].groupby('r_mid_um').r.agg(['mean', 'min', 'max'])
        ax_g.fill_between(sub.index, sub['min'], sub['max'], color=col, alpha=.13, lw=0)
        ax_g.plot(sub.index, sub['mean'], color=col, ls=ls, lw=1.3 if p in ('Fibrinogen', 'KIM1') else .85,
                  marker='o', ms=1.6, label=lab)
    c = corr_df[corr_df['sample'].isin(CTRL) & corr_df.target.eq('Fibrinogen')].groupby('r_mid_um').r.mean()
    ax_g.plot(c.index, c, color='#777777', ls=':', lw=.8, label='Ctrl. Fib.')
    shown = corr_df[corr_df['sample'].isin(AKI)].r
    ax_g.set(xlim=(0, 565), ylim=(min(-.04, float(c.min()) - .015), max(.52, float(shown.max()) + .025)),
             xticks=[100, 300, 500], yticks=[0, .2, .4], xlabel='Tubule separation (µm)',
             ylabel='Residual spatial correlation')
    ax_g.legend(loc='lower center', bbox_to_anchor=(.5, 1.02), ncol=3, fontsize=5.0, handlelength=1.2,
                columnspacing=.5, handletextpad=.25, borderaxespad=0)

    # h — gene-level PC1 association and residual Moran's I.
    ax_h = axes_at(fig, 152.0, plot_top, 29.0, plot_h)
    ax_h.axvline(0, c='#999999', lw=.5)
    ax_h.axhline(0, c='#999999', lw=.5, ls=':')
    ax_h.scatter(h_df.rpc1, h_df.mi, s=4.5, alpha=.65, c='#B9B9B9', edgecolors='none')
    near = {'Spp1': (4, 3), 'Fga': (-3, -17), 'Fgg': (5, 7), 'Clu': (-11, 7), 'Mt1': (-14, 4)}
    right = {'Havcr1': .145, 'Krt20': .095, 'Mki67': .044, 'Cdkn1a': -.021}
    for gene in (*near, *right):
        r = h_df[h_df.gene.eq(gene)].iloc[0]
        col = SECRETORY if r.rpc1 < 0 else CYCLING
        ax_h.scatter(r.rpc1, r.mi, s=12, c=col, edgecolor='white', lw=.3, zorder=4)
        pos = dict(xytext=(.60, right[gene]), ha='right') if gene in right else \
            dict(xytext=near[gene], textcoords='offset points', ha='left')
        ax_h.annotate(gene, (r.rpc1, r.mi), va='center', fontsize=5.1, color=col, fontstyle='italic', zorder=5,
                      arrowprops=dict(arrowstyle='-', color='#999999', lw=.35, shrinkA=1, shrinkB=1), **pos)
    ax_h.set(xlim=(min(-.76, float(h_df.rpc1.min()) - .04), .65), ylim=(-.04, max(.365, float(h_df.mi.max()) + .025)),
             xticks=[-.6, -.3, 0, .3], yticks=[0, .1, .2, .3], xlabel='PC1 correlation (r)',
             ylabel='PT residual clustering (Moran’s I)')
    injury_axis_labels(fig, 152.0, 29.0, plot_top - 3.4)
    return axes_e, ax_f, ax_g, ax_h


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draft-figures', default=str(REPO / 'pseudonephron_supplementary_draft2 2.pdf'),
                   help='Draft 2 figure PDF with the original Fig. 4 raster, or a previous assembly PNG of this script whose a–d are reused')
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    p.add_argument('--axis-path', type=Path, help='Explicit coordinate file for the original manuscript comparison')
    p.add_argument('--output-stem', default='fig4_aki_complete')
    args = p.parse_args()

    results_root = Path(args.results_root)
    out_dir = results_root / 'paper_figures/fig4/draft2_assembly'
    out_dir.mkdir(parents=True, exist_ok=True)

    style()
    print('[1] Extracting Draft 2 Fig. 4 panels a–d...')
    src = Path(args.draft_figures)
    rgb = None if src.suffix.lower() == '.png' else source_image_fig4(src)
    print('[2] Computing audited e–h panels from current COAST v4fix + bin2cell PT_cell_only...')
    data = compute_row_data(results_root, args.axis_path)

    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), dpi=300, facecolor='white')
    row_top = plot_previous_ad(fig, src) if rgb is None else plot_source_ad(fig, rgb)
    print(f'[3] Drawing e–h row at top={row_top:.1f} mm on {WIDTH_MM:.0f}x{HEIGHT_MM:.0f} mm page...')
    draw_row_eh(fig, row_top + 1.5, data)
    out_png = out_dir / f'{args.output_stem}.png'
    out_pdf = out_dir / f'{args.output_stem}.pdf'
    fig.savefig(out_png, dpi=300, facecolor='white')
    fig.savefig(out_pdf, facecolor='white')
    fig.savefig(out_dir / f'{args.output_stem}.svg', dpi=300, facecolor='white')
    plt.close(fig)
    print(f'Saved {out_png} and {out_pdf}')


if __name__ == '__main__':
    main()
