#!/usr/bin/env python3
"""Supplementary Fig. 8 | Validation and spatial-geometry controls for Fig. 4e-h.

Four panels backing the Fig. 4e-h AKI two-scale injury-continuum Results text:
  a, Held-out interior-S2 prediction error reduction (%) by continuous COAST
     position (reference and 3,629-gene-withheld axes) in tubules and
     PT-assigned single cells.
  b, Variance partitioning of the pan-PT injury continuum (PC1): incremental
     R^2 (%) of COAST nephron position beyond 500-um tissue tiles, 500-um tiles
     beyond nephron position, shared variance, and cortical depth alone.
  c, Within-tubule single-cell coupling: cell-level correlation (after tubule
     fixed effects) between injury-programme expression and homeostatic PT
     identity inside individual AKI PT-S2 cross-sections.
  d, Within-tubule single-cell synchronization (intraclass correlation, ICC)
     across the nine injury and metabolic programmes in AKI PT-S2 tubules.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))

import fig4_draft2_assembly as f4
import fig5_aki_last_row as row

WIDTH_MM, HEIGHT_MM = 183.0, 146.0
CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
ALL_SEC = CTRL + AKI
PT_SEGS = ('PT-S1', 'PT-S2', 'PT-S3')

TEAL = '#1B7F79'
PURPLE = '#7A3E9D'
GREY = '#9A9A9A'
SLATE = '#4A6274'
AMBER = '#C87D20'

HOMEOSTATIC_PT = ['Slc34a1', 'Lrp2', 'Acsm2', 'Slc13a3', 'Pck1', 'Slc5a2', 'Slc22a6', 'Gpx3']
PROG_LABELS = {
    'Fibrinogen': 'Fibrinogen',
    'Spp1': 'Spp1',
    'Acute_phase': 'Acute phase',
    'FAO': 'FAO',
    'Arrest': 'Cdkn1a',
    'KIM1': 'KIM-1',
    'Proliferation': 'Proliferation',
    'E2F': 'E2F targets',
    'Dediff': 'Dediff.',
}


def axes_at(fig, x: float, top: float, w: float, h: float):
    return fig.add_axes([x / WIDTH_MM, 1.0 - (top + h) / HEIGHT_MM, w / WIDTH_MM, h / HEIGHT_MM])


def heading(fig, letter: str, title: str, x: float, top: float):
    fig.text(x / WIDTH_MM, 1.0 - top / HEIGHT_MM, letter, fontsize=9.0, weight='bold', va='top')
    fig.text((x + 4.2) / WIDTH_MM, 1.0 - top / HEIGHT_MM, title, fontsize=6.6, weight='bold', va='top')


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


def r2_ols(X: np.ndarray, y: np.ndarray) -> float:
    Xd = np.column_stack([np.ones(len(y)), X])
    beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    yhat = Xd @ beta
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return max(0.0, 1.0 - ss_res / max(ss_tot, 1e-12))


def cv_error_reduction(X_base: np.ndarray, X_add: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 0) -> float:
    """5-fold CV percentage reduction in MSE when adding X_add to X_base."""
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(y))
    folds = np.array_split(idx, n_splits)
    X_full = np.column_stack([X_base, X_add])
    mse_b, mse_f = [], []
    for k in range(n_splits):
        te = folds[k]
        tr = np.concatenate([folds[j] for j in range(n_splits) if j != k])
        Xb_tr = np.column_stack([np.ones(len(tr)), X_base[tr]])
        Xb_te = np.column_stack([np.ones(len(te)), X_base[te]])
        bb, *_ = np.linalg.lstsq(Xb_tr, y[tr], rcond=None)
        mse_b.append(float(np.mean((y[te] - Xb_te @ bb) ** 2)))

        Xf_tr = np.column_stack([np.ones(len(tr)), X_full[tr]])
        Xf_te = np.column_stack([np.ones(len(te)), X_full[te]])
        bf, *_ = np.linalg.lstsq(Xf_tr, y[tr], rcond=None)
        mse_f.append(float(np.mean((y[te] - Xf_te @ bf) ** 2)))
    return 100.0 * (1.0 - np.mean(mse_f) / max(np.mean(mse_b), 1e-12))


def compute_icc(values: np.ndarray, groups: np.ndarray) -> float:
    """One-way random-effects ICC(1) across tubules (each with >= 4 cells)."""
    df = pd.DataFrame({'y': values, 'g': groups})
    counts = df.groupby('g').size()
    keep = counts[counts >= 4].index
    df = df[df['g'].isin(keep)]
    if df['g'].nunique() < 20:
        return np.nan
    grand = df['y'].mean()
    grp = df.groupby('g')['y']
    ni = grp.size().to_numpy(float)
    mi = grp.mean().to_numpy(float)
    k = len(ni)
    N = ni.sum()
    ss_between = float(np.sum(ni * (mi - grand) ** 2))
    ss_within = float(np.sum((df['y'].to_numpy(float) - df.groupby('g')['y'].transform('mean').to_numpy(float)) ** 2))
    ms_between = ss_between / max(k - 1, 1)
    ms_within = ss_within / max(N - k, 1)
    n0 = (N - np.sum(ni ** 2) / N) / max(k - 1, 1)
    denom = ms_between + (n0 - 1.0) * ms_within
    return float(max(0.0, (ms_between - ms_within) / denom)) if denom > 1e-12 else np.nan


def compute_all(results_root: Path, data_root: Path) -> dict:
    ps_all = pd.read_parquet(results_root / 'coast_runs/aki/04_pseudospace/pseudospace.parquet')
    qc_full = ad.read_h5ad(results_root / 'coast_runs/aki/02_qc/units_qc.h5ad')
    qc = qc_full[ps_all.index].copy()
    del qc_full

    mpp = np.sqrt(qc.obs['area_um2'].to_numpy(float) / qc.obs['polygon_area_px'].to_numpy(float))
    xy = qc.obs[['x_centroid', 'y_centroid']].to_numpy(float) * mpp[:, None]
    ps_all = ps_all.copy()
    ps_all['x_um'], ps_all['y_um'] = xy[:, 0], xy[:, 1]
    ps_all['feature_index'] = qc.obs['feature_index'].astype(int).to_numpy()
    ps_all['log_lib'] = np.log1p(np.asarray(qc.layers['counts'].sum(1)).ravel())
    ps_all['depth'] = np.nan
    for s in ALL_SEC:
        m = ps_all['sample'].eq(s).to_numpy()
        ps_all.loc[m, 'depth'] = row._radial_boundary_depth(xy[m])

    # Reference and injury-blind (withheld) PT axes
    val_dir = results_root / 'paper_figures/fig5_aki/last_row/validation'
    fb = pd.read_parquet(val_dir / 'injury_blind_current.parquet')
    matched = json.loads((val_dir / 'matched_summary.json').read_text())
    lo, hi = matched['interior_reference_range']

    ps_pt = ps_all[ps_all['segment_class'].isin(PT_SEGS)].copy()
    ps_pt['t_ref'] = row._normalize_pt_axis(ps_pt, 'pseudospace')
    tc = 'pseudospace' if 'pseudospace' in fb.columns else 't'
    ps_pt = ps_pt.join(fb[[tc, 'segment_class']].rename(columns={tc: 'raw_blind', 'segment_class': 'blind_seg'}), how='inner')
    ps_pt['t_blind'] = row._normalize_pt_axis(ps_pt, 'raw_blind')

    # Programme scores in tubules
    pnames = list(f4.PROG_DEFS.keys())
    all_pg = sorted({g for gs in f4.PROG_DEFS.values() for g in gs} | set(HOMEOSTATIC_PT))
    qc_pt = qc[ps_pt.index]
    avail_t = [g for g in all_pg if g in qc_pt.var_names]
    expr_t = pd.DataFrame(qc_pt[:, avail_t].layers['lognorm'].toarray() / np.log(2.0), index=ps_pt.index, columns=avail_t)
    del qc, qc_pt
    prog_t = pd.DataFrame({k: expr_t[[g for g in gs if g in avail_t]].mean(1) for k, gs in f4.PROG_DEFS.items()}, index=ps_pt.index)
    prog_t['contrast'] = prog_t['Dediff'] + prog_t['KIM1'] - prog_t['Fibrinogen'] - prog_t['Spp1']

    # Bin2Cell PT-assigned single cells
    b2c_dir = data_root / 'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    ct = pd.read_parquet(b2c_dir / 'cell_to_tubule.parquet')
    ct['sample_norm'] = ct['sample'].str.replace('_', '', regex=False)

    ptc_tubule = {}
    cell_level_s2 = {}
    for sec, b2n in [('Ctrl1A2', 'Ctrl_1A2'), ('Ctrl1A4', 'Ctrl_1A4'), ('IR2A2', 'IR_2A2'), ('IR2A4', 'IR_2A4')]:
        ac = ad.read_h5ad(b2c_dir / f'{b2n}_filtered.h5ad')
        avail_c = [g for g in all_pg if g in ac.var_names]
        sec_pt = ps_pt[ps_pt['sample'].eq(sec)]
        f_to_uid = dict(zip(sec_pt['feature_index'].astype(int), sec_pt.index))
        cs = ct[(ct['sample_norm'].eq(sec)) & (ct['in_tubule']) & (ct['cell_type'].isin(['PT_S1', 'PT_S2', 'PT_S3']))]
        cs = cs[cs['feature_index'].astype(int).isin(f_to_uid)]
        ic = ac.obs_names.get_indexer(cs['cell_uid'].str.rsplit('-', n=1).str[0])
        cs, ic = cs.loc[ic >= 0], ic[ic >= 0]
        lib = np.asarray(ac.layers['counts'][ic].sum(1)).ravel().astype(float)
        raw = ac.layers['counts'][ic][:, ac.var_names.get_indexer(avail_c)].toarray().astype(float)
        del ac

        # Tubule-aggregated PT-assigned cell profiles
        df_a = pd.DataFrame(raw, columns=avail_c)
        df_a['fidx'] = cs['feature_index'].astype(int).to_numpy()
        df_a['lib'] = lib
        gsum = df_a.groupby('fidx').sum()
        gsum = gsum[gsum['lib'] >= 500.0]
        lt = np.log2(1.0 + gsum[avail_c].div(gsum['lib'], axis=0) * 1e4)
        lt.index = [f_to_uid[int(f)] for f in lt.index]
        p_df = pd.DataFrame({k: lt[[g for g in gs if g in avail_c]].mean(1) for k, gs in f4.PROG_DEFS.items()}, index=lt.index)
        p_df['ptc_log_lib'] = np.log1p(gsum['lib'].to_numpy(float))
        p_df['contrast'] = p_df['Dediff'] + p_df['KIM1'] - p_df['Fibrinogen'] - p_df['Spp1']
        ptc_tubule[sec] = p_df

        # Cell-level table inside AKI PT-S2 tubules for panels c & d
        if sec in AKI:
            lc = np.log2(1.0 + raw / np.maximum(lib[:, None], 1.0) * 1e4)
            cdf = pd.DataFrame(lc, columns=avail_c)
            uid_arr = np.array([f_to_uid[int(f)] for f in cs['feature_index'].astype(int)])
            s2_uids = set(sec_pt.index[sec_pt['segment_class'].eq('PT-S2')])
            keep_s2 = np.isin(uid_arr, list(s2_uids)) & (lib >= 200.0)
            cdf = cdf.loc[keep_s2].copy()
            c_out = pd.DataFrame({k: cdf[[g for g in gs if g in avail_c]].mean(1) for k, gs in f4.PROG_DEFS.items()})
            c_out['Homeostatic'] = cdf[[g for g in HOMEOSTATIC_PT if g in avail_c]].mean(1)
            c_out['uid'] = uid_arr[keep_s2]
            c_out['log_lib'] = np.log1p(lib[keep_s2])
            cell_level_s2[sec] = c_out

    # Panel a: Held-out CV error reduction (%) in interior PT-S2 (tubules and PT-assigned cells)
    panel_a = []
    for unit_type in ('Tubules', 'PT cells'):
        for ax_name, ax_col in (('Ref.', 't_ref'), ('Withheld', 't_blind')):
            for sec in ALL_SEC:
                sub = ps_pt[
                    ps_pt['sample'].eq(sec)
                    & ps_pt['segment_class'].eq('PT-S2')
                    & ps_pt['blind_seg'].eq('PT-S2')
                    & ps_pt['t_ref'].between(lo, hi)
                ]
                if unit_type == 'Tubules':
                    y = prog_t.loc[sub.index, 'contrast'].to_numpy(float)
                    llib = sub['log_lib'].to_numpy(float)
                else:
                    sub = sub.loc[sub.index.intersection(ptc_tubule[sec].index)]
                    y = ptc_tubule[sec].loc[sub.index, 'contrast'].to_numpy(float)
                    llib = ptc_tubule[sec].loc[sub.index, 'ptc_log_lib'].to_numpy(float)
                tx = np.floor(sub['x_um'].to_numpy(float) / 500.0).astype(int)
                ty = np.floor(sub['y_um'].to_numpy(float) / 500.0).astype(int)
                tdum = pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in zip(tx, ty)]), drop_first=True).to_numpy(float)
                X_base = np.column_stack([llib, f4.bs_design(sub['depth'].to_numpy(float), 5), tdum])
                X_pos = row._poly_design(sub[ax_col].to_numpy(float), 3)
                gain = cv_error_reduction(X_base, X_pos, y, n_splits=5, seed=0)
                panel_a.append({
                    'unit': unit_type, 'axis': ax_name, 'sample': sec,
                    'cond': 'AKI' if sec in AKI else 'Ctrl', 'gain_pct': gain, 'n': len(sub),
                })

    # Panel b: Variance partitioning of pan-PT PC1 in AKI kidneys
    panel_b = []
    for sec in AKI:
        sub = ps_pt[ps_pt['sample'].eq(sec)]
        sub = sub.loc[sub.index.intersection(ptc_tubule[sec].index)]
        pf = ptc_tubule[sec].loc[sub.index]
        # Fit PC1 on raw-standardized programme matrix (oriented so Dediff > 0, Fibrinogen < 0)
        M = f4.zscore(pf[pnames].to_numpy(float))
        u, svals, vt = np.linalg.svd(M, full_matrices=False)
        v = vt[0].copy()
        if v[pnames.index('Dediff')] - v[pnames.index('Fibrinogen')] < 0:
            v = -v
        pc1 = M @ v

        tx = np.floor(sub['x_um'].to_numpy(float) / 500.0).astype(int)
        ty = np.floor(sub['y_um'].to_numpy(float) / 500.0).astype(int)
        X_tile = pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in zip(tx, ty)]), drop_first=True).to_numpy(float)
        X_pos = f4.bs_design(sub['t_blind'].to_numpy(float), 6)
        X_dep = f4.bs_design(sub['depth'].to_numpy(float), 5)

        r2_pos = 100.0 * r2_ols(X_pos, pc1)
        r2_tile = 100.0 * r2_ols(X_tile, pc1)
        r2_both = 100.0 * r2_ols(np.column_stack([X_pos, X_tile]), pc1)
        r2_dep = 100.0 * r2_ols(X_dep, pc1)
        panel_b.append({
            'sample': sec,
            'pos_unique': r2_both - r2_tile,
            'tile_unique': r2_both - r2_pos,
            'shared': max(0.0, r2_pos + r2_tile - r2_both),
            'depth_only': r2_dep,
            'total_pos_tile': r2_both,
        })

    # Panel c: Within-tubule single-cell correlation with homeostatic PT identity (tubule fixed effects)
    panel_c = []
    for sec in AKI:
        cdf = cell_level_s2[sec]
        counts = cdf.groupby('uid').size()
        cdf = cdf[cdf['uid'].isin(counts[counts >= 4].index)].copy()
        # Subtract within-tubule mean (exact tubule fixed effect) and residualize library size
        llib_c = cdf['log_lib'] - cdf.groupby('uid')['log_lib'].transform('mean')
        hom_c = cdf['Homeostatic'] - cdf.groupby('uid')['Homeostatic'].transform('mean')
        hom_r = f4.resid(llib_c.to_numpy(float)[:, None], hom_c.to_numpy(float))
        for p in pnames:
            if p == 'FAO':
                continue
            val_c = cdf[p] - cdf.groupby('uid')[p].transform('mean')
            val_r = f4.resid(llib_c.to_numpy(float)[:, None], val_c.to_numpy(float))
            r = float(np.corrcoef(val_r, hom_r)[0, 1])
            panel_c.append({'sample': sec, 'prog': p, 'r': r, 'n_cells': len(cdf), 'n_tubules': int(cdf['uid'].nunique())})

    # Panel d: Within-tubule ICC across programmes in AKI PT-S2
    panel_d = []
    for sec in AKI:
        cdf = cell_level_s2[sec]
        groups = cdf['uid'].to_numpy()
        for p in pnames:
            icc = compute_icc(cdf[p].to_numpy(float), groups)
            panel_d.append({'sample': sec, 'prog': p, 'icc': icc})

    return {
        'panel_a': panel_a,
        'panel_b': panel_b,
        'panel_c': panel_c,
        'panel_d': panel_d,
    }


def make_figure(data: dict, out_dir: Path) -> None:
    style()
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), dpi=300)

    # Row 1: a (left), b (right)
    # Row 2: c (left), d (right)
    # ------------------------------------------------------------------
    # Panel a: Held-out interior-S2 prediction gain (%)
    heading(fig, 'a', 'COAST position improves interior-S2 contrast prediction', 3.0, 2.5)
    ax_a = axes_at(fig, 13.0, 11.5, 73.0, 50.0)
    dfa = pd.DataFrame(data['panel_a'])
    groups = [('Tubules', 'Ref.'), ('Tubules', 'Withheld'), ('PT cells', 'Ref.'), ('PT cells', 'Withheld')]
    xpos = np.array([0.0, 1.0, 2.4, 3.4])
    for i, (u, axn) in enumerate(groups):
        sub = dfa[(dfa['unit'] == u) & (dfa['axis'] == axn)]
        for cond, off, col in (('Ctrl', -0.18, GREY), ('AKI', 0.18, PURPLE)):
            vals = sub[sub['cond'] == cond]['gain_pct'].to_numpy(float)
            ax_a.bar(xpos[i] + off, vals.mean(), width=0.30, color=col, alpha=0.25, edgecolor=col, lw=0.7)
            for j, v in enumerate(vals):
                mk = 'o' if j == 0 else 's'
                ax_a.scatter(xpos[i] + off + (-0.05 if j == 0 else 0.05), v, s=16, color=col, marker=mk, zorder=4)
    ax_a.axhline(0, color='#666666', lw=0.5, ls=':')
    ax_a.set_xticks(xpos)
    ax_a.set_xticklabels(['Ref.\n(Tubules)', 'Withheld\n(Tubules)', 'Ref.\n(PT cells)', 'Withheld\n(PT cells)'])
    ax_a.set_ylabel('Held-out MSE reduction (%)')
    ax_a.set_ylim(min(-2.0, dfa['gain_pct'].min() - 1.5), max(12.0, dfa['gain_pct'].max() * 1.25))
    ax_a.legend(handles=[
        mpl.patches.Patch(fc=PURPLE, alpha=0.35, ec=PURPLE, label='AKI (IR2A2, IR2A4)'),
        mpl.patches.Patch(fc=GREY, alpha=0.35, ec=GREY, label='Control (Ctrl1A2, Ctrl1A4)'),
    ], loc='upper right', fontsize=5.0)

    # ------------------------------------------------------------------
    # Panel b: Variance partitioning of pan-PT PC1
    heading(fig, 'b', 'Variance partitioning of pan-PT injury continuum (PC1)', 96.0, 2.5)
    ax_b = axes_at(fig, 108.0, 11.5, 71.0, 50.0)
    dfb = pd.DataFrame(data['panel_b'])
    comps = [
        ('pos_unique', 'COAST position\n(beyond 500-µm tiles)', PURPLE),
        ('tile_unique', '500-µm tissue tiles\n(beyond position)', TEAL),
        ('shared', 'Shared\n(position + tiles)', SLATE),
        ('depth_only', 'Cortical depth\nalone', AMBER),
    ]
    y_idx = np.arange(len(comps))[::-1]
    for yi, (col_k, lab, color) in zip(y_idx, comps):
        vals = dfb[col_k].to_numpy(float)
        ax_b.barh(yi, vals.mean(), height=0.55, color=color, alpha=0.28, edgecolor=color, lw=0.7)
        for j, v in enumerate(vals):
            mk = 'o' if j == 0 else 's'
            ax_b.scatter(v, yi + (-0.11 if j == 0 else 0.11), s=18, color=color, marker=mk, zorder=4)
        ax_b.text(max(vals.max(), vals.mean()) + 1.4, yi, f'{vals[0]:.1f}% / {vals[1]:.1f}%',
                  va='center', ha='left', fontsize=5.0, color='#333333')
    ax_b.set_yticks(y_idx)
    ax_b.set_yticklabels([c[1] for c in comps])
    ax_b.set_xlabel('PC1 variance explained (%)')
    ax_b.set_xlim(0, max(dfb['pos_unique'].max(), dfb['tile_unique'].max(), dfb['shared'].max()) + 22.0)

    # ------------------------------------------------------------------
    # Panel c: Within-tubule single-cell coupling to homeostatic PT identity
    heading(fig, 'c', 'Within-tubule cell coupling to homeostatic PT identity', 3.0, 74.0)
    ax_c = axes_at(fig, 21.0, 83.0, 65.0, 52.0)
    dfc = pd.DataFrame(data['panel_c'])
    order_c = dfc.groupby('prog')['r'].mean().sort_values().index.tolist()
    yc = np.arange(len(order_c))
    for yi, p in enumerate(order_c):
        vals = dfc[dfc['prog'] == p]['r'].to_numpy(float)
        mu = vals.mean()
        col = PURPLE if mu < 0 else TEAL
        ax_c.barh(yi, mu, height=0.58, color=col, alpha=0.28, edgecolor=col, lw=0.7)
        for j, v in enumerate(vals):
            ax_c.scatter(v, yi + (-0.10 if j == 0 else 0.10), s=15, color=col, marker=('o' if j == 0 else 's'), zorder=4)
    ax_c.axvline(0, color='#444444', lw=0.6)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([PROG_LABELS[p] for p in order_c])
    ax_c.set_xlabel('Within-tubule cell correlation with homeostatic PT (r)')
    ax_c.set_xlim(-0.13, 0.05)

    # ------------------------------------------------------------------
    # Panel d: Within-tubule single-cell synchronization (ICC)
    heading(fig, 'd', 'Within-tubule synchronization in AKI PT-S2 cross-sections', 96.0, 74.0)
    ax_d = axes_at(fig, 114.0, 83.0, 65.0, 52.0)
    dfd = pd.DataFrame(data['panel_d'])
    order_d = dfd.groupby('prog')['icc'].mean().sort_values().index.tolist()
    yd = np.arange(len(order_d))
    sec_set = {'Fibrinogen', 'Spp1', 'Acute_phase'}
    for yi, p in enumerate(order_d):
        vals = dfd[dfd['prog'] == p]['icc'].to_numpy(float)
        mu = vals.mean()
        col = TEAL if p in sec_set else (GREY if p == 'FAO' else PURPLE)
        ax_d.barh(yi, mu, height=0.58, color=col, alpha=0.28, edgecolor=col, lw=0.7)
        for j, v in enumerate(vals):
            ax_d.scatter(v, yi + (-0.10 if j == 0 else 0.10), s=15, color=col, marker=('o' if j == 0 else 's'), zorder=4)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([PROG_LABELS[p] for p in order_d])
    ax_d.set_xlabel('Intraclass correlation within tubule (ICC)')
    ax_d.set_xlim(0, max(0.35, float(dfd['icc'].max()) * 1.25))
    ax_d.legend(handles=[
        mpl.patches.Patch(fc=TEAL, alpha=0.35, ec=TEAL, label='Secretory pole'),
        mpl.patches.Patch(fc=PURPLE, alpha=0.35, ec=PURPLE, label='Dediff. / cycling pole'),
    ], loc='lower right', fontsize=4.9)

    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'svg'):
        fig.savefig(out_dir / f'supp_fig8_aki_controls.{ext}', dpi=300)
    plt.close(fig)
    (out_dir / 'supp_fig8_aki_controls_stats.json').write_text(json.dumps(data, indent=2))
    print('Wrote', out_dir / 'supp_fig8_aki_controls.pdf')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    p.add_argument('--out-dir', type=Path, default=None)
    args = p.parse_args()
    out_dir = args.out_dir or (args.results_root / 'paper_figures/supplementary')
    data = compute_all(args.results_root, args.data_root)
    make_figure(data, out_dir)


if __name__ == '__main__':
    main()
