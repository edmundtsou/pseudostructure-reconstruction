"""Review assembly of Draft 2 Fig. 4 (mouse AKI).

Retain the inherited panels a–d and draw the enlarged, current-data panels e–h:
within-S2 gradients and their spatial holdout, pan-PT injury programme loadings,
local tissue maps and spatial correlations, and incremental positional variance
versus residual tissue clustering. The output is a clarity-review figure.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from scipy.interpolate import BSpline
from PIL import Image
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))

import fig5_aki_last_row as row
from aki_literature_story_test import load_tubules
from fig5_aki_cell_validation import cell_counts

WIDTH_MM, HEIGHT_MM = 183.0, 258.0
CTRL, AKI, ALL_SEC, PT_SEGS = row.CTRL, row.AKI, row.ALL_SEC, row.PT_SEGS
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
        source_width = 165.0
        h = source_width * data.shape[0] / data.shape[1]
        ax = axes_at(fig, (WIDTH_MM-source_width)/2, top, source_width, h)
        ax.imshow(data, interpolation='nearest')
        ax.set_axis_off()
        top += h + pad
    return top


def spline_basis(x, df=5):
    """Cubic B-spline with quantile knots; the intercept is fitted separately."""
    x = np.asarray(x, dtype=float)
    internal = np.quantile(x, np.linspace(0, 1, df - 1)[1:-1])
    knots = np.r_[np.repeat(x.min(), 4), internal, np.repeat(x.max(), 4)]
    return BSpline.design_matrix(x, knots, 3).toarray()[:, 1:]


def compute_row_data(results_root: Path, data_root: Path = REPO / 'data'):
    """Current, fingerprint-checked withheld fit and PT-restricted cell counts."""
    pt_df, qc, withheld = load_tubules(results_root)
    locations = qc.obs[['sample', 'x_centroid', 'y_centroid', 'area_um2', 'polygon_area_px']].copy()
    mpp = np.sqrt(locations.area_um2 / locations.polygon_area_px)
    locations['x_um'] = locations.x_centroid * mpp
    locations['y_um'] = locations.y_centroid * mpp
    context = {s: locations.loc[locations['sample'].eq(s), ['x_um', 'y_um']].to_numpy() for s in AKI}
    ids = qc.obs_names.get_indexer(pt_df.index)
    X_pt_cnt = qc.layers['counts'][ids].tocsr()
    X_pt_log = qc.layers['lognorm'][ids].tocsr()
    var_names = np.array(qc.var_names)
    qc.file.close()
    pt_df['log_lib'] = np.log1p(np.asarray(X_pt_cnt.sum(1)).ravel())
    pt_df['log_area'] = np.log(pt_df.area_um2)
    pnames = list(PROG_DEFS)
    all_pg = sorted({g for gs in PROG_DEFS.values() for g in gs} | set(BUSE_STC))
    pg_idx = [np.where(var_names == g)[0][0] for g in all_pg]
    expr_pg = pd.DataFrame(X_pt_log[:, pg_idx].toarray() / np.log(2.0), index=pt_df.index, columns=all_pg)
    prog_df = pd.DataFrame({k: expr_pg[gs].mean(1) for k, gs in PROG_DEFS.items()}, index=pt_df.index)
    prog_df['KIM1_dediff'] = expr_pg[row.INJ_GENES].mean(1)
    prog_df['Buse_STC'] = expr_pg[BUSE_STC].mean(1)
    primary = set(row.FIB_GENES + row.INJ_GENES + BUSE_STC)
    if not primary.issubset(withheld):
        raise ValueError('Primary injury targets missing from target-withheld integration')

    ctrl = pt_df['sample'].isin(CTRL)
    labels = pt_df.loc[ctrl, 'segment_class'].map(dict(zip(PT_SEGS, range(3)))).to_numpy(int)
    b_s12, b_s23 = [row.boundary(pt_df.loc[ctrl, 'position'].to_numpy(), labels, i) for i in (0, 1)]
    bins = np.linspace(0, 1, 21)
    bin_c = (bins[:-1] + bins[1:]) / 2
    e_progs = ['Fibrinogen', 'Spp1', 'KIM1_dediff', 'Buse_STC', 'E2F']
    e_curves = {}
    for name in e_progs:
        centered = prog_df[name] - prog_df.loc[ctrl, name].mean()
        curves = {}
        for condition, sections in [('aki', AKI), ('ctrl', CTRL)]:
            arrays = []
            for sec in sections:
                m = pt_df['sample'].eq(sec)
                indexes = np.clip(np.digitize(pt_df.loc[m, 'position'], bins) - 1, 0, len(bin_c)-1)
                arrays.append(centered[m].groupby(indexes).mean().reindex(range(len(bin_c))).to_numpy())
            curves[condition] = np.array(arrays)
        peak = float(np.nanmax(np.nanmean(curves['aki'], axis=0)))
        if peak <= 0:
            raise ValueError(f'Nonpositive AKI peak for {name}')
        e_curves[name] = {k: v / peak for k, v in curves.items()}

    # Current v4fix cell-to-tubule mapping, with nucleus containment checks.
    cells = pd.read_parquet(results_root / 'paper_figures/supplementary/niche/cells.parquet')
    cells = cells[cells.unit.isin(pt_df.index) & cells.cell_type.str.startswith('PT_') & cells.in_tubule].copy()
    if not np.array_equal(cells.unit.map(pt_df.feature_index), cells.feature_index):
        raise ValueError('Cell-to-tubule feature mismatch')
    if not cells.unit.map(pt_df['sample']).astype(str).eq(cells['sample'].astype(str)).all():
        raise ValueError('Cell-to-tubule sample mismatch')
    checkpoint = data_root / 'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    f_loads = {seg: [] for seg in PT_SEGS}
    f_s2_standardized = {}
    f_explained = {seg: [] for seg in PT_SEGS}
    for sec in AKI:
        cs = cells.loc[cells['sample'].eq(sec)].reset_index(drop=True)
        agg = cell_counts(cs, sec, checkpoint, data_root, all_pg)
        agg = agg.loc[agg.lib >= 500]
        lt = np.log2(1 + agg[all_pg].div(agg.lib, axis=0) * 1e4)
        scores = pd.DataFrame({k: lt[PROG_DEFS[k]].mean(1) for k in pnames}, index=lt.index)
        for seg in PT_SEGS:
            sub = pt_df.loc[pt_df['sample'].eq(sec) & pt_df.segment_class.eq(seg)]
            sub = sub.loc[sub.index.intersection(scores.index)]
            _, tiles = np.unique(np.floor(sub[['x_um', 'y_um']].to_numpy()/500).astype(int), axis=0, return_inverse=True)
            cov = np.column_stack([np.log1p(agg.loc[sub.index, 'lib']), spline_basis(sub.depth),
                                   row._poly_design(sub.position.to_numpy(), 5),
                                   pd.get_dummies(tiles, drop_first=True).to_numpy(float)])
            R = zscore(resid(cov, scores.loc[sub.index, pnames].to_numpy()))
            _, singular, vt = np.linalg.svd(R, full_matrices=False)
            v = vt[0].copy()
            if v[pnames.index('Dediff')] < 0:
                v = -v
            f_loads[seg].append(v)
            f_explained[seg].append(float(singular[0]**2 / np.sum(singular**2)))
            if seg == 'PT-S2':
                f_s2_standardized[sec] = R
    f_loads = {k: np.asarray(v) for k, v in f_loads.items()}
    # Opposite kidney's learned direction, so the displayed scores do not learn their own loadings.
    f_scores = {sec: f_s2_standardized[sec] @ f_loads['PT-S2'][1-i] for i, sec in enumerate(AKI)}

    # Spatial residuals are shared by the tissue maps and distance correlations.
    dist_bins = [(0, 60), (60, 120), (120, 200), (200, 300), (300, 450), (450, 600)]
    g_targets = ['Fibrinogen', 'Spp1', 'KIM1_dediff', 'E2F']
    corr_rows, maps = [], {}
    for sec in ALL_SEC:
        m2 = pt_df['sample'].eq(sec) & pt_df.segment_class.eq('PT-S2')
        sub = pt_df.loc[m2]
        xy = sub[['x_um', 'y_um']].to_numpy()
        cov = np.column_stack([sub.log_lib, spline_basis(sub.depth), row._poly_design(sub.position.to_numpy(), 5)])
        R = zscore(resid(cov, prog_df.loc[sub.index, g_targets].to_numpy()))
        if sec in AKI:
            maps[sec] = {'context': context[sec], 'values': pd.DataFrame(R, index=sub.index, columns=g_targets).join(sub[['x_um', 'y_um']])}
        pairs = cKDTree(xy).query_pairs(600, output_type='ndarray')
        dist = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
        for lo, hi in dist_bins:
            p = pairs[(dist > lo) & (dist <= hi)]
            if len(p) < 30:
                continue
            for j, target in enumerate(g_targets):
                corr_rows.append({'sample': sec, 'r_mid_um': (lo + hi)/2, 'target': target,
                                  'r': float(np.mean(R[p[:, 0], j] * R[p[:, 1], j])), 'n_pairs': len(p)})
    corr_df = pd.DataFrame(corr_rows)

    # Every gene meeting the same per-kidney induction/detection screen.
    cpm_sec = {}
    detection = {}
    for sec in ALL_SEC:
        m = pt_df['sample'].eq(sec).to_numpy()
        counts = X_pt_cnt[m]
        c = np.asarray(counts.sum(0)).ravel().astype(float)
        cpm_sec[sec] = 1e6 * c / c.sum()
        detection[sec] = np.asarray((counts > 0).mean(0)).ravel()
    cpm_ctrl = np.mean([cpm_sec[s] for s in CTRL], axis=0)
    keep = ~np.isin(var_names, list(NON_PT_EXCLUDE))
    for sec in AKI:
        keep &= (np.log2((cpm_sec[sec]+1)/(cpm_ctrl+1)) >= 1) & (detection[sec] >= .10)
    h_idx = np.flatnonzero(keep)
    h_df = pd.DataFrame({'gene': var_names[h_idx]})
    for sec in AKI:
        m = pt_df['sample'].eq(sec).to_numpy()
        sub = pt_df.iloc[m]
        seg_d = pd.get_dummies(sub.segment_class, drop_first=True).to_numpy(float)
        cov_no = np.column_stack([sub.log_lib, sub.log_area, spline_basis(sub.depth), seg_d])
        cov_full = np.column_stack([cov_no, spline_basis(sub.position, 6)])
        Y = X_pt_log[m][:, h_idx].toarray() / np.log(2.0)
        R_no, R_full = resid(cov_no, Y), resid(cov_full, Y)
        h_df[f'pr2_{sec}'] = np.clip(1 - np.sum(R_full**2, axis=0)/np.maximum(np.sum(R_no**2, axis=0), 1e-12), 0, 1)
        h_df[f'mi_{sec}'] = morans_i_k6(sub[['x_um', 'y_um']].to_numpy(), R_full)
    h_df['pr2'] = h_df[[f'pr2_{s}' for s in AKI]].mean(axis=1)
    h_df['mi'] = h_df[[f'mi_{s}' for s in AKI]].mean(axis=1)
    cv = pd.read_csv(results_root / 'paper_figures/fig5_aki/literature_story_test/central_s2_position.csv')
    cv = cv.loc[cv.target.eq('injury_balance')].copy()
    if len(cv) != 8:
        raise ValueError('Incomplete central-S2 validation table')
    return dict(b_s12=b_s12, b_s23=b_s23, bin_c=bin_c, e_curves=e_curves, pnames=pnames,
                f_loads=f_loads, f_scores=f_scores, f_explained=f_explained, corr_df=corr_df,
                h_df=h_df, maps=maps, cv=cv, n_sections=pt_df.groupby('sample').size().to_dict())


TEAL, PURPLE = '#18847D', '#8551A1'
TEAL_LIGHT, PURPLE_LIGHT, OCHRE = '#5CA6A0', '#AF83BF', '#A67B38'
CTRL_COLOR, AKI_COLOR = '#24658D', '#C52D24'


def draw_row_eh(fig, row_top: float, d):
    """Two rows of complementary longitudinal and physical-spatial evidence."""
    heading(fig, 'e', 'Opposing injury gradients within S2', 1.5, row_top)
    heading(fig, 'f', 'Shared injury response across segments', 106, row_top)
    top, height = row_top + 12.5, 33.0
    b12, b23, x = d['b_s12'], d['b_s23'], d['bin_c']
    ax_e = axes_at(fig, 11.5, top, 51.0, height)
    for lo, hi, bg in ((0, b12, S1_BG), (b12, b23, S2_BG), (b23, 1, S3_BG)):
        ax_e.axvspan(lo, hi, color=bg, alpha=.85, linewidth=0)
    for bound in (b12, b23):
        ax_e.axvline(bound, color='#9BA7A4', linestyle='--', linewidth=.6)
    primary = [('Fibrinogen', TEAL, 'Fibrinogen'), ('KIM1_dediff', PURPLE, 'KIM-1 / dediff.')]
    support = [('Spp1', TEAL_LIGHT, 'Spp1'), ('E2F', PURPLE_LIGHT, 'E2F targets'), ('Buse_STC', OCHRE, 'STC markers')]
    for name, color, label in support + primary:
        y = d['e_curves'][name]['aki']
        is_main = name in {'Fibrinogen', 'KIM1_dediff'}
        ax_e.fill_between(x, np.nanmin(y, axis=0), np.nanmax(y, axis=0), color=color,
                          alpha=.18 if is_main else .07, linewidth=0)
        ax_e.plot(x, np.nanmean(y, axis=0), color=color, lw=1.65 if is_main else .8,
                  linestyle='-' if is_main else '--', label=label, zorder=4 if is_main else 2)
        if is_main:
            ax_e.plot(x, np.nanmean(d['e_curves'][name]['ctrl'], axis=0), color='#888888', lw=.65, ls=':')
    ax_e.axhline(0, color='#AAAAAA', lw=.5)
    ax_e.set(xlim=(0, 1), ylim=(-.12, 1.27), xticks=[0,.25,.5,.75,1], yticks=[0,.5,1],
             xlabel='PT position (withheld fit)', ylabel='Induction (fraction of peak)')
    for c, lab in ((b12/2, 'S1'), ((b12+b23)/2, 'S2'), ((b23+1)/2, 'S3')):
        ax_e.text(c, 1.23, lab, fontsize=6, ha='center', va='top', weight='bold')
    # One key serves e and g. Control profiles are identified in the legend too.
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], color=c, lw=1.5 if i < 2 else .9, ls='-' if i < 2 else '--', label=l)
               for i, (_, c, l) in enumerate(primary + support)]
    handles += [Line2D([0], [0], color='#888888', linestyle=':', lw=.8, label='Control')]
    ax_e.legend(handles=handles, ncol=2, loc='lower center', bbox_to_anchor=(.48, 1.025),
                fontsize=5.4, columnspacing=.65, handlelength=1.45, handletextpad=.35, labelspacing=.18)

    ax_cv = axes_at(fig, 76.0, top, 25.0, height)
    fig.text(88.5/WIDTH_MM, 1-(row_top+5.4)/HEIGHT_MM, 'Gain from PT position',
             ha='center', va='top', fontsize=6.5, weight='bold')
    fig.text(88.5/WIDTH_MM, 1-(row_top+8.1)/HEIGHT_MM, 'Central S2 • held-out tiles',
             ha='center', va='top', fontsize=5.6)
    ax_cv.axhline(0, color='#777777', linewidth=.6, ls=':')
    for i, assay in enumerate(['tubule', 'PT_cells']):
        for condition, sections, offset, color in [('Control', CTRL, -.18, CTRL_COLOR), ('AKI', AKI, .18, AKI_COLOR)]:
            y = d['cv'].set_index(['assay','sample']).loc[[(assay,s) for s in sections], 'heldout_gain'].to_numpy() * 100
            for j, val in enumerate(y):
                ax_cv.scatter(i+offset+(-.045 if j == 0 else .045), val, c=color, marker=('o','s')[j],
                              s=14, edgecolor='white', linewidth=.4, zorder=3)
            ax_cv.plot([i+offset-.10,i+offset+.10], [y.mean(),y.mean()], color=color, lw=1.0, zorder=2)
    ax_cv.set(xlim=(-.45,1.45), ylim=(-1,9), xticks=[0,1], xticklabels=['Tubules','PT cells'],
              yticks=[0,4,8], ylabel='Error reduction (%)')
    ax_cv.legend(handles=[Line2D([0], [0], marker='o', color=c, lw=0, ms=3, label=l)
                          for c,l in [(CTRL_COLOR,'Control'),(AKI_COLOR,'AKI')]],
                 loc='upper right', fontsize=5.2, handletextpad=.2, labelspacing=.2)

    # PC1 loadings: symbols encode anatomical segment, fill encodes loading sign.
    ax_f = axes_at(fig, 128.5, top, 32.0, height)
    order = np.argsort(d['f_loads']['PT-S2'].mean(axis=0))
    ypos = np.arange(len(order))
    means = d['f_loads']['PT-S2'].mean(axis=0)[order]
    ax_f.axvline(0, lw=.6, color='#777777')
    ax_f.barh(ypos, means, height=.69, color=[TEAL if v<0 else PURPLE for v in means], alpha=.18)
    markers = ['s','o','^']
    for idx, (seg, marker) in enumerate(zip(PT_SEGS, markers)):
        for vals in d['f_loads'][seg][:, order]:
            ax_f.scatter(vals, ypos + (idx-1)*.23, marker=marker, s=12.5,
                         c=[TEAL if v<0 else PURPLE for v in vals], edgecolor='white', linewidth=.35, zorder=3)
    pretty = {'Fibrinogen':'Fibrinogen','Spp1':'Spp1','Acute_phase':'Acute phase','FAO':'FAO',
              'Arrest':'Arrest','KIM1':'KIM-1','Proliferation':'Proliferation','E2F':'E2F targets','Dediff':'Dediff.'}
    ax_f.set_yticks(ypos, [pretty[d['pnames'][i]] for i in order], fontsize=5.7)
    ax_f.set(xlim=(-.60,.60), ylim=(-.6,len(ypos)-.4), xticks=[-.5,0,.5], xlabel='PC1 loading')
    ax_f.legend(handles=[Line2D([0], [0], marker=m, color='#666666', lw=0, ms=3.2, label=s.replace('PT-',''))
                         for m,s in zip(markers,PT_SEGS)], loc='lower center', bbox_to_anchor=(.5,1.01),
                ncol=3, fontsize=5.4, handletextpad=.15, columnspacing=.5)
    fig.text(128.5/WIDTH_MM, 1-(row_top+5.4)/HEIGHT_MM, 'Fibrinogen-rich', ha='left', va='top', color=TEAL, fontsize=5.5)
    fig.text(160.5/WIDTH_MM, 1-(row_top+5.4)/HEIGHT_MM, 'Cycling', ha='right', va='top', color=PURPLE, fontsize=5.5)
    # Score distributions projected using the other AKI kidney's learned S2 loadings.
    ax_fs = axes_at(fig, 165, top, 12, height)
    violin = ax_fs.violinplot([d['f_scores'][s] for s in AKI], positions=[1,2], widths=.72,
                              showextrema=False, showmedians=True)
    for body in violin['bodies']:
        body.set_facecolor('#777777'); body.set_edgecolor('#555555'); body.set_alpha(.52)
    violin['cmedians'].set_color('#333333'); violin['cmedians'].set_linewidth(.8)
    ax_fs.axhline(0, color='#ABABAB', linewidth=.6, ls=':')
    ax_fs.set(xlim=(.48,2.52), ylim=(-7.2,7.2), xticks=[1,2], xticklabels=['1','2'], yticks=[-6,0,6], xlabel='AKI kidney')
    ax_fs.yaxis.tick_right(); ax_fs.spines['right'].set_visible(True); ax_fs.spines['left'].set_visible(False)
    ax_fs.set_title('S2 scores', fontsize=5.7, pad=3)

    second = row_top + 53.0
    heading(fig, 'g', 'Local tissue geography within S2', 1.5, second)
    heading(fig, 'h', 'Axial variation and local clustering', 106, second)
    map_top = second + 10.1
    # An expression-independent example: choose a 2.4-mm square with the most S2
    # profiles from the first kidney. The same square and residual scale apply to both maps.
    sec = AKI[0]
    data = d['maps'][sec]['values']
    context = d['maps'][sec]['context']
    xy = data[['x_um','y_um']].to_numpy()
    size = 2400.
    centers = np.array(np.meshgrid(np.arange(xy[:,0].min(),xy[:,0].max()+300,300),
                                   np.arange(xy[:,1].min(),xy[:,1].max()+300,300))).reshape(2,-1).T
    counts = np.sum(np.max(np.abs(xy[None,:,:]-centers[:,None,:]),axis=2)<=size/2,axis=1)
    center = centers[int(np.argmax(counts))]
    lo, hi = center-size/2, center+size/2
    fig.text(25.5/WIDTH_MM, 1-(second+5.3)/HEIGHT_MM, 'AKI kidney 1 • same tissue region',
             ha='center', va='top', fontsize=6)
    from matplotlib.colors import Normalize
    norm = Normalize(-2.5,2.5)
    cmap = mpl.colormaps['BrBG']
    map_axes=[]
    for left, (target, _, lab) in zip([1.5,27.3], primary):
        ax_m = axes_at(fig,left,map_top,24,24)
        ckeep = ((context >= lo) & (context <= hi)).all(axis=1)
        keep = ((xy >= lo) & (xy <= hi)).all(axis=1)
        ax_m.scatter(context[ckeep,0],context[ckeep,1],s=1.2,c='#DADADA',lw=0,rasterized=True)
        val=data.loc[:,target].to_numpy()
        ax_m.scatter(xy[keep,0],xy[keep,1],c=val[keep],s=4.0,cmap=cmap,norm=norm,lw=.10,
                     edgecolor='#929292',rasterized=True)
        ax_m.set(xlim=(lo[0],hi[0]), ylim=(hi[1],lo[1]), aspect='equal')
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for spine in ax_m.spines.values(): spine.set_visible(True); spine.set_color('#CCCCCC')
        ax_m.set_title(lab,fontsize=5.8,pad=2)
        ax_m.plot([lo[0]+140,lo[0]+640],[hi[1]-150]*2,color='#333333',lw=1.0,solid_capstyle='butt')
        map_axes.append(ax_m)
    cax = axes_at(fig,7.2,map_top+26.0,31.5,1.7)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',ticks=[-2.5,0,2.5],extend='both')
    cb.ax.tick_params(labelsize=5.3,length=1.7,pad=1)
    cb.set_label('Residual score (SD)',fontsize=5.6,labelpad=1)
    fig.text(50.4/WIDTH_MM,1-(map_top+26.0)/HEIGHT_MM,'500 µm',ha='right',va='top',fontsize=5.4)

    ax_g = axes_at(fig,63.0,second+9.4,38.0,31.7)
    ax_g.axhline(0,color='#888888',lw=.55,ls=':')
    for target, color, _ in [support[0],support[1],*primary]:
        a=d['corr_df']; a=a[(a['sample'].isin(AKI)) & a.target.eq(target)].groupby('r_mid_um').r.agg(['mean','min','max'])
        ax_g.fill_between(a.index,a['min'],a['max'],color=color,alpha=.16 if target in {'Fibrinogen','KIM1_dediff'} else .08,lw=0)
        ax_g.plot(a.index,a['mean'],color=color,lw=1.6 if target in {'Fibrinogen','KIM1_dediff'} else .85,
                  linestyle='-' if target in {'Fibrinogen','KIM1_dediff'} else '--',marker='o',ms=2)
        if target in {'Fibrinogen','KIM1_dediff'}:
            c=d['corr_df']; c=c[(c['sample'].isin(CTRL)) & c.target.eq(target)].groupby('r_mid_um').r.mean()
            ax_g.plot(c.index,c,color='#929292',ls=':',lw=.7)
    ax_g.set(xlim=(0,560),ylim=(-.045,.53),xticks=[0,200,400],yticks=[0,.2,.4],
             xlabel='Inter-tubule distance (µm)',ylabel='Spatial autocorrelation')

    ax_h = axes_at(fig,119.5,second+9.4,60.5,31.7)
    data = d['h_df']
    ax_h.axhline(0,color='#A0A0A0',ls=':',lw=.55)
    ax_h.scatter(100*data.pr2,data.mi,s=7,color='#A3A9AD',alpha=.70,edgecolor='white',lw=.15)
    highlighted = {'Fga':(TEAL,(-6,11)), 'Fgg':(TEAL,(9,5)), 'Fgb':(TEAL,(-17,-4)),
                   'Spp1':(TEAL,(5,2)), 'Clu':(TEAL,(-10,8)), 'Mt1':(TEAL,(-15,-3)),
                   'Havcr1':(PURPLE,(8,5)), 'Krt20':(PURPLE,(8,-1)),
                   'Cdkn1a':(PURPLE,(8,-9))}
    for gene,(color,offset) in highlighted.items():
        r=data.loc[data.gene.eq(gene)]
        if r.empty: continue
        gx,gy=float(r.pr2.iloc[0])*100,float(r.mi.iloc[0])
        ax_h.scatter(gx,gy,s=16,c=color,edgecolor='white',lw=.4,zorder=4)
        ax_h.annotate(gene,(gx,gy),xytext=offset,textcoords='offset points',fontsize=5.6,
                      fontstyle='italic',color=color,weight='bold',zorder=5,
                      arrowprops=dict(arrowstyle='-',color='#919191',lw=.45,shrinkA=1,shrinkB=2))
    ax_h.set(xlim=(-.2,21.7),ylim=(-.034,.30),xticks=[0,5,10,15,20],yticks=[0,.1,.2,.3],
             xlabel='Variation beyond segment labels (partial R², %)',ylabel="Residual clustering (Moran’s I)")
    ax_h.set_title(f'{len(data):,} induced genes • mean of 2 AKI kidneys',fontsize=6.0,pad=3)
    return {'e':ax_e,'e-cv':ax_cv,'f':ax_f,'f-score':ax_fs,'g-m1':map_axes[0],'g-m2':map_axes[1],'g':ax_g,'h':ax_h}, dict(sample=sec, x_min=float(lo[0]),y_min=float(lo[1]),side_um=size,n_s2=int(np.sum(keep)))


def write_source_data(out, d, roi):
    """Keep plotted numerical sources local to the ignored results directory."""
    out.mkdir(exist_ok=True)
    profiles = []
    for target, curves in d['e_curves'].items():
        for condition, sections in [('ctrl', CTRL), ('aki', AKI)]:
            for sample, values in zip(sections, curves[condition]):
                profiles.append(pd.DataFrame({'sample':sample, 'program':target,
                                              'position':d['bin_c'], 'scaled_induction':values}))
    pd.concat(profiles, ignore_index=True).to_csv(out/'e_profiles.csv',index=False)
    d['cv'].to_csv(out/'e_prediction.csv',index=False)
    loads = [dict(sample=sample,segment=seg,program=program,loading=value)
             for seg, matrix in d['f_loads'].items() for sample, vals in zip(AKI,matrix)
             for program,value in zip(d['pnames'],vals)]
    pd.DataFrame(loads).to_csv(out/'f_loadings.csv',index=False)
    pd.concat([pd.DataFrame({'sample':sample,'score':vals}) for sample,vals in d['f_scores'].items()],
              ignore_index=True).to_csv(out/'f_scores.csv',index=False)
    d['corr_df'].to_csv(out/'g_correlogram.csv',index=False)
    for sec, m in d['maps'].items():
        m['values'].to_csv(out/f'g_residuals_{sec}.csv',index=False)
    d['h_df'].to_csv(out/'h_genes.csv',index=False)
    (out/'manifest.json').write_text(json.dumps({
        'figure_mm':[WIDTH_MM,HEIGHT_MM], 'source_image_rows':[[40,2598],[2750,2824]],
        'source_image_width_mm':165.0, 'position':'current target-withheld control-quantile axis',
        'control_boundaries':[d['b_s12'],d['b_s23']], 'pt_units':d['n_sections'],
        'h_genes':len(d['h_df']), 'f_pc1_variance':d['f_explained'],
        'g_map_roi':roi, 'g_map_selection':'first AKI kidney, most S2 centroids in 2.4-mm square across 300-µm grid',
        'g_map_scale_sd':[-2.5,2.5],
    },indent=2)+'\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draft-figures', type=Path, required=True)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results'))))
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data'))))
    args = p.parse_args()
    out_dir = args.results_root / 'paper_figures/fig4/draft2_assembly'
    out_dir.mkdir(parents=True, exist_ok=True)
    style()
    print('[1] Extracting Draft 2 Fig. 4 panels a–d...', flush=True)
    rgb = source_image_fig4(args.draft_figures)
    print('[2] Computing current audited e–h panels...', flush=True)
    data = compute_row_data(args.results_root, args.data_root)
    print(f'[3] Drawing revised layout: {len(data["h_df"])} induced genes', flush=True)
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), dpi=300, facecolor='white')
    row_top = plot_source_ad(fig, rgb)
    axes, roi = draw_row_eh(fig, row_top + 1.5, data)
    from audit_panel_alignment import require_matplotlib_panel_alignment
    # The inherited panel artwork is raster. The explicitly grouped new plot
    # areas include paired companion plots and equal-scale tissue maps.
    require_matplotlib_panel_alignment(
        fig, axes=list(axes.values()), panel_ids={ax:key for key,ax in axes.items()},
        row_groups=[['e','e-cv'],['f','f-score'],['e','f'],['g-m1','g-m2'],['g','h']],
        json_out=out_dir/'fig4_clarity_preview.alignment.json', strict=True)
    stem = out_dir / 'fig4_clarity_preview'
    fig.savefig(stem.with_suffix('.png'),dpi=300,facecolor='white')
    fig.savefig(stem.with_suffix('.pdf'),dpi=300,facecolor='white')
    fig.savefig(stem.with_suffix('.svg'),dpi=300,facecolor='white')
    plt.close(fig)
    write_source_data(out_dir/'fig4_clarity_source_data',data,roi)
    print(f'Saved {stem}.png/.pdf/.svg', flush=True)


if __name__ == '__main__':
    main()
