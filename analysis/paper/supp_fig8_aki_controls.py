#!/usr/bin/env python3
"""Supplementary Fig. 8 | Per-kidney support for Fig. 4e-h (reference COAST PT axis).

  a, S2 injury contrast (KIM-1/dedifferentiation minus fibrinogen) along PT position in each kidney.
  b, Held-out error reduction from adding PT position in whole cross-sections and PT-assigned cells.
  c, Fig. 4g for each kidney.
  d, Fig. 4h measured in each AKI kidney separately.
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
from scipy.interpolate import BSpline

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'paper'))

import fig4_draft2_assembly as f4
import fig5_aki_last_row as row
from aki_literature_story_test import load_tubules
from fig5_aki_sensitivity import _cv_gain

W, H = 183.0, 152.0
CTRL, AKI = ('Ctrl1A2', 'Ctrl1A4'), ('IR2A2', 'IR2A4')
SAMPLES = CTRL + AKI
ROW_AXIS = 'paper_figures/fig6/placement/injury_blind.parquet'
CONTROL, INJURED, TEAL, PURPLE = '#235B85', '#C8352B', '#167C78', '#76479B'
COLOR = dict(zip(SAMPLES, (CONTROL, CONTROL, INJURED, INJURED)))
LINE = dict(zip(SAMPLES, ('-', '--') * 2))
MARK = dict(zip(SAMPLES, 'os' * 2))
NAME = dict(zip(SAMPLES, ('Control kidney 1', 'Control kidney 2', 'AKI kidney 1', 'AKI kidney 2')))
PROGRAMS = (('Fibrinogen', 'Fibrinogen'), ('Spp1', 'Spp1'), ('KIM1', 'KIM-1'),
            ('Dediff', 'Dedifferentiation'), ('E2F', 'E2F targets'))
FIB_GENES, DEDIFF_GENES = ('Spp1', 'Fga', 'Fgg', 'Clu'), ('Havcr1', 'Krt20', 'Mki67')
# Label offsets in points, (right, down), where the default would collide.
OFFSET = {('mi_', 'Fgg'): (3, 5), ('mi_', 'Fga'): (3, -.5), ('mi_', 'Clu'): (2, -3),
          ('r_', 'Spp1'): (3, -4), ('r_', 'Fgg'): (4, -.5), ('r_', 'Fga'): (3, 5),
          ('r_', 'Mki67'): (-3, 6), ('r_', 'Havcr1'): (-3, 3), ('r_', 'Krt20'): (3, -1)}


def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
        'font.size': 6, 'axes.labelsize': 6, 'axes.titlesize': 6.2, 'xtick.labelsize': 5.5,
        'ytick.labelsize': 5.5, 'axes.linewidth': .55, 'axes.spines.top': False,
        'axes.spines.right': False, 'xtick.major.size': 2, 'ytick.major.size': 2,
        'xtick.major.width': .55, 'ytick.major.width': .55, 'xtick.major.pad': 1.5,
        'ytick.major.pad': 1.5, 'axes.labelpad': 2, 'legend.frameon': False, 'pdf.fonttype': 42,
        'svg.fonttype': 'none',
    })


def axes_at(fig, x, top, w, h):
    return fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])


def heading(fig, letter, title, x, top):
    fig.text(x / W, 1 - top / H, letter, fontsize=9, weight='bold', va='top')
    fig.text((x + 4.2) / W, 1 - (top + .4) / H, title, fontsize=6.6, weight='bold', va='top')


def bs_design(x, df):
    """Cubic B-spline basis with quantile knots, intercept dropped (as in Fig. 4)."""
    x = np.asarray(x, float)
    inner = np.quantile(x, np.linspace(0, 1, max(1, df - 3) + 2)[1:-1])
    knots = np.r_[[x.min()] * 4, inner, [x.max()] * 4]
    return BSpline.design_matrix(x, knots, 3).toarray()[:, 1:]


def s2_contrast(results):
    """Adjusted contrast in eight position bins per kidney, plus the held-out gain."""
    ps, qc, _ = load_tubules(results)
    counts = qc.layers['counts'][qc.obs_names.get_indexer(ps.index)].tocsr()
    lib = np.asarray(counts.sum(1)).ravel()
    genes = pd.Index(qc.var_names)

    def score(names):
        return np.log1p(counts[:, genes.get_indexer(names)].toarray() / lib[:, None] * 1e4).mean(1)

    ps['y'], ps['lib'] = score(row.INJ_GENES) - score(row.FIB_GENES), lib
    # Also compute PT-assigned cell contrast on the same reference PT axis
    b2c_dir = Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data'))) / 'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    ct = pd.read_parquet(b2c_dir / 'cell_to_tubule.parquet')
    ct['sample_norm'] = ct['sample'].str.replace('_', '', regex=False)
    ptc_y = {}
    need_g = list(dict.fromkeys(list(row.INJ_GENES) + list(row.FIB_GENES)))
    for sec, b2n in [('Ctrl1A2', 'Ctrl_1A2'), ('Ctrl1A4', 'Ctrl_1A4'), ('IR2A2', 'IR_2A2'), ('IR2A4', 'IR_2A4')]:
        ac = ad.read_h5ad(b2c_dir / f'{b2n}_filtered.h5ad')
        sec_pt = ps[ps['sample'].eq(sec)]
        f_to_uid = dict(zip(sec_pt['feature_index'].astype(int), sec_pt.index))
        cs = ct[(ct['sample_norm'].eq(sec)) & (ct['in_tubule']) & (ct['cell_type'].isin(['PT_S1', 'PT_S2', 'PT_S3']))]
        cs = cs[cs['feature_index'].astype(int).isin(f_to_uid)]
        ic = ac.obs_names.get_indexer(cs['cell_uid'].str.rsplit('-', n=1).str[0])
        cs, ic = cs.loc[ic >= 0], ic[ic >= 0]
        clib = np.asarray(ac.layers['counts'][ic].sum(1)).ravel().astype(float)
        craw = ac.layers['counts'][ic][:, ac.var_names.get_indexer(need_g)].toarray().astype(float)
        del ac
        dfa = pd.DataFrame(craw, columns=need_g)
        dfa['fidx'] = cs['feature_index'].astype(int).to_numpy()
        dfa['lib'] = clib
        gsum = dfa.groupby('fidx').sum()
        gsum = gsum[gsum['lib'] >= 500.0]
        lt = np.log1p(gsum[need_g].div(gsum['lib'], axis=0) * 1e4)
        lt.index = [f_to_uid[int(f)] for f in lt.index]
        ptc_y[sec] = pd.DataFrame({
            'y': lt[list(row.INJ_GENES)].mean(1) - lt[list(row.FIB_GENES)].mean(1),
            'lib': gsum['lib'].to_numpy(float),
        }, index=lt.index)

    curves, gains = [], []
    for s in SAMPLES:
        d = ps[ps['sample'].eq(s) & ps.core]
        cov = np.column_stack([np.log(d.lib), row._poly_design(d.depth.to_numpy()), np.log(d.area_um2),
                               d.bin_coverage, d.ray, d.log_glom])
        tile = np.unique(np.floor(d[['x_um', 'y_um']].to_numpy() / 500).astype(int), axis=0,
                         return_inverse=True)[1].ravel()
        gains.append(dict(assay='tubule', sample=s, n=len(d),
                          heldout_gain=_cv_gain(d.reference.to_numpy(), d[['y']].to_numpy(), cov, tile)[0]))
        dc = d.loc[d.index.intersection(ptc_y[s].index)]
        yc = ptc_y[s].loc[dc.index]
        cov_c = np.column_stack([np.log(yc.lib), row._poly_design(dc.depth.to_numpy()), np.log(dc.area_um2),
                                 dc.bin_coverage, dc.ray, dc.log_glom])
        tile_c = np.unique(np.floor(dc[['x_um', 'y_um']].to_numpy() / 500).astype(int), axis=0,
                           return_inverse=True)[1].ravel()
        gains.append(dict(assay='PT_cells', sample=s, n=len(dc),
                          heldout_gain=_cv_gain(dc.reference.to_numpy(), yc[['y']].to_numpy(), cov_c, tile_c)[0]))
        b = pd.qcut(d.reference, 8, labels=False).to_numpy()
        C = cov - cov.mean(0)
        X = np.column_stack([np.eye(8)[b], C / np.where(C.std(0) > 0, C.std(0), 1)])
        y = d.y.to_numpy()
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        res = y - X @ beta
        V = np.linalg.pinv(X.T @ X) * (res @ res) / (len(y) - np.linalg.matrix_rank(X))
        curves += [dict(sample=s, position=d.reference[b == k].mean(), mean=beta[k], se=V[k, k] ** .5)
                   for k in range(8)]
    return pd.DataFrame(curves), pd.DataFrame(gains).set_index(['assay', 'sample'])


def genes_per_kidney(results, axis_path, genes):
    """Fig. 4h quantities before averaging over the two AKI kidneys."""
    ps = pd.read_parquet(results / 'coast_runs/aki/04_pseudospace/pseudospace.parquet')
    qc = ad.read_h5ad(results / 'coast_runs/aki/02_qc/units_qc.h5ad')[ps.index].copy()
    xy = (qc.obs[['x_centroid', 'y_centroid']].to_numpy(float)
          * np.sqrt(qc.obs.area_um2 / qc.obs.polygon_area_px).to_numpy(float)[:, None])
    ps['x_um'], ps['y_um'] = xy.T
    ps['log_area'] = np.log(qc.obs.area_um2.to_numpy(float))
    ps['log_lib'] = np.log1p(np.asarray(qc.layers['counts'].sum(1)).ravel())
    for s in SAMPLES:
        m = ps['sample'].eq(s).to_numpy()
        ps.loc[m, 'depth'] = row._radial_boundary_depth(xy[m])
    keep = ps.segment_class.isin(f4.PT_SEGS).to_numpy()
    pt = ps[keep].copy()
    pt['t'] = row._normalize_pt_axis(pt, 'pseudospace')
    names = pd.Index(qc.var_names)
    X = qc.layers['lognorm'][np.flatnonzero(keep)].tocsr() / np.log(2)
    P = np.column_stack([np.asarray(X[:, names.get_indexer(g)].mean(1)).ravel()
                         for g in f4.PROG_DEFS.values()])
    Y = X[:, names.get_indexer(genes)].toarray()

    def cov_s2(d, tiles):
        c = [d.log_lib, bs_design(d.depth.to_numpy(), 5), row._poly_design(d.t.to_numpy(), 5)]
        if tiles:
            k = np.floor(d[['x_um', 'y_um']].to_numpy() / 500).astype(int)
            c.append(pd.get_dummies(pd.Series([f'{a}_{b}' for a, b in k]), drop_first=True).to_numpy(float))
        return np.column_stack(c)

    s2 = {s: (pt['sample'].eq(s) & pt.segment_class.eq('PT-S2')).to_numpy() for s in AKI}
    load = {}
    for s, m in s2.items():
        v = np.linalg.svd(f4.zscore(f4.resid(cov_s2(pt[m], False), P[m])), full_matrices=False)[2][0]
        load[s] = v * np.sign(v[list(f4.PROG_DEFS).index('Dediff')])
    out = pd.DataFrame(index=pd.Index(genes, name='gene'))
    for s, other in zip(AKI, AKI[::-1]):
        m = pt['sample'].eq(s).to_numpy()
        d = pt[m]
        cov = np.column_stack([d.log_lib, d.log_area, bs_design(d.depth.to_numpy(), 5),
                               pd.get_dummies(d.segment_class, drop_first=True).to_numpy(float),
                               bs_design(d.t.to_numpy(), 6)])
        out['mi_' + s] = f4.morans_i_k6(d[['x_um', 'y_um']].to_numpy(float), f4.resid(cov, Y[m]))
        m, cov = s2[s], cov_s2(pt[s2[s]], True)
        pc = f4.zscore(f4.resid(cov, P[m])) @ load[other]
        pc = (pc - pc.mean()) / np.linalg.norm(pc - pc.mean())
        R = f4.resid(cov, Y[m])
        norm = np.linalg.norm(R, axis=0)
        out['r_' + s] = np.where(norm > 1e-12, pc @ R / np.maximum(norm, 1e-12), 0)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results-root', type=Path,
                    default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    args = ap.parse_args()
    results = args.results_root.resolve()
    out = results / 'paper_figures/supplementary'
    out.mkdir(parents=True, exist_ok=True)

    curves, table = s2_contrast(results)
    axis_path = results / ROW_AXIS
    corr, h = f4.compute_row_data(results, axis_path)[-2:]
    per = genes_per_kidney(results, axis_path, h.gene.to_numpy())

    style()
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))

    heading(fig, 'a', 'Opposing injury programs change along S2', 1, 1)
    ax = axes_at(fig, 13, 8, 66, 34)
    for s in SAMPLES:
        d = curves[curves['sample'].eq(s)]
        ax.fill_between(d.position, d['mean'] - d.se, d['mean'] + d.se, color=COLOR[s], alpha=.15, lw=0)
        ax.plot(d.position, d['mean'], color=COLOR[s], ls=LINE[s], marker=MARK[s], ms=2.6, lw=1.1,
                mec='white', mew=.3, label=NAME[s])
    ax.set(xlabel='PT position',
           ylabel='KIM-1/dedifferentiation − fibrinogen\n(mean ln expression)')
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.02), fontsize=5.5, handlelength=2.2, labelspacing=.5)

    heading(fig, 'b', 'PT position improves held-out prediction', 103, 1)
    ax = axes_at(fig, 117, 8, 62, 34)
    ax.axhline(0, color='#BBBBBB', lw=.6, zorder=0)
    for i, assay in enumerate(('tubule', 'PT_cells')):
        for k, s in enumerate(SAMPLES):
            v = 100 * table.loc[(assay, s), 'heldout_gain']
            x = i + (k - 1.5) * .17
            ax.plot([x, x], [0, v], color=COLOR[s], lw=1.1, solid_capstyle='butt')
            ax.plot(x, v, MARK[s], color=COLOR[s], ms=4.2, mec='white', mew=.4)
            if s in AKI:
                ax.text(x, v + .55, f'{v:.1f}', ha='center', va='bottom', fontsize=5.5)
    ax.set(xlim=(-.5, 1.5), ylim=(-1.5, max(10.0, 100 * table.heldout_gain.max() * 1.25)),
           xticks=[0, 1], xticklabels=['Whole cross-sections', 'PT-assigned cells'],
           ylabel='Error reduction (%)')
    ax.tick_params(axis='x', length=0)

    heading(fig, 'c', 'Fibrinogen and Spp1 cluster in both AKI kidneys', 1, 53)
    for j, (key, label) in enumerate(PROGRAMS):
        ax = axes_at(fig, 13 + j * 34.2, 61, 29.5, 26)
        ax.axhline(0, color='#BBBBBB', lw=.6, zorder=0)
        for s in SAMPLES:
            d = corr[corr['sample'].eq(s) & corr.target.eq(key)]
            ax.plot(d.r_mid_um, d.r, color=COLOR[s], ls=LINE[s], marker=MARK[s], ms=2.3, lw=1, mec='white', mew=.3)
        ax.set(ylim=(-.06, .54), yticks=[0, .2, .4], xlim=(0, 560), xticks=[0, 250, 500], title=label)
        if j:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel('Residual correlation')
        if j == 2:
            ax.set_xlabel('Distance between S2 tubules (µm)')

    heading(fig, 'd', 'Gene measurements agree between AKI kidneys', 1, 97)
    stats = {}
    for j, (key, title) in enumerate((('mi_', 'Residual spatial clustering (Moran’s I)'),
                                      ('r_', 'Correlation with injury PC1 within S2'))):
        ax = axes_at(fig, 13 + j * 62, 107, 36, 36)
        x, y = per[key + AKI[0]], per[key + AKI[1]]
        stats[key + 'pearson'] = float(np.corrcoef(x, y)[0, 1])
        lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
        pad = .05 * (hi - lo)
        lim = (lo - pad, hi + pad)
        ax.plot(lim, lim, color='#CCCCCC', lw=.6, ls=(0, (3, 2)), zorder=0)
        ax.scatter(x, y, s=3, color='#B5B8BA', lw=0, alpha=.7, rasterized=True)
        for names, color in ((FIB_GENES, TEAL), (DEDIFF_GENES, PURPLE)):
            for g in names:
                ax.plot(x[g], y[g], 'o', color=color, ms=3.4, mec='white', mew=.4)
                dx, dy = OFFSET.get((key, g), (3, -1))
                ax.annotate(g, (x[g], y[g]), xytext=(dx, dy), textcoords='offset points', fontsize=5.4,
                            style='italic', color=color, va='center', ha='left' if dx > 0 else 'right')
        ax.set(xlim=lim, ylim=lim, xlabel='AKI kidney 1', ylabel='AKI kidney 2')
        ax.set_title(title, fontsize=6)
        ax.locator_params(nbins=4)
        ax.text(.04, .97, f"r = {stats[key + 'pearson']:.2f}", transform=ax.transAxes, va='top', fontsize=5.8)

    for k, (color, label) in enumerate(((TEAL, 'Fibrinogen-rich'), (PURPLE, 'Dedifferentiation, cycling'),
                                        ('#B5B8BA', 'Other AKI-induced genes'))):
        fig.text(124 / W, 1 - (112 + 5 * k) / H, '●', color=color, fontsize=5.5, va='center')
        fig.text(127 / W, 1 - (112 + 5 * k) / H, label, fontsize=5.8, va='center')

    stem = out / 'supp_fig8_aki_controls'
    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(stem.with_suffix('.' + ext), dpi=300)
    plt.close(fig)
    at250 = corr[corr.r_mid_um.eq(250)].pivot(index='target', columns='sample', values='r')
    stem.with_name(stem.name + '_stats.json').write_text(json.dumps({
        'heldout_gain': {a: table.loc[a].heldout_gain.to_dict() for a in ('tubule', 'PT_cells')},
        'n': {a: table.loc[a].n.astype(int).to_dict() for a in ('tubule', 'PT_cells')},
        'residual_r_200_300um': at250.round(4).T.to_dict(), 'n_genes': len(per), **stats,
        'genes': per.loc[list(FIB_GENES + DEDIFF_GENES)].round(4).T.to_dict()}, indent=1))
    print(table, at250.round(3), len(per), stats, per.loc[list(FIB_GENES + DEDIFF_GENES)].round(3), sep='\n')


if __name__ == '__main__':
    main()
