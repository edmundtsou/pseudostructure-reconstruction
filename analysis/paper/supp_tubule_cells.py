"""Supplementary Figure: the cell types inside PT tubules change along the COAST axis.

Cells are the bin2cell reconstructions of the mouse bundle with its cell-type annotation; a cell belongs to the tubule
polygon (v4fix) that contains it (cell_to_tubule.parquet, feature_index = unit number of the aki COAST run). Each PT
tubule carries its COAST position, ranked within its section. Cells of the bundle's 'Plvap_positive_capillary_endothelium'
annotation that sit inside PT tubules carry PT transcripts and no more endothelial transcript than PT cells (panel d), so
they are drawn as their own group, 'transitional PT'.

  a  example tubules of one control section ordered by position, cells coloured by type
  b  cell-type composition of PT tubules along the axis (20 position bins), every section
  c  within-tubule mixing of the S1/S2/S3 labels (Gini-Simpson, tubules with >= 4 PT cells) against labels shuffled
     among cells of the same position bin in other tubules (50 shuffles)
  d  marker expression (mean log1p CP10k) of the control cells at positions 0.55-0.8, with endothelium outside tubules

  python analysis/paper/supp_tubule_cells.py [--data-root <dir>] [--results-root <dir>]
Writes <results-root>/paper_figures/supplementary/tubule_cells.{png,pdf} and tubule_cells_composition.csv.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Polygon
from scipy import sparse

REPO = next(p for p in Path(__file__).resolve().parents if (p / 'pseudospace').is_dir())
BUNDLE = 'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
SECTIONS = {'Ctrl_1A2': 'Ctrl1A2', 'Ctrl_1A4': 'Ctrl1A4', 'IR_2A2': 'IR2A2', 'IR_2A4': 'IR2A4'}
EC = 'Plvap_positive_capillary_endothelium'
GROUPS = {'PT_S1': 'S1', 'PT_S2': 'S2', EC: 'transitional PT', 'PT_S3': 'S3'}
COLORS = {'S1': '#9ecae1', 'S2': '#3182bd', 'transitional PT': '#e6550d', 'S3': '#08306b', 'other': '#bdbdbd'}
MARKERS = ['Lrp2', 'Plvap', 'Emcn', 'Kdr', 'Slc34a1', 'Slc7a13', 'Slc22a7', 'Pigr']
NBIN, MIN_PT, NSHUF, GALLERY = 20, 4, 50, (0.05, 0.2, 0.35, 0.5, 0.62, 0.68, 0.75, 0.9)


def cells_in_pt(data_root: Path, results_root: Path) -> pd.DataFrame:
    m = pd.read_parquet(data_root / BUNDLE / 'cell_metadata.parquet',
                        columns=['cell_uid', 'sample', 'cell_type', 'x_fullres_px', 'y_fullres_px'])
    t = pd.read_parquet(data_root / BUNDLE / 'cell_to_tubule.parquet', columns=['cell_uid', 'feature_index', 'in_tubule'])
    c = m.merge(t, on='cell_uid')
    c = c[c.in_tubule & c.feature_index.notna()].copy()
    c['sample'] = c['sample'].astype(str)
    c['section'] = c['sample'].map(SECTIONS)
    c['unit'] = c['section'] + '_unit_' + c.feature_index.astype(int).astype(str)
    ps = pd.read_parquet(results_root / 'coast_runs/aki/04_pseudospace/pseudospace.parquet')
    ps = ps[ps.coarse_class == 'PT'].copy()
    ps['x'] = ps.groupby('sample').pseudospace.rank(pct=True)
    c = c.merge(ps[['x']], left_on='unit', right_index=True)
    c['bin'] = np.minimum((c.x * NBIN).astype(int), NBIN - 1)
    c['group'] = c.cell_type.map(GROUPS).fillna('other')
    return c


def mixing(c: pd.DataFrame, rng) -> pd.DataFrame:
    rows = []
    for s, d in c[c.group.isin(['S1', 'S2', 'S3'])].groupby('section'):
        n = d.groupby('unit').size()
        d = d[d.unit.isin(n[n >= MIN_PT].index)].reset_index(drop=True)
        gs = lambda lab: d.assign(l=lab).groupby('unit').l.agg(lambda v: 1 - (v.value_counts(normalize=True) ** 2).sum())  # noqa: E731
        obs, ub = gs(d.group.to_numpy()), d.groupby('unit').bin.first()
        idx = d.groupby('bin').indices
        null = []
        for _ in range(NSHUF):
            lab = d.group.to_numpy().copy()
            for ix in idx.values():
                lab[ix] = rng.permutation(lab[ix])
            null.append(gs(lab))
        null = pd.concat(null, axis=1).mean(1)
        for b in range(NBIN):
            u = ub[ub == b].index
            rows.append(dict(section=s, bin=b, n_tubules=len(u), observed=obs[u].mean(), shuffled=null[u].mean()))
    return pd.DataFrame(rows)


def markers(c: pd.DataFrame, data_root: Path) -> pd.DataFrame:
    meta = pd.read_parquet(data_root / BUNDLE / 'cell_metadata.parquet', columns=['cell_uid', 'sample', 'cell_type']).astype(str)
    rows = []
    for raw in ['Ctrl_1A2', 'Ctrl_1A4']:
        a = ad.read_h5ad(data_root / BUNDLE / f'{raw}_filtered.h5ad', backed='r')
        d = c[(c['sample'] == raw) & c.x.between(0.55, 0.8)]
        sets = {g: d[d.group == g].cell_uid for g in ['S2', 'transitional PT', 'S3']}
        sets['endothelium outside tubules'] = meta[(meta['sample'] == raw) & (meta.cell_type == EC)
                                                   & ~meta.cell_uid.isin(c.cell_uid)].cell_uid
        for g, uid in sets.items():
            ix = np.sort(a.obs_names.get_indexer(uid.str.rsplit('-', n=1).str[0]))
            sub = a[ix[ix >= 0]].to_memory()
            X = sparse.csr_matrix(sub.layers['counts'])
            tot = np.asarray(X.sum(1)).ravel()
            gi = [sub.var_names.get_loc(k) for k in MARKERS]
            v = np.log1p(X[:, gi].toarray() / tot[:, None] * 1e4).mean(0)
            rows.append(dict(section=SECTIONS[raw], group=g, n=len(sub), **dict(zip(MARKERS, v))))
    return pd.DataFrame(rows)


def gallery(ax, c: pd.DataFrame, data_root: Path, section='Ctrl1A2'):
    feats = json.load(open(data_root / f'segmentations/v4fix/{section}_v4fix.geojson'))['features']
    d = c[c.section == section]
    n = d.groupby('unit').agg(x=('x', 'first'), n=('group', 'size'))
    n = n[n.n >= 8]
    off = 0.0
    for target in GALLERY:
        u = (n.x - target).abs().nsmallest(15).index
        u = n.loc[u].n.idxmax()
        ring = np.asarray(feats[int(u.rsplit('_', 1)[1])]['geometry']['coordinates'][0], float)
        cen = ring.mean(0)
        ring = ring - cen
        r = np.abs(ring).max()
        ax.add_patch(Polygon(np.c_[ring[:, 0] / r + off, -ring[:, 1] / r], fill=False, lw=0.7, ec='0.3'))
        cu = d[d.unit == u]
        ax.scatter((cu.x_fullres_px - cen[0]) / r + off, -(cu.y_fullres_px - cen[1]) / r,
                   c=cu.group.map(COLORS), s=16, edgecolors='k', linewidths=0.2, zorder=3)
        ax.text(off, -1.35, f'{n.x[u]:.2f}', ha='center', fontsize=7)
        off += 2.3
    ax.set_xlim(-1.2, off - 1.1)
    ax.set_ylim(-1.6, 1.2)
    ax.set_aspect('equal')
    ax.axis('off')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--data-root', default=os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data')))
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    data_root, results_root = Path(args.data_root), Path(args.results_root)
    out = results_root / 'paper_figures/supplementary'
    out.mkdir(parents=True, exist_ok=True)
    c = cells_in_pt(data_root, results_root)
    comp = c.groupby(['section', 'bin']).group.value_counts(normalize=True).unstack(fill_value=0)
    comp.to_csv(out / 'tubule_cells_composition.csv')
    mix = mixing(c, np.random.default_rng(0))
    mk = markers(c, data_root)
    print(c.groupby('section').unit.nunique().to_string(), len(c))
    print(mix.round(3).to_string())
    print(mk.round(2).to_string())

    plt.rcParams.update({'font.size': 7, 'axes.spines.top': False, 'axes.spines.right': False})
    fig = plt.figure(figsize=(7.2, 7.2))
    gs = fig.add_gridspec(4, 4, height_ratios=[1.3, 1, 1, 1.1], hspace=0.7, wspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    gallery(ax, c, data_root)
    ax.text(-0.02, 1.0, 'a', transform=ax.transAxes, fontsize=10, fontweight='bold')
    xc = (np.arange(NBIN) + 0.5) / NBIN
    for j, s in enumerate(SECTIONS.values()):
        d = comp.loc[s].reindex(range(NBIN)).fillna(0)
        ax = fig.add_subplot(gs[1, j])
        ax.stackplot(xc, *[d.get(k, 0 * xc) for k in COLORS], colors=list(COLORS.values()), labels=list(COLORS))
        ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], title=s)
        if j == 0:
            ax.set_ylabel('fraction of cells')
            ax.text(-0.45, 1.12, 'b', transform=ax.transAxes, fontsize=10, fontweight='bold')
        if j == 3:
            ax.legend(fontsize=6, frameon=False, loc='center left', bbox_to_anchor=(1.0, 0.5))
        m = mix[mix.section == s].set_index('bin')
        m = m[m.n_tubules >= 30]
        ax = fig.add_subplot(gs[2, j])
        ax.plot((m.index + 0.5) / NBIN, m.observed, color='k', lw=1.2, label='observed')
        ax.plot((m.index + 0.5) / NBIN, m.shuffled, color='0.6', lw=1.2, ls='--', label='shuffled')
        ax.set(xlim=(0, 1), ylim=(0, 0.5), xticks=[0, 0.5, 1], xlabel='PT position')
        if j == 0:
            ax.set_ylabel('within-tubule mixing')
            ax.text(-0.45, 1.12, 'c', transform=ax.transAxes, fontsize=10, fontweight='bold')
        if j == 3:
            ax.legend(fontsize=6, frameon=False, loc='center left', bbox_to_anchor=(1.0, 0.5))
    ax = fig.add_subplot(gs[3, :3])
    order = ['S2', 'transitional PT', 'S3', 'endothelium outside tubules']
    mm = mk.groupby('group')[MARKERS].mean().loc[order]
    im = ax.imshow(mm.to_numpy(), cmap='Greys', aspect='auto', vmin=0)
    ax.set(xticks=range(len(MARKERS)), yticks=range(len(order)))
    ax.set_xticklabels(MARKERS, rotation=40, ha='right', style='italic')
    ax.set_yticklabels(order)
    for i in range(len(order)):
        for k in range(len(MARKERS)):
            v = mm.iat[i, k]
            ax.text(k, i, f'{v:.1f}', ha='center', va='center', fontsize=6, color='w' if v > 2 else 'k')
    fig.colorbar(im, ax=ax, fraction=0.03, label='log1p CP10k')
    ax.text(-0.3, 1.1, 'd', transform=ax.transAxes, fontsize=10, fontweight='bold')
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'tubule_cells.{ext}', dpi=300, bbox_inches='tight')


if __name__ == '__main__':
    main()
