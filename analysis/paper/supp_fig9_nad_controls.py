#!/usr/bin/env python3
"""Supplementary Fig. 9 | Tryptophan-NAD+ profiles in PT-assigned cells and on gene-withheld axes.

  a, Fig. 5f,g profiles from PT-assigned cells only.
  b, Fig. 5f,g profiles after rebuilding the axis without the plotted gene (five rebuilt axes).
  c, Early-to-late change in ACMSD and ASPDH in every section, for both checks together.

Position, bins, smoothing and r follow Fig. 5. The rebuilt axes are the complementary gene halves of
fig3_robustness.py; each gene is scored only on the axes whose half did not contain it.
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
from scipy import sparse

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'analysis' / 'paper'), str(REPO / 'analysis' / 'paper' / 'spatial_compare')]

from common import CTRL, HUMAN, PT, load_run, rate_profile, reference_quantile, roots
from hvm_functional_position import pt_cell_counts

W, H = 183.0, 143.0
SAMPLES = list(CTRL) + list(HUMAN)
GENES = ('Slc6a19', 'Haao', 'Acmsd', 'Aspdh')
MOUSE, HUMAN_RED = '#235B85', '#C8352B'
COLOR = dict(zip(SAMPLES, (MOUSE, MOUSE, HUMAN_RED, HUMAN_RED)))
LINE = dict(zip(SAMPLES, ('-', '--') * 2))
MARK = dict(zip(SAMPLES, 'os' * 2))
NAME = dict(zip(SAMPLES, ('Mouse kidney 1', 'Mouse kidney 2', 'Human section 1', 'Human section 2')))
SEGMENTS = ('#E6EEF8', '#E8F2E9', '#F8F1E8')
GRID = .12 + .04 * np.arange(20)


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


def withheld_axes(results, ref):
    """Reference PT tubules reordered on each rebuilt axis, with the genes offered to that rebuild."""
    qc = ad.read_h5ad(results / 'coast_runs/hvm/02_qc/units_qc.h5ad', backed='r')
    qobs = qc.obs.loc[ref.index].copy()
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    qc.file.close()
    pt, control = ref.segment_class.isin(PT), ref['sample'].isin(CTRL)
    axes = {'reference': (ref.t.where(pt), set())}
    folder = results / 'paper_figures/fig3/robustness/hvm/reruns'
    for seed in range(5):
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        cut = len(pool) // 2
        for half, offered in (('A', perm[:cut]), ('B', perm[cut:])):
            path = folder / f'gene_half_s{seed}_{half}.parquet'
            info = json.loads(path.with_suffix('.json').read_text())
            if (len(pool), len(offered)) != (info['n_pool'], info['n_offered']):
                raise ValueError(f'Refit feature pool mismatch: {path.name}')
            t = pd.read_parquet(path).t.reindex(ref.index).where(pt)
            axes[f'{seed}{half}'] = (pd.Series(reference_quantile(t, control), index=ref.index),
                                     set(pool[offered]))
    return axes, qobs


def binned_cpm(obs, counts, library, position):
    """Pooled CPM (section x gene x bin) and units per bin over PT positions 0.1-0.9."""
    t = np.nan_to_num(np.asarray(position, float), nan=-1)
    bins = np.where((t >= .1) & (t <= .9), np.clip((t - .1) / .04, 0, 19).astype(int), -1)
    rates, n = [], []
    for sample in SAMPLES:
        ids = np.flatnonzero(obs['sample'].eq(sample).to_numpy() & (bins >= 0))
        rates.append(rate_profile(counts[ids], bins[ids], 20, library[ids])[0])
        n.append(np.bincount(bins[ids], minlength=20))
    return np.array(rates), np.array(n)


def fraction_of_peak(rate):
    smooth = np.convolve(np.pad(rate, 1, 'edge'), [.25, .5, .25], 'valid')
    return smooth / smooth.max()


def analyse(results, data):
    ref, _, counts, genes = load_run(results, 'hvm', counts=True)
    library = np.asarray(counts.sum(1)).ravel()
    axes, qobs = withheld_axes(results, ref)
    args = argparse.Namespace(results_root=results, data_root=data)
    cell_ref, raw, _ = pt_cell_counts(args, ref, qobs, genes, list(GENES))
    cell_ref = cell_ref[cell_ref.segment_class.isin(PT)]
    raw = raw.loc[cell_ref.index, list(GENES)]
    assays = {'tubule': (ref, counts[:, pd.Index(genes).get_indexer(GENES)], library),
              'PT_cells': (cell_ref, sparse.csr_matrix(raw.to_numpy()), cell_ref.lib.to_numpy())}
    rows, curves = [], {}
    for assay, (obs, x, lib) in assays.items():
        for axis, (position, offered) in axes.items():
            rate, n = binned_cpm(obs, x, lib, position.reindex(obs.index))
            ok = (n >= 10).all(0)
            log = np.log2(rate + 2)
            change = np.log2((rate[..., -5:].mean(-1) + 5) / (rate[..., :5].mean(-1) + 5))
            for j, gene in enumerate(GENES):
                if gene in offered:
                    continue
                curves[assay, axis, gene] = np.array([fraction_of_peak(r) for r in rate[:, j]])
                rows.append(dict(assay=assay, axis=axis, gene=gene, bins=int(ok.sum()),
                                 r=np.corrcoef(log[:2, j].mean(0)[ok], log[2:, j].mean(0)[ok])[0, 1],
                                 **{f'change_{s}': c for s, c in zip(SAMPLES, change[:, j])}))
    n_units = {a: obs.loc[obs.segment_class.isin(PT), 'sample'].value_counts().reindex(SAMPLES).to_dict()
               for a, (obs, _, _) in assays.items()}
    return pd.DataFrame(rows), curves, n_units


def check(table, results):
    """Tubule r must equal the table behind Fig. 5."""
    saved = pd.read_csv(results / 'paper_figures/fig5/theme_audit/axis_metrics.csv.gz',
                        usecols=['gene', 'axis', 'r_log'])
    both = table[table.assay.eq('tubule')].merge(saved, on=['gene', 'axis'])
    assert len(both) == 24 and np.allclose(both.r, both.r_log, atol=1e-6), 'r differs from Fig. 5'


def profile_axes(fig, j, top, gene, borders):
    ax = axes_at(fig, 13 + j * 43.5, top, 36, 24)
    for lo, hi, color in zip((.1, *borders), (*borders, .9), SEGMENTS):
        ax.axvspan(lo, hi, color=color, lw=0)
    ax.set(xlim=(.1, .9), ylim=(0, 1.06), xticks=[.2, .5, .8], yticks=[0, .5, 1], xlabel='PT position')
    ax.set_title(gene.upper(), style='italic', pad=8)
    if j == 0:
        ax.set_ylabel('Fraction of peak')
    else:
        ax.set_yticklabels([])
    return ax


def main():
    data, results = roots()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=data)
    parser.add_argument('--results-root', type=Path, default=results)
    args = parser.parse_args()
    results = args.results_root
    out = results / 'paper_figures' / 'supplementary'
    out.mkdir(parents=True, exist_ok=True)

    table, curves, n_units = analyse(results, args.data_root)
    check(table, results)
    withheld = table[table.axis.ne('reference')]
    borders = pd.read_csv(results / 'paper_figures/fig5/screen/genes.csv', usecols=['b12', 'b23'],
                          nrows=1).iloc[0].tolist()
    style()
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))

    heading(fig, 'a', 'Profiles in PT-assigned cells', 1, 1)
    for j, gene in enumerate(GENES):
        ax = profile_axes(fig, j, 13, gene, borders)
        for sample, y in zip(SAMPLES, curves['PT_cells', 'reference', gene]):
            ax.plot(GRID, y, color=COLOR[sample], ls=LINE[sample], lw=1)
        r = table.query("assay == 'PT_cells' and axis == 'reference' and gene == @gene").r.item()
        ax.text(.5, 1.02, f'r = {r:.2f}'.replace('-', '−'), transform=ax.transAxes, ha='center', fontsize=5.5)

    heading(fig, 'b', 'Profiles after rebuilding the axis without the plotted gene', 1, 49)
    for j, gene in enumerate(GENES):
        ax = profile_axes(fig, j, 61, gene, borders)
        rebuilt = withheld.query("assay == 'tubule' and gene == @gene")
        for axis in rebuilt.axis:
            y = curves['tubule', axis, gene]
            for species, color in ((slice(0, 2), MOUSE), (slice(2, 4), HUMAN_RED)):
                ax.plot(GRID, y[species].mean(0), color=color, lw=.6, alpha=.75)
        ax.text(.5, 1.02, f'median r = {rebuilt.r.median():.2f}'.replace('-', '−'), transform=ax.transAxes,
                ha='center', fontsize=5.5)

    heading(fig, 'c', 'ACMSD and ASPDH change in opposite directions in every section', 1, 97)
    for j, (gene, assay, title) in enumerate((('Acmsd', 'tubule', 'Whole cross-sections'),
                                             ('Acmsd', 'PT_cells', 'PT-assigned cells'),
                                             ('Aspdh', 'tubule', 'Whole cross-sections'),
                                             ('Aspdh', 'PT_cells', 'PT-assigned cells'))):
        ax = axes_at(fig, 13 + j * 32 + (j > 1) * 9, 107, 26, 27)
        ax.axhline(0, color='#B5B8BA', lw=.6)
        for k, sample in enumerate(SAMPLES):
            values = withheld.query('assay == @assay and gene == @gene')[f'change_{sample}']
            full = table.query("assay == @assay and gene == @gene and axis == 'reference'")[f'change_{sample}'].item()
            ax.plot([k - .28, k + .28], [full] * 2, color='#222222', lw=1, zorder=3)
            ax.scatter(k + np.linspace(-.18, .18, len(values)), values, s=8, marker=MARK[sample],
                       color=COLOR[sample], lw=0, alpha=.85, zorder=2)
        ax.set(xlim=(-.6, 3.6), xticks=range(4), xticklabels=['1', '2', '1', '2'],
               ylim=(-5, 1.6) if gene == 'Acmsd' else (-.4, .9),
               yticks=[-4, -2, 0] if gene == 'Acmsd' else [-.3, 0, .3, .6])
        ax.set_title(title, pad=3)
        for x, label, color in ((.5, 'Mouse', MOUSE), (2.5, 'Human', HUMAN_RED)):
            ax.text(x, -.17, label, transform=ax.get_xaxis_transform(), ha='center', va='top', color=color)
        if j % 2 == 0:
            ax.set_ylabel(f'{gene.upper()} late vs early (log$_2$)')
        else:
            ax.set_yticklabels([])

    handles = [plt.Line2D([], [], color=COLOR[s], ls=LINE[s], lw=1, label=NAME[s]) for s in SAMPLES]
    fig.legend(handles=handles, loc='upper right', bbox_to_anchor=(1 - 3 / W, 1 - .6 / H), ncol=4, fontsize=5.6,
               handlelength=2.2, columnspacing=1.4, borderaxespad=0)
    handles = [plt.Line2D([], [], color='#777777', marker='o', ms=2.6, lw=0, label='Rebuilt axes'),
               plt.Line2D([], [], color='#222222', lw=1, label='Main axis')]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(152 / W, 1 - 109 / H), fontsize=5.6,
               handlelength=1.4, borderaxespad=0)

    stem = out / 'supp_fig9_nad_controls'
    for ext in ('pdf', 'svg', 'png'):
        tmp = out / f'supp_fig9_nad_controls.tmp.{ext}'
        fig.savefig(tmp, dpi=300, facecolor='white')
        os.replace(tmp, stem.with_suffix(f'.{ext}'))
    plt.close(fig)
    (out / 'supp_fig9_nad_controls_stats.json').write_text(json.dumps(
        {'n_pt_units': n_units, 'metrics': table.to_dict('records')}, indent=2))
    print(table.pivot_table(index=['gene', 'assay'], columns='axis', values='r').round(2).to_string())
    print(json.dumps(n_units))


if __name__ == '__main__':
    main()
