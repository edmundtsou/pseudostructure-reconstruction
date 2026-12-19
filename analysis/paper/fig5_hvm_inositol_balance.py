"""Exploratory Fig. 5 alternative. Run fig5_hvm_inositol_audit.py first.

Spatial resampling is conditional on the section and axis. Both human sections
are cortex from one donor. These are transcript ratios, not metabolic rates.
"""
import argparse
import json
import os
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.model_selection import GroupKFold

from fig5_aki_last_row import _poly_design, _radial_boundary_depth
from fig5_hvm_inositol_audit import (REPO, SAMPLES, WINDOW, fingerprints,
                                     same_s2_mask, shared_pt_positions)
from fig5_hvm_reversals_row import COLOR, SECTIONS

GENES = ['Miox', 'Slc5a11', 'Dcxr']
AXES = {'reference': 'segment_class', 'withheld': 'blind_label'}
EDGES = np.linspace(*WINDOW, 4)


def contrasts(log_ratio):
    """Early, middle and late on last dimension. Positive bend for a later fall."""
    early, middle, late = np.moveaxis(log_ratio, -1, 0)
    return np.stack([late - early, middle - early, late - middle,
                     (middle - early) - (late - middle)], axis=-1)


def load_units(root, audit, genes):
    meta = json.loads((audit / 'target_withheld_current.json').read_text())
    summary = json.loads((audit / 'audit_summary.json').read_text())
    if summary['inputs'] != fingerprints(root, audit) or not set(genes) <= set(meta['genes']):
        raise ValueError('Rerun the HVM inositol audit with all targets excluded')
    if any(summary['centroids'][s]['max_error_pixels'] > 1 for s in SAMPLES):
        raise ValueError('Centroid check failed')
    p = shared_pt_positions(root, audit / 'target_withheld_current.parquet')
    q = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad')
    for sample in SAMPLES:
        d = q.obs[q.obs['sample'] == sample]
        xy = d[['x_centroid', 'y_centroid']].to_numpy(float)
        p.loc[p['sample'] == sample, 'depth'] = pd.Series(_radial_boundary_depth(xy), index=d.index)
    q = q[p.index]
    if not np.array_equal(q.obs['sample'], p['sample']) or not set(genes) <= set(q.var_names):
        raise ValueError('Check QC sample identities and measured orthologs')
    counts = q.layers['counts'].tocsr()
    nuclear = ~q.var_names.str.lower().str.startswith('mt-')
    p['lib'] = np.asarray(counts[:, nuclear].sum(1)).ravel()
    p['mito'] = 1 - p.lib / np.asarray(counts.sum(1)).ravel()
    p['area'], p['coverage'] = q.obs.area_um2, q.obs.bin_coverage
    tiles = np.floor(q.obs[['x_centroid', 'y_centroid']].to_numpy() / 1000)
    p['tile'] = np.unique(tiles, axis=0, return_inverse=True)[1].ravel()
    p['s2'] = same_s2_mask(p)
    p[genes] = counts[:, q.var_names.get_indexer(genes)].toarray()
    return p


def prediction_gain(d, axis, denominator):
    """Condition on the two-gene total, score added position on held-out tiles."""
    d = d[d.Miox + d[denominator] > 0]
    y = d[['Miox', denominator]].to_numpy(float)
    t = d[axis].to_numpy()
    x = np.column_stack([pd.get_dummies(d[AXES[axis]], dtype=float),
                         np.log1p(d.lib), d.mito, np.log(d.area), d.coverage,
                         _poly_design(d.depth.to_numpy())])
    dev = np.zeros(2)
    for train, test in GroupKFold(5).split(t, groups=d.tile):
        for j, design in enumerate([x, np.column_stack([x, t, t*t])]):
            model = sm.GLM(y[train], design[train], family=sm.families.Binomial()).fit()
            if not model.converged:
                raise ValueError('Unconverged binomial model')
            n = y[test].sum(1)
            dev[j] += sm.families.Binomial().deviance(
                y[test, 0] / n, model.predict(design[test]), freq_weights=n)
    return 1 - dev[1] / dev[0]


def resample(d, axis, rng):
    # Reuse each tile draw across genes and all three parts of the PT.
    n = d.tile.nunique()
    cube = np.zeros((n, 3, len(GENES)))
    np.add.at(cube, (pd.factorize(d.tile)[0], np.digitize(d[axis], EDGES[1:3])),
              d[GENES].to_numpy())
    weights = rng.multinomial(n, np.full(n, 1/n), size=2000)
    draws = (weights @ cube.reshape(n, -1)).reshape(-1, 3, len(GENES))
    if np.any(draws <= 0):
        raise ValueError('Unsupported bootstrap window, no pseudocount applied')
    return np.log2(draws)


def pair_context(groups, totals):
    """Count dependent pairs, comparing only genes with the same inversion."""
    rows = []
    for block, g in groups.groupby('block'):
        x = np.stack([totals[a, s][g.index].to_numpy() for a in AXES for s in SAMPLES])
        if np.any(x <= 0):
            raise ValueError('Empty gene window')
        i, j = np.triu_indices(len(g), 1)
        z = contrasts(np.log2(x[:, :, i] / x[:, :, j]).transpose(2, 0, 1))
        direction = np.sign(z[:, :1, 0])
        shared = (z[:, :, 0] * direction > 0).all(1)
        mouse = np.tile([s in SECTIONS['mouse'] for s in SAMPLES], len(AXES))
        timing = -direction * z[:, :, 3] * np.where(mouse, 1, -1)
        rows.append(pd.DataFrame(dict(block=block, first=g.index[i], second=g.index[j],
                                      shared=shared, both_later=shared & (-direction * z[:, :, 3] > 0).all(1),
                                      mouse_later=shared & (timing > 0).all(1),
                                      human_later=shared & (timing < 0).all(1))))
    return pd.concat(rows, ignore_index=True)


def external(data, root):
    """Per-donor segment ratios without pseudocounts, separate from the figure."""
    ortho = pd.read_csv(root/'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    human = ortho.set_index('mouse_symbol').loc[GENES, 'human_symbol']
    lake = ad.read_h5ad(data/'external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad', backed='r')
    census = ad.read_h5ad(data/'external/census_pt_cells/mouse_pt_cells.h5ad')
    rows = []
    for source, a in [('Lake', lake), ('Census', census)]:
        o = a.obs
        if source == 'Lake':
            keep = o.disease.eq('normal') & o.region.eq('C')
            labels = o['subclass.l2']
            symbols = a.raw.var.feature_name
            cols = [np.flatnonzero(symbols == g) for g in human]
            matrix = a.raw.X
        else:
            keep = o.development_stage.eq('3-6 month-old mature stage')
            labels = 'PT-S' + o.cell_type.astype(str).str.extract(r'segment (\d)$')[0]
            cols = [np.flatnonzero(a.var_names == g) for g in GENES]
            matrix = a.X.tocsr()
        if any(len(c) != 1 for c in cols):
            raise ValueError('Missing or ambiguous external symbol')
        for donor, d in o[keep & labels.isin(['PT-S1', 'PT-S2', 'PT-S3'])].groupby('donor_id', observed=True):
            counts = []
            for seg in ['PT-S1', 'PT-S2', 'PT-S3']:
                ids = np.sort(o.index.get_indexer(d.index[labels.loc[d.index] == seg]))
                if len(ids) < 30:
                    break
                counts.append(np.asarray(matrix[ids, :][:, np.concatenate(cols)].sum(0)).ravel())
            if len(counts) == 3:
                rows.append((source, donor, np.array(counts)))
    lake.file.close()
    tpm = pd.read_csv(data/'external/segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz',
                      sep='\t').set_index('Gene_symbol').loc[GENES]
    for mouse in sorted({c.split('_')[0] for c in tpm if '_PTS1_' in c}):
        means = [tpm.filter(regex=f'^{mouse}_PTS{i}_').mean(1) for i in (1, 2, 3)]
        rows.append(('Chen', mouse, np.stack(means)))
    result = []
    for source, donor, v in rows:
        if not (v > 0).all():
            raise ValueError('External ratio lacks support')
        for j, g in enumerate(GENES[1:], 1):
            z = np.log2(v[:, 0] / v[:, j])
            result.append([source, donor, g, *z, *contrasts(z)])
    return pd.DataFrame(result, columns=['source', 'donor', 'denominator', 'S1', 'S2', 'S3', 'net', 'first', 'second', 'bend'])


def plot(profiles, stats, out, gene):
    with plt.rc_context({'font.size': 7, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.linewidth': .6, 'pdf.fonttype': 42}):
        fig, axes = plt.subplots(1, 4, figsize=(8.7, 2.5), layout='constrained')
        for ax, title in zip(axes, ['MIOX', gene.upper(), 'MIOX / ' + gene.upper(), 'Where the ratio falls']):
            ax.set_title(title, loc='left', fontweight='bold', fontsize=8)
            ax.axhline(0, lw=.6, color='.7', zorder=0)
        for ax in axes[:3]:
            ax.axvspan(.4, .65, color='#eff1f2', zorder=-1)
            ax.set(xticks=[.15, .4, .65, .9], xlabel='PT position (COAST)')
        axes[0].set_ylabel('log₂ change from early PT')
        for species, samples in SECTIONS.items():
            for i, sample in enumerate(samples):
                d = profiles[sample]
                for ax, y in zip(axes, [d.Miox, d[gene], d.Miox - d[gene]]):
                    ax.plot(d.index, y-y.iloc[:2].mean(), color=COLOR[species], lw=1.4,
                            ls=['-', '--'][i], label=species.capitalize() if not i else None)
        axes[0].legend(frameon=False, loc='lower left', fontsize=6)
        for ax in axes[:2]:
            ax.set_ylim(-4.35, 3.45)
        ax = axes[3]
        for j, s in enumerate(SAMPLES):
            r = stats.loc[s]
            color = COLOR['mouse' if s in SECTIONS['mouse'] else 'human']
            for k, var in enumerate(['first', 'second']):
                y = r[var]
                ax.errorbar(k + (j-1.5)*.085, y, yerr=[[y-r[var+'_lo']], [r[var+'_hi']-y]],
                            fmt='o', color=color, ms=3.5, lw=.9, mfc='white' if j%2 else color)
        ax.set(xticks=[0, 1], xticklabels=['Early → mid', 'Mid → late'], xlim=(-.36, 1.36),
               ylabel='Change in log₂ ratio')
        fig.supxlabel('Two mice (blue) and two cortical sections from one human donor (red)   •   '
                      '73 genes withheld from COAST   •   Bars show 95% tile bootstrap intervals', fontsize=6.6)
        for ext in ['pdf', 'png']:
            fig.savefig(out / f'miox_{gene.lower()}.{ext}', dpi=220)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, default=os.getenv('PSEUDOSPACE_RESULTS_ROOT', REPO/'results'))
    parser.add_argument('--data-root', type=Path, default=os.getenv('PSEUDOSPACE_DATA_ROOT', REPO/'data'))
    args = parser.parse_args()
    fig5 = args.results_root/'paper_figures/fig5'
    audit, out = fig5/'inositol_candidate', fig5/'inositol_balance'
    out.mkdir(parents=True, exist_ok=True)
    genes = pd.read_csv(fig5/'reversals_row/reversed_genes_summary.csv', index_col='gene')
    p = load_units(args.results_root, audit, genes.index.tolist())
    rng = np.random.default_rng(1501)
    totals, rows, profiles, checks = {}, [], {}, []
    for axis in AXES:
        for s in SAMPLES:
            section = p[p['sample'] == s]
            d = section[section[axis].between(*WINDOW)]
            v = d.groupby(np.digitize(d[axis], EDGES[1:3]))[[*genes.index, 'lib']].sum()
            totals[axis, s] = v
            for subset, k in [('all', d), ('low_mito', d[d.mito <= section.mito.median()])]:
                for left in (.35, .40, .45):
                    for right in (.60, .65, .70):
                        b = k.groupby(np.digitize(k[axis], [left, right]))[GENES].sum()
                        vals = contrasts(np.log2(b.Miox / b.Dcxr).to_numpy())
                        checks.append([axis, s, subset, left, right, *vals])
            draws = resample(d, axis, rng)
            for j, g in enumerate(GENES[1:], 1):
                z = contrasts(np.log2(v.Miox / v[g]).to_numpy())
                bounds = np.quantile(contrasts(draws[:, :, 0] - draws[:, :, j]), [.025, .975], axis=0)
                r = dict(axis=axis, sample=s, denominator=g, gain=prediction_gain(d, axis, g),
                         s2_reads=section.loc[section.s2, g].sum())
                for k, key in enumerate(['net', 'first', 'second', 'bend']):
                    r[key], r[key+'_lo'], r[key+'_hi'] = z[k], *bounds[:, k]
                rows.append(r)
            if axis == 'withheld':
                edges = np.linspace(*WINDOW, 13)
                b = d.groupby(np.digitize(d[axis], edges[1:-1]))[[*GENES, 'lib']].sum()
                if len(b) != 12 or (b <= 0).any().any():
                    raise ValueError('Unsupported profile bin')
                b.index = (edges[:-1]+edges[1:])/2
                profiles[s] = np.log2(b[GENES].div(b.lib, axis=0)*1e6)
    cols = ['axis', 'sample', 'subset', 'left', 'right', 'net', 'first', 'second', 'bend']
    pd.DataFrame(checks, columns=cols).to_csv(out/'dcxr_sensitivity.csv', index=False)
    stats = pd.DataFrame(rows)
    stats.to_csv(out/'contrasts.csv', index=False)
    pd.concat(totals, names=['axis', 'sample', 'third'])[[*GENES, 'lib']].to_csv(out/'counts.csv')
    pair_context(genes, totals).to_csv(out/'pair_context.csv', index=False)
    external(args.data_root, args.results_root).to_csv(out/'external.csv', index=False)
    for g in GENES[1:]:
        rows = stats[(stats.axis == 'withheld') & (stats.denominator == g)]
        plot(profiles, rows.set_index('sample'), out, g)


if __name__ == '__main__':
    main()
