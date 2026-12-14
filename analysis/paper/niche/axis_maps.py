"""Show the same PT masks before and after removing segment or continuous positional means."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

if __package__:
    from .residuals import blocked_residual, design, residual
else:
    from residuals import blocked_residual, design, residual

MODELS = ['Before', 'Segments', 'COAST']
FORMULAS = ['1', 'C(segment_class)', 'bs(pseudospace, df=8)']
INK, TEAL = '#142f41', '#00786f'
CMAP = LinearSegmentedColormap.from_list('deviation', ['#084886', '#529ac0', '#e3e5e4', '#e58852', '#ac2f18'])


def compare(d, y):
    """Use a common denominator, the observed SD, so that subtraction can reduce contrast."""
    y = np.asarray(y, dtype=float)
    if not np.isfinite(y).all() or y.std() == 0:
        raise ValueError('Expected a finite, varying expression vector')
    fits = [residual(y, design(d, formula)) for formula in FORMULAS]
    return pd.DataFrame(np.column_stack(fits) / y.std(), index=d.index, columns=MODELS)


def local_average(xy, values, radius=125):
    """Same circular neighborhood for every column, including the central profile."""
    tree = cKDTree(xy)
    w = tree.sparse_distance_matrix(tree, radius, output_type='coo_matrix').tocsr()
    w.data[:] = 1
    return (w @ np.asarray(values)) / np.asarray(w.sum(axis=1))


def check_peak(frame, root, out):
    """Reuse the screen's gene-half choices. Only the regression holds out spatial tiles."""
    splits = pd.read_parquet(out / 'screen_splits.parquet', filters=[('gene', '==', 'Pigr')],
                             columns=['seed', 'axis']).drop_duplicates()
    if len(splits) != 5 or set(splits.seed) != set(range(5)):
        raise ValueError('Expected one complementary Pigr axis per integration split')
    controls = frame.loc[frame.target == 'Pigr']
    n_before = controls['sample'].value_counts()
    records = []
    for seed, axis in splits.sort_values('seed').itertuples(index=False):
        path = root / f'paper_figures/fig3/robustness/aki/reruns/gene_half_s{seed}_{axis}.parquet'
        t = pd.read_parquet(path, columns=['t']).t.reindex(controls.index).dropna()
        rank = (t.rank() - .5) / len(t)
        for sample, d in controls.loc[t.index].assign(pseudospace=rank).groupby('sample', observed=True):
            tiles = np.unique(d[['u', 'v']].to_numpy() // 500, axis=0, return_inverse=True)[1]
            loss = [np.mean(blocked_residual(d.expression.to_numpy(), design(d, f), tiles)**2)
                    for f in FORMULAS]
            records.append(dict(sample=sample, seed=seed, axis=axis, n_before=n_before[sample], n_after=len(d),
                                segment_r2=1 - loss[1] / loss[0], coast_r2=1 - loss[2] / loss[0]))
    return pd.DataFrame(records)


def registered_polygons(data, qc, sample, d):
    """Read v4fix polygons in profile order and verify registration in micrometres."""
    import shapely

    obs = qc.obs.loc[d.index]
    scale = np.sqrt(obs.area_um2 / obs.polygon_area_px).to_numpy()
    features = json.loads((data / 'segmentations/v4fix' / f'{sample}_v4fix.geojson').read_text())['features']
    geom = [shapely.geometry.shape(features[i]['geometry']) for i in obs.feature_index.astype(int)]
    if any(g.geom_type != 'Polygon' or len(g.interiors) for g in geom):
        raise ValueError('Map rendering expects simple v4fix polygons')
    xy = d[['u', 'v']].to_numpy()
    centers = np.array([[g.centroid.x, g.centroid.y] for g in geom]) * scale[:, None]
    if not np.allclose(centers, xy, atol=1e-4, rtol=0):
        raise ValueError('Recheck registration of COAST profiles and current v4fix polygons')
    return [np.asarray(g.exterior.coords) * k for g, k in zip(geom, scale)]


def collect(data, root, out):
    import anndata as ad

    profiles = pd.read_parquet(out / 'profiles.parquet')
    qc = ad.read_h5ad(root / 'coast_runs/aki/02_qc/units_qc.h5ad', backed='r')
    genes = ['Slc5a2', 'Pigr']
    result, polygons = [], {}
    for sample, d in profiles.groupby('sample', observed=True):
        polygons[sample] = registered_polygons(data, qc, sample, d)
        xy = d[['u', 'v']].to_numpy()
        if sample.startswith('Ctrl'):
            x = qc.layers['counts'][qc.obs_names.get_indexer(d.index)]
            values = np.log1p(x[:, [qc.var_names.get_loc(g) for g in genes]].toarray()
                              * 1e4 / d.lib.to_numpy()[:, None])
            targets = dict(zip(genes, values.T))
        else:
            targets = {'Fibrinogen': d.Fibrinogen.to_numpy()}
        for target, y in targets.items():
            r = compare(d, y)
            r[['map_' + name for name in MODELS]] = local_average(xy, r)
            r['expression'] = y
            for name in MODELS[1:]:
                r['fit_' + name] = y - y.std() * r[name]
            result.append(d[['sample', 'segment_class', 'pseudospace', 'u', 'v']].join(r).assign(target=target))
    qc.file.close()
    return pd.concat(result), polygons


def export(fig, name, exclude=()):
    fig.canvas.draw()
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        print('Optional publication alignment audit unavailable')
    else:
        require_matplotlib_panel_alignment(fig, json_out=name.with_suffix('.alignment.json'),
                                           exclude_axes=exclude, strict=True)
    fig.savefig(name.with_suffix('.pdf'), dpi=600)
    fig.savefig(name.with_suffix('.svg'), dpi=600)
    fig.savefig(name.with_suffix('.png'), dpi=300)
    fig.savefig(name.with_suffix('.tiff'), dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


def maps(frame, polygons, mouse, out, smooth=True):
    fig, axes = plt.subplots(3, 3, figsize=np.array([183, 198]) / 25.4)
    fig.subplots_adjust(left=.035, right=.97, top=.862, bottom=.049, wspace=.045, hspace=.26)
    heads = [('Before adjustment', 'Compared with the whole PT'),
             ('After segment adjustment', 'Compared with the S1, S2 or S3 mean'),
             ('After COAST adjustment', 'Compared with the fitted positional trend')]
    for ax, (title, detail) in zip(axes[0], heads):
        x = (ax.get_position().x0 + ax.get_position().x1) / 2
        fig.text(x, .956, title, fontsize=8.3, weight='bold', ha='center')
        fig.text(x, .932, detail, fontsize=7, ha='center', color='#455d6b')
    rows = [('Slc5a2', 'Control', 'The broad gradient fades after segment adjustment'),
            ('Pigr', 'Control', 'A band remains after segment adjustment and fades with COAST'),
            ('Fibrinogen', 'Injured', 'Local patches remain after COAST adjustment')]
    vmax = 1.15 if smooth else 1.8
    for row, (gene, condition, note) in enumerate(rows):
        sample = ('Ctrl1A' if condition == 'Control' else 'IR2A') + str(mouse * 2)
        d = frame[(frame['sample'] == sample) & (frame.target == gene)]
        rings = polygons[sample]
        coords = np.vstack(rings)
        center = (coords.min(0) + coords.max(0)) / 2
        bbox = axes[row, 0].get_position()
        y = bbox.y1 + .014
        fig.text(.033, y, 'abc'[row], weight='bold', fontsize=10)
        fig.text(.063, y, gene, fontsize=8.5, weight='bold', style='italic' if row < 2 else 'normal')
        fig.text(.197, y, f'{condition} {mouse}', fontsize=7.4, color='#435d6a')
        fig.text(.321, y, note, fontsize=7.4)
        width = 7050 * bbox.width * 183 / (bbox.height * 198)
        for ax, name in zip(axes[row], MODELS):
            v = d['map_' + name if smooth else name].to_numpy()
            ax.add_collection(PolyCollection(rings, facecolors=CMAP(Normalize(-vmax, vmax)(v)),
                                             edgecolors='none', rasterized=True))
            ax.set(xlim=center[0] + np.array([-.5, .5]) * width, ylim=center[1] + np.array([3525, -3525]))
            ax.axis('off')
    key = fig.add_axes([.359, .016, .282, .011])
    key.imshow(np.linspace(0, 1, 256)[None, :], cmap=CMAP, aspect='auto')
    key.axis('off')
    fig.text(.345, .021, 'Lower than expected', ha='right', va='center', fontsize=7)
    fig.text(.655, .021, 'Higher than expected', va='center', fontsize=7)
    fig.text(.50, .036, 'Expected', ha='center', fontsize=6.6)
    ax = axes[2, 0]
    ax.plot([.02, .02 + 1000 / width], [-.12, -.12], transform=ax.transAxes, color=INK, lw=1.6, clip_on=False)
    ax.text(.04 + 1000 / width, -.12, '1 mm', va='center', transform=ax.transAxes, fontsize=6.5)
    export(fig, out / f'axis_maps_{mouse}{"_individual" if not smooth else ""}', [key])


def utility(frame, mouse, out):
    """Contrast a single section's PT curve with a separate two-control cell screen."""
    d = frame[(frame['sample'] == f'Ctrl1A{mouse * 2}') & (frame.target == 'Pigr')].sort_values('pseudospace')
    bins = pd.cut(d.pseudospace, np.linspace(0, 1, 21), include_lowest=True)
    means = d.groupby(bins, observed=True)[['pseudospace', 'expression', 'fit_Segments']].mean()
    counts = pd.read_csv(out / 'screen_counts.csv').query("scope == 'pair' and max_ratio == 2")
    n = counts[['baseline', 'shuffled', 'coast']].median().to_numpy()
    fig, (a, b) = plt.subplots(1, 2, figsize=np.array([183, 68]) / 25.4)
    fig.subplots_adjust(left=.084, right=.97, bottom=.215, top=.812, wspace=.55)
    for x, label, title in [(.022, 'a', 'Segment averages miss the peak'),
                            (.531, 'b', 'Fewer associations survive adjustment')]:
        fig.text(x, .905, label, weight='bold', fontsize=10)
        fig.text(x + .032, .905, title, weight='bold', fontsize=8.3)
    a.plot(means.pseudospace, means.expression, 'o', ms=4.2, color=INK,
           markeredgecolor='white', markeredgewidth=.5, zorder=3, label=f'Observed, control {mouse}')
    a.plot(means.pseudospace, means.fit_Segments, '--', color='#af5419', lw=1.4, label='Segment means')
    a.plot(d.pseudospace, d.fit_COAST, color=TEAL, lw=1.6, label='COAST fit')
    a.set(xlim=(0, 1), ylim=(0, max(2.2, means.expression.max() * 1.1)),
          ylabel=r'$\it{Pigr}$ expression (log-normalized)', xlabel='Position along the proximal tubule')
    a.set_xticks([0, .25, .5, .75, 1], ['Early', '0.25', '0.5', '0.75', 'Late'])
    a.legend(loc='upper left', borderaxespad=.2, frameon=False, handlelength=1.8)
    b.barh([2, 1, 0], n, height=.55, color=['#546779', '#9eacb7', TEAL])
    b.set_yticks([2, 1, 0], ['Segments only', '+ shuffled position', '+ COAST position'])
    b.set(xlim=(0, n.max() * 1.22), ylim=(-.6, 2.6), xlabel='Gene–neighbor pairs retained in both controls')
    b.tick_params(axis='y', length=0)
    for y, count in zip([2, 1, 0], n):
        b.text(count + 5, y, f'{count:g}', fontsize=8.5, weight='bold', va='center')
    export(fig, out / f'axis_utility_{mouse}')


def plot_style():
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 7,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none', 'text.color': INK, 'axes.labelcolor': INK,
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6,
                         'axes.edgecolor': INK, 'ytick.color': INK, 'xtick.color': INK, 'mathtext.fontset': 'dejavusans'})


def main():
    from _roots import _a, OUT, RES
    out = Path(OUT)
    plot_style()
    frame, polygons = collect(Path(_a.data_root), Path(RES), out)
    frame.to_parquet(out / 'axis_maps.parquet')
    check_peak(frame, Path(RES), out).to_csv(out / 'axis_peak_heldout.csv', index=False)
    summary = frame.groupby(['sample', 'target'], observed=True)[MODELS].var(ddof=0)
    summary.to_csv(out / 'axis_variance_remaining.csv')
    print(summary.round(3))
    for mouse in (1, 2):
        utility(frame, mouse, out)
        for smooth in (True, False):
            maps(frame, polygons, mouse, out, smooth)


if __name__ == '__main__':
    main()
