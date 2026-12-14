"""Single supplementary plate tracing fibrinogen from PT position to local coexpression."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np
import pandas as pd

if __package__:
    from . import axis_maps as maps, residuals as rs
else:
    import axis_maps as maps
    import residuals as rs

INJURED = ['IR2A2', 'IR2A4']
DISPLAY = INJURED[1]
CHANNELS = ['observed', 'positional', 'remaining']
STYLES = [dict(color='#026f73', marker='o'), dict(color='#814783', marker='^')]


def decompose(d):
    """Express all three terms in units of the original, within-section SD."""
    y = d.Fibrinogen.to_numpy()
    r = rs.residual(y, rs.design(d, 'bs(pseudospace, df=8)'))
    if not np.isfinite(r).all() or y.std() == 0:
        raise ValueError('Expected varying, finite fibrinogen measurements')
    observed = (y - y.mean()) / y.std()
    remaining = r / y.std()
    return d.assign(observed=observed, positional=observed - remaining, remaining=remaining)


def neighbors(d, quartile):
    """For each top-quartile anchor, give equal weight to its two partner groups."""
    high = quartile.to_numpy() == 4
    matched = rs.matched_partners(d, high)
    eligible = matched.loc[high[matched.index]]
    return dict(n=len(d), high=high.sum(), matched_high=len(eligible),
                near=eligible.near.mean(), far=eligible.far.mean())


def load(data, root, out):
    import anndata as ad

    frame = pd.read_parquet(out / 'profiles.parquet')
    frame = frame.loc[frame['sample'].isin(INJURED)].copy()
    qc = ad.read_h5ad(root / 'coast_runs/aki/02_qc/units_qc.h5ad', backed='r')
    try:
        obs = qc.obs.loc[frame.index]
        if not obs['sample'].astype(str).eq(frame['sample'].astype(str)).all() or not frame.index.is_unique:
            raise ValueError('Recheck PT sample identity and profile IDs')
        frame['diameter'] = obs.equivalent_diameter_um
        cols = [qc.var_names.get_loc(g) for g in rs.FIB + ['Lrg1']]
        counts = qc.layers['counts'][qc.obs_names.get_indexer(frame.index)][:, cols].toarray()
        score = np.log1p(counts[:, :3] * 1e4 / frame.lib.to_numpy()[:, None]).mean(axis=1)
        np.testing.assert_allclose(score, frame.Fibrinogen, atol=1e-6)
        frame['detected'] = counts[:, 3] > 0
        rings = maps.registered_polygons(data, qc, DISPLAY, frame[frame['sample'] == DISPLAY])
    finally:
        qc.file.close()
    return frame, rings


def analyze(frame, out):
    profiles, trends, spatial, detection = [], [], [], []
    for sample in INJURED:
        d = decompose(frame[frame['sample'] == sample])
        profiles.append(d)
        bins = pd.cut(d.pseudospace, np.linspace(0, 1, 11), include_lowest=True)
        g = d.groupby(bins, observed=True)
        trend = g[['pseudospace'] + CHANNELS].mean().assign(n=g.size(), sample=sample)
        trends.append(trend)
        for column in ['remaining', 'Fibrinogen_resid']:
            quartile = pd.qcut(d[column], 4, labels=False) + 1
            spatial.append(dict(sample=sample, model=column, **neighbors(d, quartile)))
            rates = d.detected.groupby(quartile.rename('quartile')).agg(['size', 'sum', 'mean'])
            detection.append(rates.assign(sample=sample, model=column))
    profiles = pd.concat(profiles)
    trends = pd.concat(trends).reset_index(drop=True)
    spatial = pd.DataFrame(spatial)
    detection = pd.concat(detection).reset_index()
    profiles.to_parquet(out / 'fibrinogen_profiles.parquet')
    for name, table in [('positions', trends), ('neighbors', spatial), ('lrg1', detection)]:
        table.to_csv(out / f'fibrinogen_{name}.csv', index=False)
    return (profiles[profiles['sample'] == DISPLAY], trends,
            spatial[spatial.model == 'remaining'], detection[detection.model == 'remaining'])


def tissue(fig, axes, d, rings):
    """Averaging all terms over exactly the same profiles preserves subtraction."""
    local = maps.local_average(d[['u', 'v']].to_numpy(), d[CHANNELS])
    np.testing.assert_allclose(local[:, 0] - local[:, 1], local[:, 2], atol=1e-12)
    coords = np.vstack(rings)
    center = (coords.min(0) + coords.max(0)) / 2
    box = axes[0].get_position()
    aspect = box.width * fig.get_figwidth() / (box.height * fig.get_figheight())
    height = 1.045 * max(np.ptp(coords[:, 1]), np.ptp(coords[:, 0]) / aspect)
    width = height * aspect
    for ax, values in zip(axes, local.T):
        ax.add_collection(PolyCollection(rings, facecolors=maps.CMAP(plt.Normalize(-1.15, 1.15)(values)),
                                         edgecolors='none', rasterized=True))
        ax.set(xlim=center[0] + np.array([-.5, .5]) * width, ylim=center[1] + np.array([.5, -.5]) * height)
        ax.axis('off')
    for x, symbol in zip([.335, .665], ['−', '=']):
        fig.text(x, box.y0 + box.height / 2, symbol, fontsize=18, va='center', ha='center', color='#546978')
    key = fig.add_axes([.39, .353, .22, .011])
    key.imshow(np.linspace(0, 1, 256)[None, :], cmap=maps.CMAP, aspect='auto')
    key.axis('off')
    fig.text(.377, .3585, 'Lower', ha='right', va='center', fontsize=7.3)
    fig.text(.623, .3585, 'Higher', va='center', fontsize=7.3)
    fig.text(.5, .369, '0', ha='center', fontsize=6.5)
    ax = axes[0]
    ax.plot([.08, .08 + 1000 / width], [-.055]*2, transform=ax.transAxes, color=maps.INK, lw=1.5, clip_on=False)
    ax.text(.11 + 1000 / width, -.055, '1 mm', va='center', transform=ax.transAxes, fontsize=7)
    fig.text(.945, .3585, 'Injured mouse 2', ha='right', va='center', fontsize=7.3)
    return key


def figure(out, rings, d, trends, spatial, detection):
    maps.plot_style()
    fig = plt.figure(figsize=tuple(np.array([183, 188]) / 25.4))
    outer = fig.add_gridspec(2, 2, left=.093, right=.966, bottom=.078, top=.903, wspace=.37, hspace=3.05,
                             height_ratios=[.89, 1.11])
    a, b, f, g = [fig.add_subplot(cell) for cell in outer]
    strip = fig.add_gridspec(1, 3, left=.018, right=.982, top=.651, bottom=.374, wspace=.126)
    axes = [fig.add_subplot(cell) for cell in strip]
    for x, y, letter, title in [
            (.024, .932, 'a', 'Before removing the PT gradient'),
            (.528, .932, 'b', 'After removing the PT gradient'),
            (.024, .672, 'c', 'Observed fibrinogen RNA'),
            (.354, .672, 'd', 'Expected from position'),
            (.684, .672, 'e', 'Remaining variation'),
            (.024, .297, 'f', 'High fibrinogen is more common nearby'),
            (.528, .297, 'g', r'$\it{Lrg1}$ detection rises with fibrinogen')]:
        fig.text(x, y, letter, weight='bold', fontsize=10)
        fig.text(x + .031, y, title, weight='bold', fontsize=8.1)
    for ax in [a, b]:
        ax.axhline(0, color='#91a4b1', linestyle='--', lw=.7, zorder=0)
        ax.set(xlim=(0, 1), ylim=(-1.3, 1), yticks=[-1, -.5, 0, .5, 1],
               xlabel='Position along the proximal tubule', ylabel='Fibrinogen RNA (s.d.)')
        ax.set_xticks([0, .25, .5, .75, 1], ['Early', '0.25', '0.5', '0.75', 'Late'])
    for i, sample in enumerate(INJURED):
        curve = trends[trends['sample'] == sample]
        style = dict(**STYLES[i], ms=4.5, mec='white', mew=.45, lw=1.25, label=f'Injured mouse {i + 1}')
        for ax, field in [(a, 'observed'), (b, 'remaining')]:
            ax.plot(curve.pseudospace, curve[field], **style)
        row = spatial[spatial['sample'] == sample].iloc[0]
        rates = detection[detection['sample'] == sample]
        f.plot([0, 1], [100 * row.near, 100 * row.far], **style)
        for x, value in enumerate([row.near, row.far]):
            f.text(x + (1 if x else -1) * .075, 100 * value, f'{value:.1%}', va='center',
                   ha='left' if x else 'right', color=style['color'], fontsize=7)
        g.plot(rates.quartile + (i - .5) * .07, 100 * rates['mean'], **style)
    f.set(xlim=(-.43, 1.43), ylim=(24, 41), yticks=[25, 30, 35, 40],
          ylabel='Also in the top quartile (%)', xlabel='Distance from a top-quartile profile')
    f.set_xticks([0, 1], ['Nearby (75–150 µm)', 'Farther (300–500 µm)'])
    g.set(xlim=(.73, 4.27), ylim=(0, 60), yticks=[0, 15, 30, 45, 60],
          ylabel=r'Profiles with $\it{Lrg1}$ RNA (%)', xlabel='Fibrinogen RNA after position adjustment')
    g.set_xticks(range(1, 5), ['Lowest 25%', 'Q2', 'Q3', 'Highest 25%'])
    fig.legend(*a.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(.5, 1),
               ncol=2, frameon=False, handlelength=2.3, fontsize=7.4)
    key = tissue(fig, axes, d, rings)
    maps.export(fig, out / 'fibrinogen', exclude=[key])


def main():
    from _roots import _a, OUT, RES
    out = Path(OUT)
    frame, rings = load(Path(_a.data_root), Path(RES), out)
    figure(out, rings, *analyze(frame, out))


if __name__ == '__main__':
    main()
