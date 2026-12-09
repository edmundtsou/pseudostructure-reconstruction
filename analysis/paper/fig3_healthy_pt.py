"""Draft new Fig. 3: the healthy mouse proximal tubule along pseudostructure (Caleb's 2026-11-27 layout, revised).

Control PT units of the control/AKI fit, on COAST's coordinate as a quantile of these units (x), the axis of the
AKI figure. Inputs are the saved screens: fig4/screen (curve vs S1/S2/S3 means, decoy-calibrated) and fig6/screen
(all control curves).
 a  PT units on the tissue, coloured by x; other segmented structures in the capture area grey
 b  segment means vs COAST curve for genes whose curve beats the S1/S2/S3 means in both mice (decoy-calibrated 5%),
    that change >= 2-fold along the PT in both mice and pass the neighbour-segment filter; scaled per gene to its curve
 c  Caleb's eight programmes (MSigDB 2024.1 mouse Reactome / WikiPathways sets, his labels and order), one box each,
    stacked on a shared x-axis: mean of the members' centred log2 curves per mouse, scaled 0-1; peaks joined. Members are restricted to the screened PT genes that pass the
    neighbour filter. programme_check.csv adds each set's amplitude against 10,000 same-size random gene sets.
 d  Caleb's switch rule on our curves: own-maximum scaled linear curves, first crossing between the two peaks, per
    mouse; height = the share of maximum at the crossing. Reference: 2,000 random pairs of genes that change >= 2-fold
    in both mice, from different families, same rule; grey when >= 25% of passing random pairs are lower.
 e  one gene: observed bins, curve, S1/S2/S3 means and bulk mean, both mice
Writes only to this folder.
"""
import itertools
import os
import json
import re
from pathlib import Path

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely.geometry as sg
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D

REPO = Path(__file__).resolve().parents[2]
RES = Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
OUT = RES / 'paper_figures' / 'fig3_healthy'
PROG_JSON = REPO / 'analysis' / 'package_configs' / 'healthy_pt_programmes.json'
MICE = ('Ctrl1A2', 'Ctrl1A4')
PT = ('PT-S1', 'PT-S2', 'PT-S3')
SEG_COLORS = ('#4C8DC9', '#5BA55B', '#C9A46B')
MOUSE = '#275D83'
STYLES = ('-', '--')
W, H = 183, 192
XR = (0.055, 0.945)
PROGRAMMES = (  # Caleb's Fig. 3c sets, labels and order
    ('REACTOME_TRANSPORT_OF_INORGANIC_CATIONS_ANIONS_AND_AMINO_ACIDS_OLIGOPEPTIDES', 'Solute & amino-acid transport'),
    ('REACTOME_GLYOXYLATE_METABOLISM_AND_GLYCINE_DEGRADATION', 'Glycine degradation'),
    ('REACTOME_METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES', 'Amino-acid metabolism'),
    ('REACTOME_DRUG_ADME', 'Drug ADME (phase I/II)'),
    ('REACTOME_PEROXISOMAL_LIPID_METABOLISM', 'Peroxisomal lipid metabolism'),
    ('WP_PPAR_SIGNALING_PATHWAY', 'PPAR signalling'),
    ('REACTOME_NICOTINATE_METABOLISM', 'Nicotinate / vitamin transport'),
    ('WP_CHOLESTEROL_BIOSYNTHESIS', 'Cholesterol biosynthesis'))
N_RANDOM_SETS = 10000
PAIRS = (('Alpl', 'Ggt1', 'ALP', 'γ-GT'), ('Slc5a12', 'Slc5a8', 'SMCT2', 'SMCT1'),
         ('Slc5a2', 'Slc5a1', 'SGLT2', 'SGLT1†'), ('Slc6a19', 'Slc6a18', 'B0AT1', 'B0AT3'),
         ('Slc7a9', 'Slc7a13', 'b⁰,⁺AT', 'AGT1'), ('Slc22a8', 'Slc22a7', 'OAT3', 'OAT2'),
         ('Slc22a6', 'Slc22a7', 'OAT1', 'OAT2'))
FAMILIES = [  # Caleb's family rule (10_more_examples.py): the regex match is the family name
    (r'^Slc\d+a', 'transporter'), (r'^Slco\d[a-z]', 'transporter'), (r'^Abc[a-z]', 'transporter'),
    (r'^Aqp', 'transporter'), (r'^Kcn[a-z]', 'transporter'), (r'^Atp\d+[a-z]', 'transporter'),
    (r'^Cyp\d+[a-z]', 'enzyme'), (r'^Ugt\d[a-z]', 'enzyme'), (r'^Sult\d[a-z]', 'enzyme'), (r'^Gst[a-z]', 'enzyme'),
    (r'^Akr1[a-z]', 'enzyme'), (r'^Aldh\d[a-z]?', 'enzyme'), (r'^Acsm', 'enzyme'), (r'^Acs[lb]', 'enzyme'),
    (r'^Ces\d', 'enzyme'), (r'^Fmo', 'enzyme'), (r'^Car(?=\d)', 'enzyme'), (r'^Hsd\d+b', 'enzyme'),
    (r'^Acox', 'enzyme'), (r'^Acot', 'enzyme'), (r'^Adh(?=\d)', 'enzyme'), (r'^Ephx', 'enzyme')]
MIN_PEAK_GAP, MAX_KIDNEY_DIFF, N_RANDOM_PAIRS, SHARP_PERCENTILE = .2, .1, 2000, 25
EXAMPLE = 'Cyp4a14'
LABELLED = ('Slc5a2', 'Gatm', 'Slc34a1', 'Pah', 'Cyp4a12a', 'Slc22a6', 'Cyp2e1', 'Acox1', 'Hpd', 'Ehhadh',
            'Cyp51', 'Slc7a13', 'Slc5a8', 'Slc22a7', 'Hmgcr')  # Caleb's labels


def ax_mm(fig, x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])


def heading(ax, letter, title, dx=0, dy=6):
    ax.annotate(letter, (0, 1), xycoords='axes fraction', xytext=(dx, dy), textcoords='offset points',
                fontweight='bold', fontsize=9, va='bottom')
    ax.annotate(title, (0, 1), xycoords='axes fraction', xytext=(dx + 12, dy + .3), textcoords='offset points',
                fontweight='bold', fontsize=7.5, va='bottom')


def shade(ax, b12, b23, lo=XR[0], hi=XR[1], alpha=.13):
    for (a, b), c in zip(((lo, b12), (b12, b23), (b23, hi)), SEG_COLORS):
        ax.axvspan(a, b, color=c, alpha=alpha, lw=0, zorder=0)


def units():
    """Control PT units with x = (rank - 0.5) / n of pseudostructure among them (fig4_screen.quantile_axis)."""
    p = pd.read_parquet(RES / 'coast_runs/aki/04_pseudospace/pseudospace.parquet')
    p = p.set_index('obs_name') if 'obs_name' in p.columns else p
    pt = p[p['sample'].astype(str).isin(MICE) & p.segment_class.astype(str).isin(PT)].copy()
    pt['x'] = (pt.pseudospace.rank(method='average') - .5) / len(pt)
    return pt


def tissue_panel(axes, cax, pt, b12, b23):
    cmap = mpl.colormaps['plasma']
    for ax, m in zip(axes, MICE):
        obs = ad.read_h5ad(RES / f'coast_runs/aki/01_units/{m}_units.h5ad', backed='r').obs
        um_per_px = float(np.sqrt(obs.area_um2.sum() / obs.area_pixels.sum()))
        here = pt[pt['sample'].astype(str) == m]
        fi = obs.loc[here.index.str.replace(f'{m}_', '', n=1), 'feature_index'].to_numpy(int)
        xval = dict(zip(fi, here.x.to_numpy()))
        captured = set(obs.feature_index[obs.n_spots > 0].astype(int))
        feats = json.loads((REPO / f'data/segmentations/v4fix/{m}_v4fix.geojson').read_text())
        feats = feats['features'] if isinstance(feats, dict) else feats
        grey, col, vals = [], [], []
        for i, f in enumerate(feats):
            g = sg.shape(f['geometry'])
            if g.is_empty:
                continue
            g = g if g.geom_type == 'Polygon' else max(g.geoms, key=lambda q: q.area)
            ring = np.asarray(g.simplify(4).exterior.coords) * um_per_px / 1000
            if i in xval:
                col.append(ring)
                vals.append(xval[i])
            elif i in captured:
                grey.append(ring)
        ax.add_collection(PolyCollection(grey, facecolor='#DADADA', edgecolor='none'))
        ax.add_collection(PolyCollection(col, array=np.asarray(vals), cmap=cmap, norm=mpl.colors.Normalize(0, 1),
                                         edgecolor='none'))
        allr = np.concatenate(grey + col)
        ax.set(xlim=(allr[:, 0].min(), allr[:, 0].max()), ylim=(allr[:, 1].max(), allr[:, 1].min()), aspect='equal')
        ax.axis('off')
        ax.text(-.02, .5, m, transform=ax.transAxes, rotation=90, ha='right', va='center', fontsize=6.3)
    x0, y0 = axes[1].get_xlim()[0], axes[1].get_ylim()[0]
    axes[1].plot([x0, x0 + 1], [y0 + .15, y0 + .15], color='k', lw=1.2, clip_on=False)
    axes[1].text(x0 + 1.15, y0 + .15, '1 mm', va='center', fontsize=5.8)
    cb = plt.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1), cmap=cmap), cax=cax, ticks=[0, b12, b23, 1])
    cb.ax.set_yticklabels(['0', 'S1|S2', 'S2|S3', '1'], fontsize=5.6)
    cb.outline.set_linewidth(.4)
    cb.ax.tick_params(length=1.5, pad=1)
    cb.set_label('Pseudostructure', fontsize=6, labelpad=1)


def heatmap_panel(axes, top, lab_ax, b12, b23):
    z = np.load(RES / 'paper_figures/fig4/screen/curves.npz', allow_pickle=True)
    genes, grid = pd.Index(z['genes']), z['grid']
    table = pd.read_csv(RES / 'paper_figures/fig4/screen/genes.csv', index_col='gene').loc[genes]
    keep = (grid >= XR[0]) & (grid <= XR[1])
    gx = grid[keep]
    curves = np.stack([z[f'curve|{m}'][:, keep] for m in MICE])
    sel = table.beyond_both.to_numpy() & table.neighbour_ok.to_numpy() & (np.ptp(curves, axis=-1).min(0) >= 1)
    mean = curves.mean(0)[sel]
    clusters = np.stack([z[f'clusters|{m}'] for m in MICE]).mean(0)[sel]
    steps = clusters[:, np.where(gx < b12, 0, np.where(gx < b23, 1, 2))]
    lo, hi = mean.min(1, keepdims=True), mean.max(1, keepdims=True)
    order = np.argsort(gx[mean.argmax(1)], kind='stable')
    names = genes[sel][order]
    for ax, img, t, tb in zip(axes, (((steps - lo) / (hi - lo))[order], ((mean - lo) / (hi - lo))[order]),
                              ('S1 / S2 / S3 means', 'COAST curve'), top):
        ax.imshow(np.clip(img, 0, 1), aspect='auto', cmap='magma', interpolation='nearest',
                  extent=(gx[0], gx[-1], len(names), 0), vmin=0, vmax=1)
        for b in (b12, b23):
            ax.axvline(b, color='w', lw=.5, ls=(0, (1.5, 1.5)))
        ax.set(xticks=[.2, .5, .8], yticks=[], xlim=(gx[0], gx[-1]))
        for side in ('left', 'top', 'right'):
            ax.spines[side].set_visible(False)
        for (a, b), c in zip(((gx[0], b12), (b12, b23), (b23, gx[-1])), SEG_COLORS):
            tb.axvspan(a, b, color=c, lw=0)
        tb.set(xlim=(gx[0], gx[-1]))
        tb.axis('off')
        tb.set_title(t, fontsize=6.5, pad=2)
    axes[0].set_ylabel(f'{len(names)} genes, ordered by peak', fontsize=6.2, labelpad=2)
    axes[0].set_xlabel('Pseudostructure', labelpad=2)
    axes[0].xaxis.set_label_coords(1.08, -.07)
    rows = [(n, i) for i, n in enumerate(names) if n in LABELLED]
    lab_ax.set(ylim=(len(names), 0), xlim=(0, 1))
    lab_ax.axis('off')
    for (n, i), y in zip(rows, np.linspace(len(names) * .03, len(names) * .97, len(rows))):
        lab_ax.plot([0, .18, .32], [i + .5, i + .5, y], color='.45', lw=.4)
        lab_ax.text(.36, y, n, va='center', fontsize=5.4, style='italic')
    return len(names), [n for n in LABELLED if n not in set(names)]


def read_gmt():
    raw = json.loads(PROG_JSON.read_text())
    return {k: set(v['genes']) for k, v in raw.items()}


def programmes(curves, genes, grid):
    """Members, mean centred profile per mouse, three leading genes, and amplitude against random sets."""
    keep = (grid >= XR[0]) & (grid <= XR[1])
    c = curves[:, :, keep] - curves[:, :, keep].mean(-1, keepdims=True)
    sets, rng, out = read_gmt(), np.random.default_rng(7), []
    for key, label in PROGRAMMES:
        ix = genes.get_indexer(sorted(set(sets[key]) & set(genes)))
        prof = c[:, ix].mean(1)
        score = ((c[:, ix] - c[:, ix].mean(-1, keepdims=True)) * (prof - prof.mean(-1, keepdims=True))[:, None]).sum(-1).mean(0)
        lead = genes[ix[np.argsort(-score)[:3]]].tolist()
        amp = np.ptp(prof, axis=-1)
        null = np.stack([np.ptp(c[:, rng.choice(len(genes), len(ix), replace=False)].mean(1), axis=-1)
                         for _ in range(N_RANDOM_SETS)])
        out.append({'set': key, 'label': label, 'n': len(ix), 'lead': lead, 'prof': prof,
                    'peak_x': grid[keep][prof.mean(0).argmax()],
                    **{f'amp_{m}': amp[k] for k, m in enumerate(MICE)},
                    **{f'p_{m}': (1 + (null[:, k] >= amp[k]).sum()) / (1 + N_RANDOM_SETS) for k, m in enumerate(MICE)},
                    'r_mice': np.corrcoef(prof[0], prof[1])[0, 1]})
    return out, grid[keep]


def programme_panel(fig, boxes, progs, gx, b12, b23):
    """One box per programme, stacked on a shared x-axis in order of peak; y = each mouse's mean profile scaled 0-1.
    A white dot marks the peak of the two-mouse mean and a dashed line joins the peaks, so the sequence reads down."""
    peaks = []
    for i, (ax, p) in enumerate(zip(boxes, progs)):
        shade(ax, b12, b23)
        lin = np.stack([(q - q.min()) / np.ptp(q) for q in p['prof']])
        for k in range(2):
            ax.plot(gx, lin[k], color=MOUSE, ls=STYLES[k], lw=.9)
        mean = lin.mean(0)
        j = int(mean.argmax())
        ax.plot(gx[j], mean[j], 'o', ms=3, mfc='white', mec='k', mew=.6, zorder=5)
        peaks.append((gx[j], mean[j]))
        ax.set(xlim=XR, ylim=(-.12, 1.15), yticks=[0, 1], xticks=[.2, .5, .8])
        ax.tick_params(axis='y', labelsize=5, length=1.5, pad=1)
        if i < len(boxes) - 1:
            ax.set_xticklabels([])
        tr = ax.get_yaxis_transform()
        ax.text(-.08, .72, p['label'], transform=tr, ha='right', va='center', fontsize=5.7, fontweight='bold')
        ax.text(-.08, .22, f'{", ".join(p["lead"])} · {p["n"]} genes', transform=tr, ha='right', va='center',
                fontsize=5, style='italic', color='.35')
        amp = np.mean([p[f'amp_{m}'] for m in MICE])
        ax.text(1.03, .5, f'{amp:.1f} log₂', transform=tr, va='center', fontsize=5.3, color='.35')
    for (a, pa), (b, pb) in zip(zip(boxes, peaks), zip(boxes[1:], peaks[1:])):
        fig.add_artist(mpl.patches.ConnectionPatch(pa, pb, 'data', 'data', axesA=a, axesB=b, color='.45', lw=.6,
                                                   ls=(0, (2, 1.5)), zorder=6))
    for (lo, hi), name, col in zip(((XR[0], b12), (b12, b23), (b23, XR[1])), ('S1', 'S2', 'S3'), SEG_COLORS):
        boxes[0].text((lo + hi) / 2, 1.32, name, ha='center', va='bottom', fontsize=6, color=col, fontweight='bold')
    boxes[0].text(1.03, 1.32, 'range', transform=boxes[0].get_yaxis_transform(), va='bottom', fontsize=5.2, color='.45')
    boxes[-1].set_xlabel('Pseudostructure', labelpad=2)


def family(sym):
    for pat, _ in FAMILIES:
        m = re.match(pat, sym)
        if m and re.fullmatch(pat + r'\d+[a-z]?', sym):
            return m.group(0)
    return None


def switch(e, l, xs):
    """Caleb's rule: (position, height) of the first crossing between the peaks of own-max scaled curves, e early."""
    pe, pl = xs[np.argmax(e)], xs[np.argmax(l)]
    m = (xs >= pe) & (xs <= pl)
    d, xx, ee = (e - l)[m], xs[m], e[m]
    idx = np.flatnonzero(np.sign(d[:-1]) != np.sign(d[1:]))
    if pe >= pl or not len(idx):
        return np.nan, np.nan, pe, pl
    i = idx[0]
    f = d[i] / (d[i] - d[i + 1])
    return float(xx[i] + f * (xx[i + 1] - xx[i])), float(ee[i] + f * (ee[i + 1] - ee[i])), pe, pl


def switches(zc, grid, universe):
    keep = (grid >= XR[0]) & (grid <= XR[1])
    xs = grid[keep]
    allg = pd.Index(zc['genes'])
    lin = {m: 2 ** zc[f'curve|{m}'][:, keep] for m in MICE}
    scaled = {m: lin[m] / lin[m].max(1, keepdims=True) for m in MICE}

    def pair(a, b):
        ia, ib = allg.get_loc(a), allg.get_loc(b)
        r = {'early': a, 'late': b}
        for m in MICE:
            x0, h, pe, pl = switch(scaled[m][ia], scaled[m][ib], xs)
            r.update({f'x_{m}': x0, f'h_{m}': h, f'gap_{m}': pl - pe})
        r['x'] = np.nanmean([r[f'x_{m}'] for m in MICE])
        r['h'] = np.nanmean([r[f'h_{m}'] for m in MICE])
        r['passes'] = bool(all(r[f'gap_{m}'] >= MIN_PEAK_GAP and np.isfinite(r[f'x_{m}']) for m in MICE)
                           and abs(r[f'x_{MICE[0]}'] - r[f'x_{MICE[1]}']) <= MAX_KIDNEY_DIFF)
        return r

    ix = allg.get_indexer(universe)
    log2 = np.stack([zc[f'curve|{m}'][ix][:, keep] for m in MICE])
    zon = universe[np.ptp(log2, axis=-1).min(0) >= 1]
    peak = {g: np.mean([xs[np.argmax(scaled[m][allg.get_loc(g)])] for m in MICE]) for g in zon}
    rng, rand = np.random.default_rng(0), set()
    while len(rand) < N_RANDOM_PAIRS:
        a, b = rng.choice(np.asarray(zon), 2, replace=False)
        if family(a) is not None and family(a) == family(b):
            continue
        rand.add(tuple(sorted((a, b), key=lambda g: peak[g])))
    ref = pd.DataFrame([pair(a, b) for a, b in sorted(rand)])
    passing = ref.loc[ref.passes, 'h']
    rows = []
    for e, l, p, q in PAIRS:
        r = pair(e, l)
        r.update({'early_protein': p, 'late_protein': q, 'random_lower_pct': 100 * float((passing <= r['h']).mean())})
        rows.append(r)
    return pd.DataFrame(rows), passing


def switch_panel(ax, sw, ref_h, b12, b23):
    shade(ax, b12, b23, lo=0, hi=1)
    n = len(sw)
    tr = ax.get_yaxis_transform()
    for i, r in sw.iterrows():
        sharp = r.random_lower_pct < SHARP_PERCENTILE
        c1, c2 = ('.1', '.35') if sharp else ('.62', '.62')
        for m, mk, dy in zip(MICE, ('o', 's'), (-.2, .2)):
            ax.plot(r[f'x_{m}'], i + dy, mk, ms=2.4, mfc='white', mec=MOUSE, mew=.6, zorder=3)
        ax.plot([r.x] * 2, [i - .12, i + .12], color='k', lw=1, zorder=4)
        ax.text(-.04, i - .02, f'{r.early_protein} → {r.late_protein}', transform=tr, ha='right', va='bottom',
                fontsize=5.8, color=c1)
        ax.text(-.04, i + .04, f'{r.early} → {r.late}', transform=tr, ha='right', va='top', fontsize=5,
                style='italic', color=c2)
        ax.text(1.04, i, f'{r.x:.2f}', transform=tr, va='center', fontsize=5.7)
        ax.plot([1.36, 1.36 + r.h * .35], [i, i], transform=tr, color='.25' if sharp else '.78', lw=3.6,
                solid_capstyle='butt', clip_on=False)
        ax.text(1.39 + r.h * .35, i, f'{r.h:.2f}', transform=tr, va='center', fontsize=5.5,
                color='.1' if sharp else '.55')
    ax.text(1.02, -.75, 'position', transform=tr, fontsize=5.2, color='.4')
    ax.text(1.36, -.75, 'height', transform=tr, fontsize=5.2, color='.4')
    ax.set(ylim=(n - .5, -.5), xlim=(0, 1), xticks=[0, .5, 1], yticks=[])
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Switch position', labelpad=2)
    return float(ref_h.median()), int(len(ref_h))


def example_panel(ax, b12, b23):
    z = np.load(RES / 'paper_figures/fig4/screen/curves.npz', allow_pickle=True)
    i = pd.Index(z['genes']).get_loc(EXAMPLE)
    grid = z['grid']
    keep = (grid >= XR[0]) & (grid <= XR[1])
    shade(ax, b12, b23)
    for k, m in enumerate(MICE):
        ax.plot(grid[keep], z[f'curve|{m}'][i, keep], color=MOUSE, ls=STYLES[k], lw=1.1, zorder=3)
        ax.scatter(z[f'bin_x|{m}'][i], z[f'bins|{m}'][i], s=3, color=MOUSE, alpha=.5, lw=0, zorder=2)
        for (a, b), v in zip(((XR[0], b12), (b12, b23), (b23, XR[1])), z[f'clusters|{m}'][i]):
            ax.plot([a, b], [v, v], color='.15', lw=1.6, ls=STYLES[k], solid_capstyle='butt', zorder=2.5)
        ax.axhline(z[f'bulk|{m}'][i], color='.65', lw=2.2, alpha=.6, ls=STYLES[k], zorder=1)
    ax.set(xlim=XR, xticks=[.2, .5, .8])
    ax.set_ylabel('log₂ counts per 10k')
    ax.set_xlabel('Pseudostructure', labelpad=2)
    ax.set_title(EXAMPLE, fontsize=6.5, style='italic', loc='left', pad=2)
    ax.legend([Line2D([], [], color='.65', lw=2.2, alpha=.6), Line2D([], [], color='.15', lw=1.6),
               Line2D([], [], color=MOUSE, lw=1.1)], ['Bulk', 'S1 / S2 / S3 means', 'COAST curve'],
              fontsize=5.6, loc='upper left', bbox_to_anchor=(1.02, 1), handlelength=1.4, borderaxespad=0,
              labelspacing=.3)


def main():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 6.5, 'pdf.fonttype': 42,
        'axes.linewidth': .56, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.labelpad': 2.4,
        'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.major.pad': 2, 'ytick.major.pad': 2,
        'xtick.major.width': .55, 'ytick.major.width': .55, 'legend.frameon': False,
    })
    axes_csv = pd.read_csv(RES / 'paper_figures/fig6/screen/axes.csv').iloc[0]
    b12, b23 = float(axes_csv.b12), float(axes_csv.b23)
    zc = np.load(RES / 'paper_figures/fig6/screen/all_curves.npz', allow_pickle=True)
    grid = zc['grid']
    screened = pd.read_csv(RES / 'paper_figures/fig4/screen/genes.csv', index_col='gene')
    allg = pd.Index(zc['genes'])
    universe = allg.intersection(screened.index[screened.neighbour_ok])
    curves = np.stack([zc[f'curve|{m}'][allg.get_indexer(universe)] for m in MICE])
    assert np.isfinite(curves[:, :, (grid >= XR[0]) & (grid <= XR[1])]).all()
    progs, gx = programmes(curves, universe, grid)
    sw, ref_h = switches(zc, grid, universe)

    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor='white')
    a = [ax_mm(fig, 9, 155, 42, 25), ax_mm(fig, 9, 125, 42, 25)]
    acb = ax_mm(fig, 53, 130, 1.6, 45)
    b = [ax_mm(fig, 78, 127, 40, 50), ax_mm(fig, 121, 127, 40, 50)]
    btop = [ax_mm(fig, 78, 177.6, 40, 1.6), ax_mm(fig, 121, 177.6, 40, 1.6)]
    blab = ax_mm(fig, 161.5, 127, 18, 50)
    c = [ax_mm(fig, 45, 98 - 10.3 * i, 45, 7.4) for i in range(len(progs))]
    d = ax_mm(fig, 128, 70, 28, 33)
    e = ax_mm(fig, 124, 22, 28, 22)

    heading(a[0], 'a', 'The PT axis on the tissue', dx=-12, dy=8)
    heading(btop[0], 'b', 'Segment means vs continuous curves', dx=-30, dy=11)
    heading(c[0], 'c', 'Programmes in sequence', dx=-120, dy=14)
    heading(d, 'd', 'Axial switches', dx=-60, dy=12)
    heading(e, 'e', 'What bulk and segments miss', dx=-52, dy=12)

    tissue_panel(a, acb, units(), b12, b23)
    n_heat, missing_labels = heatmap_panel(b, btop, blab, b12, b23)
    programme_panel(fig, c, progs, gx, b12, b23)
    ref_med, n_ref = switch_panel(d, sw, ref_h, b12, b23)
    example_panel(e, b12, b23)
    handles = [Line2D([], [], color=MOUSE, lw=1.2, ls=s) for s in STYLES]
    handles += [Line2D([], [], marker=mk, ls='', ms=2.6, mfc='white', mec=MOUSE, mew=.6) for mk in ('o', 's')]
    fig.legend(handles, [f'{m} curve' for m in MICE] + [f'{m} switch' for m in MICE], loc='center',
               bbox_to_anchor=(.5, 6 / H), ncol=4, fontsize=6, handlelength=2.2)

    pd.DataFrame([{k: v for k, v in p.items() if k not in ('prof',)} | {'lead': ', '.join(p['lead'])} for p in progs]
                 ).to_csv(OUT / 'programme_check.csv', index=False)
    sw.to_csv(OUT / 'switches_shown.csv', index=False)
    pd.Series({'heatmap_genes': n_heat, 'universe': len(universe), 'random_pairs_passing': n_ref,
               'random_pair_median_height': ref_med, 'labels_not_in_heatmap': ' '.join(missing_labels),
               'b12': b12, 'b23': b23}).to_csv(OUT / 'numbers.csv')
    OUT.mkdir(parents=True, exist_ok=True); (RES / 'paper_figures' / 'main').mkdir(parents=True, exist_ok=True); fig.savefig(OUT / 'fig3_healthy_pt.png', dpi=300); fig.savefig(RES / 'paper_figures' / 'main' / 'fig3_healthy_pt.png', dpi=300); fig.savefig(RES / 'paper_figures' / 'main' / 'fig3_healthy_pt.pdf')
    fig.savefig(OUT / 'fig3_healthy_pt.pdf', dpi=600)
    plt.close(fig)


if __name__ == '__main__':
    main()
