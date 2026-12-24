"""Draft 2 program panels (Fig. 3e healthy, Fig. 4d AKI, Fig. 5d mouse vs human) drawn by one function so they look the same.

Shared by all three panels:
  - the six programs, order, labels and lead genes of Fig. 3e; members = Fig. 3 universe (screen + neighbour filter)
  - profile = mean of the members' log2 curves, each gene centred within its kidney / section
  - y scale: 0-1 = range of the mean healthy-mouse profile, at the same mm per unit in every row of every panel
    (Fig. 4d rows only extend downward where the AKI curves need room, so the control curves are drawn exactly as in Fig. 3e)
  - open circle = peak of the mean healthy-mouse profile (mean of the per-kidney 0-1 scaled profiles), bar = 95 % resampling
    interval, dotted line joining the peaks; S1/S2/S3 shading at each axis' boundaries; same x-limits
Panel-specific (as in Draft 2): right column (3e range, 4d mean AKI - control change after the typical gene, 5d human size and shape r);
Fig. 5d uses the mouse + human fit and only members measured in both species, greys the two programs that cannot be compared, and adds
the human-specific fatty-acid row.

Inputs are Caleb's cached curves and resamples (15_res4_figs3to5 tree, COAST v0.2.0); nothing is refitted.
  Fig. 3e curves  03_fig3_v020/cache/curves.npz (control-only GAM)
  Fig. 4d curves  05_fig5_v020/cache/curves.npz (four-kidney GAM), typical gene from 05b_fig5_aki_switches/cache/revision.npz
  Fig. 5d curves  04_fig4_v020/cache/curves.npz (mouse + human fit), screened genes = 04_fig4_v020/tables/reversals.csv
  Peak intervals  3e and 4d: control kidneys of the 100 four-kidney resamples (05b cache/boot.npz + 07 cache/boot_aki.npz).
                  Ponytail: Draft 2's 3e used 500 control-only resamples, which were not cached for the two new sets; the point
                  curves of the two fits agree at r = 1.00, so the intervals differ only by resampling noise. Rerun
                  07_literature_programmes/02_resample.py healthy with the six sets to restore them.
                  5d: mouse sections of the 200 mouse + human resamples (04 cache/boot.npz + 07 cache/boot_human.npz).

  python analysis/paper/fig_programs_matched.py --revision-root <.../paper_revision/15_res4_figs3to5> --results-root <results>
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch

SEG_COLORS = ('#4C8DC9', '#5BA55B', '#C9A46B')
BLUE, RED = '#275D83', '#C8352B'
XLIM = (0.05, 0.95)
WIN = (0.055, 0.945)
UNIT = 6.0            # mm per scaled unit, every row of every panel
BASE = (-0.15, 1.15)  # y-limits of a row with healthy curves only
GAP = 4.2             # mm between rows
MM = 1 / 25.4
PROGRAMS = (  # key, label, source
    ('solute', 'Solute & amino-acid transport', 'draft:REACTOME_TRANSPORT_OF_INORGANIC_CATIONS_ANIONS_AND_AMINO_ACIDS_OLIGOPEPTIDES'),
    ('glyox', 'Glyoxylate & glycine degradation', 'reactome:REACTOME_GLYOXYLATE_METABOLISM_AND_GLYCINE_DEGRADATION'),
    ('inorg', 'Inorganic anion transport (SLC)', 'reactome:REACTOME_SLC_MEDIATED_TRANSPORT_OF_INORGANIC_ANIONS'),
    ('perox', 'Peroxisomal lipid metabolism', 'draft:REACTOME_PEROXISOMAL_LIPID_METABOLISM'),
    ('bile', 'Bile acid & oxysterol metabolism', 'reactome:REACTOME_SYNTHESIS_OF_BILE_ACIDS_AND_BILE_SALTS'),
    ('chol', 'Cholesterol biosynthesis', 'draft:WP_CHOLESTEROL_BIOSYNTHESIS'))
CTRL, AKI, HUMAN = ('Ctrl1A2', 'Ctrl1A4'), ('IR2A2', 'IR2A4'), ('HUK1_COR1', 'HUK1_MED1')
NOT_COMPARED = {'bile', 'chol'}   # Draft 2 Results: 13 of 20 and 4 of 10 measured (the Methods rule, < 8 or < half, would keep bile)
BORDERS = {'aki': (0.331, 0.664), 'hvm': (0.325, 0.693)}   # Methods: S1-S2 and S2-S3 boundaries of each axis


def s01(v):
    return (v - v.min(-1, keepdims=True)) / np.ptp(v, axis=-1, keepdims=True)


def centred(v):
    return v - v.mean(-1, keepdims=True)


def peak(prof, x):
    """Peak of the mean of the per-kidney 0-1 scaled profiles (fig3lib.peak_position)."""
    return x[s01(prof).mean(0).argmax()]


def gene_sets(rev):
    data = rev.parents[1] / 'data/mouse_vs_human/pathway_gene_sets'
    draft = json.loads((rev / '03_fig3_v020/inputs/healthy_pt_programmes.json').read_text())

    def from_draft(name):
        v = draft[name] if name in draft else next(d for d in draft.values() if isinstance(d, dict) and name in d)[name]
        return set(v['genes'] if isinstance(v, dict) else v)

    def gmt(f):
        return {q[0]: set(q[2:]) for q in (line.rstrip('\n').split('\t') for line in open(data / f))}

    react, hall = gmt('m2.cp.reactome.v2026.1.Mm.symbols.gmt'), gmt('mh.all.v2026.1.Mm.symbols.gmt')
    sets = {k: from_draft(s.split(':')[1]) if s.startswith('draft') else react[s.split(':')[1]] for k, _, s in PROGRAMS}
    return sets, hall['HALLMARK_FATTY_ACID_METABOLISM']


def load(rev):
    z3 = np.load(rev / '03_fig3_v020/cache/curves.npz', allow_pickle=True); G3 = pd.Index(z3['genes'].astype(str))
    g3 = pd.read_csv(rev / '03_fig3_v020/tables/genes.csv', index_col='gene')
    universe = [g for g in g3.index[g3.neighbour_ok] if g in G3]
    sets, fa = gene_sets(rev)
    mem = {k: sorted(v & set(universe)) for k, v in sets.items()}
    grid = z3['grid']; xr = (grid >= WIN[0]) & (grid <= WIN[1]); x = grid[xr]

    def stack(z, G, genes, ks, mask):
        ix = G.get_indexer(genes); assert (ix >= 0).all()
        return np.stack([z[f'curve|{k}'][ix][:, mask] for k in ks])

    # ---- Fig. 3e: control-only GAM
    healthy = {k: centred(stack(z3, G3, g, CTRL, xr)).mean(1) for k, g in mem.items()}
    lead = {}
    for k, g in mem.items():
        c = centred(stack(z3, G3, g, CTRL, xr)); p = c.mean(1)
        score = (centred(c) * centred(p)[:, None]).sum(-1).mean(0); lead[k] = [g[i] for i in np.argsort(-score)]   # full ranking; panels show the first three they use

    # ---- Fig. 4d: four-kidney GAM, AKI after the typical gene (07_literature_programmes/03_aki.py profile_stats)
    z5 = np.load(rev / '05_fig5_v020/cache/curves.npz', allow_pickle=True); G5 = pd.Index(z5['genes'].astype(str))
    typ = np.load(rev / '05b_fig5_aki_switches/cache/revision.npz')['typ']
    aki = {}
    for k, g in mem.items():
        r0 = stack(z5, G5, g, CTRL + AKI, xr).mean(1)
        aki[k] = r0 - r0[:2].mean() - typ
    # ---- peak intervals from the four-kidney resamples (control kidneys)
    b1, b2 = (np.load(rev / f, allow_pickle=True) for f in ('05b_fig5_aki_switches/cache/boot.npz', '07_literature_programmes/cache/boot_aki.npz'))
    bg = list(b1['genes'].astype(str)); extra = [i for i, g in enumerate(b2['genes'].astype(str)) if g not in set(bg)]
    BC = np.concatenate([b1['curves'], b2['curves'][:, :, extra]], 2); bg = pd.Index(bg + list(b2['genes'].astype(str)[extra]))
    ci_ctrl, ci_cover = {}, {}
    for k, g in mem.items():
        ix = bg.get_indexer(g); ci_cover[k] = float((ix >= 0).mean()); ix = ix[ix >= 0]   # Slc13a1 (inorganic anions) was never resampled
        pk = [peak(np.nanmean(centred(BC[b, :2][:, ix]), 1), x) for b in range(BC.shape[0])]
        ci_ctrl[k] = np.percentile(pk, [2.5, 97.5])

    # ---- Fig. 5d: mouse + human fit, members measured in both species (07_literature_programmes/04_human.py)
    z4 = np.load(rev / '04_fig4_v020/cache/curves.npz', allow_pickle=True); G4 = pd.Index(z4['genes'].astype(str))
    scr = list(pd.read_csv(rev / '04_fig4_v020/tables/reversals.csv', index_col=0).index)
    secs = CTRL + HUMAN; on = np.all([np.isfinite(z4[f'curve|{s}']).any(0) for s in secs], 0); x5 = z4['grid'][on]
    A = centred(stack(z4, G4, scr, secs, on)); spos = {g: i for i, g in enumerate(scr)}
    c1, c2 = (np.load(rev / f, allow_pickle=True) for f in ('04_fig4_v020/cache/boot.npz', '07_literature_programmes/cache/boot_human.npz'))
    hg = list(c1['genes'].astype(str)); extra = [i for i, g in enumerate(c2['genes'].astype(str)) if g not in set(hg)]
    BH = np.concatenate([c1['curves'], c2['curves'][:, :, extra]], 2)[..., on]; hg = pd.Index(hg + list(c2['genes'].astype(str)[extra]))
    human = {}
    for i, (k, g) in enumerate(list(mem.items()) + [('fa', sorted(fa & set(universe)))]):
        m = [q for q in g if q in spos]; ix = [spos[q] for q in m]; pr = A[:, ix].mean(1); mm, hh = pr[:2].mean(0), pr[2:].mean(0)
        size = np.array([(v * mm).sum() / (mm ** 2).sum() for v in pr[2:]])
        rng = np.random.default_rng(10 + i)                                             # matched-gradient random sets (04_human.py)
        pj = (A[:2].mean(0) * mm).sum(1) / (mm ** 2).sum(); nn = np.stack([np.argsort(np.abs(pj - pj[v]), kind='stable')[1:51] for v in ix])
        ch = np.stack([nn[a, rng.integers(0, 50, 1000)] for a in range(len(ix))]); rk = (A[2:].mean(0)[ch].mean(0) * mm).sum(1) / (mm ** 2).sum()
        bi = hg.get_indexer(m); ok = bi >= 0
        pk = [peak(np.nanmean(centred(BH[b, :2][:, bi[ok]]), 1), x5) for b in range(BH.shape[0])]
        n_all = len(g) if k == 'fa' else len(mem[k])
        human[k] = dict(prof=pr, n=len(m), n_all=n_all, comparable=k not in NOT_COMPARED, measured=m, size=100 * size.mean(),
                        r=np.corrcoef(mm, hh)[0, 1], r_h=np.corrcoef(pr[2], pr[3])[0, 1], null=100 * np.percentile(rk, [2.5, 97.5]),
                        ci=np.percentile(pk, [2.5, 97.5]), boot_coverage=float(ok.mean()))
    return dict(x=x, x5=x5, mem=mem, lead=lead, healthy=healthy, aki=aki, ci_ctrl=ci_ctrl, ci_cover=ci_cover, human=human)


def scaled(prof, ref):
    """0-1 = range of the mean of the reference (healthy mouse) rows."""
    m = prof[ref].mean(0); return (prof - m.min()) / np.ptp(m)


def row_specs(D):
    """Per panel and program: x, curves (with colors / styles), y-limits, peak, interval and right-hand text."""
    out = {'3e': [], '4d': [], '5d': []}
    for k, label, _ in PROGRAMS:
        n = len(D['mem'][k]); sub = f"{', '.join(D['lead'][k][:3])} · {n} genes"
        p = D['healthy'][k]; v = scaled(p, [0, 1])
        out['3e'].append(dict(key=k, label=label, sub=sub, x=D['x'], curves=[(v[0], BLUE, '-'), (v[1], BLUE, '--')], ref=v,
                              peak=peak(p, D['x']), ci=D['ci_ctrl'][k], right=[(f'{np.ptp(p, axis=-1).mean():.1f} log$_2$', '.25')], borders=BORDERS['aki']))
        a = D['aki'][k]; va = scaled(a, [0, 1]); change = (a[2:] - a[:2].mean(0)).mean()
        out['4d'].append(dict(key=k, label=label, sub=sub, x=D['x'], curves=[(va[0], BLUE, '-'), (va[1], BLUE, '--'), (va[2], RED, '-'), (va[3], RED, '--')],
                              ref=va[:2], peak=peak(a[:2] - a[:2].mean(-1, keepdims=True), D['x']), ci=D['ci_ctrl'][k],
                              right=[(f'{change:+.1f} log$_2$'.replace('-', '−'), '.25')], borders=BORDERS['aki']))
        h = D['human'][k]; vh = scaled(h['prof'], [0, 1]); nc = not h['comparable']
        right = ([('not compared', '.45'), (f"{h['n']} of {h['n_all']} measured", '.55')] if nc else
                 [(f"{h['size']:.0f} %    {h['r']:.2f}".replace('-', '−'), '.25'), (f"random {h['null'][0]:.0f} to {h['null'][1]:.0f}".replace('-', '−'), '.55')])
        out['5d'].append(dict(key=k, label=label, sub=f"{', '.join([g for g in D['lead'][k] if g in h['measured']][:3])} · {h['n']}/{h['n_all']} genes", x=D['x5'],
                              curves=[(vh[0], BLUE, '-'), (vh[1], BLUE, '--'), (vh[2], RED, '-'), (vh[3], RED, '--')], ref=vh[:2], grey=nc,
                              peak=peak(h['prof'][:2], D['x5']), ci=h['ci'], right=right, borders=BORDERS['hvm']))
    h = D['human']['fa']; vh = scaled(h['prof'], [0, 1])
    out['5d'].append(dict(key='fa', label='Fatty-acid metabolism', sub=f"Hallmark · {h['n']}/{h['n_all']} genes", x=D['x5'], extra=True,
                          curves=[(vh[0], BLUE, '-'), (vh[1], BLUE, '--'), (vh[2], RED, '-'), (vh[3], RED, '--')], ref=vh[:2],
                          peak=peak(h['prof'][:2], D['x5']), ci=None, borders=BORDERS['hvm'],  # 36 % of members resampled: no interval
                          right=[(f"human r {h['r_h']:.2f}", '.25'), (f"vs mouse r {h['r']:.2f}".replace('-', '−'), '.55')]))
    for rows in out.values():
        for r in rows:
            lo = min(BASE[0], min(c.min() for c, *_ in r['curves']) - .08)
            r['ylim'] = (lo, max(BASE[1], max(c.max() for c, *_ in r['curves']) + .08))
    return out


HEAD = {'3e': ('Programs along the healthy PT', 'range'), '4d': ('Programs in AKI', 'mean change,\nAKI − control'),
        '5d': ('Programs in mouse and human', 'human size (% of\nmouse), shape r')}
LEGEND = {'3e': [(BLUE, '-', 'Control kidney 1'), (BLUE, '--', 'Control kidney 2')],
          '4d': [(BLUE, '-', 'Control kidney 1'), (BLUE, '--', 'Control kidney 2'), (RED, '-', 'AKI kidney 1'), (RED, '--', 'AKI kidney 2')],
          '5d': [(BLUE, '-', 'Mouse kidney 1'), (BLUE, '--', 'Mouse kidney 2'), (RED, '-', 'Human section 1'), (RED, '--', 'Human section 2')]}


def draw(fig, panel, rows, x0, top, pitch, plot_w=40, label_w=44, title=True, legend=True, unit=UNIT):
    """Rows of one panel; x0 / top in mm from the figure's left / top; pitch[i] = mm reserved for row i (shared across panels)."""
    W, H = fig.get_size_inches() / MM
    axes, peaks, y = [], [], top
    for i, r in enumerate(rows):
        if r.get('extra'):
            y += 3.5
            fig.add_artist(Line2D([(x0) / W, (x0 + label_w + plot_w + 24) / W], [1 - (y - 1.2) / H] * 2, color='.6', lw=.5))
            fig.text((x0) / W, 1 - (y - 1.6) / H, 'human-specific', fontsize=5.2, color='.35', fontweight='bold', va='bottom')
        h = unit * (r['ylim'][1] - r['ylim'][0])
        ax = fig.add_axes([(x0 + label_w) / W, 1 - (y + h) / H, plot_w / W, h / H]); axes.append(ax)
        for (a, b), c in zip(((XLIM[0], r['borders'][0]), r['borders'], (r['borders'][1], XLIM[1])), SEG_COLORS):
            ax.axvspan(a, b, color=c, alpha=.13, lw=0, zorder=0)
        al = .4 if r.get('grey') else 1
        for c, col, ls in r['curves']:
            ax.plot(r['x'], c, color=col, ls=ls, lw=.9, alpha=al)
        j = int(np.argmin(np.abs(r['x'] - r['peak']))); yp = r['ref'].mean(0)[j]
        if r['ci'] is not None:
            ax.plot(r['ci'], [yp] * 2, color='k', lw=1.1, solid_capstyle='butt', zorder=4.5, alpha=al)
        ax.plot(r['x'][j], yp, 'o', ms=3, mfc='white', mec='k', mew=.6, zorder=5, alpha=al); peaks.append((ax, (r['x'][j], yp), r.get('extra')))
        ax.set(xlim=XLIM, ylim=r['ylim'], yticks=[0, 1], xticks=[.2, .5, .8])
        ax.tick_params(axis='y', labelsize=5, length=1.5, pad=1); ax.tick_params(axis='x', labelsize=5.4, length=1.5, pad=1)
        if i < len(rows) - 1:
            ax.set_xticklabels([])
        tr = ax.get_yaxis_transform()
        ax.text(-.06, .72, r['label'], transform=tr, ha='right', va='center', fontsize=5.7, fontweight='bold', color='.5' if r.get('grey') else 'k')
        ax.text(-.06, .22, r['sub'], transform=tr, ha='right', va='center', fontsize=5, style='italic', color='.35')
        for t, (s, col) in enumerate(r['right']):
            ax.text(1.04, .62 - .42 * t, s, transform=tr, va='center', fontsize=5.3 if t == 0 else 4.6, color=col)
        y += pitch[i] if i < len(pitch) else h + GAP
    chain = [p for p in peaks if not p[2]]
    for (a, pa, _), (b, pb, _) in zip(chain, chain[1:]):
        fig.add_artist(ConnectionPatch(pa, pb, 'data', 'data', axesA=a, axesB=b, color='.45', lw=.6, ls=(0, (2, 1.5)), zorder=6))
    a0 = axes[0]; tr = a0.get_yaxis_transform()
    for (lo, hi), name, col in zip(((XLIM[0], rows[0]['borders'][0]), rows[0]['borders'], (rows[0]['borders'][1], XLIM[1])), ('S1', 'S2', 'S3'), SEG_COLORS):
        a0.text((lo + hi) / 2, 1.2, name, transform=tr, ha='center', va='bottom', fontsize=6, color=col, fontweight='bold')
    a0.text(-.06, 1.2, 'scaled level\n(0–1 = healthy mouse range)', transform=tr, ha='right', va='bottom', fontsize=5, color='.45', linespacing=1.05)
    a0.text(1.04, 1.2, HEAD[panel][1], transform=tr, ha='left', va='bottom', fontsize=5, color='.45', linespacing=1.05)
    if title:
        fig.text(x0 / W, 1 - (top - 9.5) / H, HEAD[panel][0], fontsize=7.5, fontweight='bold', va='bottom')
    axes[-1].set_xlabel('PT position', fontsize=6, labelpad=1.5)
    if not legend:
        return y
    hs = [Line2D([], [], color=c, ls=ls, lw=.9) for c, ls, _ in LEGEND[panel]] + [Line2D([], [], color='k', lw=1.1, marker='o', ms=3, mfc='white', mec='k', mew=.6)]
    lb = [t for *_, t in LEGEND[panel]] + ['healthy peak, 95 % interval']
    fig.legend(hs, lb, loc='upper left', bbox_to_anchor=((x0 + 6) / W, 1 - (y + 6) / H), ncol=3, fontsize=5.2, handlelength=2, frameon=False, columnspacing=1)
    return y


# Program-panel boxes in the Draft 2 figure rasters (pixels: left, top, right, bottom), below each panel heading and above the shared
# legend; the box is cleared and the matched panel drawn into it at the raster's own scale (all figures are 183 mm wide).
INSERT = {'3e': ('fig3', 1040, 900, 2161, 1985), '4d': ('fig4', 1040, 775, 2161, 1685), '5d': ('fig5', 1370, 1025, 2882, 2160)}
FIG_PAGES = {'fig3': 'Figure 3. COAST resolves continuous', 'fig5': 'Figure 5. COAST compares the proximal tubule between mouse'}
KEEP = {'5d': (1370, 1025, 1470, 1140)}   # strip where panel c's column headers run into the box: keep both (darker pixel wins)
INSET_UNIT = 4.6      # mm per scaled unit in the inserted panels (the largest that fits Fig. 4d)


def figure_rasters(pdf, fig4_png):
    import io
    import pymupdf
    from PIL import Image
    out = {'fig4': np.asarray(Image.open(fig4_png).convert('RGB'))}
    with pymupdf.open(pdf) as doc:
        for key, text in FIG_PAGES.items():
            page = [p for p in doc if text in p.get_text()]
            assert len(page) == 1, (key, len(page))
            (im,) = page[0].get_images(full=True)
            out[key] = np.asarray(Image.open(io.BytesIO(doc.extract_image(im[0])['image'])).convert('RGB'))
    return out


def insert_panels(R, pdf, fig4_png, out, tag=''):
    from PIL import Image
    rasters = figure_rasters(pdf, fig4_png)
    for panel, (key, x0, y0, x1, y1) in INSERT.items():
        base = rasters[key].copy(); px_mm = base.shape[1] / 183.0
        w_mm, h_mm = (x1 - x0) / px_mm, (y1 - y0) / px_mm
        rows = R[panel]; hs = [INSET_UNIT * (r['ylim'][1] - r['ylim'][0]) for r in rows]
        head, foot = 8.5, 7.5                                                  # S1/S2/S3 header above, x-axis label below
        extra = 3.5 * sum(bool(r.get('extra')) for r in rows)
        gap = (h_mm - head - foot - sum(hs) - extra) / (len(rows) - 1); assert gap > 1.5, (panel, gap)
        fig = plt.figure(figsize=(w_mm * MM, h_mm * MM), facecolor='white')
        draw(fig, panel, rows, 0, head, [h + gap for h in hs], plot_w=w_mm - 37 - 21, label_w=37, title=False, legend=False, unit=INSET_UNIT)
        tmp = out / f'_inset_{panel}.png'; fig.savefig(tmp, dpi=px_mm * 25.4, facecolor='white'); plt.close(fig)
        ins = np.asarray(Image.open(tmp).convert('RGB').resize((x1 - x0, y1 - y0), Image.LANCZOS)); tmp.unlink()
        base[y0:y1, x0:x1] = ins
        if panel in KEEP:
            a, b, c, d = KEEP[panel]
            base[b:d, a:c] = np.minimum(base[b:d, a:c], rasters[key][b:d, a:c])
        name = f'{key}_full{tag if key == "fig5" else ""}.png'
        Image.fromarray(base).save(out / name, dpi=(px_mm * 25.4,) * 2)
        print(panel, '->', out / name, f'box {w_mm:.1f} x {h_mm:.1f} mm, row gap {gap:.1f} mm')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--revision-root', required=True, type=Path, help='paper_revision/15_res4_figs3to5 of the resolution-4 run')
    ap.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', 'results')))
    ap.add_argument('--figure-pdf', type=Path, help='Draft 2 figure PDF; with --fig4-png, insert the panels into Figs. 3, 4 and 5')
    ap.add_argument('--compare-all', action='store_true', help='Fig. 5d: compare every program (no "not compared" rows); outputs get _all')
    ap.add_argument('--fig4-png', type=Path, help='assembled Fig. 4 (fig4_draft2_assembly.py output)')
    a = ap.parse_args()
    out = a.results_root / 'paper_figures/programs_matched'; out.mkdir(parents=True, exist_ok=True)
    mpl.rcParams.update({'font.size': 6.5, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                         'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic',
                         'axes.linewidth': .56, 'axes.spines.top': False, 'axes.spines.right': False,
                         'xtick.major.width': .55, 'ytick.major.width': .55, 'svg.fonttype': 'none', 'pdf.fonttype': 42})
    global NOT_COMPARED
    tag = '_all' if a.compare_all else ''
    if a.compare_all:
        NOT_COMPARED = set()
    D = load(a.revision_root); R = row_specs(D)
    n = max(len(r) for r in R.values())
    pitch = [max(UNIT * (R[p][i]['ylim'][1] - R[p][i]['ylim'][0]) for p in R if i < len(R[p])) + GAP for i in range(n)]
    height = 14 + sum(pitch) + 22
    # one figure per panel (own row spacing; same mm per unit), and the three side by side with rows aligned
    for p in R:
        own = [UNIT * (r['ylim'][1] - r['ylim'][0]) + GAP for r in R[p]]
        fig = plt.figure(figsize=(118 * MM, (14 + sum(own) + 22) * MM), facecolor='white'); draw(fig, p, R[p], 2, 14, own)
        for e in ('png', 'pdf', 'svg'):
            fig.savefig(out / f'fig{p}_programs{tag if p == "5d" else ""}.{e}', dpi=300)
        plt.close(fig)
    fig = plt.figure(figsize=(3 * 118 * MM, height * MM), facecolor='white')
    for i, p in enumerate(R):
        draw(fig, p, R[p], 2 + 118 * i, 14, pitch)
    for e in ('png', 'pdf'):
        fig.savefig(out / f'programs_3e_4d_5d{tag}.{e}', dpi=300)
    plt.close(fig)
    tab = []
    for p, rows in R.items():
        for r in rows:
            tab.append(dict(panel=p, program=r['label'], peak=r['peak'], ci_lo=None if r['ci'] is None else r['ci'][0], ci_hi=None if r['ci'] is None else r['ci'][1], genes=r['sub'], right=' | '.join(s for s, _ in r['right'])))
    pd.DataFrame(tab).to_csv(out / f'programs_matched{tag}.csv', index=False)
    if a.figure_pdf and a.fig4_png:
        (out / 'full').mkdir(exist_ok=True); insert_panels(R, a.figure_pdf, a.fig4_png, out / 'full', tag)
    print(pd.DataFrame(tab).round(3).to_string(), '\ninterval gene coverage, 3e/4d', D['ci_cover'], '5d', {k: round(v['boot_coverage'], 2) for k, v in D['human'].items()}, '\n->', out)


if __name__ == '__main__':
    main()
