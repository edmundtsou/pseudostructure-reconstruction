"""Assemble manuscript Fig. 5 from Draft 2 panels a–d and audited PT panels e–i.

The first four panels and their shared legend are extracted from the supplied
manuscript figure PDF. The new panels are drawn from the current local tables.
The two screens have different gene universes and gradient definitions.
"""
from __future__ import annotations

import argparse
import io
import json
import os
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from PIL import Image
from matplotlib.lines import Line2D

from fig5_hvm_reversals_row import REPO, SECTIONS, COLOR, EXAMPLES, WINDOW
from fig5_hvm_inositol_candidate import profile


WIDTH_MM, HEIGHT_MM = 183., 252.
PURPLE, ORANGE = '#6F3785', '#D48623'


def axes_at(fig, x, top, width, height):
    return fig.add_axes([x/WIDTH_MM, 1-(top+height)/HEIGHT_MM,
                         width/WIDTH_MM, height/HEIGHT_MM])


def heading(fig, letter, title, x, top):
    fig.text(x/WIDTH_MM, 1-top/HEIGHT_MM, letter, fontsize=9, weight='bold', va='top')
    fig.text((x+6)/WIDTH_MM, 1-top/HEIGHT_MM, title, fontsize=7.2, weight='bold', va='top')


def source_image(path):
    """Extract the raster from the exact Fig. 5 in the Draft 2 figure document."""
    with pymupdf.open(path) as doc:
        pages = [p for p in doc if 'Fig. 5 COAST compares the proximal tubule between mouse and human' in p.get_text()]
        if len(pages) != 1:
            raise ValueError('Expected one Draft 2 Fig. 5 page')
        images = pages[0].get_images(full=True)
        if len(images) != 1:
            raise ValueError('Expected one embedded manuscript figure image')
        raw = doc.extract_image(images[0][0])
        rgb = np.asarray(Image.open(io.BytesIO(raw['image'])).convert('RGB'))
        page = pages[0].number + 1
    if rgb.shape[:2] != (3108, 2881):
        raise ValueError('Draft figure dimensions changed; verify crop boundaries')
    return rgb, page


def plot_source(fig, rgb):
    # a–d end above the blank separator beginning at pixel 2161. The original
    # shared key is below e; preserve it verbatim for the retained panels.
    images = [rgb[:2161], rgb[3043:3108]]
    top = 0.
    for data in images:
        height = WIDTH_MM*data.shape[0]/data.shape[1]
        ax = axes_at(fig, 0, top, WIDTH_MM, height)
        ax.imshow(data, interpolation='nearest')
        ax.set_axis_off()
        top += height


def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
        'font.size': 6.0, 'axes.labelsize': 6.0, 'axes.titlesize': 6.0,
        'xtick.labelsize': 5.5, 'ytick.labelsize': 5.5,
        'axes.linewidth': .55, 'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.major.pad': 1.5,
        'ytick.major.pad': 1.5, 'axes.labelpad': 2,
        'legend.frameon': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'mathtext.default': 'regular',
    })


def reversal_panels(fig, root):
    screen = pd.read_csv(root/'screen/genes.csv', index_col='gene')
    scr = screen[screen.screened].copy()
    contrast = pd.DataFrame({sp: scr[[f'E_{s}' for s in secs]].mean(1) for sp, secs in SECTIONS.items()})
    rev = scr.catR.astype(bool)
    if len(scr) != 3912 or rev.sum() != 61 or not np.isfinite(contrast.to_numpy()).all():
        raise ValueError('Reversal screen differs from the audited result')
    up = rev & contrast.mouse.gt(0)
    down = rev & contrast.mouse.lt(0)
    if (up.sum(), down.sum()) != (33, 28):
        raise ValueError('Unexpected directions among the audited reversals')
    tab = contrast.loc[rev].copy()
    tab['block'] = np.where(tab.mouse.gt(0), 0, 1)
    tab['magnitude'] = (tab.mouse-tab.human).abs()
    tab = tab.sort_values(['block', 'magnitude'], ascending=[True, False])
    curves = np.load(root/'screen/all_curves.npz', allow_pickle=True)
    grid = curves['grid']
    row = {str(g): i for i,g in enumerate(curves['genes'])}
    keep = (grid >= WINDOW[0]) & (grid <= WINDOW[1])
    s2 = screen.b12.iloc[0], screen.b23.iloc[0]
    top = 145.
    heading(fig, 'e', '61 audited reversals', 1.5, top)
    e = axes_at(fig, 12, 156, 48, 39)
    e.axhline(0, color='#999999', lw=.55)
    e.axvline(0, color='#999999', lw=.55)
    e.scatter(contrast.mouse[~rev], contrast.human[~rev], color='#B8B8B8', s=2.1,
              alpha=.55, linewidths=0, rasterized=True)
    for mask, color, text in [(up, PURPLE, 'Mouse rises (33)'), (down, ORANGE, 'Human rises (28)')]:
        e.scatter(contrast.mouse[mask], contrast.human[mask], color=color, s=12,
                  edgecolors='white', linewidths=.25, label=text, zorder=3)
    e.set(xlim=(-9, 9), ylim=(-9, 9), xticks=[-8,-4,0,4,8], yticks=[-8,-4,0,4,8],
          xlabel='Mouse S3 core − S1 core (log₂)', ylabel='Human S3 core − S1 core (log₂)')
    e.plot([-9,9],[-9,9], color='#B0B0B0', ls=':', lw=.55, zorder=0)
    # Explicit counts and class mapping in the empty corners.
    e.text(-8.45, 8.1, '28', color=ORANGE, fontsize=6.5, weight='bold', va='top')
    e.text(8.45, -8.1, '33', color=PURPLE, fontsize=6.5, weight='bold', va='bottom', ha='right')
    fig.text(12/WIDTH_MM, 1-151.5/HEIGHT_MM, '3,912 orthologs  •  0 mixed-split calls', fontsize=5.5)

    heading(fig, 'f', 'Reversed expression profiles', 62.5, top)
    f = axes_at(fig, 72, 156, 38, 39)
    # Standardize each species mean over the common window, then make uniform bins.
    edges = np.linspace(*WINDOW, 13)
    matrices = []
    for sp, secs in SECTIONS.items():
        values = np.stack([curves[f'curve|{s}'][[row[g] for g in tab.index]][:,keep] for s in secs]).mean(0)
        sd = values.std(1, keepdims=True)
        if not np.isfinite(values).all() or (sd == 0).any():
            raise ValueError(f'Incomplete audited reversal profile: {sp}')
        values = (values-values.mean(1, keepdims=True))/sd
        bins = np.minimum(np.searchsorted(edges, grid[keep], side='right')-1, 11)
        matrices.append(np.stack([values[:,bins==i].mean(1) for i in range(12)], axis=1))
    matrix = np.hstack([matrices[0], np.full((61,1),np.nan), matrices[1]])
    im = f.imshow(matrix, aspect='auto', cmap='RdBu_r', interpolation='nearest', vmin=-1.8, vmax=1.8)
    f.axhline(32.5, color='white', lw=1)
    f.set_xticks([5.5,18.5], ['Mouse PT','Human PT'])
    f.set_xlabel('S1 → S3 in each species')
    ticks, labels = [], []
    for index,g in enumerate(tab.index):
        if g in ['Mme','Hpgd','Slc17a3','Slc5a11','Miox','Dcxr','Aldh3b1'] and all(abs(index-t)>=4 for t in ticks):
            ticks.append(index)
            labels.append(g)
    f.set_yticks(ticks, labels, fontstyle='italic', fontsize=5.5)
    f.tick_params(axis='both', length=0)
    cax = axes_at(fig, 111.5, 165, 1.9, 24)
    cb = fig.colorbar(im, cax=cax, ticks=[-1.5,0,1.5])
    cb.ax.set_title('z', fontsize=5.5)
    cb.ax.tick_params(labelsize=5.5, length=1.5)

    heading(fig, 'g', 'Examples of reversal', 122., top)
    examples = []
    for i, (gene, name) in enumerate(EXAMPLES):
        ax = axes_at(fig, 130+28*(i%2), 156+22.5*(i//2), 22, 16.5)
        examples.append(ax)
        ax.axvspan(*s2, color='#E7EFE4', lw=0)
        ax.axhline(0, color='#BBBBBB', lw=.5)
        for sp, secs in SECTIONS.items():
            for j,s in enumerate(secs):
                y = curves[f'curve|{s}'][row[gene]][keep]
                center = np.mean(y)
                ax.plot(grid[keep], y-center, color=COLOR[sp], ls='-' if j==0 else '--', lw=1.1)
                bx = curves[f'bin_x|{s}'][row[gene]]
                by = curves[f'bins|{s}'][row[gene]]
                selected = np.isfinite(by) & (bx>=WINDOW[0]) & (bx<=WINDOW[1])
                ax.plot(bx[selected], by[selected]-center, color=COLOR[sp], ls='none',
                        marker='o' if j==0 else 's', markersize=1.5, markeredgewidth=.4,
                        markerfacecolor=COLOR[sp] if j==0 else 'white')
        ax.set_title(gene, fontstyle='italic', pad=2)
        ax.set(xlim=WINDOW, xticks=[.25,.5,.75])
        if i<2:
            ax.tick_params(labelbottom=False)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
    fig.text(123.2/WIDTH_MM, 1-175/HEIGHT_MM, 'Centered log₂ CP10k', rotation=90,
             rotation_mode='anchor', ha='center', va='center', fontsize=6)
    fig.text(155/WIDTH_MM, 1-201.7/HEIGHT_MM, 'PT position', ha='center', va='top', fontsize=6)
    curves.close()
    return e, f, cax, examples


def inositol_panels(fig, root):
    data = pd.read_csv(root/'inositol_candidate/profiles.csv').query("subset == 'all'")
    conditional = pd.read_csv(root/'inositol_candidate/conditional_gradients.csv').query(
        "subset == 'PT-S2_same_units' and target == 'module'")
    heading(fig, 'h', 'Inositol-associated expression', 1.5, 205)
    heading(fig, 'i', 'Opposing gradients inside matched S2', 92., 205)
    h = axes_at(fig, 12, 214, 72, 30)
    profile(h, data, 'reference', 'module')
    h.set(ylabel='Centered log₂ CPM', xlabel='PT position')
    h.text(.5, 1.035, 'Slc5a11, Miox, Dcxr, Aldh3b1', transform=h.transAxes,
           fontsize=6, fontstyle='italic', ha='center')
    i = axes_at(fig, 103, 214, 72, 30)
    i.axhline(0, color='#AAAAAA', lw=.55, ls=':')
    order = [s for secs in SECTIONS.values() for s in secs]
    for j,s in enumerate(order):
        col = COLOR['mouse' if j<2 else 'human']
        d = conditional[conditional['sample'].eq(s)].set_index('axis')
        y = d.loc[['reference','withheld'],'conditional_rho'].to_numpy()
        marker = 'o' if j%2==0 else 's'
        i.plot([j-.11,j+.11], y, color=col, lw=.75)
        i.scatter(j-.11, y[0], color=col, s=22, marker=marker, zorder=3)
        i.scatter(j+.11, y[1], facecolor='white', edgecolor=col, s=22, marker=marker, lw=.8, zorder=3)
    n = conditional[conditional.axis.eq('reference')].set_index('sample').loc[order,'n']
    i.set(xlim=(-.5,3.5), ylim=(-.4,.4), xticks=range(4),
          xticklabels=[f'{label}\n(n={v})' for label,v in zip(['M1','M2','H1','H2'],n)],
          ylabel='Adjusted Spearman ρ', yticks=[-.4,-.2,0,.2,.4])
    i.legend(handles=[Line2D([],[], marker='o', color='#555555', ms=4, lw=0, label='Reference'),
                      Line2D([],[], marker='o', color='#555555', mfc='white', ms=4, lw=0,
                             label='73 genes withheld')],
             fontsize=5.5, loc='lower center', bbox_to_anchor=(.5,1.02), ncol=2,
             columnspacing=1.2, handletextpad=.3)
    return h,i


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draft-figures', type=Path, required=True)
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO/'results')))
    args = p.parse_args()
    root = args.results_root/'paper_figures/fig5'
    out = root/'draft2_assembly'
    out.mkdir(parents=True, exist_ok=True)
    rgb, page = source_image(args.draft_figures)
    style()
    fig = plt.figure(figsize=(WIDTH_MM/25.4, HEIGHT_MM/25.4))
    plot_source(fig, rgb)
    e,f,cax,g = reversal_panels(fig, root)
    h,i = inositol_panels(fig, root)
    from audit_panel_alignment import require_matplotlib_panel_alignment
    # Source panels are a single embedded raster. The new panels have explicit
    # comparable axes groups; the reversal scatter and heatmap differ in width.
    ids = {e:'e', f:'f', **{ax:f'g{j+1}' for j,ax in enumerate(g)}, h:'h',i:'i'}
    require_matplotlib_panel_alignment(
        fig, axes=list(ids), panel_ids=ids,
        row_groups=[['e','f'],['g1','g2'],['g3','g4'],['h','i']],
        column_groups=[['g1','g3'],['g2','g4']],
        json_out=out/'fig5.alignment.json', strict=True)
    fig.savefig(out/'fig5.pdf', dpi=400)
    fig.savefig(out/'fig5.svg', dpi=400)
    fig.savefig(out/'fig5.png', dpi=400)
    fig.savefig(out/'fig5.tiff', dpi=600)
    plt.close(fig)
    (out/'source.json').write_text(json.dumps({
        'source_page': page, 'source_image_px':[2881,3108],
        'preserved_image_rows':[[0,2161],[3043,3108]],
        'figure_mm':[WIDTH_MM,HEIGHT_MM], 'shape_screen_n':3943,
        'audited_contrast_screen_n':3912,'audited_reversals':61,
        'added_panels':'e–i','source_panels':'a–d, raster from manuscript draft'
    }, indent=2)+'\n')


if __name__ == '__main__':
    main()
