"""Rechecks the first mouse-human final row (fig4_hvm_last_row.py; F-013, F-017, F-019) at matched PT position.

That row correlated genes with position inside each segment label. A label does not span the same stretch of the PT in
the two species, so such a contrast mixes a difference in the gene with a difference in where the label lies.

  spans     5-95 % positions of each label per section
  genes     the same partial Spearman rho (library, mitochondrial share, depth) inside the label, and with the label
            ignored inside position windows where all four sections are subsampled to one position histogram (20 draws)
  classes   the row's gene classes under each definition, and where its S1 calls go
  pairs     how often two genes' curves turn from |r| near 1 to the opposite sign between species, over all pairs

  python analysis/paper/fig5_last_row_audit.py
Writes <results-root>/paper_figures/fig5/last_row_audit/{spans,genes}.csv and summary.json.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_hvm_last_row as row  # noqa: E402
import fig4_screen as fs  # noqa: E402

MOUSE, HUMAN, SECTIONS = row.MOUSE, row.HUMAN, row.ALL_SEC
WINDOWS = {'matched, 0.15-0.33': (0.15, 0.33),    # where the S1 labels of both species lie
           'matched, 0.15-0.65': (0.15, 0.65),    # the stretch the human S1 label covers
           'matched, 0.32-0.68': (0.324, 0.677)}  # mouse S2
SHOW = ('Slc22a8', 'Slc22a7', 'Mme', 'Pck1', 'Pdk4', 'Psat1', 'Agt')
N_BINS, N_DRAWS = 10, 20


def matched_units(x, section, lo, hi, rng) -> dict:
    """Units of each section inside [lo, hi), subsampled so that every section has the same count in every bin."""
    bins = np.where((x >= lo) & (x < hi), np.digitize(x, np.linspace(lo, hi, N_BINS + 1)) - 1, -1)
    take = {s: [] for s in SECTIONS}
    for b in range(N_BINS):
        own = {s: np.flatnonzero((section == s) & (bins == b)) for s in SECTIONS}
        n = min(map(len, own.values()))
        for s in SECTIONS:
            take[s].append(rng.choice(own[s], n, replace=False))
    return {s: np.concatenate(v) for s, v in take.items()}


def classify(r: pd.DataFrame) -> pd.Series:
    """The row's classes by effect size (its permutation p <= 0.01 never binds at these sizes in the label version)."""
    m, h = r[list(MOUSE)].to_numpy(), r[list(HUMAN)].to_numpy()
    agree = lambda z: np.sign(z[:, 0]) == np.sign(z[:, 1])  # noqa: E731
    low, high = lambda z: np.abs(z).min(1), lambda z: np.abs(z).max(1)
    both = agree(m) & agree(h) & (low(m) >= 0.15) & (low(h) >= 0.15)
    same = np.sign(m[:, 0]) == np.sign(h[:, 0])
    c = np.full(len(r), 'none', object)
    c[both & same], c[both & ~same] = 'conserved', 'inverted'
    c[agree(m) & (low(m) >= 0.2) & (high(h) < 0.1)] = 'mouse only'
    c[agree(h) & (low(h) >= 0.2) & (high(m) < 0.1)] = 'human only'
    return pd.Series(c, index=r.index)


def pair_flips(root: Path) -> dict:
    z = np.load(root / 'paper_figures/fig5/screen/all_curves.npz', allow_pickle=True)
    names, w = z['genes'].astype(str), (z['grid'] >= 0.19) & (z['grid'] <= 0.875)
    screened = pd.read_csv(root / 'paper_figures/fig5/screen/genes.csv', index_col=0)['screened'].astype(bool)
    curve = {s: z[f'curve|{s}'][:, w].astype(float) for s in SECTIONS}
    ok = np.isin(names, screened.index[screened]) & np.all([np.isfinite(curve[s]).all(1) for s in SECTIONS], 0)
    out = {}
    for label, least in (('all pairs', 0.0), ('both genes range >= 0.5 log2 in every section', 0.5)):
        k = ok & np.all([np.ptp(np.log2(2 ** curve[s] + 0.5), axis=1) >= least for s in SECTIONS], 0)
        r = {}
        for s in SECTIONS:
            c = curve[s][k] - curve[s][k].mean(1, keepdims=True)
            c /= np.linalg.norm(c, axis=1, keepdims=True)
            r[s] = (c @ c.T)[np.triu_indices(k.sum(), 1)]
        m, h = (r[MOUSE[0]] + r[MOUSE[1]]) / 2, (r[HUMAN[0]] + r[HUMAN[1]]) / 2
        agree = (r[MOUSE[0]] * r[MOUSE[1]] > 0) & (r[HUMAN[0]] * r[HUMAN[1]] > 0)
        out[label] = {'genes': int(k.sum()), '|r| > 0.9 in mouse': round(float((abs(m) > 0.9).mean()), 3),
                      '|r| > 0.9 in human': round(float((abs(h) > 0.9).mean()), 3),
                      'flip by more than 1.5': round(float(((abs(m - h) > 1.5) & agree).mean()), 3),
                      'flip by more than 1.8': int(((abs(m - h) > 1.8) & agree).sum())}
    at = {g: i for i, g in enumerate(names)}
    step = lambda c: float(np.log2(2 ** c[-1] + 0.5) - np.log2(2 ** c[0] + 0.5))  # noqa: E731
    out['end minus start, log2'] = {g: {s: round(step(curve[s][at[g]]), 2) for s in SECTIONS}
                                    for g in ('Mme', 'Agt', 'Ace', 'Slc16a1', 'Slc16a4', 'Slc16a9', 'Slc16a12') if g in at}
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    root = Path(p.parse_args().results_root)
    out = root / 'paper_figures/fig5/last_row_audit'
    out.mkdir(parents=True, exist_ok=True)

    u = pd.read_parquet(root / 'coast_runs/hvm/04_pseudospace/pseudospace.parquet')
    u = u[u['segment_class'].isin(row.PT_SEGS)]
    a = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad')[u.index]
    counts, names = a.layers['counts'].tocsr(), a.var_names.to_numpy(str)
    section, label = u['sample'].to_numpy(str), u['segment_class'].to_numpy(str)
    mouse = np.isin(section, MOUSE)
    x = fs.quantile_axis(u['pseudospace'].to_numpy(float), mouse)
    mt = np.char.startswith(np.char.lower(names), 'mt-')
    total = np.asarray(counts.sum(1)).ravel()
    mito = np.asarray(counts[:, mt].sum(1)).ravel() / total
    depth = np.empty(len(u))
    for s in SECTIONS:
        depth[section == s] = row._radial_boundary_depth(a.obs.loc[section == s, ['x_centroid', 'y_centroid']].to_numpy(float))
    detected = lambda k: np.asarray((counts[k] > 0).mean(0)).ravel() >= 0.05  # noqa: E731
    keep = np.flatnonzero(detected(mouse) & detected(~mouse) & ~mt)
    Y = a.layers['lognorm'].tocsc()[:, keep].toarray()

    def rho(units: dict) -> pd.DataFrame:
        r = {}
        for s, k in units.items():
            cov = np.column_stack([np.log1p(total[k]), mito[k], row._poly_design(depth[k], 3)])
            r[s] = row._rank_matrix(row._residualize(Y[k], cov)).T @ row._rank_matrix(row._residualize(x[k][:, None], cov)).ravel()
        return pd.DataFrame(r, index=pd.Index(names[keep], name='gene'))

    spans = pd.DataFrame([{'section': s, 'label': g, 'units': int(k.sum()), **dict(zip(('p05', 'median', 'p95'), np.quantile(x[k], [.05, .5, .95]).round(3)))}
                          for s in SECTIONS for g in row.PT_SEGS for k in [(section == s) & (label == g)]])
    spans.to_csv(out / 'spans.csv', index=False)
    rng = np.random.default_rng(0)
    R = {f'label {g}': rho({s: np.flatnonzero((section == s) & (label == g)) for s in SECTIONS}) for g in ('PT-S1', 'PT-S2')}
    n_units = {}
    for name, (lo, hi) in WINDOWS.items():
        draws = [matched_units(x, section, lo, hi, rng) for _ in range(N_DRAWS)]
        n_units[name] = len(draws[0][SECTIONS[0]])
        R[name] = sum(rho(d) for d in draws) / N_DRAWS
    pd.concat(R, axis=1).to_csv(out / 'genes.csv')
    C = {k: classify(r) for k, r in R.items()}
    S1 = C['label PT-S1']
    summary = {
        'n_genes': len(keep), 'units_per_section_in_matched_windows': n_units,
        'classes': {k: c.value_counts().to_dict() for k, c in C.items()},
        'inverted': {k: c.index[c == 'inverted'].tolist() for k, c in C.items()},
        'fate_of_S1_label_calls': {w: {c: C[w][S1.index[S1 == c]].value_counts().to_dict() for c in ('mouse only', 'human only', 'inverted')}
                                   for w in ('matched, 0.15-0.33', 'matched, 0.15-0.65')},
        'rho': {g: {k: r.loc[g].round(2).to_dict() for k, r in R.items()} for g in SHOW}, 'pairs': pair_flips(root)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(spans.to_string(index=False))
    print(json.dumps({k: v for k, v in summary.items() if k != 'rho'}, indent=1))
    print(pd.concat({k: r.loc[list(SHOW)] for k, r in R.items()}).round(2).to_string())


if __name__ == '__main__':
    main()
