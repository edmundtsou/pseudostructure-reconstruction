"""COAST refits behind the transition-rate row of the mouse-human figure (fig5_transitions.py).

  human_only, mouse_only   the two sections of one species, integrated and fitted without the other species, so that
                           Harmony cannot align a transition of one species with a transition of the other
  without_half_a, _b       the joint fit with a random half of the genes withheld from the integration features; a
                           gene's change is then read on the axis that did not use it

Every refit runs coast_fit.two_pass on the QC units of results/coast_runs/hvm with the settings of that run.

  python analysis/paper/fig5_transition_fits.py [--fit NAME ...]
Writes <results-root>/paper_figures/fig5/transitions/fits/{<name>.parquet, gene_halves.csv}.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import coast_fit as cf  # noqa: E402

MOUSE, HUMAN = ('Ctrl1A2', 'Ctrl1A4'), ('HUK1_COR1', 'HUK1_MED1')
FITS = ('human_only', 'mouse_only', 'without_half_a', 'without_half_b')


def gene_halves(genes, seed: int = 0) -> pd.Series:
    half = np.random.default_rng(seed).permutation(np.arange(len(genes)) % 2)
    return pd.Series(np.where(half == 0, 'a', 'b'), index=pd.Index(sorted(genes), name='gene'), name='half')


def main() -> None:
    import anndata as ad

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    p.add_argument('--fit', nargs='+', choices=FITS, default=list(FITS))
    args = p.parse_args()
    root = Path(args.results_root)
    out = root / 'paper_figures/fig5/transitions/fits'
    out.mkdir(parents=True, exist_ok=True)
    P = cf.panels('hvm')
    qc = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad')
    halves = gene_halves(qc.var_names)
    halves.to_csv(out / 'gene_halves.csv')
    for name in args.fit:
        if name in ('human_only', 'mouse_only'):
            units = qc[qc.obs['sample'].isin(HUMAN if name == 'human_only' else MOUSE)].copy()
            for col in ('sample', 'condition'):
                units.obs[col] = units.obs[col].astype('category').cat.remove_unused_categories()
            exclude = ()
        else:
            units, exclude = qc, halves.index[halves == name[-1]]
        _, p2, _ = cf.two_pass(units, P, exclude_genes=exclude)
        table = cf.stage04_table(p2)
        table.to_parquet(out / f'{name}.parquet')
        print(name, len(table), table[table.coarse_class == 'PT'].groupby(['segment_class', 'sample'])['pseudospace']
              .agg(['size', 'median']).round(3).to_string(), flush=True)


if __name__ == '__main__':
    main()
