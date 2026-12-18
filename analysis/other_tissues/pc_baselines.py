"""Does COAST order the kidney and the test tissues better than a single principal component does?

F-006 (testis), F-014 (liver) and F-015 (cortex) were judged mainly against shuffled truth, which any axis that follows
the tissue beats. Here every coordinate is scored against the same truth as in the original scripts:

  kidney   the paper's two fits (results/coast_runs/{aki,hvm}); order of the segment labels, whole nephron and PT only
  liver    MERFISH hepatocytes; portal-to-central distance ratio from non-hepatocyte landmark cells
  cortex   excitatory neurons; layer rank of the cell type, and the mean layer rank of the 20 nearest neurons (the
           neuron's own label left out)
  testis   Sertoli cells summed per tubule, two mice; published stage angle and germ-cell stage class. The stages form a
           cycle, so the simple baseline is the angle in the plane of the first two Harmony components. Both are also
           tested with an arc of stages deleted from one mouse, the comparison made with scPrisma in F-006

Coordinates: COAST on 2, 5, 10 and 20 components (the stored fit for the kidney, defaults for the testis) and each of the
first five components alone. The interval of COAST minus the best single component resamples units; the best component is
picked with the truth, which favours it.

  python analysis/other_tissues/pc_baselines.py --testis-dir <folder with SertoliGroupedByTubule_*_Raw.h5ad and out/germ_stage.csv>
Writes <results-root>/other_tissues/pc_baselines/{scores.csv,summary.json}.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import coast
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[2]
LAYERS = {'L2/3 IT': 0.0, 'L4': 1.0, 'L5 IT': 2.0, 'L6 IT': 3.0, 'L6 CT': 3.5, 'L6b': 4.0}   # as in cortex/run_cortex.py
SEGMENTS = ('PT-S1', 'PT-S2', 'PT-S3', 'mTAL', 'cTAL', 'DCT1', 'DCT2', 'CNT', 'CCD', 'OMCD', 'IMCD')
STAGES = ('I-III', 'IV-VI', 'VII-VIII', 'IX-X', 'XI-XII')
N_PCS, N_BOOT = (2, 5, 10, 20), 1000


def fit(a, rep, n_starts):
    a.obsm['X_use'] = rep
    coast.tl.pseudostructure(a, use_rep='X_use', n_starts=n_starts, n_jobs=n_starts)
    return a.obs['pseudostructure'].to_numpy(float)


def prepared(a):
    a.obs['sample'] = 's'
    a = coast.pp.filter_units(a, min_counts=50).copy()
    coast.pp.normalize(a)
    sc.pp.pca(a, n_comps=20)
    return a


def linear(a, truths: dict) -> tuple[list, dict]:
    """Scores of COAST and of single components against open-ended truths, and the paired bootstrap difference."""
    pcs = a.obsm['X_pca'].copy()
    coord = {f'COAST, {n} PCs': fit(a, pcs[:, :n], 5) for n in N_PCS}
    coord.update({f'PC{k + 1} alone': pcs[:, k] for k in range(5)})
    rows, diff, rng = [], {}, np.random.default_rng(0)
    for name, truth in truths.items():
        score = {c: abs(spearmanr(v, truth).statistic) for c, v in coord.items()}
        rows += [{'truth': name, 'coordinate': c, 'rho': r} for c, r in score.items()]
        best = max((c for c in score if c.endswith('alone')), key=score.get)
        d = []
        for _ in range(N_BOOT):
            i = rng.integers(0, len(truth), len(truth))
            d.append(abs(spearmanr(coord['COAST, 20 PCs'][i], truth[i]).statistic) - abs(spearmanr(coord[best][i], truth[i]).statistic))
        diff[name] = {'COAST, 20 PCs': round(score['COAST, 20 PCs'], 3), 'best single PC': best, 'its rho': round(score[best], 3),
                      'difference, 95% interval': np.quantile(d, [0.025, 0.975]).round(3).tolist()}
    return rows, diff


def liver(root: Path):
    a = ad.read_h5ad(root / 'liver_merfish/MERFISH_liver_object.h5ad')
    xy, kind = np.asarray(a.obsm['spatial'], float), a.obs['free_annotation']
    hep = kind.isin(['periportal hepatocyte', 'pericentral hepatocyte']).to_numpy()
    reach = lambda k: cKDTree(xy[k]).query(xy[hep], k=5)[0].mean(1)  # noqa: E731
    portal = reach(kind.isin(['periportal endothelial cell', 'bile duct epithelial cell']).to_numpy())
    central = reach((kind == 'pericentral endothelial cell').to_numpy())
    h = ad.AnnData(a.layers['counts'][hep].copy(), obs=pd.DataFrame({'truth': portal / (portal + central)}, index=a.obs_names[hep]),
                   var=a.var.copy())
    h = prepared(h)
    return linear(h, {'portal-central distance ratio': h.obs['truth'].to_numpy()})


def cortex(root: Path):
    a = ad.read_h5ad(root / 'cortex/cortex.h5ad')
    a = a[a.obs['celltype'].isin(LAYERS)].copy()
    a.obs['rank'] = a.obs['celltype'].astype(str).map(LAYERS).astype(float)
    a = prepared(a)
    xy, rank = np.asarray(a.obsm['spatial'], float), a.obs['rank'].to_numpy()
    near = cKDTree(xy).query(xy, k=21)[1][:, 1:]
    return linear(a, {'layer rank of the cell type': rank, 'mean layer rank of 20 neighbours': rank[near].mean(1)})


def plane_angle(z):
    """Angle of each unit around the centre of the first two components, as a fraction of a turn."""
    return (np.arctan2(*(z[:, :2] - z[:, :2].mean(0)).T[::-1]) / (2 * np.pi)) % 1


def placement_error(x, kept, whole, truth, cyclic: bool, k: int = 7) -> float:
    """Median circular error, in degrees, of mouse `kept` read through its k nearest tubules of mouse `whole`
    (as testis/testis_partial_compare.py)."""
    d = np.abs(x[kept][:, None] - x[whole][None, :])
    near = np.argsort(np.minimum(d, 1 - d) if cyclic else d, axis=1)[:, :k]
    stage = np.angle(np.exp(2j * np.pi * truth[whole][near]).mean(1)) / (2 * np.pi)
    miss = np.abs(stage - truth[kept]) % 1
    return float(np.median(np.minimum(miss, 1 - miss)) * 360)


def testis(folder: Path):
    raw = ad.read_h5ad(folder / 'SertoliGroupedByTubule_UntreatedAndBusulfan_Raw.h5ad')
    raw.obs_names = raw.obs['Tubule'].astype(str).to_numpy()
    raw = raw[raw.obs['batch'].isin(['0305', '0525'])].copy()
    raw.obs['sample'] = raw.obs['batch'].astype(str)
    stage = pd.read_csv(folder / 'out/germ_stage.csv', index_col=0)['germ_stage'].map({s: i for i, s in enumerate(STAGES)})

    def cyclic(t, u, period, turns=(0,)):
        """Rank correlation with a cyclic truth, cut where it fits best in either direction (as testis_eval.best_cut).

        An angle has no natural start, so it is also cut at each of `turns`; COAST and single components are not."""
        return max(spearmanr((t - a0) % 1 if len(turns) > 1 else t, (s * (u - c)) % period).statistic
                   for a0 in turns for c in range(period) for s in (1, -1))

    rows, errors, n = [], {}, 0
    for lost in (None, (0, 120), (120, 240), (240, 360), (60, 240)):   # arc of stages deleted from mouse 0305
        a = raw if lost is None else raw[~((raw.obs['sample'] == '0305') & raw.obs['AngleFromOrder'].between(*lost)).to_numpy()]
        a = coast.pp.filter_units(a.copy(), min_counts=500)
        coast.pp.normalize(a)
        coast.pp.integrate(a, batch_key='sample')
        coast.tl.pseudostructure(a, n_starts=7, n_jobs=7)
        z, truth = a.obsm['X_harmony'], a.obs['AngleFromOrder'].to_numpy(float)
        coord = {'COAST': a.obs['pseudostructure'].to_numpy(float), 'angle of components 1-2': plane_angle(z)}
        kept = (a.obs['sample'] == '0305').to_numpy()
        errors['all stages' if lost is None else f'{lost[0]}-{lost[1]} deleted'] = {
            c: round(placement_error(v, kept, ~kept, truth / 360, c != 'COAST'), 1) for c, v in coord.items()}
        if lost is None:
            n = a.n_obs
            germ = stage.reindex(a.obs_names).to_numpy(float)
            known = np.isfinite(germ)
            coord.update({'component 1 alone': z[:, 0], 'component 2 alone': z[:, 1]})
            for c, v in coord.items():
                turns = np.arange(0, 1, 1 / 72) if c.startswith('angle') else (0,)
                rows.append({'truth': 'published stage angle', 'coordinate': c, 'rho': cyclic(v, truth, 360, turns)})
                rows.append({'truth': 'germ-cell stage class', 'coordinate': c, 'rho': cyclic(v[known], germ[known], len(STAGES), turns)})
            t = coord['COAST']   # with the freedom the angle has
            rows.append({'truth': 'published stage angle', 'coordinate': 'COAST rank as a cycle',
                         'rho': cyclic(pd.Series(t).rank(pct=True).to_numpy(), truth, 360, np.arange(0, 1, 1 / 72))})
            rows.append({'truth': 'germ-cell stage class', 'coordinate': 'COAST rank as a cycle',
                         'rho': cyclic(pd.Series(t[known]).rank(pct=True).to_numpy(), germ[known], len(STAGES), np.arange(0, 1, 1 / 72))})
    return rows, {'tubules': n, 'median placement error of mouse 0305, degrees': errors}


def kidney(root: Path):
    rank = {c: i for i, c in enumerate(SEGMENTS)}
    rows = []
    for run in ('aki', 'hvm'):
        u = pd.read_parquet(root / f'coast_runs/{run}/04_pseudospace/pseudospace.parquet')
        z = ad.read_h5ad(root / f'coast_runs/{run}/03_integration/pass2.h5ad', backed='r')[u.index].obsm['X_harmony']
        order = u['segment_class'].astype(str).map(rank).to_numpy(float)
        coord = {'COAST': u['pseudospace'].to_numpy(float), **{f'PC{k + 1} alone': z[:, k] for k in range(5)},
                 'angle of components 1-2': plane_angle(z)}
        for s in u['sample'].unique():
            here = (u['sample'] == s).to_numpy() & np.isfinite(order)
            for truth, k in (('segment order, nephron', here), ('segment order, PT', here & (u['coarse_class'] == 'PT').to_numpy())):
                for c, v in coord.items():   # the angle is cut where it fits best; correlations ignore direction
                    cuts = np.arange(0, 1, 1 / 72) if c.startswith('angle') else (0,)
                    r = max(abs(spearmanr((v[k] - a0) % 1 if len(cuts) > 1 else v[k], order[k]).statistic) for a0 in cuts)
                    rows.append({'truth': f'{truth}, {run}/{s}', 'coordinate': c, 'rho': r})
    return rows, {t: pd.DataFrame(rows)[lambda d: d['truth'].str.startswith(t)].groupby('coordinate')['rho'].agg(['min', 'max']).round(3)
                  .agg(list, axis=1).to_dict() for t in ('segment order, nephron', 'segment order, PT')}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    p.add_argument('--testis-dir', type=Path)
    args = p.parse_args()
    data, out = args.data_root / 'external/other_tissues', args.results_root / 'other_tissues/pc_baselines'
    out.mkdir(parents=True, exist_ok=True)
    jobs = {'kidney': lambda: kidney(args.results_root), 'liver': lambda: liver(data), 'cortex': lambda: cortex(data)}
    if args.testis_dir:
        jobs['testis'] = lambda: testis(args.testis_dir)
    else:
        print('testis skipped: no --testis-dir', file=sys.stderr)
    table, summary = [], {}
    for name, job in jobs.items():
        rows, summary[name] = job()
        table += [{'tissue': name, **r} for r in rows]
    t = pd.DataFrame(table)
    t.to_csv(out / 'scores.csv', index=False)
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(t.round(3).to_string(index=False))
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
