"""Healthy-mouse PT niche sensitivity screen across five held-out gene-half axes."""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import patsy
from scipy import sparse
from scipy.spatial import cKDTree

def half_assignment(pool, seed: int) -> tuple[set[str], set[str]]:
    """Match fig3_robustness.perturb's complementary gene_half split exactly."""
    pool = np.asarray(pool, dtype=str)
    perm = np.random.default_rng([4, int(seed)]).permutation(len(pool))
    cut = len(pool) // 2
    return set(pool[perm[:cut]]), set(pool[perm[cut:]])


def align_axis(axis: pd.Series, units: pd.Series) -> np.ndarray:
    """Map rerun tubule coordinates onto cell rows, retaining missing positions as NaN."""
    values = axis.reindex(pd.Index(units.astype(str))).to_numpy(dtype=float)
    return values


def design_matrices(x: pd.DataFrame, position: np.ndarray, shuffled: np.ndarray) -> dict[str, np.ndarray]:
    """Build nested designs, fitting spline bases only on valid position rows."""
    base = patsy.dmatrix('C(segment_class) + loglib', x, return_type='matrix')
    ok = np.isfinite(position)
    coast = np.full((len(x), 6), np.nan)
    if ok.any():
        coast[ok] = np.asarray(patsy.dmatrix('bs(v, df=6)-1', {'v': position[ok]}, return_type='matrix'))
    shuf = np.full((len(x), 6), np.nan)
    shuffle_ok = np.isfinite(shuffled)
    if shuffle_ok.any():
        shuf[shuffle_ok] = np.asarray(patsy.dmatrix('bs(v, df=6)-1', {'v': shuffled[shuffle_ok]}, return_type='matrix'))
    return {'label': np.asarray(base), 'label+COAST': np.c_[base, coast], 'label+shuffled': np.c_[base, shuf]}


def marker_ratios(counts: sparse.csr_matrix, gene_names, labels, pt_mask, neighbour_names) -> dict:
    """Neighbour-cell pseudobulk CP10k divided by PT pseudobulk CP10k."""
    result = {}
    genes = np.asarray(gene_names, dtype=str)
    labels = np.asarray(labels, dtype=str)
    lib = np.asarray(counts.sum(axis=1)).ravel()
    p = np.asarray(counts[pt_mask].sum(axis=0)).ravel() / lib[pt_mask].sum() * 1e4
    for neighbour in neighbour_names:
        nmask = labels == neighbour
        if not nmask.any() or not pt_mask.any():
            continue
        n = np.asarray(counts[nmask].sum(axis=0)).ravel() / max(lib[nmask].sum(), 1) * 1e4
        ratio = n / (p + 1e-12)
        result[neighbour] = dict(zip(genes, ratio))
    return result


def fit_design(y, features, codes, design):
    """Separate partial regressions with uncorrected tubule-clustered sandwich errors."""
    q, _ = np.linalg.qr(design, mode='reduced')
    ry = np.ascontiguousarray(y - q @ (q.T @ y))
    rf = features - q @ (q.T @ features)
    ss = np.sum(rf**2, axis=0)
    if (ss < 1e-10).any():
        raise ValueError('Neighbour exposure has no residual variance')
    beta = (rf.T @ ry) / ss[:, None]
    t = np.empty_like(beta)
    for k, f in enumerate(rf.T):
        # Sum f*(ry - f*beta) by tubule without forming another cells x genes matrix.
        weights = sparse.csr_matrix((f, (codes, np.arange(len(f)))))
        score = weights @ ry
        score -= (weights @ f)[:, None] * beta[k]
        se = np.sqrt(np.sum(score**2, axis=0)) / ss[k]
        t[k] = beta[k] / np.where(se > 0, se, np.nan)
    return beta, t


def run(data_root: Path, results_root: Path) -> pd.DataFrame:
    out = results_root / 'paper_figures/supplementary/niche'
    cells = pd.read_parquet(out / 'cells.parquet')
    checkpoint = data_root / 'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    qc = ad.read_h5ad(results_root / 'coast_runs/aki/02_qc/units_qc.h5ad', backed='r')
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from fig3_robustness import EXCLUDE_COL
    pool = qc.var_names[~qc.var[EXCLUDE_COL].to_numpy(bool)]
    qc.file.close()
    rows = []

    for raw in ('Ctrl_1A2', 'Ctrl_1A4'):
        sample = raw.replace('_', '')
        x = cells.loc[cells['sample'].astype(str).eq(sample)].reset_index(drop=True)
        meta = pd.read_parquet(checkpoint / 'cell_metadata.parquet', columns=['cell_uid', 'sample', 'cell_type', 'x_um', 'y_um'])
        meta = meta.loc[meta['sample'].astype(str).eq(raw)].reset_index(drop=True)
        tree = cKDTree(meta[['x_um', 'y_um']].to_numpy())
        near = tree.query_ball_point(x[['x_um', 'y_um']].to_numpy(), r=50)
        mtypes = meta.cell_type.astype(str).to_numpy()
        neighbours = [k for k in sorted(set(mtypes)) if not k.startswith('PT_')]
        ncounts = {k: np.fromiter((np.count_nonzero(mtypes[idx] == k) for idx in near), dtype=np.int32, count=len(near)) for k in neighbours}

        full = ad.read_h5ad(checkpoint / f'{raw}_filtered.h5ad', backed='r')
        ids = x.cell_uid.astype(str).str.rsplit('-', n=1).str[0]
        cell_idx = full.obs_names.get_indexer(ids)
        if (cell_idx < 0).any():
            raise ValueError(f'{sample}: {int((cell_idx < 0).sum())} niche cells are absent from filtered counts')
        counts = sparse.csr_matrix(full.layers['counts'][cell_idx])
        # Include all annotated same-section cells for pseudobulk ratios.
        all_idx = full.obs_names.get_indexer(meta.cell_uid.astype(str).str.rsplit('-', n=1).str[0])
        if (all_idx < 0).any() or len(np.unique(all_idx)) != len(meta):
            raise ValueError(f'{sample}: incomplete or duplicate annotation to cell mapping')
        all_counts = sparse.csr_matrix(full.layers['counts'][all_idx])
        ratios = marker_ratios(all_counts, full.var_names, meta.cell_type.to_numpy(),
                               meta.cell_type.astype(str).str.startswith('PT_').to_numpy(), neighbours)
        full.file.close()
        gene_names = np.asarray(full.var_names, dtype=str)
        detection = np.asarray((counts > 0).mean(axis=0)).ravel()
        keep = detection >= .05
        genes = gene_names[keep]
        pt_counts = counts[:, keep]
        totals = np.asarray(counts.sum(axis=1)).ravel()
        Y = np.log1p(pt_counts.toarray() / np.maximum(totals[:, None], 1) * 1e4).astype(np.float64)

        # Recreate all five partitions independently and assert against rerun metadata/index alignment.
        unit_labels = x[['unit', 'segment_class']].drop_duplicates('unit').set_index('unit')['segment_class']
        for seed in range(5):
            half_a, half_b = half_assignment(pool, seed)
            rng = np.random.default_rng(seed)
            for ax, offered in [('A', half_a), ('B', half_b)]:
                path = results_root / f'paper_figures/fig3/robustness/aki/reruns/gene_half_s{seed}_{ax}.parquet'
                info = json.loads(path.with_suffix('.json').read_text())
                if (info['n_offered'], info['n_pool'], info['seed'], info['half']) != (len(offered), len(pool), seed, ax):
                    raise ValueError(f'{path}: split metadata disagree with Fig. 3')
                table = pd.read_parquet(path)
                aligned = table.reindex(unit_labels.index).dropna(subset=['t'])
                if aligned.empty or not aligned['sample'].eq(sample).all():
                    raise ValueError(f'{path}: section IDs do not align with cell assignments')
                # Genes outside the integration pool are tested once, against A.
                gi = np.array([g not in half_a if ax == 'A' else g in half_a for g in genes])
                rank = aligned.t.rank(pct=True)
                shuffle = rank.groupby(unit_labels.loc[rank.index], observed=True).transform(
                    lambda values: rng.permutation(values.to_numpy()))
                t = align_axis(rank, x.unit)
                ts = align_axis(shuffle, x.unit)
                valid = np.isfinite(t)
                designs = design_matrices(x, t, ts)
                codes = pd.factorize(x.unit[valid], sort=True)[0]
                keep_nb = [k for k in neighbours if (ncounts[k][valid] > 0).mean() >= .01]
                features = np.log1p(np.column_stack([ncounts[k][valid] for k in keep_nb]).astype(float))
                response = np.ascontiguousarray(Y[np.ix_(valid, gi)])
                for name, matrix in designs.items():
                    betas, tvals = fit_design(response, features, codes, matrix[valid])
                    for k, nb in enumerate(keep_nb):
                        rows.extend((sample, seed, ax, name, nb, g, b, tv, ratios[nb][g])
                                    for g, b, tv in zip(genes[gi], betas[k], tvals[k]))
                print(f'{sample} split={seed} axis={ax} genes={gi.sum()}', flush=True)
    result = pd.DataFrame(rows, columns=['sample', 'seed', 'axis', 'design', 'neighbour', 'gene', 'beta', 't', 'marker_ratio'])
    result.to_parquet(out / 'screen_splits.parquet', index=False)
    return result


if __name__ == '__main__':
    from _roots import _a
    run(Path(_a.data_root), Path(_a.results_root))
