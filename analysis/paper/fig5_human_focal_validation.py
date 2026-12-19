"""Check the round-7 focal stress signature in PT-cell counts and independent nuclei.

The cell reconstruction uses the same tissue assay. Lake nuclei supply independent
donors for molecular association, but have no measured focal spatial position.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import shapely
from scipy import sparse
from scipy.spatial import cKDTree
from shapely.geometry import shape

import fig5_aki_last_row as row
from fig5_aki_sensitivity import _conditional_rho


SEEDS = ['Spp1', 'Clu', 'Vcam1', 'C3', 'Igfbp7', 'Fga']
EXCLUDED = set(SEEDS) | {'Havcr1', 'Krt8', 'Krt20', 'Anxa2', 'Anxa3', 'Fgb', 'Fgg'}
METABOLIC = ['Aldob', 'Aldh6a1', 'Hpd', 'Pah', 'Hao2', 'Ass1', 'Bhmt',
             'Pck1', 'Fbp1', 'G6pc', 'Prodh2', 'Agxt2', 'Gldc', 'Got1', 'Got2']
HUMAN = ('HUK1_COR1', 'HUK1_MED1')
IDENTITY = ['LRP2', 'CUBN', 'SLC34A1', 'SLC5A2', 'AQP1', 'SLC22A6', 'SLC22A8']


def gene_sets(root):
    source = root / 'paper_figures/fig5/parallel_explore/round7_human_focal_niches'
    screen = pd.read_csv(source / 'stresstest_linear_cpm_orth3912_screen.csv')
    mouse = pd.read_csv(source / 'part4_cross_species_human_focal_vs_mouse_aki_orthologs.csv')
    d = mouse[mouse.in_orth3912 & ~mouse.gene.isin(EXCLUDED)].merge(
        screen[['gene', 'r_lincpm_mean']], on='gene')
    d = d.dropna(subset=['r_lincpm_mean', 'r_aki_fibspp1_adj_mean'])
    shared = set(d.nlargest(100, 'r_lincpm_mean').gene) & set(
        d.nlargest(100, 'r_aki_fibspp1_adj_mean').gene)
    return {'stress6': SEEDS, 'stress4': SEEDS[:3] + ['Igfbp7'],
            'shared_up': sorted(shared), 'aa_gng': METABOLIC}


def scores(counts, symbols, sets):
    """Use a nuclear denominator excluding all tested genes to avoid shared counts."""
    genes = sorted(set(g for gs in sets.values() for g in gs) & set(symbols))
    if not symbols.is_unique:
        raise ValueError('Ambiguous gene symbols')
    loc = symbols.get_indexer(genes)
    nuclear = ~symbols.str.lower().str.startswith('mt-')
    library = np.asarray(counts[:, nuclear].sum(1)).ravel()
    total = np.asarray(counts.sum(1)).ravel()
    target = counts[:, loc].toarray()
    other = library - target.sum(1)
    log_rate = np.log1p(1e4 * target / np.maximum(other[:, None], 1))
    results = {}
    for name, gs in sets.items():
        columns = [genes.index(g) for g in gs if g in genes]
        if len(columns) < 3:
            raise ValueError(f'Too few genes measured for {name}')
        results[name] = log_rate[:, columns].mean(1)
    return pd.DataFrame({**results, 'other_library': other, 'mt': 1 - library / np.maximum(total, 1)})


def aggregate(counts, units, chosen):
    code, names = pd.factorize(units[chosen], sort=True)
    idx = np.flatnonzero(chosen)
    assignment = sparse.csr_matrix((np.ones(len(idx)), (code, idx)),
                                   shape=(len(names), counts.shape[0]))
    return names, assignment @ counts, np.asarray(assignment.sum(1)).ravel()


def moran(values, xy):
    y = values - values.mean()
    neighbors = cKDTree(xy).query(xy, k=7)[1][:, 1:]
    return float(y @ y[neighbors].mean(1) / (y @ y))


def local(root, data, out, sets, human_sets):
    run = root / 'coast_runs/hvm'
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    ps = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    ps = ps.loc[ps.index.intersection(qc.obs_names)].copy()
    obs = qc.obs.loc[ps.index]
    xy = obs[['x_centroid', 'y_centroid']].to_numpy(float) * np.sqrt(
        obs.area_um2 / obs.polygon_area_px).to_numpy()[:, None]
    ps[['x_um', 'y_um']] = xy
    for s in HUMAN:
        k = ps['sample'].eq(s)
        ps.loc[k, 'depth'] = row._radial_boundary_depth(xy[k])
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['t'] = row._normalize_pt_axis(ps, 'pseudospace')
    ps = ps[ps['sample'].isin(HUMAN) & ps.t.between(.15, .90)].copy()
    obs = obs.loc[ps.index]
    bulk = scores(qc[ps.index].layers['counts'].tocsr(), qc.var_names, sets)
    bulk.index = ps.index
    cells_path = root / 'paper_figures/supplementary/human_cells'
    pt = ad.read_h5ad(cells_path / 'human_pt.h5ad', backed='r')
    pt_ids = pt.obs_names.copy()
    pt.file.close()
    cells = ad.read_h5ad(cells_path / 'human_cells.h5ad')
    units = cells.obs.unit.astype(str)
    chosen = units.isin(ps.index).to_numpy()
    is_pt = cells.obs_names.isin(pt_ids)
    counts = cells.layers['counts'].tocsr()
    marker_indices = cells.var_names.get_indexer(IDENTITY)
    if (marker_indices < 0).any():
        raise ValueError('Missing PT identity markers')
    strict = np.asarray((counts[:, marker_indices] > 0).sum(1)).ravel() >= 2
    # Check the same feature indices and actual nucleus containment in the current polygons.
    for s in HUMAN:
        k = chosen & cells.obs.section.eq(s).to_numpy()
        if not units[k].map(ps['sample']).eq(s).all():
            raise ValueError(f'{s}: cell section mismatch')
        feats = json.loads((data / f'{s}_v2.geojson').read_text())['features']
        ids = units[k].map(obs.feature_index).astype(int)
        polys = {i: shape(feats[i]['geometry']) for i in ids.unique()}
        centroids = np.array([(polys[i].centroid.x, polys[i].centroid.y) for i in ids.unique()])
        unit_ids = [f'{s}_unit_{i}' for i in ids.unique()]
        if not np.allclose(centroids, obs.loc[unit_ids, ['x_centroid', 'y_centroid']], atol=1, rtol=0):
            raise ValueError(f'{s}: polygon centroid mismatch')
        if not shapely.intersects_xy(ids.map(polys).to_numpy(),
                                    cells.obs.loc[k, 'nucleus_x_fullres_px'],
                                    cells.obs.loc[k, 'nucleus_y_fullres_px']).all():
            raise ValueError(f'{s}: nucleus outside mapped polygon')
    all_counts = units[chosen].value_counts()
    pt_counts = units[chosen & is_pt].value_counts()
    ps['other_fraction'] = 1 - pt_counts.reindex(ps.index, fill_value=0) / all_counts.reindex(ps.index)
    # Number of cells outside the curated PT clusters within 45 microns of the centroid.
    for s in HUMAN:
        k = ps['sample'].eq(s)
        sec_cells = cells.obs.section.eq(s).to_numpy()
        scale = np.sqrt(obs.loc[k, 'area_um2'] / obs.loc[k, 'polygon_area_px']).median()
        cell_xy = cells.obs[['nucleus_x_fullres_px', 'nucleus_y_fullres_px']].to_numpy(float) * scale
        centers = ps.loc[k, ['x_um', 'y_um']].to_numpy()
        ps.loc[k, 'neighbors_other'] = cKDTree(cell_xy[sec_cells & ~is_pt]).query_ball_point(
            centers, 45, return_length=True)
    rows = []
    for name, keep in [('all_cells', chosen), ('pt_cells', chosen & is_pt),
                       ('pt_marker_positive', chosen & is_pt & strict),
                       ('other_cells', chosen & ~is_pt)]:
        indices, matrix, n_cells = aggregate(counts, units, keep)
        values = scores(matrix, cells.var_names, human_sets)
        values.index = indices
        values['n_cells'] = n_cells
        values = values.loc[values.other_library >= 500]
        for s in HUMAN:
            ix = ps.index[ps['sample'].eq(s)].intersection(values.index)
            d, v, b = ps.loc[ix], values.loc[ix], bulk.loc[ix]
            pos = d[['x_um', 'y_um']].to_numpy()
            _, tiles = np.unique(np.floor(pos / 500).astype(int), axis=0, return_inverse=True)
            cov = np.column_stack([row._poly_design(d.t, 5), row._poly_design(d.depth),
                                   pd.get_dummies(d.segment_class, drop_first=True),
                                   np.log(obs.loc[ix, 'area_um2']), obs.loc[ix, 'bin_coverage'],
                                   np.log(v.other_library), v.mt, np.log1p(v.n_cells),
                                   d.other_fraction, np.log1p(d.neighbors_other)])
            tile_cov = np.column_stack([cov, pd.get_dummies(tiles, drop_first=True)])
            for seed in ('stress6', 'stress4'):
                y = np.column_stack([v.shared_up, v.aa_gng, b[seed]])
                local_r = _conditional_rho(v[seed].to_numpy(), y, cov)
                tile_r = _conditional_rho(v[seed].to_numpy(), y, tile_cov)
                bulk_cov = np.column_stack([cov, np.log(b.other_library), b.mt])
                bulk_r = _conditional_rho(b[seed].to_numpy(),
                                          b[['shared_up', 'aa_gng']].to_numpy(), bulk_cov)
                residual = row._residualize(v[[seed]].to_numpy(), cov).ravel()
                bulk_residual = row._residualize(b[[seed]].to_numpy(), bulk_cov).ravel()
                rows.append(dict(sample=s, pool=name, seed=seed, n_units=len(ix),
                                 n_cells=int(v.n_cells.sum()), n_tiles=int(tiles.max()+1),
                                 rho_up=local_r[0], rho_down=local_r[1], rho_bulk_seed=local_r[2],
                                 tile_rho_up=tile_r[0], tile_rho_down=tile_r[1],
                                 tile_rho_bulk_seed=tile_r[2], bulk_rho_up=bulk_r[0],
                                 bulk_rho_down=bulk_r[1], moran=moran(residual, pos),
                                 bulk_moran=moran(bulk_residual, pos)))
    pd.DataFrame(rows).to_csv(out / 'cell_associations.csv', index=False)


def lake(data, out, human_sets):
    a = ad.read_h5ad(data / 'external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad', backed='r')
    obs = a.obs
    mask = (obs.disease.eq('normal') & obs.region.eq('C') & obs['subclass.l2'].isin(row.PT_SEGS))
    obs = obs.loc[mask].copy()
    symbols = pd.Index(a.raw.var.feature_name.astype(str))
    raw = a.raw.X[np.flatnonzero(mask), :]
    a.file.close()
    # Keep unique symbols, preserving counts from the other genes in the library.
    unique = ~symbols.duplicated(keep=False)
    values = scores(raw[:, unique].tocsr(), symbols[unique], human_sets)
    values.index = obs.index
    obs = obs.join(values)
    obs = obs[obs.other_library > 0]
    results = []
    for donor, d in obs.groupby('donor_id', observed=True):
        if len(d) < 100:
            continue
        cov = np.column_stack([np.log(d.other_library), d.mt,
                               pd.get_dummies(d['subclass.l2'], drop_first=True)])
        for seed in ('stress6', 'stress4'):
            r = _conditional_rho(d[seed].to_numpy(), d[['shared_up', 'aa_gng']].to_numpy(), cov)
            results.append(dict(donor=donor, seed=seed, n_nuclei=len(d),
                                source_category='|'.join(sorted(d.disease_category.astype(str).unique())),
                                n_detected_seed=int(d[seed].gt(0).sum()), rho_up=r[0], rho_down=r[1]))
    pd.DataFrame(results).to_csv(out / 'lake_associations.csv', index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', row.REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO / 'results')))
    p.add_argument('--mode', choices=['local', 'lake', 'both'], default='both')
    args = p.parse_args()
    out = args.results_root / 'paper_figures/fig5/parallel_explore/final_human_epithelial_audit'
    out.mkdir(parents=True, exist_ok=True)
    sets = gene_sets(args.results_root)
    orth = pd.read_csv(args.results_root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    orth = orth[~orth.mouse_symbol.duplicated(keep=False) & ~orth.human_symbol.duplicated(keep=False)]
    mapping = orth.set_index('mouse_symbol').human_symbol
    sets = {name: [g for g in gs if g in mapping] for name, gs in sets.items()}
    human_sets = {name: [mapping[g] for g in gs if g in mapping] for name, gs in sets.items()}
    (out / 'gene_sets.json').write_text(json.dumps({'mouse': sets, 'human': human_sets}, indent=2) + '\n')
    if args.mode in ('local', 'both'):
        local(args.results_root, args.data_root, out, sets, human_sets)
    if args.mode in ('lake', 'both'):
        lake(args.data_root, out, human_sets)


if __name__ == '__main__':
    main()
