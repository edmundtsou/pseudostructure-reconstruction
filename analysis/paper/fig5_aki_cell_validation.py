"""PT-assigned-cell validation of continuous AKI findings and local neighborhoods.

The cell segmentation and annotation use the same tissue assay. Aggregate raw
counts only from annotated PT cells whose nuclei lie in current v4fix tubules;
compare with the tubule-level reconstruction. This tests cellular composition
and position-dependent neighborhoods, without adding biological replicates.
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
from shapely.geometry import shape

import fig5_aki_last_row as row
from fig5_aki_sensitivity import _conditional_rho, _cv_gain, input_fingerprints
from fig5_aki_alternative_ideas import window_rates, ratio_screen, write_window_screen


NEIGHBORS = ['n_neutrophil', 'n_fibroblast', 'n_capillary', 'n_smc', 'n_distal', 'n_all']
CELL_PROGRAMS = {'Fibrinogen': row.FIB_GENES, 'KIM1/dediff': row.INJ_GENES,
                 'Proliferation': ['Mki67','Top2a','Pcna'], 'Inflammatory/secretory': row.INFL_GENES}


def cell_counts(cells, sample, checkpoint, data_root, genes):
    """Align targeted raw counts to the PT cells and aggregate by tubule."""
    name = sample.replace('Ctrl', 'Ctrl_').replace('IR', 'IR_')
    a = ad.read_h5ad(checkpoint / f'{name}_filtered.h5ad')
    ids = cells.cell_uid.str.rsplit('-', n=1).str[0]
    idx = a.obs_names.get_indexer(ids)
    if (idx < 0).any() or not ids.is_unique:
        raise ValueError(f'{sample}: unresolved or duplicate PT cell IDs')
    polys = json.loads((data_root/'segmentations/v4fix'/f'{sample}_v4fix.geojson').read_text())['features']
    masks = {i: shape(polys[int(i)]['geometry']) for i in cells.feature_index.unique()}
    if not shapely.intersects_xy(cells.feature_index.map(masks).to_numpy(),
                                 cells.nucleus_x_fullres_px, cells.nucleus_y_fullres_px).all():
        raise ValueError(f'{sample}: mapped PT nucleus outside current v4fix polygon')
    raw = a.layers['counts'][idx].tocsr()
    library = np.asarray(raw.sum(1)).ravel()
    if not np.allclose(np.log(library), cells.loglib):
        raise ValueError(f'{sample}: cell library mismatch')
    nuclear = ~a.var_names.str.match(r'^(?:mt-|MT-)')
    loc = a.var_names.get_indexer(genes)
    if (loc < 0).any():
        raise ValueError(f'{sample}: missing genes {np.asarray(genes)[loc < 0]}')
    y = pd.DataFrame(raw[:,loc].toarray(), columns=genes)
    y['lib'] = library
    y['lib_nuclear'] = np.asarray(raw[:, nuclear].sum(1)).ravel()
    detection = pd.DataFrame({
        'fib_any': (y[row.FIB_GENES] > 0).any(axis=1),
        'fib_two_chains': (y[row.FIB_GENES] > 0).sum(axis=1) >= 2,
        'Havcr1_detected': y.Havcr1 > 0,
        'Krt8_or_Krt20': (y[['Krt8','Krt20']] > 0).any(axis=1),
        'cycling_detected': (y[['Mki67','Top2a']] > 0).any(axis=1),
    }).astype(float)
    detection['fib_and_Havcr1'] = detection.fib_any * detection.Havcr1_detected
    unit = cells.unit.to_numpy()
    aggregate = y.groupby(unit).sum()
    fractions = detection.groupby(unit).mean()
    cells_per_unit = cells.groupby('unit').size().rename('n_pt_cells')
    neighbors = cells.groupby('unit')[NEIGHBORS+['loglib']].mean()
    return aggregate.join(fractions).join(cells_per_unit).join(neighbors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO/'results')))
    parser.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', row.REPO/'data')))
    args = parser.parse_args()
    root, data = args.results_root, args.data_root
    run = root/'coast_runs/aki'
    validation = root/'paper_figures/fig5_aki/last_row/validation'
    alternatives = root/'paper_figures/fig5_aki/alternative_ideas'
    out = alternatives/'cell_validation'
    out.mkdir(parents=True, exist_ok=True)
    if json.loads((validation/'matched_summary.json').read_text())['inputs'] != input_fingerprints(root, validation):
        raise ValueError('Refresh the target-withheld coordinate first')
    metadata = json.loads((validation/'injury_blind_current.json').read_text())
    ps = pd.read_parquet(run/'04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['reference'] = row._normalize_pt_axis(ps, 'pseudospace')
    blind = pd.read_parquet(validation/'injury_blind_current.parquet')
    ps = ps.join(blind[['segment_class', 't']].rename(columns={'segment_class':'blind_label','t':'raw_blind'}))
    shared = ps.raw_blind.notna()
    ps.loc[shared, 'withheld'] = row._normalize_pt_axis(ps.loc[shared], 'raw_blind')
    qc = ad.read_h5ad(run/'02_qc/units_qc.h5ad', backed='r')
    obs = qc.obs.loc[ps.index].copy()
    qc.file.close()
    if not (obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('QC section mismatch')
    # Candidate ratios were discovered at the tubule level before this assay slice.
    # Validate only pairs whose members were both explicitly withdrawn from integration.
    ref = pd.read_csv(alternatives/'matched_s2_family_ratios_t.csv').set_index('name')
    withheld = pd.read_csv(alternatives/'matched_s2_family_ratios_withheld.csv').set_index('name')
    candidates = ref.index[ref.interaction & withheld.interaction & ref.interaction_direction.eq(withheld.interaction_direction)]
    ratio_pairs = pd.DataFrame([v.split('/') for v in candidates], columns=['early','late'])
    ratio_pairs = ratio_pairs[ratio_pairs.early.isin(metadata['genes']) & ratio_pairs.late.isin(metadata['genes'])]
    # Also track the original pre-defined SLC6 handoff as a sensitivity lead.
    ratio_pairs = pd.concat([ratio_pairs, pd.DataFrame([['Slc6a13','Slc6a19']], columns=['early','late'])]).drop_duplicates()
    genes = sorted(set(g for gs in CELL_PROGRAMS.values() for g in gs) | set(ratio_pairs.early) | set(ratio_pairs.late) | {'Agt','Cyp24a1','Igfbp7','Spink1','Hmox1','Slc48a1'})
    cells = pd.read_parquet(root/'paper_figures/supplementary/niche/cells.parquet')
    cells = cells[cells.unit.isin(ps.index) & cells.cell_type.str.startswith('PT_') & cells.in_tubule].copy()
    observed_cells = cells.unit.map(obs.feature_index)
    if not (observed_cells.to_numpy() == cells.feature_index.to_numpy()).all():
        raise ValueError('Unit-to-nucleus feature indices do not match the current QC object')
    if not (cells.unit.map(ps['sample']).astype(str) == cells['sample'].astype(str)).all():
        raise ValueError('Unit-to-nucleus section mismatch')
    checkpoint = data/'bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints'
    aggregates = []
    for s in row.ALL_SEC:
        aggregates.append(cell_counts(cells[cells['sample'].eq(s)].reset_index(drop=True), s, checkpoint, data, genes))
    agg = pd.concat(aggregates)
    agg = agg[agg.lib >= 500]
    ps = ps.join(agg, how='inner')
    obs = obs.loc[ps.index]
    xy = obs[['x_centroid','y_centroid']].to_numpy(float)*np.sqrt(obs.area_um2/obs.polygon_area_px).to_numpy()[:,None]
    ps['depth'] = np.nan
    for s in row.ALL_SEC:
        m = ps['sample'].eq(s).to_numpy()
        ps.loc[m,'depth'] = row._radial_boundary_depth(xy[m])
    logexpr = np.log1p(ps[genes].div(ps.lib, axis=0)*1e4)
    for name, gs in CELL_PROGRAMS.items():
        ps[name] = logexpr[gs].mean(axis=1)
    targets = list(CELL_PROGRAMS) + ['fib_any','fib_two_chains','Havcr1_detected','Krt8_or_Krt20','cycling_detected','fib_and_Havcr1']
    # Neighbor abundance outcomes are analyzed with total neighbors as a covariate.
    neighborhoods = NEIGHBORS[:-1]
    rows = []
    lo,hi = ps.loc[ps.segment_class.eq('PT-S2') & ps['sample'].isin(row.CTRL), 'reference'].quantile([.1,.9])
    for s in row.ALL_SEC:
        for subset in ('all_s2','agree_core'):
            m = (ps.segment_class.eq('PT-S2') & ps['sample'].eq(s)).to_numpy()
            if subset == 'agree_core':
                m &= (ps.blind_label.eq('PT-S2') & ps.reference.between(lo,hi)).to_numpy()
            for axis in ('reference','withheld'):
                k = m & ps[axis].notna().to_numpy()
                d = ps.loc[k]
                t = d[axis].to_numpy()
                cov = np.column_stack([np.log(d.lib), row._poly_design(d.depth.to_numpy()), np.log(obs.loc[d.index,'area_um2']),
                                       obs.loc[d.index,'bin_coverage'], np.log1p(d.n_pt_cells), np.log1p(d.n_all)])
                _,tiles = np.unique(np.floor(xy[k]/500).astype(int),axis=0,return_inverse=True)
                for kind, names in [('cell_target',targets),('neighborhood',neighborhoods)]:
                    local = np.column_stack([cov, np.log1p(d[neighborhoods].to_numpy())]) if kind == 'cell_target' else cov
                    tile_cov = np.column_stack([local,pd.get_dummies(tiles,drop_first=True).to_numpy(float)])
                    y = d[names].to_numpy(float)
                    rho = _conditional_rho(t,y,local)
                    tr = _conditional_rho(t,y,tile_cov)
                    gain = _cv_gain(t,y,local,tiles)
                    rows.extend({'sample':s,'subset':subset,'axis':axis,'target':g,'kind':kind,'n':int(k.sum()),
                                 'mean':np.mean(y[:,j]),'rho':r,'tile_rho':v,'heldout_gain':cv}
                                for j,(g,r,v,cv) in enumerate(zip(names,rho,tr,gain)))
    pd.DataFrame(rows).to_csv(out/'cell_and_neighborhood_gradients.csv',index=False)
    # Pooled PT-cell counts within each matched S2 window: assess ratio effects and
    # per-cell detection fraction shifts using the same window definitions as the bulk screen.
    subset = ps[ps.blind_label.eq(ps.segment_class)].copy()
    from scipy.sparse import csr_matrix
    summary = {'n_annotated_pt_cells': {s:int(ps.loc[ps['sample'].eq(s),'n_pt_cells'].sum()) for s in row.ALL_SEC},
               'n_tubules': ps.groupby('sample').size().to_dict(), 'interior_range':[lo,hi], 'ratios':{}, 'gene_windows':{}}
    for axis in ('reference','withheld'):
        subset['t'] = subset[axis]
        r,b,bounds,support,det = window_rates(csr_matrix(subset[genes].to_numpy()), subset.lib_nuclear.to_numpy(), subset, 'PT-S2')
        summary['ratios'][axis] = ratio_screen(r,b,pd.Index(genes),ratio_pairs,det,out/f'cell_ratios_{axis}.csv')
        summary['gene_windows'][axis] = write_window_screen(r,b,genes,out/f'cell_gene_windows_{axis}.csv',eligible=det>=.05)
        rows=[]
        for s in row.ALL_SEC:
            d=subset[subset['sample'].eq(s) & subset.segment_class.eq('PT-S2')]
            for window, wlo,whi in [('early',bounds[0],bounds[2]),('late',bounds[3],bounds[5])]:
                k=d.t.between(wlo,whi,inclusive='left')
                for target in ['fib_any','fib_two_chains','Havcr1_detected','fib_and_Havcr1','Krt8_or_Krt20','cycling_detected']:
                    rows.append({'sample':s,'window':window,'target':target,'n_tubules':int(k.sum()),
                                 'mean_tubule_cell_fraction':float(d.loc[k,target].mean())})
        pd.DataFrame(rows).to_csv(out/f'cell_detection_windows_{axis}.csv',index=False)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
