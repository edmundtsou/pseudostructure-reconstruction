"""Targeted sensitivity for round-7 AKI metabolic and regulatory signatures.

Use the identical concordant central-S2 tubules from the audited final row.
Regulon scores summarize signed target RNA; they do not measure TF activity directly.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import fig5_aki_last_row as row
from fig5_aki_sensitivity import _conditional_rho, _cv_gain, input_fingerprints


MODULES = {
    'FAO': ['Cpt1a', 'Cpt2', 'Acadl', 'Acadm', 'Acadvl', 'Hadha', 'Hadhb',
            'Acox1', 'Ehhadh'],
    'Gluconeogenesis': ['Pck1', 'Pcx', 'Fbp1', 'Aldob', 'G6pc'],
    'Glycolysis': ['Hk1', 'Pfkl', 'Pfkp', 'Pkm', 'Ldha', 'Ldhb', 'Slc2a1',
                   'Pdk4', 'Pdk1', 'Eno1'],
    'Nuclear_OXPHOS': ['Ndufs1', 'Ndufv1', 'Sdha', 'Sdhb', 'Uqcrc1', 'Uqcrc2',
                       'Cox4i1', 'Cox5a', 'Atp5a1', 'Atp5b'],
    'TCA': ['Cs', 'Aco2', 'Idh2', 'Ogdh', 'Suclg1', 'Suclg2', 'Fh1', 'Mdh2'],
    'Fibrinogen': row.FIB_GENES,
    'KIM1/dediff': row.INJ_GENES,
    'Proliferation': ['Mki67', 'Top2a', 'Pcna'],
}
REGULATORS = ['E2F1', 'NFKB2', 'REL', 'RELA', 'PPARA', 'RXRA', 'HNF4A']


def regulons(data, root):
    tables = data / 'external/regulator_networks'
    orth = pd.read_csv(root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    orth = orth[~orth.human_symbol.duplicated(keep=False) & ~orth.mouse_symbol.duplicated(keep=False)]
    h2m = orth.set_index('human_symbol').mouse_symbol
    ct = pd.read_csv(tables / 'collectri_human.tsv', sep='\t')
    ct = ct[ct.source_genesymbol.isin(REGULATORS)]
    ct['gene'] = ct.target_genesymbol.map(h2m)
    ct['weight'] = ct.consensus_stimulation.astype(int) - ct.consensus_inhibition.astype(int)
    ct = ct.dropna(subset=['gene']).groupby(['source_genesymbol', 'gene']).weight.mean()
    result = {}
    for tf in REGULATORS:
        edges = ct.loc[tf]
        result[tf] = edges[edges.ne(0)]
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', row.REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', row.REPO / 'results')))
    args = p.parse_args()
    root = args.results_root
    run = root / 'coast_runs/aki'
    validation = root / 'paper_figures/fig5_aki/last_row/validation'
    matched = json.loads((validation / 'matched_summary.json').read_text())
    if matched['inputs'] != input_fingerprints(root, validation):
        raise ValueError('Refresh the audited validation fit')
    withdrawn = set(json.loads((validation / 'injury_blind_current.json').read_text())['genes'])
    ps = pd.read_parquet(run / '04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['reference'] = row._normalize_pt_axis(ps, 'pseudospace')
    b = pd.read_parquet(validation / 'injury_blind_current.parquet').rename(
        columns={'t': 'raw_blind', 'segment_class': 'blind_label'})
    ps = ps.join(b[['raw_blind', 'blind_label']], how='inner')
    ps['withheld'] = row._normalize_pt_axis(ps, 'raw_blind')
    qc = ad.read_h5ad(run / '02_qc/units_qc.h5ad')
    qc = qc[ps.index].copy()
    if not (qc.obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('Unaligned samples')
    counts = qc.layers['counts']
    library = np.asarray(counts.sum(1)).ravel()
    mt = qc.var_names.str.lower().str.startswith('mt-')
    ps['mt'] = np.asarray(counts[:, mt].sum(1)).ravel() / library
    ps['log_lib'] = np.log1p(library)
    obs = qc.obs
    xy = obs[['x_centroid', 'y_centroid']].to_numpy(float) * np.sqrt(
        obs.area_um2 / obs.polygon_area_px).to_numpy()[:, None]
    ps[['x_um', 'y_um']] = xy
    for s in row.ALL_SEC:
        k = ps['sample'].eq(s)
        ps.loc[k, 'depth'] = row._radial_boundary_depth(xy[k])
    lo, hi = matched['interior_reference_range']
    core = ps.segment_class.eq('PT-S2') & ps.blind_label.eq('PT-S2') & ps.reference.between(lo, hi)
    ps = ps.loc[core].copy()
    qc = qc[ps.index]
    weights = {k: pd.Series(1., index=v) for k, v in MODULES.items()}
    hallmark = json.loads((args.data_root / 'mouse_vs_human/pathway_gene_sets/MSigDB_Hallmark_2020.json').read_text())
    e2f = next(gs for name, gs in hallmark.items() if 'E2F TARGET' in name.upper().replace('_', ' '))
    # Match human hallmark symbols through the same explicit ortholog map.
    orth = pd.read_csv(root / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    weights['E2F_targets'] = pd.Series(1., index=orth.loc[orth.human_symbol.isin(e2f), 'mouse_symbol'].unique())
    weights.update(regulons(args.data_root, root))
    genes = sorted(set(g for w in weights.values() for g in w.index) & set(qc.var_names))
    expression = pd.DataFrame(qc[:, genes].layers['lognorm'].toarray(), index=ps.index, columns=genes)
    standardized = (expression - expression.mean()) / expression.std().replace(0, np.nan)
    scores = {}
    membership = []
    for name, w in weights.items():
        available = w.index.intersection(genes)
        for scope, gs in [('all_measured', available), ('withdrawn_only', available.intersection(withdrawn))]:
            if len(gs) < (10 if name in REGULATORS else 3):
                continue
            expr = standardized if name in REGULATORS else expression
            usable = gs[expr[gs].notna().all()]
            if len(usable) < (10 if name in REGULATORS else 3):
                continue
            scores[(name, scope)] = (expr[usable] * w[usable]).sum(1) / w[usable].abs().sum()
            membership.append(dict(programme=name, scope=scope, n_genes=len(usable),
                                   n_withdrawn=int(usable.isin(withdrawn).sum()),
                                   genes=';'.join(usable)))
    values = pd.DataFrame(scores, index=ps.index)
    results = []
    for sec in row.ALL_SEC:
        d = ps[ps['sample'].eq(sec)]
        y = values.loc[d.index].to_numpy()
        o = qc.obs.loc[d.index]
        cov = np.column_stack([d.log_lib, d.mt, row._poly_design(d.depth), np.log(o.area_um2), o.bin_coverage])
        _, tiles = np.unique(np.floor(d[['x_um', 'y_um']].to_numpy()/500).astype(int), axis=0, return_inverse=True)
        tile_cov = np.column_stack([cov, pd.get_dummies(tiles, drop_first=True)])
        for axis in ('reference', 'withheld'):
            t = d[axis].to_numpy()
            rho = _conditional_rho(t, y, cov)
            tr = _conditional_rho(t, y, tile_cov)
            gain = _cv_gain(t, y, cov, tiles)
            for (name, scope), r, v, cv in zip(values.columns, rho, tr, gain):
                results.append(dict(sample=sec, axis=axis, programme=name, scope=scope,
                                    n=len(d), n_tiles=int(tiles.max()+1), rho=r,
                                    tile_rho=v, heldout_sse_gain=cv))
    out = root / 'paper_figures/fig5/parallel_explore/final_aki_regulatory_audit'
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(out / 'programme_gradients.csv', index=False)
    pd.DataFrame(membership).to_csv(out / 'programme_membership.csv', index=False)


if __name__ == '__main__':
    main()
