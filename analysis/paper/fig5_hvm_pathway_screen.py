"""Exploratory curated pathway score interactions in the common S2 interior.

Uses equal contributions of within-section standardized log1p nuclear-CP10k
member measurements. Scores are descriptive. Pathway discovery is conditional
on the fitted axes; candidates outside the earlier 73 targets require refit.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from fig5_aki_last_row import _poly_design, _radial_boundary_depth
from fig5_aki_sensitivity import _conditional_rho, _cv_gain
from fig5_hvm_inositol_audit import REPO, SAMPLES, SECTIONS, shared_pt_positions, same_s2_mask


def run(root, blind_file, out):
    run = root/'coast_runs/hvm'
    p = shared_pt_positions(root, blind_file)
    p = p[same_s2_mask(p)]
    a = ad.read_h5ad(run/'02_qc/units_qc.h5ad')
    depth = pd.Series(index=a.obs_names,dtype=float)
    for s in SAMPLES:
        d = a.obs[a.obs['sample'] == s]
        depth.loc[d.index] = _radial_boundary_depth(d[['x_centroid','y_centroid']].to_numpy(float))
    a = a[p.index]
    if not np.array_equal(a.obs['sample'].astype(str), p['sample'].astype(str)):
        raise ValueError('QC rows do not match')
    counts = a.layers['counts'].tocsr()
    mt = a.var_names.str.lower().str.startswith('mt-')
    lib = np.asarray(counts[:,~mt].sum(1)).ravel()
    mito = 1-lib/np.asarray(counts.sum(1)).ravel()
    eligible = ~mt
    for s in SAMPLES:
        k = p['sample'].eq(s).to_numpy()
        eligible &= np.asarray((counts[k] > 0).mean(0)).ravel() >= .10
    genes = a.var_names[eligible]
    members = json.loads((root/'paper_figures/gene_sets.json').read_text())
    eligible_sets = {k: sorted(set(v).intersection(genes)) for k,v in members.items()}
    eligible_sets = {k:v for k,v in eligible_sets.items() if 5 <= len(v) <= 100 and len(v) >= .25*len(members[k])}
    names = list(eligible_sets)
    cols = np.concatenate([genes.get_indexer(v) for v in eligible_sets.values()])
    rows = np.repeat(np.arange(len(names)), [len(eligible_sets[k]) for k in names])
    weights = np.concatenate([np.full(len(v),1/len(v)) for v in eligible_sets.values()])
    membership = sparse.csr_matrix((weights,(rows,cols)),shape=(len(names),len(genes)))
    values = np.log1p(1e4*counts[:,eligible].toarray()/lib[:,None])
    cov_basic = np.column_stack([np.log1p(lib),mito,np.log(a.obs.area_um2),a.obs.bin_coverage])
    xy = np.floor(a.obs[['x_centroid','y_centroid']].to_numpy(float)/1000).astype(int)
    tab = pd.DataFrame({'pathway':names,'n_genes':[len(eligible_sets[k]) for k in names],'members':[';'.join(eligible_sets[k]) for k in names]}).set_index('pathway')
    for sample in SAMPLES:
        k = p['sample'].eq(sample).to_numpy()
        y = values[k]
        z = (y-y.mean(0))/np.maximum(y.std(0),1e-8)
        scores = np.asarray(membership @ z.T).T
        cov = np.column_stack([cov_basic[k],_poly_design(depth.loc[p.index[k]].to_numpy())])
        _,tiles = np.unique(xy[k],axis=0,return_inverse=True)
        for axis in ('reference','withheld'):
            t = p.loc[k,axis].to_numpy()
            tab[f'{axis}_rho_{sample}'] = _conditional_rho(t,scores,cov)
            tab[f'{axis}_gain_{sample}'] = _cv_gain(t,scores,cov,tiles)
    rm = tab[[f'{a}_rho_{s}' for a in ('reference','withheld') for s in SECTIONS['mouse']]].to_numpy()
    rh = tab[[f'{a}_rho_{s}' for a in ('reference','withheld') for s in SECTIONS['human']]].to_numpy()
    tab['opposing_rho'] = np.maximum(0,np.maximum(np.minimum(rm.min(1),-rh.max(1)),np.minimum(-rm.max(1),rh.min(1))))
    tab['min_gain'] = tab[[f'{a}_gain_{s}' for a in ('reference','withheld') for s in SAMPLES]].min(axis=1)
    tab = tab.sort_values('opposing_rho',ascending=False)
    tab.to_csv(out/'s2_pathway_scores.csv')
    chosen = tab[(tab.opposing_rho>=.10)&(tab.min_gain>0)]
    print('genes',len(genes),'sets',len(tab),'positive replicated gradients',len(chosen));print(tab.head(16)[['n_genes','opposing_rho','min_gain']].round(3).to_string())
    (out/'s2_pathway_summary.json').write_text(json.dumps({'n_eligible_genes':len(genes),'n_pathways':len(tab),'n_opposing_rho_0.10_positive_gain':len(chosen),'unit_support':p.groupby('sample').size().to_dict()},indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',REPO/'results')))
    parser.add_argument('--blind-file',type=Path)
    args = parser.parse_args()
    out = args.results_root/'paper_figures/fig5/hvm_alternatives'
    out.mkdir(parents=True,exist_ok=True)
    run(args.results_root,args.blind_file or args.results_root/'paper_figures/fig5/inositol_candidate/target_withheld_current.parquet',out)


if __name__ == '__main__':
    main()
