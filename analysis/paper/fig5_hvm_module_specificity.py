"""Context for a post-hoc four-gene programme among same-direction reversals.

Enumerate all four-member subsets of the 28 mouse-down/human-up genes from
Fig. 5. Rank by the weakest signed S2-interior adjusted correlation across
both coordinate fits and four sections. This is a descriptive selection
context, not a calibrated pathway significance test.
"""
from __future__ import annotations

import argparse
from itertools import combinations
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from fig5_aki_last_row import _poly_design, _radial_boundary_depth, _rank_matrix, _residualize
from fig5_aki_sensitivity import _cv_gain
from fig5_hvm_inositol_audit import MODULE, REPO, SAMPLES, shared_pt_positions, same_s2_mask


def run(root, out):
    run = root/'coast_runs/hvm'
    rev = pd.read_csv(out.parent/'reversals_row/reversed_genes_summary.csv',index_col=0)
    genes = rev.index[rev.mouse_slope<0].tolist()
    p = shared_pt_positions(root, out/'target_withheld_current.parquet')
    p = p[same_s2_mask(p)]
    qc = ad.read_h5ad(run/'02_qc/units_qc.h5ad')
    depth = pd.Series(index=qc.obs_names,dtype=float)
    for s in SAMPLES:
        d = qc.obs[qc.obs['sample'] == s]
        depth.loc[d.index] = _radial_boundary_depth(d[['x_centroid','y_centroid']].to_numpy(float))
    qc = qc[p.index]
    counts = qc.layers['counts'].tocsr()
    mt = qc.var_names.str.lower().str.startswith('mt-')
    lib = np.asarray(counts[:,~mt].sum(1)).ravel()
    mito = 1-lib/np.asarray(counts.sum(1)).ravel()
    y = counts[:,qc.var_names.get_indexer(genes)].toarray()
    x = np.log1p(1e4*y/lib[:,None])
    cov_basic = np.column_stack([np.log1p(lib),mito,np.log(qc.obs.area_um2),qc.obs.bin_coverage])
    tile_xy = np.floor(qc.obs[['x_centroid','y_centroid']].to_numpy(float)/1000).astype(int)
    groups = np.array(list(combinations(range(len(genes)),4)))
    ids = [';'.join(sorted(genes[i] for i in g)) for g in groups]
    tab = pd.DataFrame(index=pd.Index(ids,name='genes'))
    for sample in SAMPLES:
        k = p['sample'].eq(sample).to_numpy()
        cov = np.column_stack([cov_basic[k],_poly_design(depth.loc[p.index[k]].to_numpy())])
        _,tiles = np.unique(tile_xy[k],axis=0,return_inverse=True)
        residual = _residualize(x[k],cov)
        # Batch groups to bound memory. Residualizing genes then averaging is
        # algebraically equivalent to residualizing each programme separately.
        all_rho = {axis: [] for axis in ('reference','withheld')}
        all_gain = {axis: [] for axis in all_rho}
        for i in range(0,len(groups),512):
            g = groups[i:i+512]
            z = _rank_matrix(residual[:,g].mean(2))
            score = x[k][:,g].mean(2)
            for axis in all_rho:
                t = p.loc[k,axis].to_numpy()
                t_rank = _rank_matrix(_residualize(t[:,None],cov)).ravel()
                all_rho[axis].append(t_rank @ z)
                all_gain[axis].append(_cv_gain(t,score,cov,tiles))
        for axis in all_rho:
            tab[f'{axis}_rho_{sample}'] = np.concatenate(all_rho[axis])
            tab[f'{axis}_gain_{sample}'] = np.concatenate(all_gain[axis])
    signed = tab[[f'{axis}_rho_{s}' for axis in ('reference','withheld') for s in SAMPLES]].to_numpy()*np.tile([-1,-1,1,1],2)
    tab['weakest_signed_rho'] = signed.min(1)
    tab['min_gain'] = tab[[f'{axis}_gain_{s}' for axis in ('reference','withheld') for s in SAMPLES]].min(axis=1)
    tab = tab.sort_values('weakest_signed_rho',ascending=False)
    tab.to_csv(out/'same_direction_four_gene_groups.csv')
    candidate = ';'.join(sorted(MODULE))
    own = tab.loc[candidate]
    summary = {'n_groups':len(tab),'candidate_rank':int(tab.index.get_loc(candidate))+1,
               'candidate_rho':float(own.weakest_signed_rho),'candidate_min_gain':float(own.min_gain),
               'n_positive_all':int((tab.weakest_signed_rho>0).sum()),
               'n_positive_gain_all':int(((tab.weakest_signed_rho>0)&(tab.min_gain>0)).sum())}
    (out/'same_direction_four_gene_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary); print(tab.head(12)[['weakest_signed_rho','min_gain']].round(3).to_string())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',REPO/'results')))
    args = p.parse_args()
    run(args.results_root,args.results_root/'paper_figures/fig5/inositol_candidate')


if __name__ == '__main__':
    main()
