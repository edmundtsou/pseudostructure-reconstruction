"""Test the S2 programme on external expression-based position proxies.

Learn an early-versus-late label classifier on S1/S3 nuclei from other donors,
excluding all 73 withheld genes. Apply its continuous score to held-out S2
nuclei. This is an independent-assay marker proxy, not measured tubule position.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

from fig5_aki_sensitivity import _conditional_rho
from fig5_hvm_inositol_audit import MODULE, REPO, PT


def lake(data_root, root, out):
    a = ad.read_h5ad(data_root/'external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad',backed='r')
    obs = a.obs
    mask = (obs.disease.eq('normal') & obs.region.eq('C') & obs['subclass.l2'].isin(PT)).to_numpy()
    obs = obs[mask].copy()
    raw = a.raw.X[np.flatnonzero(mask),:]
    symbols = pd.Index(a.raw.var.feature_name.astype(str))
    a.file.close()
    mito = symbols.str.startswith('MT-')
    library = np.asarray(raw[:,~mito].sum(1)).ravel()
    mito_share = 1-library/np.asarray(raw.sum(1)).ravel()
    orthologs = pd.read_csv(root/'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv').set_index('mouse_symbol')
    withheld = json.loads((out/'target_withheld_current.json').read_text())['genes']
    allowed = orthologs.loc[~orthologs.index.isin(withheld),'human_symbol']
    eligible = symbols.isin(allowed) & ~mito & ~symbols.duplicated(keep=False)
    X = raw[:,eligible].astype(float).multiply(1e4/library[:,None]).tocsr()
    X.data = np.log1p(X.data)
    target_genes = orthologs.loc[MODULE,'human_symbol']
    target_columns = [np.flatnonzero(symbols == g) for g in target_genes]
    if any(len(c) != 1 for c in target_columns):
        raise ValueError('Missing or ambiguous target gene symbols')
    target_counts = raw[:,np.concatenate(target_columns)].toarray()
    obs['source_category'] = obs.disease_category.astype(str)
    results = evaluate(X, target_counts, library, mito_share, obs)
    results.to_csv(out/'lake_external_position.csv',index=False)
    print('Lake human', results.round(3).to_string(index=False), sep='\n')


def evaluate(X, target_counts, library, mito_share, obs):
    target_score = np.log1p(1e4*target_counts/library[:,None]).mean(1)
    donor = obs.donor_id.astype(str).to_numpy()
    label = obs['subclass.l2'].astype(str).to_numpy()
    donors = []
    for key in np.unique(donor):
        k = donor == key
        if min((k&(label=='PT-S1')).sum(),(k&(label=='PT-S3')).sum()) >= 30:
            donors.append(key)
    results=[]
    for key in donors:
        test = donor == key
        s2 = test & (label=='PT-S2')
        if s2.sum() < 50:
            continue
        train_donors = [d for d in donors if d != key]
        # Select markers on other donors, equal-weighting donor-specific contrasts.
        diffs = []
        for d in train_donors:
            own = donor == d
            diff = np.asarray(X[own&(label=='PT-S3')].mean(0)-X[own&(label=='PT-S1')].mean(0)).ravel()
            diffs.append(diff)
        diffs = np.stack(diffs)
        consistent = (np.sign(diffs)==np.sign(diffs.mean(0))).mean(0)>=.75
        order = np.argsort(np.where(consistent,diffs.mean(0),0))
        features = np.r_[order[:50],order[-50:]]
        train = np.isin(donor,train_donors)&np.isin(label,['PT-S1','PT-S3'])
        target = (label[train]=='PT-S3').astype(int)
        weights = np.zeros(train.sum())
        for d in train_donors:
            for seg in ['PT-S1','PT-S3']:
                k = (donor[train]==d)&(label[train]==seg)
                weights[k]=1/k.sum()
        weights *= len(weights)/weights.sum()
        scaler = StandardScaler()
        train_X = scaler.fit_transform(X[train][:,features].toarray(),sample_weight=weights)
        model = LogisticRegression(C=.2,max_iter=500).fit(train_X,target,sample_weight=weights)
        held = test & np.isin(label,['PT-S1','PT-S3'])
        score = model.decision_function(scaler.transform(X[test][:,features].toarray()))
        test_label = label[test]
        held_mask = np.isin(test_label,['PT-S1','PT-S3'])
        auc = roc_auc_score(test_label[held_mask]=='PT-S3',score[held_mask])
        position = score[test_label=='PT-S2']
        nuisance = np.column_stack([np.log1p(library[s2]),mito_share[s2]])
        rho = _conditional_rho(position,target_score[s2,None],nuisance)[0]
        order = np.argsort(position)
        s2_indices = np.flatnonzero(s2)
        n = len(order)//3
        early,late = s2_indices[order[:n]],s2_indices[order[-n:]]
        rates = lambda k: np.log2(1e6*target_counts[k].sum(0)/library[k].sum()+.5)
        deltas = rates(late)-rates(early)
        results.append({'donor':key,'source_category':'|'.join(sorted(obs.loc[test,'source_category'].astype(str).unique())),
                        'n_s2':int(s2.sum()),'heldout_s1_s3_auc':auc,'rho':rho,'module_late_minus_early':deltas.mean(),
                        **{g:v for g,v in zip(MODULE,deltas)}})
    return pd.DataFrame(results)


def mouse(data_root, root, out):
    a = ad.read_h5ad(data_root/'external/census_pt_cells/mouse_pt_cells.h5ad')
    a = a[a.obs.development_stage.eq('3-6 month-old mature stage')]
    obs = a.obs.copy()
    obs['subclass.l2'] = obs.cell_type.astype(str).str.extract(r'segment (\d)$')[0].map({'1':'PT-S1','2':'PT-S2','3':'PT-S3'})
    obs['source_category'] = obs.sex.astype(str)
    raw = a.X.tocsr()
    mt = a.var_names.str.lower().str.startswith('mt-')
    library = np.asarray(raw[:,~mt].sum(1)).ravel()
    mito_share = 1-library/np.asarray(raw.sum(1)).ravel()
    ortho = pd.read_csv(root/'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv')
    withheld = json.loads((out/'target_withheld_current.json').read_text())['genes']
    eligible = a.var_names.isin(ortho.mouse_symbol) & ~a.var_names.isin(withheld) & ~mt
    X = raw[:,eligible].astype(float).multiply(1e4/library[:,None]).tocsr()
    X.data = np.log1p(X.data)
    target_counts = raw[:,a.var_names.get_indexer(MODULE)].toarray()
    tab = evaluate(X,target_counts,library,mito_share,obs)
    tab.to_csv(out/'census_mouse_external_position.csv',index=False)
    print('Census mature mouse',tab.round(3).to_string(index=False),sep='\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT',REPO/'data')))
    p.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',REPO/'results')))
    args = p.parse_args()
    out = args.results_root/'paper_figures/fig5/inositol_candidate'
    lake(args.data_root,args.results_root,out)
    mouse(args.data_root,args.results_root,out)


if __name__ == '__main__':
    main()
