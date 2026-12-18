"""Validate the selected SLC6 ratio gradient with a count model and external nuclei.

Both targets were withheld from the current integration feature pool. The
conditional count model compares their relative RNA abundance within concordant
interior S2 and holds out whole spatial tiles for prediction. Kirita GSE139107
provides an independent labeled-nucleus sensitivity using a target-excluded
marker proxy trained on the current control COAST fit, not anatomical position.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import statsmodels.api as sm

import fig5_aki_last_row as row
from fig5_aki_sensitivity import input_fingerprints

PAIR = ('Slc6a13', 'Slc6a19')


def _binomial_fit(design, counts):
    fit = sm.GLM(counts, design, family=sm.families.Binomial()).fit()
    if not fit.converged or not np.isfinite(fit.params).all():
        raise ValueError('Conditional binomial fit did not converge')
    return fit.params


def _binomial_loss(counts, eta):
    return float((counts.sum(1) * np.logaddexp(0, eta) - counts[:,0] * eta).sum())


def ratio_model(counts, t, cov, tiles):
    """Log2 odds change over the normalized interior and tile-held-out log-loss gain."""
    # Zero pair counts supply no information about the ratio.
    valid = counts.sum(1) > 0
    counts, t, cov, tiles = counts[valid], t[valid], cov[valid], tiles[valid]
    if len(t) < 30 or (counts.sum(0) == 0).any():
        raise ValueError('Insufficient paired counts for the conditional ratio model')
    _, tiles = np.unique(tiles, return_inverse=True)
    base = np.column_stack([np.ones(len(t)), cov])
    full = np.column_stack([base, t])
    tile_design = np.column_stack([base, pd.get_dummies(tiles, drop_first=True).to_numpy(float), t])
    coefficients = _binomial_fit(full, counts)
    slope = coefficients[-1] / np.log(2)
    intercept = np.r_[1., cov.mean(axis=0)] @ coefficients[:-1] / np.log(2)
    tile_slope = _binomial_fit(tile_design, counts)[-1] / np.log(2)
    n_tiles = int(tiles.max()) + 1
    if n_tiles < 5:
        raise ValueError('At least five spatial tiles required for held-out prediction')
    folds = (np.random.default_rng(24).permutation(n_tiles) % 5)[tiles]
    losses = []
    for design in (base, full):
        loss = 0.
        for k in range(5):
            test = folds == k
            if not test.any():
                continue
            coef = _binomial_fit(design[~test], counts[~test])
            loss += _binomial_loss(counts[test], design[test] @ coef)
        losses.append(loss)
    return {'n_pair_detected': int(valid.sum()), 'n_tiles': n_tiles, 'pair_count': int(counts.sum()),
            'slope_log2_ratio': float(slope), 'intercept_log2_ratio_at_mean_nuisance': float(intercept),
            'tile_slope_log2_ratio': float(tile_slope),
            'heldout_loss_gain': (losses[0]-losses[1])/losses[0]}


def read_current(root):
    run = root/'coast_runs/aki'
    validation = root/'paper_figures/fig5_aki/last_row/validation'
    if json.loads((validation/'matched_summary.json').read_text())['inputs'] != input_fingerprints(root, validation):
        raise ValueError('Refresh the target-withheld fit before ratio validation')
    metadata = json.loads((validation/'injury_blind_current.json').read_text())
    if not set(PAIR).issubset(metadata['genes']):
        raise ValueError('Both selected genes must be excluded from integration features')
    ps = pd.read_parquet(run/'04_pseudospace/pseudospace.parquet')
    ps = ps[ps.segment_class.isin(row.PT_SEGS)].copy()
    ps['reference'] = row._normalize_pt_axis(ps, 'pseudospace')
    blind = pd.read_parquet(validation/'injury_blind_current.parquet')
    ps = ps.join(blind[['segment_class','t']].rename(columns={'segment_class':'blind_label','t':'raw_blind'}))
    shared = ps.raw_blind.notna()
    ps.loc[shared,'withheld'] = row._normalize_pt_axis(ps.loc[shared], 'raw_blind')
    ps = ps[ps.segment_class.eq('PT-S2') & ps.blind_label.eq('PT-S2')].copy()
    qc = ad.read_h5ad(run/'02_qc/units_qc.h5ad')[ps.index].copy()
    if not (qc.obs['sample'].astype(str) == ps['sample'].astype(str)).all():
        raise ValueError('Sample mismatch')
    return ps, qc, metadata


def current_validation(ps, qc, out):
    bounds = {a: ps.loc[ps['sample'].isin(row.CTRL),a].quantile([.1,.9]).to_numpy() for a in ('reference','withheld')}
    common = ps.reference.between(*bounds['reference']) & ps.withheld.between(*bounds['withheld'])
    xy = qc.obs[['x_centroid','y_centroid']].to_numpy(float)*np.sqrt(qc.obs.area_um2/qc.obs.polygon_area_px).to_numpy()[:,None]
    pair_counts = qc[:,list(PAIR)].layers['counts'].toarray().astype(float)
    lib = np.log1p(np.asarray(qc.layers['counts'].sum(1)).ravel())
    area = np.log(qc.obs.area_um2.to_numpy(float))
    coverage = qc.obs.bin_coverage.to_numpy(float)
    results, profiles = [], []
    for s in row.ALL_SEC:
        sample = ps['sample'].eq(s).to_numpy()
        depth = row._radial_boundary_depth(xy[sample])
        k = common.to_numpy()[sample]
        d = ps.loc[sample].loc[k]
        cov = np.column_stack([lib[sample][k], row._poly_design(depth[k]), area[sample][k],coverage[sample][k]])
        _, tiles = np.unique(np.floor(xy[sample][k]/500).astype(int),axis=0,return_inverse=True)
        for axis,(lo,hi) in bounds.items():
            t = (d[axis].to_numpy()-lo)/(hi-lo)
            counts = pair_counts[sample][k]
            results.append({'sample':s,'axis':axis,'n_common':len(d), **ratio_model(counts,t,cov,tiles)})
            # Equal-width common-support bins for plotting the observed pooled count ratios.
            for l,u in zip(np.linspace(0,1,9)[:-1],np.linspace(0,1,9)[1:]):
                m = (t>=l)&(t<u+1e-9*(u==1))
                total = counts[m].sum(0)
                if m.sum()>=20 and total.sum()>0:
                    profiles.append({'sample':s,'axis':axis,'x':float(np.mean(t[m])), 'n':int(m.sum()),
                                     PAIR[0]:int(total[0]), PAIR[1]:int(total[1]),
                                     'log2_ratio':float(np.log2((total[0]+.5)/(total[1]+.5)))})
    pd.DataFrame(results).to_csv(out/'count_model.csv',index=False)
    pd.DataFrame(profiles).to_csv(out/'ratio_profiles.csv',index=False)
    return bounds


def stable_marker_panel(ps, qc, metadata):
    """Derive early/late S2 markers using only the two current control mice.

    Exclude every gene flagged as injury-responsive in whole PT or a plotted
    target of the prior validation. Select 20 per direction by the smaller
    absolute within-control correlation; require detection in >=10% of each
    control's concordant S2 profiles. The proxy is a marker-panel count ratio.
    """
    counts = qc.layers['counts'].tocsr()
    genes = qc.var_names
    eligible = ~genes.isin(metadata['genes']) & ~qc.var.mt.to_numpy(bool) & ~qc.var.ribo.to_numpy(bool)
    rho = []
    for s in row.CTRL:
        m = ps['sample'].eq(s).to_numpy()
        eligible &= np.asarray((counts[m]>0).mean(0)).ravel()>=.10
    names = genes[eligible]
    y = qc.layers['lognorm'][:,eligible].toarray()
    for s in row.CTRL:
        m = ps['sample'].eq(s).to_numpy()
        cov = np.column_stack([np.log1p(np.asarray(counts[m].sum(1)).ravel()), np.log(qc.obs.area_um2.to_numpy()[m])])
        t = row._rank_matrix(row._residualize(ps.loc[m,'withheld'].to_numpy()[:,None],cov)).ravel()
        rho.append(row._rank_matrix(row._residualize(y[m],cov)).T@t)
    rho = np.array(rho)
    early_score = -rho.max(0)
    late_score = rho.min(0)
    early = names[np.argsort(-early_score)[:20]].tolist()
    late = names[np.argsort(-late_score)[:20]].tolist()
    if min(early_score[np.argsort(-early_score)[:20]].min(),late_score[np.argsort(-late_score)[:20]].min()) <= 0:
        raise ValueError('Too few consistent control S2 marker genes')
    return {'early':early,'late':late}


def marker_proxy(counts, genes, panel):
    indices = {side: genes.get_indexer(names) for side,names in panel.items()}
    if any((idx < 0).any() for idx in indices.values()):
        raise ValueError('Marker proxy requires all selected genes to be measured')
    sums = {side: counts[:, idx].sum(axis=1) for side,idx in indices.items()}
    early,late = np.asarray(sums['early']).ravel(), np.asarray(sums['late']).ravel()
    return np.log2((late+.5)/(early+.5)), early+late


def read_dge_genes(path, metadata, genes):
    """Stream only requested gene rows from the public Kirita matrix."""
    counts = {}
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        # These public DGE files omit the leading gene-column header.
        barcodes = pd.Index(header[1:] if header[0] == '' else header)
        idx = np.flatnonzero(barcodes.isin(metadata.index))
        for line in f:
            gene, _, values = line.rstrip('\n').partition('\t')
            if gene in genes:
                v = np.fromstring(values, dtype=np.int32, sep='\t')
                if len(v) != len(barcodes):
                    raise ValueError(f'Count row length mismatch: {gene}')
                counts[gene] = v[idx]
            if len(counts)==len(genes):
                break
    if not set(PAIR).issubset(counts):
        raise ValueError(f'Missing external target genes: {set(PAIR)-set(counts)}')
    return pd.DataFrame(counts,index=barcodes[idx])


def external_validation(ps, qc, metadata, data_root, out):
    panel = stable_marker_panel(ps,qc,metadata)
    base = data_root/'external/kirita2020_iri'
    meta = pd.read_csv(base/'GSE139107_MouseIRI.metadata.txt.gz',sep='\t',index_col=0)
    meta = meta[meta.celltype.isin(['PTS1','PTS2','PTS3'])].copy()
    meta['mouse'] = meta.Group.astype(str)+'|'+meta.Replicates.astype(str).str.split('_').str[0]
    all_genes = pd.Index([*panel['early'],*panel['late'],*PAIR])
    tables = []
    shared_genes = set(all_genes)
    for path in sorted(base.glob('*.dge.txt.gz')):
        counts = read_dge_genes(path,meta,all_genes)
        shared_genes &= set(counts.columns)
        counts = counts.join(meta[['Group','mouse','celltype']])
        tables.append(counts)
    dropped = {side: [g for g in names if g not in shared_genes] for side,names in panel.items()}
    panel = {side: [g for g in names if g in shared_genes] for side,names in panel.items()}
    if min(map(len,panel.values())) < 10:
        raise ValueError('Too few marker genes measured in all external time points')
    current_score, _ = marker_proxy(qc.layers['counts'], qc.var_names, panel)
    current_check = {s: float(spearmanr(current_score[ps['sample'].eq(s)],ps.loc[ps['sample'].eq(s),'withheld']).statistic) for s in row.ALL_SEC}
    all_genes = pd.Index([*panel['early'],*panel['late'],*PAIR])
    data = pd.concat([t[[*all_genes,'Group','mouse','celltype']] for t in tables])
    if not data.index.is_unique:
        raise ValueError('Duplicate external nucleus identifiers')
    data['proxy'],data['panel_counts'] = marker_proxy(data[all_genes].to_numpy(),all_genes,panel)
    # Independent marker proxy quality: pooled medians of known PT segment labels in sham.
    control = data.Group.eq('Control')
    label_medians = data[control].groupby('celltype').proxy.median().to_dict()
    pt = data[data.celltype.eq('PTS2') & (data.panel_counts>=10)].copy()
    control_bounds=pt.loc[pt.Group.eq('Control'),'proxy'].quantile([.1,.35,.65,.9]).to_numpy()
    records = []
    for mouse,d in pt.groupby('mouse'):
        for scale, bounds in [('sham_reference',control_bounds),('within_mouse',d.proxy.quantile([.1,.35,.65,.9]).to_numpy())]:
            windows = [(bounds[0],bounds[1]),(bounds[2],bounds[3])]
            r=[]; n=[]; total=[]
            for lo,hi in windows:
                m=d.proxy.between(lo,hi,inclusive='left')
                count=d.loc[m,list(PAIR)].sum(0).to_numpy()
                n.append(int(m.sum())); total.append(int(count.sum()))
                r.append(float(np.log2((count[0]+.5)/(count[1]+.5))))
            records.append({'mouse':mouse,'group':d.Group.iloc[0],'scale':scale,'n_pts2':len(d),
                            'n_early':n[0],'n_late':n[1],'pair_early_counts':total[0],'pair_late_counts':total[1],
                            'early_ratio':r[0],'late_ratio':r[1],'ratio_change':r[1]-r[0],
                            'well_supported':min(n)>=30 and min(total)>=20})
    pd.DataFrame(records).to_csv(out/'external_kirita.csv',index=False)
    return {'panel':panel,'dropped_not_shared':dropped,'current_proxy_rho':current_check,'external_sham_label_medians':label_medians,
            'sham_reference_bounds':control_bounds.tolist(), 'external_cells':int(len(data)), 'external_pts2_panel_supported':int(len(pt))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT',row.REPO/'results')))
    p.add_argument('--data-root',type=Path,default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT',row.REPO/'data')))
    args=p.parse_args()
    out=args.results_root/'paper_figures/fig5_aki/alternative_ideas/ratio_validation'
    out.mkdir(parents=True,exist_ok=True)
    ps,qc,meta=read_current(args.results_root)
    bounds=current_validation(ps,qc,out)
    summary={'pair':PAIR,'interior_bounds':{k:v.tolist() for k,v in bounds.items()},
             'external':external_validation(ps,qc,meta,args.data_root,out)}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
