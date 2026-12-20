"""Multiscale directional tubule relationships and COAST-stratified S2 anatomy."""
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd

from common import roots, load_run, CTRL, HUMAN
from crawdad import fixed_reference_union, trend_summary

SCALES = (150,250,350,500,750,1000,1500)
RADII = (50,100,150)
ROLLUP = {'DCT1':'DCT','DCT2':'DCT','CNT':'CNT','CCD':'CD','IMCD':'CD',
          'OMCD':'CD','CD-PC':'CD','CD-IC':'CD','PC':'CD','IC':'CD'}


def main():
    _, results = roots()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', type=type(results), default=results)
    args = p.parse_args()
    out = args.results_root/'paper_figures/spatial_compare_exploration/anatomy'
    out.mkdir(parents=True, exist_ok=True)
    tables = []
    counts = []
    curves = []
    for kind in ('aki','hvm'):
        ps, glom, _, _ = load_run(args.results_root, kind)
        ref = ps[ps['sample'].isin(CTRL)&ps.segment_class.eq('PT-S2')].t.dropna()
        cuts = np.quantile(ref,[1/3,2/3])
        print(kind,'fixed control S2 cuts',cuts,flush=True)
        for sample, sub in ps.groupby('sample'):
            # For species comparison use cortical landmarks and omit mTAL/IMCD
            # links; optionally exclude deep cortex by distance to glomerulus.
            sub = sub.copy()
            sub['label'] = sub.segment_class.replace(ROLLUP)
            if kind == 'hvm':
                gs = glom[glom['sample'].eq(sample)]
                from scipy.spatial import cKDTree
                if len(gs):
                    dist = cKDTree(gs[['x_um','y_um']]).query(sub[['x_um','y_um']])[0]
                    sub = sub.loc[dist <= 500].copy()
                sub = sub[~sub.segment_class.isin(['mTAL','IMCD'])]
            gs = glom[glom['sample'].eq(sample)].assign(label='Glomerulus')
            pool = pd.concat([sub[['x_um','y_um','label','t']],gs[['x_um','y_um','label']]],ignore_index=True)
            use = pool.label.isin(['PT-S1','PT-S2','PT-S3','DCT','CNT','cTAL','mTAL','CD','Glomerulus'])
            pool = pool[use].copy()
            xy = pool[['x_um','y_um']].to_numpy(float)
            label = pool.label.to_numpy(str)
            # Keep the unsplit baseline using the same population; use common
            # fixed control quantiles for subsequent axial strata.
            s2 = pool.label.eq('PT-S2') & pool.t.notna()
            split = pool.label.astype(object).copy()
            split.loc[s2] = np.array(['S2_early','S2_mid','S2_late'])[np.digitize(pool.loc[s2,'t'],cuts)]
            for class_name, n in split.value_counts().items():
                counts.append(dict(run=kind,sample=sample,label=class_name,n=n))
            for radius in RADII:
                # Cross-type pairs in both directions, and unsplit S2 baseline.
                queries = [x for x in ['PT-S1','PT-S3','DCT','CNT','cTAL','mTAL','CD','Glomerulus'] if x in label]
                for mode, ll, refs in [('segment',label,['PT-S2']),
                                        ('axial',split.to_numpy(str),['S2_early','S2_mid','S2_late'])]:
                    pairs = [(a,b) for a in refs for b in queries]
                    pairs += [(b,a) for a,b in pairs]
                    for scale in SCALES:
                        frame = fixed_reference_union(xy,ll,pairs,radius,scale,
                                                      offsets=(0.,.2,.4,.6,.8),n_draws=8)
                        if len(frame):
                            tables.append(frame.assign(run=kind,sample=sample,mode=mode))
            # Continuous 2D proximity profile across fixed common PT quantiles.
            from scipy.spatial import cKDTree
            pt = pool.label.eq('PT-S2') & pool.t.notna()
            for q in queries:
                d = cKDTree(xy[label==q]).query(xy[pt])[0]
                ids = np.digitize(pool.loc[pt,'t'], np.linspace(0.,1.,21)[1:-1])
                for k in np.unique(ids):
                    m = ids == k
                    curves.append(dict(run=kind,sample=sample,query=q,t=(k+.5)/20,
                                       n=m.sum(),median_um=np.median(d[m]),
                                       frac_within_100=np.mean(d[m]<=100)))
            print(kind,sample, 'units',len(pool), 'S2',s2.sum(),flush=True)
    tab = pd.concat(tables,ignore_index=True)
    tab.to_csv(out/'directional_trends.csv',index=False)
    pd.DataFrame(counts).to_csv(out/'label_counts.csv',index=False)
    pd.DataFrame(curves).to_csv(out/'continuous_proximity.csv',index=False)
    trend_summary(tab,['run','sample','mode','radius_um','ref','query'],tested_pairs=48).to_csv(out/'trend_summary.csv',index=False)


if __name__=='__main__':
    main()
