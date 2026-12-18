"""Screen expression and family-ratio interactions hidden by a shared S2 label.

Matched units have the same PT-S2 call and [0.38, 0.64] position on two fits.
The target-withheld fit excluded the original reversal list and candidate genes.
Newly nominated genes need their own feature-exclusion refit before interpretation.
"""
from __future__ import annotations

import argparse
import json
import os
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from fig5_hvm_inositol_audit import REPO, SECTIONS, SAMPLES, shared_pt_positions, same_s2_mask

WINDOWS = ((.38, .50), (.52, .64))


def rates(p, counts, library, axis):
    by_section, counts_support, detected, bulk, support = {}, [], [], {}, {}
    t = p[axis].to_numpy()
    for sample in SAMPLES:
        s = p['sample'].eq(sample).to_numpy()
        bulk[sample] = np.log2((counts[s].sum(0) + .5) / library[s].sum() * 1e6)
        values, support[sample] = [], []
        for lo, hi in WINDOWS:
            k = s & (t >= lo) & (t < hi)
            n = int(k.sum())
            if n < 10:
                raise ValueError(f'Insufficient support: {axis} {sample} {lo}, {hi}: {n}')
            support[sample].append(n)
            total = counts[k].sum(0)
            values.append(np.log2((total + .5) / library[k].sum() * 1e6))
            counts_support.append(total)
            detected.append((counts[k] > 0).mean(0))
        by_section[sample] = np.stack(values)
    eligible = (np.min(counts_support, axis=0) >= 25) & (np.min(detected, axis=0) >= .15)
    return by_section, bulk, eligible, support


def pair_differences(values):
    return np.stack([values[h]-values[m] for m in SECTIONS['mouse'] for h in SECTIONS['human']])


def consistent_score(d):
    return np.maximum(0, np.maximum(d.min(0), -d.max(0)))


def screen(values, bulk, names, eligible, path):
    d, b = pair_differences(values), pair_differences(bulk)
    interaction = d[:, 1] - d[:, 0]
    early, late = d[:, 0], d[:, 1]
    score = consistent_score(interaction)
    reversal = ((early.max(0) < 0) & (late.min(0) > 0)) | ((early.min(0) > 0) & (late.max(0) < 0))
    reversal_score = np.where(reversal, np.minimum(consistent_score(early), consistent_score(late)), 0)
    table = pd.DataFrame({'name': names, 'eligible': eligible, 'interaction_score': score,
                          'interaction_direction': np.sign(interaction.mean(0)), 'reversal_score': reversal_score,
                          'bulk_max_abs': np.abs(b).max(0), 'early_min': early.min(0), 'early_max': early.max(0),
                          'late_min': late.min(0), 'late_max': late.max(0)})
    for sample in SAMPLES:
        table[f'early_{sample}'], table[f'late_{sample}'] = values[sample]
        table[f'bulk_{sample}'] = bulk[sample]
    table['hidden_interaction'] = table.eligible & (table.interaction_score >= 1.) & (table.bulk_max_abs <= .5)
    table.to_csv(path, index=False)
    return table


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO/'results')))
    ap.add_argument('--blind-file', type=Path, help='optional separate target-withheld rerun')
    args = ap.parse_args()
    root = args.results_root
    out = root/'paper_figures/fig5/hvm_alternatives'
    out.mkdir(parents=True, exist_ok=True)
    run = root/'coast_runs/hvm'
    p = shared_pt_positions(root, args.blind_file or root/'paper_figures/fig5/inositol_candidate/target_withheld_current.parquet')
    p = p[same_s2_mask(p)]
    qc = ad.read_h5ad(run/'02_qc/units_qc.h5ad')[p.index]
    if not np.array_equal(qc.obs['sample'].astype(str), p['sample'].astype(str)):
        raise ValueError('QC units do not match COAST positions')
    nuclear = ~qc.var_names.str.lower().str.startswith('mt-')
    genes = qc.var_names[nuclear]
    counts = qc.layers['counts'].tocsr()[:, nuclear].toarray()
    lib = counts.sum(1)
    family = pd.read_csv(root/'pt_transporter_handoffs/tables/eligible.csv', index_col=0)['family']
    family = family[family.index.isin(genes)]
    pairs = pd.DataFrame([(fam,a,b) for fam, members in family.groupby(family) for a,b in combinations(sorted(members.index),2)], columns=['family','a','b'])
    ix, iy = genes.get_indexer(pairs.a), genes.get_indexer(pairs.b)
    summary = {'n_shared_s2_units': len(p), 'support_by_sample': p.groupby('sample').size().to_dict(), 'axes': {}}
    for axis in ('reference', 'withheld'):
        v, b, eligible, support = rates(p, counts, lib, axis)
        single = screen(v,b,genes,eligible,out/f's2_gene_{axis}.csv')
        ratio_v = {s: v[s][:,ix]-v[s][:,iy] for s in SAMPLES}
        ratio_b = {s: b[s][ix]-b[s][iy] for s in SAMPLES}
        ratio = screen(ratio_v,ratio_b,pairs.a+'/'+pairs.b,eligible[ix]&eligible[iy],out/f's2_family_ratio_{axis}.csv')
        summary['axes'][axis] = {'window_support': support, 'genes_eligible': int(single.eligible.sum()),
                                 'ratios_eligible': int(ratio.eligible.sum()), 'hidden_genes': int(single.hidden_interaction.sum()),
                                 'hidden_ratios': int(ratio.hidden_interaction.sum())}
    for stem in ('s2_gene', 's2_family_ratio'):
        a = pd.read_csv(out/f'{stem}_reference.csv').set_index('name')
        b = pd.read_csv(out/f'{stem}_withheld.csv').set_index('name')
        keep = a.eligible & b.eligible & (a.interaction_direction == b.interaction_direction)
        tab = a.join(b, lsuffix='_reference', rsuffix='_withheld')
        tab['min_interaction'] = np.minimum(a.interaction_score, b.interaction_score)
        tab['min_reversal'] = np.minimum(a.reversal_score, b.reversal_score)
        tab['bulk_max_abs'] = np.maximum(a.bulk_max_abs, b.bulk_max_abs)
        tab = tab.loc[keep].sort_values('min_interaction', ascending=False)
        tab.to_csv(out/f'{stem}_joint.csv')
        selected = tab[(tab.bulk_max_abs <= .5)&(tab.min_interaction >= 1)]
        print(stem, 'hidden interactions:', len(selected), flush=True)
        print(tab.head(15)[['min_interaction','min_reversal','bulk_max_abs']].round(2).to_string(), flush=True)
        print('low bulk:',selected.head(15)[['min_interaction','min_reversal','bulk_max_abs']].round(2).to_string(),flush=True)
        summary[stem] = {'n_joint_eligible_same_direction': int(keep.sum()),'n_hidden_interactions': len(selected)}
    (out/'s2_screen_summary.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__ == '__main__':
    main()
