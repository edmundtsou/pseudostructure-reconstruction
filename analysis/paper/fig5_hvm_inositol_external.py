"""External S3-minus-S1 contrasts for the HVM inositol-associated candidate.

Lake et al. 2023 healthy cortical nuclei: paired donor-level raw-count
pseudobulks. Chen et al. 2021: technical microdissections averaged within each
mouse before computing a contrast. Chen et al. 2023: published sex-specific
means, used as independent directional checks without replicate estimates.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re

import anndata as ad
import numpy as np
import pandas as pd

from fig5_hvm_inositol_audit import MODULE, CONTROLS, REPO


def lake(root, results, out):
    source = root / 'external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad'
    a = ad.read_h5ad(source, backed='r')
    orthologs = pd.read_csv(results / 'package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv').set_index('mouse_symbol')
    symbols = a.raw.var.feature_name.to_numpy(str)
    genes = [g for g in MODULE + CONTROLS if g in orthologs.index and orthologs.loc[g, 'human_symbol'] in symbols]
    columns = [np.flatnonzero(symbols == orthologs.loc[g, 'human_symbol'])[0] for g in genes]
    mt = np.char.startswith(symbols, 'MT-')
    obs = a.obs
    mask = (obs.disease.eq('normal') & obs.region.eq('C') & obs['subclass.l2'].isin(['PT-S1', 'PT-S3'])).to_numpy()
    rows = []
    raw = a.raw.X
    for donor, d in obs[mask].groupby('donor_id', observed=True):
        by_segment = d['subclass.l2'].value_counts()
        if min(by_segment.get('PT-S1', 0), by_segment.get('PT-S3', 0)) < 30:
            continue
        stats = {}
        for segment in ('PT-S1', 'PT-S3'):
            ids = obs.index.get_indexer(d.index[d['subclass.l2'] == segment])
            counts = raw[np.sort(ids), :]
            library = float(counts[:, ~mt].sum())
            gene_counts = np.asarray(counts[:, columns].sum(0)).ravel()
            stats[segment] = (len(ids), library, gene_counts, np.log2(1e6 * gene_counts / library + .5))
        n1, l1, c1, v1 = stats['PT-S1']
        n3, l3, c3, v3 = stats['PT-S3']
        rows.extend({'donor': donor, 'source_category': '|'.join(sorted(d.disease_category.astype(str).unique())),
                     'gene': gene, 's1_n': n1, 's3_n': n3, 's1_library': l1, 's3_library': l3,
                     's1_count': x, 's3_count': y, 'contrast': delta}
                    for gene, x, y, delta in zip(genes, c1, c3, v3-v1))
    a.file.close()
    pd.DataFrame(rows).to_csv(out / 'lake_donor_contrasts.csv', index=False)


def chen(root, out):
    source = root / 'external/segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz'
    d = pd.read_csv(source, sep='\t').set_index('Gene_symbol')
    genes = [g for g in MODULE + CONTROLS if g in d.index]
    d = d.loc[genes]
    if not d.index.is_unique:
        raise ValueError('Ambiguous mouse gene symbols in microdissection table')
    rows = []
    for mouse in sorted({c.split('_')[0] for c in d if re.fullmatch(r'm\d+_PTS1_\w+', c)}):
        s1 = [c for c in d if c.startswith(f'{mouse}_PTS1_')]
        s3 = [c for c in d if c.startswith(f'{mouse}_PTS3_')]
        if not s3:
            continue
        delta = np.log2(d[s3].mean(1) + .5) - np.log2(d[s1].mean(1) + .5)
        rows.extend({'mouse': mouse, 'gene': g, 's1_replicates': len(s1), 's3_replicates': len(s3), 'contrast': v}
                    for g, v in delta.items())
    pd.DataFrame(rows).to_csv(out / 'chen_mouse_contrasts.csv', index=False)
    source = root / 'external/segment_microdissection_sex/GSE212213_TPM_Male_Female.txt.gz'
    d = pd.read_csv(source, sep='\t').set_index('Gene_symbol')
    d = d.loc[[g for g in genes if g in d.index]]
    rows = []
    for sex, prefix in [('male', ''), ('female', 'f')]:
        delta = np.log2(d[f'{prefix}PTS3'] + .5) - np.log2(d[f'{prefix}PTS1'] + .5)
        rows.extend({'sex': sex, 'gene': g, 'contrast': v} for g, v in delta.items())
    pd.DataFrame(rows).to_csv(out / 'chen_sex_contrasts.csv', index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_DATA_ROOT', REPO / 'data')))
    p.add_argument('--results-root', type=Path, default=Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', REPO / 'results')))
    args = p.parse_args()
    out = args.results_root / 'paper_figures/fig5/inositol_candidate'
    out.mkdir(parents=True, exist_ok=True)
    chen(args.data_root, out)
    lake(args.data_root, args.results_root, out)


if __name__ == '__main__':
    main()
