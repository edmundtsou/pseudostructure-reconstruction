"""Public segment-level reference checks for the pre-specified literature targets.

No continuous spatial inference from external segment labels, no cross-platform
absolute abundance comparison. Each donor/animal is retained separately.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from hvm_literature_hypotheses import GENES, PAIRS, REPO


def lake(root, genes):
    a = ad.read_h5ad(root/"kpmp_lake2023/lake2023_snRNA_v1.5.h5ad", backed="r")
    symbols = a.raw.var.feature_name.to_numpy(str)
    cols = {g: np.flatnonzero(symbols == g.upper()) for g in genes}
    cols = {g: v[0] for g, v in cols.items() if len(v) == 1}
    mt = np.char.startswith(symbols, "MT-")
    o = a.obs
    use = o.disease.eq("normal") & o.region.eq("C") & o["subclass.l2"].isin(["PT-S1","PT-S2","PT-S3"])
    rows = []
    for donor, d in o[use].groupby("donor_id", observed=True):
        for segment, group in d.groupby("subclass.l2", observed=True):
            if len(group) < 30:
                continue
            ids = np.sort(o.index.get_indexer(group.index))
            x = a.raw.X[ids,:]
            lib = float(x[:,~mt].sum())
            vals = np.asarray(x[:,list(cols.values())].sum(0)).ravel()
            for gene, count in zip(cols,vals):
                rows.append(["Lake", donor, str(segment)[-2:], gene, count, 1e6*count/lib, len(ids), "CPM"])
    a.file.close()
    return rows


def census(root, genes):
    meta = pd.read_csv(root/"census_pt_segments/mouse_pt_segment_pseudobulk_meta.csv",index_col=0)
    counts = pd.read_csv(root/"census_pt_segments/mouse_pt_segment_pseudobulk_counts.csv.gz",index_col=0)
    genes = [g for g in genes if g in counts]
    rows = []
    for idx, d in meta[meta.development_stage.eq("3-6 month-old mature stage") & (meta.n_cells >= 30)].iterrows():
        seg = "S" + str(d.cell_type)[-1]
        if seg not in ["S1","S2","S3"]:
            continue
        for g in genes:
            v = counts.loc[idx,g]
            rows.append(["Census mouse", d.donor_id, seg, g, v, 1e6*v/d.total_counts_all_genes,d.n_cells,"CPM"])
    return rows


def microdissection(root, genes):
    table = pd.read_csv(root/"segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz",sep="\t")
    table = table.drop_duplicates("Gene_symbol").set_index("Gene_symbol")
    genes = [g for g in genes if g in table.index]
    mice = sorted({c.split("_")[0] for c in table if "_PTS1_" in c})
    rows = []
    for mouse in mice:
        for seg in ("S1","S2","S3"):
            cols = [c for c in table if c.startswith(f"{mouse}_PT{seg}_")]
            if not cols:
                continue
            for g,v in table.loc[genes,cols].mean(1).items():
                rows.append(["Chen mouse", mouse, seg, g, np.nan, v, len(cols), "TPM"])
    return rows


def rat(root, genes):
    table = pd.read_csv(root/"ktea_rat_proteomics/KTEA_proteome_individual_sample.txt",sep="\t")
    table = table[table.gene.str.lower().isin([g.lower() for g in genes])].copy()
    table["gene"] = table.gene.str.capitalize()
    # Protein groups can duplicate genes; keep the strongest overall detected group.
    use = [f"S{i}_{j}" for i in range(1,4) for j in range(1,4)]
    table = table.loc[table[use].sum(1).sort_values(ascending=False).index].drop_duplicates("gene")
    rows = []
    for _,d in table.iterrows():
        for s in ("S1","S2","S3"):
            for rep in range(1,4):
                rows.append(["KTEA rat",f"{s}_rep{rep}",s,d.gene,np.nan,d[f"{s}_{rep}"],1,"protein intensity"])
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT",REPO/"results")))
    p.add_argument("--data-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT",REPO/"data")))
    args=p.parse_args()
    root=args.data_root/"external"
    out=args.results_root/"paper_figures/fig5/literature_hypotheses"
    out.mkdir(parents=True,exist_ok=True)
    rows=lake(root,GENES)+census(root,GENES)+microdissection(root,GENES)+rat(root,GENES)
    d=pd.DataFrame(rows,columns=["source","donor_or_replicate","segment","gene","reads","expression","n","unit"])
    d.to_csv(out/"external_segment_expression.csv",index=False)
    # Compare relative RNA balance within donor and platform. Rat segment protein
    # replicates are not assumed paired across segments.
    ratios=[]
    rna=d[d.source!="KTEA rat"].pivot_table(index=["source","donor_or_replicate","segment"],columns="gene",values="expression")
    for name,(a,b) in PAIRS.items():
        if not {a,b} <= set(rna):
            continue
        denom=rna[a]+rna[b]
        fraction=(rna[a]/denom).where(denom>0)
        for (source,donor,segment),v in fraction.items():
            ratios.append([source,donor,segment,name,v])
    pd.DataFrame(ratios,columns=["source","donor","segment","pair","numerator_fraction"]).to_csv(out/"external_segment_ratios.csv",index=False)


if __name__=="__main__":
    main()
