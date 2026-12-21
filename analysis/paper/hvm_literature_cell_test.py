"""Same-tissue PT-assigned cell check for literature-nominated HVM targets."""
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

from hvm_literature_hypotheses import (REPO, SAMPLES, PAIRS, SYSTEMS, load, score_tests)

GENES = sorted(set(g for p in PAIRS.values() for g in p) | set(SYSTEMS["inositol"]))


def aggregate_cells(counts, var, units, target_symbols, shared, output_symbols=None):
    if not set(target_symbols) <= set(var):
        raise ValueError(f"Missing cell targets: {set(target_symbols)-set(var)}")
    target = counts[:, var.get_indexer(target_symbols)].toarray()
    lib = np.asarray(counts[:,var.isin(shared) & ~var.str.lower().str.startswith("mt-")].sum(1)).ravel()
    total = np.asarray(counts[:,var.isin(shared)].sum(1)).ravel()
    d = pd.DataFrame(target, columns=GENES if output_symbols is None else output_symbols)
    d["lib"], d["total"], d["n_cells"], d["unit"] = lib,total,1,units
    return d.groupby("unit").sum()


def check_polygons(meta, obs, data, sample, unit_col, x_col, y_col):
    file = data/f"{sample}_v2.geojson" if sample in SAMPLES[2:] else data/"segmentations/v4fix"/f"{sample}_v4fix.geojson"
    features = json.loads(file.read_text())["features"]
    ids = meta[unit_col].map(obs.feature_index).astype(int)
    polys = {i: shape(features[i]["geometry"]) for i in ids.unique()}
    if not shapely.intersects_xy(ids.map(polys).to_numpy(),meta[x_col],meta[y_col]).all():
        raise ValueError(f"{sample}: nucleus outside mapped polygon")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT",REPO/"results")))
    p.add_argument("--data-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT",REPO/"data")))
    args=p.parse_args()
    root=args.results_root
    out=root/"paper_figures/fig5/literature_hypotheses"
    ref,_,axes,excluded,_=load(args,out)
    obs=ad.read_h5ad(root/"coast_runs/hvm/02_qc/units_qc.h5ad",backed="r")
    ortho=pd.read_csv(root/"package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    ortho=ortho.drop_duplicates("mouse_symbol").set_index("mouse_symbol")
    shared_mouse=obs.var_names.copy()
    shared_human=ortho.loc[ortho.index.intersection(shared_mouse),"human_symbol"]
    qobs=obs.obs.copy(); obs.file.close()
    tables=[]
    h=ad.read_h5ad(root/"paper_figures/supplementary/human_cells/human_pt.h5ad")
    keep=h.obs.unit.isin(ref.index)
    h=h[keep].copy()
    for sample in SAMPLES[2:]:
        m=h.obs.section.eq(sample)
        if not h.obs.loc[m,"unit"].map(ref["sample"]).eq(sample).all():
            raise ValueError("Human unit/section mismatch")
        check_polygons(h.obs[m],qobs,args.data_root,sample,"unit","nucleus_x_fullres_px","nucleus_y_fullres_px")
    tables.append(aggregate_cells(h.layers["counts"].tocsr(),h.var_names,h.obs.unit.to_numpy(),
                                  ortho.loc[GENES,"human_symbol"].tolist(),shared_human))
    del h
    meta=pd.read_parquet(root/"paper_figures/supplementary/niche/cells.parquet")
    meta=meta[meta.in_tubule & meta.unit.isin(ref.index) & meta.cell_type.str.startswith("PT_")]
    for sample in SAMPLES[:2]:
        m=meta[meta["sample"]==sample]
        if not np.array_equal(m.unit.map(qobs.feature_index),m.feature_index):
            raise ValueError("Mouse unit/feature mismatch")
        check_polygons(m,qobs,args.data_root,sample,"unit","nucleus_x_fullres_px","nucleus_y_fullres_px")
        file=args.data_root/"bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints"/f"{sample.replace('Ctrl','Ctrl_')}_filtered.h5ad"
        a=ad.read_h5ad(file)
        ids=m.cell_uid.str.rsplit("-",n=1).str[0]
        idx=a.obs_names.get_indexer(ids)
        if (idx<0).any() or not ids.is_unique:
            raise ValueError("Unresolved mouse cell IDs")
        counts=a.layers["counts"][idx].tocsr()
        if not np.allclose(np.log(np.asarray(counts.sum(1)).ravel()),m.loglib):
            raise ValueError("Mouse cell library mismatch")
        tables.append(aggregate_cells(counts,a.var_names,m.unit.to_numpy(),GENES,shared_mouse))
    d=pd.concat(tables)
    d=d.loc[d.lib>=500]
    keep=ref.index.isin(d.index)
    ref=ref.loc[keep].copy()
    d=d.reindex(ref.index)
    ref["lib"],ref["mito"]=d.lib,1-d.lib/d.total
    # Include measured cell count as an extra covariate alongside coverage.
    ref["n_pt_cells"]=d.n_cells
    axes={name:(t[keep],seg[keep]) for name,(t,seg) in axes.items()}
    for name,table in zip(("score_tests","pair_prediction","profiles","segment_expression"),
                          score_tests(ref,d[GENES],axes,excluded)):
        table.to_csv(out/f"pt_cells_{name}.csv",index=False)
    (out/"pt_cells_provenance.json").write_text(json.dumps({"n_units":ref.groupby("sample",observed=True).size().to_dict(),
        "n_cells":d.n_cells.groupby(ref["sample"],observed=True).sum().to_dict()},indent=2)+"\n")


if __name__=="__main__":
    main()
