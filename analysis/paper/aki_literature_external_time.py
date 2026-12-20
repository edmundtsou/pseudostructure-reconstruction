"""Transfer frozen Kirita early-vs-day-2 signatures to Cheung Visium.

Cheung's day 1 is an intermediate time rather than a day-2 replication.
Use the prior external spot PT-enrichment ranks, and the deposited fixed
Visium v1 grid to align count matrices to those ranks.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import fig5_aki_last_row as row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT", row.REPO / "results")))
    p.add_argument("--data-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT", row.REPO / "data")))
    args = p.parse_args()
    root, data = args.results_root, args.data_root
    out = root / "paper_figures/fig5_aki/literature_story_test"
    signatures = json.loads((out / "manifest.json").read_text())["phase_signatures"]
    spots = pd.read_csv(root / "pt_external_spatial_iri/tables/spots.csv")
    spots = spots.loc[spots.dataset.eq("Cheung")]
    grid = pd.read_csv(data / "external/gharaie2023_iri_visium/GSM7429786_NL1_tissue_positions_list.csv.gz",
                       header=None, names=["barcode", "in_tissue", "row", "col", "px_row", "px_col"]).set_index("barcode")
    if len(grid) != 4992:
        raise ValueError("Incorrect Visium reference grid")
    rows = []
    for section, d in spots.groupby("section"):
        path = data / "external/cheung2022_iri_visium" / f"{section}_filtered_feature_bc_matrix.h5"
        with h5py.File(path, "r") as f:
            m = f["matrix"]
            x = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])).T.tocsr()
            symbols = m["features"]["name"][:].astype(str)
            barcodes = m["barcodes"][:].astype(str)
        if not set(barcodes) <= set(grid.index):
            raise ValueError(f"{section}: unrecognized barcodes")
        ranks = d.set_index(["row", "col"])["pt rank"]
        coordinates = pd.MultiIndex.from_frame(grid.loc[barcodes, ["row", "col"]])
        # Prior table contains the selected top-40% spots only; omitted spots
        # have lower rank and are not used for the PT-enriched sensitivity.
        weights = ranks.reindex(coordinates).fillna(0).to_numpy()
        for cutoff in (.6, .75):
            mask = weights >= cutoff
            counts = np.asarray(x[mask].sum(axis=0)).ravel()
            expr = np.log2(1 + pd.Series(counts, index=symbols).groupby(level=0).sum() / counts.sum() * 1e6)
            for name, (plus, minus) in signatures.items():
                positive = list(set(plus) & set(expr.index))
                negative = list(set(minus) & set(expr.index))
                rows.append({"section": section, "time": d.time.iloc[0], "signature": name,
                             "pt_rank_cutoff": cutoff, "n_spots": int(mask.sum()),
                             "n_positive": len(positive), "n_negative": len(negative),
                             "score": expr.loc[positive].mean() - expr.loc[negative].mean()})
    pd.DataFrame(rows).to_csv(out / "external_cheung_time.csv", index=False)


if __name__ == "__main__":
    main()
