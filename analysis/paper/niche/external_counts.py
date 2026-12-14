"""Extract raw external Visium counts aligned to notebook 105's retained spots.

Usage: python analysis/paper/niche/external_counts.py [--data-root PATH] [--results-root PATH]
Roots and output directory follow the shared niche ``_roots`` convention.
"""
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

from _roots import OUT, RES
from residuals import GENES

CHEUNG_SECTIONS = (
    "GSM6009058_visium1qui GSM6009059_visium2qui GSM6009060_visium3qui "
    "GSM6009061_visium1d0p5 GSM6009062_visium2d0p5 GSM6009063_visium3d0p5 "
    "GSM6009064_visium1d1 GSM6009065_visium2d1 GSM6009066_visium3d1"
).split()
GHARAIE_SECTIONS = (
    "GSM7429786_NL1 GSM7429787_NL2 GSM7429788_IL1 GSM7429789_IL2"
).split()


def _unique_key_index(frame: pd.DataFrame, label: str) -> dict[tuple[str, int, int], int]:
    keys = list(zip(frame.section.astype(str), frame.row.astype(int), frame.col.astype(int)))
    if len(keys) != len(set(keys)):
        raise ValueError(f"{label} contains duplicate section/row/col keys")
    return {key: i for i, key in enumerate(keys)}


def _gene_columns(symbols: np.ndarray, wanted: list[str]) -> dict[str, np.ndarray]:
    names = np.asarray(symbols, dtype=str)
    return {gene: np.flatnonzero(names == gene) for gene in wanted}


def _read_cheung(path: Path):
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        X = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                              shape=tuple(m["shape"][:])).T.tocsr()
        barcodes = m["barcodes"][:].astype(str)
        symbols = m["features"]["name"][:].astype(str)
    return X, barcodes, symbols


def _read_gharaie(root: Path, section: str):
    X = sparse.csr_matrix(mmread(root / f"{section}_matrix.mtx.gz").T)
    barcodes = pd.read_csv(root / f"{section}_barcodes.tsv.gz", header=None)[0].astype(str).to_numpy()
    symbols = pd.read_csv(root / f"{section}_features.tsv.gz", header=None, sep="\t")[1].astype(str).to_numpy()
    pos = pd.read_csv(root / f"{section}_tissue_positions_list.csv.gz", header=None,
                      names=["barcode", "in_tissue", "row", "col", "px_row", "px_col"])
    pos = pos.set_index("barcode")
    hit = pos.index.get_indexer(barcodes)
    if (hit < 0).any():
        raise ValueError(f"{section}: {int((hit < 0).sum())} barcodes have no tissue position")
    return X, barcodes, symbols, pos.iloc[hit][["row", "col"]].reset_index(drop=True)


def main():
    # _roots parses --data-root/--results-root and exports normalized roots.
    from _roots import _a

    data_root = Path(_a.data_root).expanduser()
    cheung_root = data_root / "external" / "cheung2022_iri_visium"
    gharaie_root = data_root / "external" / "gharaie2023_iri_visium"
    spots_path = Path(RES) / "pt_external_spatial_iri" / "tables" / "spots.csv"
    spots = pd.read_csv(spots_path)
    required = {"dataset", "section", "row", "col"}
    missing = required - set(spots.columns)
    if missing:
        raise ValueError(f"spots.csv missing required columns: {sorted(missing)}")
    _unique_key_index(spots, "spots.csv")
    output = spots.copy()
    for col in ["library_raw", *GENES]:
        output[col] = np.nan

    seen_sections = set()
    section_summaries = []
    for dataset, sections in (("Cheung", CHEUNG_SECTIONS), ("Gharaie", GHARAIE_SECTIONS)):
        for section in sections:
            mask = (spots.dataset == dataset) & (spots.section.astype(str) == section)
            if not mask.any():
                raise ValueError(f"No retained spots found for {dataset}/{section}")
            if section in seen_sections:
                raise ValueError(f"Section name is not unique across datasets: {section}")
            seen_sections.add(section)

            if dataset == "Cheung":
                X, barcodes, symbols = _read_cheung(cheung_root / f"{section}_filtered_feature_bc_matrix.h5")
                # Notebook 105 maps Cheung barcodes through Gharaie's deposited full Visium grid.
                pos_file = gharaie_root / "GSM7429786_NL1_tissue_positions_list.csv.gz"
                pos = pd.read_csv(pos_file, header=None,
                                  names=["barcode", "in_tissue", "row", "col", "px_row", "px_col"]).set_index("barcode")
                hit = pos.index.get_indexer(barcodes)
                if (hit < 0).any():
                    raise ValueError(f"{section}: {int((hit < 0).sum())} barcodes absent from Visium grid")
                coords = pos.iloc[hit][["row", "col"]].reset_index(drop=True)
            else:
                X, barcodes, symbols, coords = _read_gharaie(gharaie_root, section)
            if X.shape != (len(barcodes), len(symbols)):
                raise ValueError(f"{section}: matrix shape {X.shape} does not match barcode/gene lengths")
            orig = pd.DataFrame({"section": section, "row": coords.row, "col": coords.col})
            orig_index = _unique_key_index(orig, f"original {section} positions")

            target_rows = np.flatnonzero(mask.to_numpy())
            wanted_keys = [(section, int(spots.iloc[i].row), int(spots.iloc[i].col)) for i in target_rows]
            absent = [key for key in wanted_keys if key not in orig_index]
            if absent:
                raise ValueError(f"{section}: {len(absent)} saved spot keys do not match original positions; example {absent[0]}")
            source_rows = np.fromiter((orig_index[key] for key in wanted_keys), dtype=np.int64)
            # Validate the one-to-one join independently before extracting any counts.
            if len(source_rows) != len(set(source_rows.tolist())):
                raise ValueError(f"{section}: saved positions do not align 1:1 to original spots")
            totals = np.asarray(X[source_rows].sum(axis=1)).ravel().astype(np.int64)
            output.loc[target_rows, "library_raw"] = totals
            by_gene = _gene_columns(symbols, GENES)
            absent_genes = [g for g, ix in by_gene.items() if len(ix) == 0]
            if absent_genes:
                raise ValueError(f"{section}: requested genes absent from original matrix: {absent_genes}")
            block = X[source_rows]
            for gene, cols in by_gene.items():
                output.loc[target_rows, gene] = np.asarray(block[:, cols].sum(axis=1)).ravel()
            section_summaries.append({"dataset": dataset, "section": section, "retained_spots": len(target_rows),
                                      "original_spots": X.shape[0], "genes_absent": absent_genes,
                                      "median_library_raw": float(np.median(totals))})

    if seen_sections != set(spots.section.astype(str).unique()):
        unexpected = sorted(set(spots.section.astype(str).unique()) - seen_sections)
        raise ValueError(f"spots.csv includes unexpected sections: {unexpected}")
    count_cols = ["library_raw", *GENES]
    if output[count_cols].isna().any().any():
        raise ValueError("Count extraction left missing values")
    out_path = Path(OUT) / "external_counts.parquet"
    output.to_parquet(out_path, index=False)
    print(f"Saved {len(output):,} aligned spots × {len(output.columns)} columns: {out_path}")
    for row in section_summaries:
        print(f"{row['dataset']}/{row['section']}: {row['retained_spots']:,}/{row['original_spots']:,} spots; "
              f"median raw library {row['median_library_raw']:,.0f}")


if __name__ == "__main__":
    main()
