"""Inputs for the full testis figure: cell positions with tubule masks (Chakravorty 2026), the joint COAST fit on Sertoli
per-tubule profiles with its UMAP, genes along the axis tested per mouse, and their fitted curves."""
import numpy as np, pandas as pd, anndata as ad
import coast
from testis_eval import load, fit
cells = []
for f in ["Dataset1_Untreated_WithPositions_WithLabels_raw.h5ad", "Dataset2_Untreated_WithPositions_WithLabels_raw.h5ad"]:
    a = ad.read_h5ad(f, backed="r")
    o = a.obs[["CellType", "tubule"]].copy(); o[["x", "y"]] = np.asarray(a.obsm["spatial"]); cells.append(o)
cells = pd.concat(cells); cells["sample"] = cells["tubule"].str.split("_").str[1]
cells.to_parquet("out/cells_spatial.parquet")
u = fit(load(["0305", "0525"]))
u.write_h5ad("out/untreated_fit.h5ad")
calls = {}
for m in ["0305", "0525"]:
    calls[m] = coast.tl.test_genes(u[u.obs["sample"] == m].copy(), n_jobs=16)
    calls[m].to_csv(f"out/test_genes_{m}.csv")
both = calls["0305"].index[calls["0305"]["significant"] & calls["0525"]["significant"]]
print("genes along the axis: 0305", calls["0305"]["significant"].sum(), "0525", calls["0525"]["significant"].sum(), "both", len(both))
size = (calls["0305"].loc[both, "log2_range"] + calls["0525"].loc[both, "log2_range"]) / 2
top = size.sort_values(ascending=False).index[:80]
curves = coast.tl.fit_curves(u, list(top), sample_key="sample", n_jobs=16)
curves.to_csv("out/curves_top80.csv")

# Heatmap genes (fig_testis_full.py reads out/curves_fig.csv): the 60 strongest by summed lr rank among genes called in
# both mice with mean >= 2 counts per tubule, plus the named Sertoli/signalling genes called in both mice.
a, b = calls["0305"], calls["0525"]
mean = pd.Series(np.asarray(u.layers["counts"].mean(0)).ravel(), index=u.var_names)
named = [g for g in ["rora", "cux1", "notch1", "fzd5", "tcf7l2", "axin2", "ccnd1", "rapgef5", "dlg3", "plce1", "arid5b",
                     "wt1", "gata1", "sox9", "dmrt1", "jun", "stat3", "tnfaip3"] if g in both]
rank = a.loc[both, "lr"].rank(ascending=False) + b.loc[both, "lr"].rank(ascending=False)
genes = list(dict.fromkeys(list(rank[mean.reindex(both) >= 2].sort_values().index[:60]) + named))
coast.tl.fit_curves(u, genes, sample_key="sample", n_jobs=16).to_csv("out/curves_fig.csv")
