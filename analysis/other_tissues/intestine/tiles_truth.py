"""Units = 32 um tiles of epithelial 8 um bins; truth = geodesic distance from the crypt line through non-muscle tissue."""
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
B = pd.read_parquet("out/bins_compartment.parquet")
B["row"] = B["row"].astype(np.int64); B["col"] = B["col"].astype(np.int64)
tissue = B[B["compartment"] != "muscle"].copy()
idx = pd.Series(np.arange(len(tissue)), index=pd.MultiIndex.from_arrays([tissue["row"], tissue["col"]]))
r, c = tissue["row"].to_numpy(), tissue["col"].to_numpy(); I, J, W = [], [], []
for dr, dc, w in [(0, 1, 8.0), (1, 0, 8.0), (1, 1, 8 * 2**.5), (1, -1, 8 * 2**.5)]:
    j = idx.reindex(pd.MultiIndex.from_arrays([r + dr, c + dc])).to_numpy()
    ok = ~np.isnan(j); I += list(np.flatnonzero(ok)); J += list(j[ok].astype(int)); W += [w] * ok.sum()
G = sparse.coo_matrix((W, (I, J)), shape=(len(tissue),) * 2).tocsr()
from scipy.spatial import cKDTree
mus = B[B["compartment"] == "muscle"][["row", "col"]].to_numpy(float)
near = cKDTree(mus).query(tissue[["row", "col"]].to_numpy(float), distance_upper_bound=5)[0] <= 5   # within 40 um of muscle
src = np.flatnonzero(((tissue["compartment"] == "crypt") & near).to_numpy())
print("crypt sources", len(src), "of", (tissue["compartment"] == "crypt").sum())
d = dijkstra(G, directed=False, indices=src, min_only=True)
tissue["geo_um"] = d
print("geodesic distance pct", np.nanpercentile(d[np.isfinite(d)], [5, 50, 95, 99]).round(0), "unreached", np.isinf(d).mean().round(3))
tissue.to_parquet("out/bins_geodesic.parquet")

a = sc.read_10x_h5("binned_outputs/square_008um/filtered_feature_bc_matrix.h5"); a.var_names_make_unique()
epi = tissue[tissue["compartment"].isin(["epithelium", "crypt"]) & np.isfinite(tissue["geo_um"])].copy()
epi["tile"] = (epi["row"] // 4).astype(str) + "_" + (epi["col"] // 4).astype(str)
keep = epi.groupby("tile").filter(lambda g: len(g) >= 6)
a = a[keep.index]
M = sparse.csr_matrix((np.ones(len(keep)), (pd.factorize(keep["tile"])[0], np.arange(len(keep)))))
tiles = pd.factorize(keep["tile"])[1]
X = (M @ a.X).tocsr()
u = ad.AnnData(X, obs=pd.DataFrame(index=tiles), var=a.var[[]])
g = keep.groupby("tile")
u.obs["geo_um"] = g["geo_um"].median().reindex(tiles).to_numpy()
u.obs["n_bins"] = g.size().reindex(tiles).to_numpy()
u.obs["crypt_frac"] = g["compartment"].apply(lambda s: (s == "crypt").mean()).reindex(tiles).to_numpy()
u.obs["row"] = g["row"].mean().reindex(tiles).to_numpy(); u.obs["col"] = g["col"].mean().reindex(tiles).to_numpy()
u.obs["sample"] = "ileum"
print(u, u.obs.describe().round(1))
u.write_h5ad("out/tiles.h5ad")
