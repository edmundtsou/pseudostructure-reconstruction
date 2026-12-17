import numpy as np, pandas as pd, anndata as ad
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
hep = (o["broad_anno"] == "Hepatocytes").to_numpy(); h = o[hep].copy(); Xh = X[np.flatnonzero(hep)]
k = 8; h["tile"] = (h["row"] // k).astype(str) + "_" + (h["col"] // k).astype(str); code, tiles = pd.factorize(h["tile"])
u = ad.AnnData((sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h))))) @ Xh).tocsr(), obs=pd.DataFrame(index=tiles), var=pd.DataFrame(index=genes)); u.var_names_make_unique()
g = h.groupby(code); u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy(); u.obs["sample"] = "C107"
u.obs["row"] = g["row"].mean().to_numpy(); u.obs["col"] = g["col"].mean().to_numpy()
u = u[u.obs["n_bins"] >= 32].copy(); u = coast.pp.filter_units(u, min_counts=200); coast.pp.normalize(u); coast.pp.integrate(u, batch_key="sample")
coast.tl.pseudostructure(u, early_genes=["SDS", "HAL", "CYP2F1", "ASS1"], late_genes=["CYP2E1", "GLUL", "CYP1A2", "OAT"], n_starts=7, n_jobs=7)
t = u.obs["pseudostructure"].to_numpy(); y = u.obs["lobule_pos"].to_numpy(); H = u.obsm["X_harmony"]; P = u.obsm["X_pca"]
lib = np.log(np.asarray(u.layers["counts"].sum(1)).ravel())
print("coord vs: truth %.2f, lib %.2f, row %.2f, col %.2f" % tuple(spearmanr(t, v).statistic for v in (y, lib, u.obs["row"], u.obs["col"])))
print("PC k vs truth", [round(spearmanr(P[:, i], y).statistic, 2) for i in range(6)])
print("PC k vs lib  ", [round(spearmanr(P[:, i], lib).statistic, 2) for i in range(6)])
print("Harmony k vs truth", [round(spearmanr(H[:, i], y).statistic, 2) for i in range(6)])
print("Harmony k vs coord", [round(spearmanr(H[:, i], t).statistic, 2) for i in range(6)])
print("PC var ratio", np.round(u.uns["pca"]["variance_ratio"][:6], 3) if "pca" in u.uns else "")
q = pd.qcut(t, 10, labels=False); print("truth by decile", pd.Series(y).groupby(q).median().round(2).tolist())
L = u.varm["PCs"] if "PCs" in u.varm else None
if L is not None:
    hv = u.var_names[u.var["highly_variable"]] if "highly_variable" in u.var else u.var_names
    for i in (0, 1, 3):
        w = pd.Series(L[:, i], index=u.var_names); w = w[w != 0]
        print(f"PC{i+1} +", w.nlargest(10).index.tolist()); print(f"PC{i+1} -", w.nsmallest(10).index.tolist())
print(u.obsm["X_pca"].shape, np.var(u.obsm["X_pca"], 0)[:8].round(1), np.var(u.obsm["X_pca"], 0).sum().round(1))
