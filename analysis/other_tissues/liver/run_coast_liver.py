"""COAST on 32 um hepatocyte tiles of human liver C107; truth = geometric lobule position (never shown to COAST)."""
import numpy as np, pandas as pd, anndata as ad
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
hep = (o["broad_anno"] == "Hepatocytes").to_numpy()
h = o[hep].copy(); h["tile"] = (h["row"] // 4).astype(str) + "_" + (h["col"] // 4).astype(str)
code, tiles = pd.factorize(h["tile"])
M = sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h)))))
u = ad.AnnData((M @ X[np.flatnonzero(hep)]).tocsr(), obs=pd.DataFrame(index=tiles), var=pd.DataFrame(index=genes))
u.var_names_make_unique()
g = h.groupby(code)
u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy()
u.obs["row"] = g["row"].mean().to_numpy(); u.obs["col"] = g["col"].mean().to_numpy(); u.obs["sample"] = "C107"
u = u[u.obs["n_bins"] >= 8].copy()
u = coast.pp.filter_units(u, min_counts=500); coast.pp.normalize(u); coast.pp.integrate(u, batch_key="sample")
coast.tl.pseudostructure(u, early_genes=["SDS", "HAL", "CYP2F1", "ASS1"], late_genes=["CYP2E1", "GLUL", "CYP1A2", "OAT"], n_starts=7, n_jobs=7)
t, y = u.obs["pseudostructure"], u.obs["lobule_pos"]
print(f"tiles {u.n_obs}  rho(COAST, geometric position) = {spearmanr(t, y).statistic:.3f}  |rho(PC1)| = {abs(spearmanr(u.obsm['X_pca'][:, 0], y).statistic):.3f}")
print("median counts/tile", np.median(np.asarray(u.layers["counts"].sum(1)).ravel()))
q = pd.qcut(t, 10, labels=False); print("median geometric position by COAST decile", y.groupby(q).median().round(2).tolist())
u.obs.to_csv("out/coast_C107.csv")
