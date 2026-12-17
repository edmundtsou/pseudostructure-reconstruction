"""Tile-size sweep (16-64 um) for COAST vs PC1 vs a known-marker score, against the geometric lobule position. All sizes reported."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
EARLY, LATE = ["SDS", "HAL", "CYP2F1", "ASS1"], ["CYP2E1", "GLUL", "CYP1A2", "OAT"]
hep = (o["broad_anno"] == "Hepatocytes").to_numpy(); h0 = o[hep]; Xh = X[np.flatnonzero(hep)]
rows = []
for k in (3, 4, 6, 8):
    h = h0.copy(); h["tile"] = (h["row"] // k).astype(str) + "_" + (h["col"] // k).astype(str)
    code, tiles = pd.factorize(h["tile"])
    u = ad.AnnData((sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h))))) @ Xh).tocsr(), obs=pd.DataFrame(index=tiles), var=pd.DataFrame(index=genes))
    u.var_names_make_unique()
    g = h.groupby(code); u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy(); u.obs["sample"] = "C107"
    u = u[u.obs["n_bins"] >= max(2, k * k // 2)].copy()
    u = coast.pp.filter_units(u, min_counts=200); coast.pp.normalize(u); coast.pp.integrate(u, batch_key="sample")
    coast.tl.pseudostructure(u, early_genes=EARLY, late_genes=LATE, n_starts=7, n_jobs=7)
    y = u.obs["lobule_pos"]
    sc.tl.score_genes(u, LATE, score_name="late", random_state=0); sc.tl.score_genes(u, EARLY, score_name="early", random_state=0)
    rows.append((k * 8, u.n_obs, np.median(np.asarray(u.layers["counts"].sum(1)).ravel()), spearmanr(u.obs["pseudostructure"], y).statistic,
                 abs(spearmanr(u.obsm["X_pca"][:, 0], y).statistic), spearmanr(u.obs["late"] - u.obs["early"], y).statistic))
    print(rows[-1], flush=True)
pd.DataFrame(rows, columns=["tile_um", "tiles", "median_counts", "rho_coast", "rho_pc1", "rho_marker_score"]).to_csv("out/sweep_C107.csv", index=False)
