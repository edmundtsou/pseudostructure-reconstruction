"""Does the fold go away with a stiffer / shorter curve? Also a truth-free fold flag: is the known-marker score monotone along the coordinate?"""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
EARLY, LATE = ["SDS", "HAL", "CYP2F1", "ASS1"], ["CYP2E1", "GLUL", "CYP1A2", "OAT"]
hep = (o["broad_anno"] == "Hepatocytes").to_numpy(); h0 = o[hep]; Xh = X[np.flatnonzero(hep)]
def tiles(k):
    h = h0.copy(); h["tile"] = (h["row"] // k).astype(str) + "_" + (h["col"] // k).astype(str); code, tl = pd.factorize(h["tile"])
    u = ad.AnnData((sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h))))) @ Xh).tocsr(), obs=pd.DataFrame(index=tl), var=pd.DataFrame(index=genes)); u.var_names_make_unique()
    g = h.groupby(code); u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy(); u.obs["sample"] = "C107"
    u = u[u.obs["n_bins"] >= k * k // 2].copy(); u = coast.pp.filter_units(u, min_counts=200); coast.pp.normalize(u); coast.pp.integrate(u, batch_key="sample")
    sc.tl.score_genes(u, LATE, score_name="late", random_state=0); sc.tl.score_genes(u, EARLY, score_name="early", random_state=0)
    return u
def fold_flag(t, m):   # fraction of the marker-score range lost to non-monotonicity along the coordinate (decile medians)
    d = pd.Series(m).groupby(pd.qcut(t, 10, labels=False)).median().to_numpy()
    return 1 - abs(d[-1] - d[0]) / (d.max() - d.min())
rows = []
for k in (4, 8):
    u = tiles(k); y = u.obs["lobule_pos"]; m = (u.obs["late"] - u.obs["early"]).to_numpy()
    for nn, mu in [(50, 0.1), (50, 1.0), (50, 10.0), (20, 0.1), (10, 0.1), (5, 0.1)]:
        coast.tl.pseudostructure(u, early_genes=EARLY, late_genes=LATE, n_nodes=nn, mu=mu, n_starts=7, n_jobs=7)
        t = u.obs["pseudostructure"].to_numpy()
        rows.append((k * 8, nn, mu, spearmanr(t, y).statistic, fold_flag(t, m))); print(rows[-1], flush=True)
pd.DataFrame(rows, columns=["tile_um", "n_nodes", "mu", "rho_truth", "fold_flag"]).to_csv("out/stiffness_C107.csv", index=False)
