"""Curve features restricted to genes not enriched in the authors' macrophage, mesenchymal or endothelial bins (hepatocyte mean >= 0.8x each) (cell-type labels only; no position information). Same tiles and COAST settings as before; tile sizes 24-64 um."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
EARLY, LATE = ["SDS", "HAL", "CYP2F1", "ASS1"], ["CYP2E1", "GLUL", "CYP1A2", "OAT"]
lib = np.asarray(X.sum(1)).ravel(); N = sparse.diags(1e4 / np.maximum(lib, 1)) @ X
is_hep = (o["broad_anno"] == "Hepatocytes").to_numpy()
mh = np.asarray(N[is_hep].mean(0)).ravel(); keep = mh > 0.05
for grp in ["Myeloid", "Mesenchyme", "Endothelia"]:   # spread through the lobule; cholangiocytes are portal-only, so not used
    keep &= mh >= 0.8 * np.asarray(N[(o["broad_anno"] == grp).to_numpy()].mean(0)).ravel()
hep_genes = genes[keep]
print("hepatocyte genes", len(hep_genes), "e.g.", list(hep_genes[:10]))
pd.Series(hep_genes).to_csv("out/hepatocyte_genes.csv", index=False)
h0 = o[is_hep]; Xh = X[np.flatnonzero(is_hep)]; rows = []
def fold_flag(t, m):
    d = pd.Series(m).groupby(pd.qcut(t, 10, labels=False)).median().to_numpy(); return 1 - abs(d[-1] - d[0]) / (d.max() - d.min())
for k in (3, 4, 6, 8):
    h = h0.copy(); h["tile"] = (h["row"] // k).astype(str) + "_" + (h["col"] // k).astype(str); code, tl = pd.factorize(h["tile"])
    u = ad.AnnData((sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h))))) @ Xh).tocsr(), obs=pd.DataFrame(index=tl), var=pd.DataFrame(index=genes)); u.var_names_make_unique()
    g = h.groupby(code); u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy(); u.obs["sample"] = "C107"
    u.obs["row"] = g["row"].mean().to_numpy(); u.obs["col"] = g["col"].mean().to_numpy()
    u = u[u.obs["n_bins"] >= k * k // 2].copy(); u = coast.pp.filter_units(u, min_counts=200); coast.pp.normalize(u)
    sc.tl.score_genes(u, LATE, score_name="late", random_state=0); sc.tl.score_genes(u, EARLY, score_name="early", random_state=0)
    v = u[:, u.var_names.isin(hep_genes)].copy()
    coast.pp.integrate(v, batch_key="sample")
    coast.tl.pseudostructure(v, early_genes=EARLY, late_genes=LATE, n_starts=7, n_jobs=7)
    t = v.obs["pseudostructure"].to_numpy(); y = v.obs["lobule_pos"].to_numpy()
    rows.append((k * 8, v.n_obs, spearmanr(t, y).statistic, abs(spearmanr(v.obsm["X_pca"][:, 0], y).statistic),
                 spearmanr(v.obs["late"] - v.obs["early"], y).statistic, fold_flag(t, (v.obs["late"] - v.obs["early"]).to_numpy())))
    print(rows[-1], flush=True)
    v.obs[["lobule_pos", "row", "col", "pseudostructure", "late", "early"]].to_csv(f"out/coast_hepgenes_{k*8}um.csv")
pd.DataFrame(rows, columns=["tile_um", "tiles", "rho_coast", "rho_pc1", "rho_marker_score", "fold_flag"]).to_csv("out/sweep_hepgenes_C107.csv", index=False)
