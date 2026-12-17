"""Liver with COAST's own pipeline: leiden -> label_clusters (hepatocyte vs non-parenchymal panels) -> drop 'other' -> re-integrate
on non-NPC-enriched genes -> curve. Same truth as before (geometric lobule position, never shown to COAST)."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
import coast
o = pd.read_parquet("out/bins_truth.parquet"); X = sparse.load_npz("out/X.npz"); genes = pd.read_csv("out/genes.csv").iloc[:, 0].to_numpy()
hep_genes = set(pd.read_csv("out/hepatocyte_genes.csv").iloc[:, 0])
EARLY, LATE = ["SDS", "HAL", "CYP2F1", "ASS1"], ["CYP2E1", "GLUL", "CYP1A2", "OAT"]
PANELS = {"hepatocyte": ["ALB", "APOA1", "APOC3", "SERPINA1", "TF", "HP", "FGB", "AHSG"],
          "other": ["CD163", "C1QA", "C1QB", "MARCO", "CD68", "VWF", "STAB2", "DCN", "COL1A1", "PTPRC", "KRT7", "KRT19"]}
is_hep = (o["broad_anno"] == "Hepatocytes").to_numpy(); h0 = o[is_hep]; Xh = X[np.flatnonzero(is_hep)]
def fold_flag(t, m):
    d = pd.Series(m).groupby(pd.qcut(t, 10, labels=False)).median().to_numpy(); return 1 - abs(d[-1] - d[0]) / (d.max() - d.min())
rows = []
for NPC, k in [(n, 8) for n in (2, 5, 10, 20)]:
    h = h0.copy(); h["tile"] = (h["row"] // k).astype(str) + "_" + (h["col"] // k).astype(str); code, tl = pd.factorize(h["tile"])
    u = ad.AnnData((sparse.csr_matrix((np.ones(len(h)), (code, np.arange(len(h))))) @ Xh).tocsr(), obs=pd.DataFrame(index=tl), var=pd.DataFrame(index=genes)); u.var_names_make_unique()
    g = h.groupby(code); u.obs["lobule_pos"] = g["lobule_pos"].mean().to_numpy(); u.obs["n_bins"] = g.size().to_numpy(); u.obs["sample"] = "C107"
    u = u[u.obs["n_bins"] >= k * k // 2].copy(); u = coast.pp.filter_units(u, min_counts=200); coast.pp.normalize(u)
    coast.pp.integrate(u, batch_key="sample"); sc.tl.leiden(u, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    coast.tl.label_clusters(u, panels=PANELS)
    v = u[u.obs["label"] == "hepatocyte"].copy()
    sc.tl.score_genes(v, LATE, score_name="late", random_state=0); sc.tl.score_genes(v, EARLY, score_name="early", random_state=0)
    v = v[:, v.var_names.isin(hep_genes)].copy(); coast.pp.integrate(v, batch_key="sample", n_pcs=NPC)
    coast.tl.pseudostructure(v, early_genes=EARLY, late_genes=LATE, n_starts=7, n_jobs=7)
    t, y, m = v.obs["pseudostructure"].to_numpy(), v.obs["lobule_pos"].to_numpy(), (v.obs["late"] - v.obs["early"]).to_numpy()
    rows.append((NPC, k * 8, u.n_obs, v.n_obs, spearmanr(t, y).statistic, abs(spearmanr(v.obsm["X_pca"][:, 0], y).statistic), spearmanr(m, y).statistic, fold_flag(t, m)))
    print(rows[-1], "truth by decile", pd.Series(y).groupby(pd.qcut(t, 10, labels=False)).median().round(2).tolist(), flush=True)
pd.DataFrame(rows, columns=["n_pcs", "tile_um", "tiles", "kept", "rho_coast", "rho_pc1", "rho_marker", "fold_flag"]).to_csv("out/npcs_C107.csv", index=False)
