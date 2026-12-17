"""COAST on 32 um epithelial tiles of the 10x mouse ileum Visium HD; truth = geodesic distance from the crypt base (never shown to COAST)."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from scipy.stats import spearmanr
import coast

def run(u, label):
    u = coast.pp.filter_units(u.copy(), min_counts=500)
    coast.pp.normalize(u)
    coast.pp.integrate(u, batch_key="sample")
    coast.tl.pseudostructure(u, early_genes=["Olfm4", "Lgr5", "Mki67"], late_genes=["Ada", "Nt5e", "Apoa4"], n_starts=7, n_jobs=7)
    pc1 = u.obsm["X_pca"][:, 0]
    r = spearmanr(u.obs["pseudostructure"], u.obs["geo_um"]).statistic
    rp = abs(spearmanr(pc1, u.obs["geo_um"]).statistic)
    print(f"{label}: tiles {u.n_obs}  rho(COAST, geodesic) = {r:.3f}   |rho(PC1, geodesic)| = {rp:.3f}")
    return u, (label, u.n_obs, r, rp)

U = ad.read_h5ad("out/tiles.h5ad")
rows = []
u, row = run(U, "crypt-villus, all epithelium"); rows.append(row)
u.obs[["geo_um", "crypt_frac", "row", "col", "pseudostructure"]].to_csv("out/coast_all.csv")
v, row = run(U[(U.obs["crypt_frac"] == 0).to_numpy()], "villus only (no crypt bins)"); rows.append(row)
v.obs[["geo_um", "row", "col", "pseudostructure"]].to_csv("out/coast_villus.csv")
pd.DataFrame(rows, columns=["units", "n", "rho_coast", "rho_pc1"]).to_csv("out/summary.csv", index=False)
