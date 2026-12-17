"""Villus-only tiles, COAST fitted separately inside each stretch of gut (one regional identity per fit)."""
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr
import coast
U = ad.read_h5ad("out/tiles.h5ad")
rows = []
for kind, mask in [("villus only", U.obs["crypt_frac"] == 0), ("all epithelium", U.obs["crypt_frac"] >= 0)]:
    u0 = U[mask.to_numpy()].copy()
    radius = np.hypot(u0.obs["row"] - 455, u0.obs["col"] - 395)
    seg = pd.qcut(radius, 10, labels=False)
    for s in range(10):
        u = u0[(seg == s).to_numpy()].copy()
        u = coast.pp.filter_units(u, min_counts=500); coast.pp.normalize(u); coast.pp.integrate(u, batch_key="sample")
        coast.tl.pseudostructure(u, early_genes=["Olfm4", "Lgr5", "Mki67"], late_genes=["Ada", "Nt5e", "Apoa4"], n_starts=7, n_jobs=7)
        g = u.obs["geo_um"]
        rows.append((kind, s, u.n_obs, spearmanr(u.obs["pseudostructure"], g).statistic, abs(spearmanr(u.obsm["X_pca"][:, 0], g).statistic)))
        print(rows[-1])
R = pd.DataFrame(rows, columns=["units", "segment", "n", "rho_coast", "rho_pc1"]); R.to_csv("out/per_segment.csv", index=False)
print(R.groupby("units")[["rho_coast", "rho_pc1"]].agg(["median", "min", "max"]).round(3))
