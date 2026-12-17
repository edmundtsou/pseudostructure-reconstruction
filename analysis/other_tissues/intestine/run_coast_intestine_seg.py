"""As run_coast_intestine.py, but each stretch of gut (5 bands of Swiss-roll radius = position along the gut) is a sample for
Harmony, as each specimen is in the kidney: the gut's proximal-distal identity is integrated out, villus height is left."""
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr
import coast

def run(u, label, n_seg):
    u = u.copy()
    radius = np.hypot(u.obs["row"] - 455, u.obs["col"] - 395)
    u.obs["sample"] = pd.qcut(radius, n_seg, labels=[f"seg{i}" for i in range(n_seg)]).astype(str) if n_seg > 1 else "ileum"
    u = coast.pp.filter_units(u, min_counts=500)
    coast.pp.normalize(u)
    coast.pp.integrate(u, batch_key="sample")
    coast.tl.pseudostructure(u, early_genes=["Olfm4", "Lgr5", "Mki67"], late_genes=["Ada", "Nt5e", "Apoa4"], n_starts=7, n_jobs=7)
    t, g = u.obs["pseudostructure"], u.obs["geo_um"]
    within = np.mean([spearmanr(t[u.obs["sample"] == s], g[u.obs["sample"] == s]).statistic for s in u.obs["sample"].unique()])
    pc1 = abs(spearmanr(u.obsm["X_pca"][:, 0], g).statistic)
    print(f"{label}, {n_seg} segment(s): n={u.n_obs} rho={spearmanr(t, g).statistic:.3f} mean within-segment rho={within:.3f} |rho PC1|={pc1:.3f}")
    return u

U = ad.read_h5ad("out/tiles.h5ad")
for n in (1, 5, 10):
    run(U, "all epithelium", n)
    v = run(U[(U.obs["crypt_frac"] == 0).to_numpy()], "villus only", n)
    v.obs[["geo_um", "row", "col", "sample", "pseudostructure"]].to_csv(f"out/coast_villus_seg{n}.csv")
