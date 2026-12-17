"""COAST on Sertoli-only per-tubule pseudobulks (Chakravorty 2026, Cell; figshare 10.6084/m9.figshare.27275226).
Truths: scPrisma angle (theirs) and germ-cell stage class (germ_stage.py; independent of Sertoli expression)."""
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr
import coast

GERM = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"]
ORDER = ["I-III", "IV-VI", "VII-VIII", "IX-X", "XI-XII"]

def load(conditions):
    a = ad.read_h5ad("SertoliGroupedByTubule_UntreatedAndBusulfan_Raw.h5ad")
    a.obs_names = a.obs["Tubule"].astype(str).to_numpy()
    a = a[a.obs["batch"].isin(conditions)].copy()
    a.obs["sample"] = a.obs["batch"].astype(str)
    return a

def fit(a, n_starts=7):
    a = coast.pp.filter_units(a, min_counts=500)
    coast.pp.normalize(a)
    coast.pp.integrate(a, batch_key="sample")
    coast.tl.pseudostructure(a, n_starts=n_starts, n_jobs=n_starts)
    return a

def best_cut(t, ang):
    """Spearman of an open coordinate against a cyclic angle, cutting the cycle where it fits best (1 deg grid, both directions)."""
    return max((spearmanr(t, (s * (ang - c)) % 360).statistic, c, s) for c in range(360) for s in (1, -1))

def germ_rank(t, stage):
    """Spearman of the coordinate against the 5 germ-cell stage classes, best of the 5 cyclic cut points x 2 directions."""
    k = stage.map({s: i for i, s in enumerate(ORDER)}).to_numpy()
    ok = ~np.isnan(k.astype(float))
    return max(spearmanr(t[ok], (s * (k[ok] - c)) % 5).statistic for c in range(5) for s in (1, -1))

if __name__ == "__main__":
    rows = []
    a = fit(load(["0305", "0525"]))
    a.obs[["sample", "AngleFromOrder", "pseudostructure"]].assign(germ_stage=GERM.reindex(a.obs_names)).to_csv("out/untreated_coast.csv")
    t, ang = a.obs["pseudostructure"].to_numpy(), a.obs["AngleFromOrder"].to_numpy()
    r, cut, s = best_cut(t, ang)
    rows.append(("untreated, both mice", a.n_obs, r, germ_rank(t, GERM.reindex(a.obs_names))))
    for m in ["0305", "0525"]:
        k = (a.obs["sample"] == m).to_numpy()
        rows.append((f"untreated, mouse {m} (joint fit)", k.sum(), best_cut(t[k], ang[k])[0], germ_rank(t[k], GERM.reindex(a.obs_names[k]))))
    print(pd.crosstab(GERM.reindex(a.obs_names), pd.cut(a.obs["pseudostructure"], 5)))
    rng = np.random.default_rng(0)
    null = [best_cut(t, rng.permutation(ang))[0] for _ in range(50)]
    rows.append(("null: shuffled angle (max of 50)", a.n_obs, max(null), np.nan))
    pd.DataFrame(rows, columns=["fit", "tubules", "rho_vs_scPrisma_angle", "rho_vs_germ_stage"]).to_csv("out/summary_untreated.csv", index=False)
    print(pd.DataFrame(rows, columns=["fit", "tubules", "rho_angle", "rho_germ"]).round(3).to_string())
