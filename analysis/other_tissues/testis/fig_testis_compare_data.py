"""COAST ordering vs the original paper's ordering (Chakravorty 2026: scPrisma on whole tubules -> Tubule Angle).
Same gene test on both orderings: the paper's Methods test, ported (their helper functions are not in the deposit):
per-tubule expression normalised to 10,000 and log1p (their tubule-level normalisation), 6 deg bins, circular moving
average over 5 bins, 1,000 shuffles of the angles, 99% noise band per bin; called when the profile stays outside the band
for >= 50 contiguous degrees (9 bins). Ponytail: run on Sertoli per-tubule pseudobulks, not their single Sertoli cells."""
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr, rankdata
from testis_eval import best_cut

B, W, NPERM, RUN = 60, 5, 1000, 9
u = ad.read_h5ad("out/untreated_fit.h5ad")
C = u.layers["counts"]; C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
X = np.log1p(C / C.sum(1, keepdims=True) * 1e4)
genes = u.var_names.to_numpy()
t, ang = u.obs["pseudostructure"].to_numpy(), u.obs["AngleFromOrder"].to_numpy()
r, cut, s = best_cut(t, ang)
paper = (s * (ang - cut)) % 360                        # paper's angle, re-origined at COAST's cut and direction
coast_ang = (rankdata(t) - 0.5) / len(t) * 360         # COAST order -> evenly spaced angles, as the paper converts order
print(f"Spearman COAST vs paper angle {r:.3f}; cut {cut} deg, direction {s}")
for m in ["0305", "0525"]:
    k = (u.obs["sample"] == m).to_numpy(); print(m, round(spearmanr(t[k], paper[k]).statistic, 3))

def profiles(a):
    """60 x genes circular moving average of per-bin means; empty bins -> 0, as in the paper's binning code."""
    b = np.minimum((a // (360 / B)).astype(int), B - 1)
    H = np.zeros((B, len(a))); H[b, np.arange(len(a))] = 1
    n = H.sum(1, keepdims=True); M = np.divide(H @ X, n, out=np.zeros((B, X.shape[1])), where=n > 0)
    P = np.concatenate([M[-(W // 2):], M, M[:W // 2]])
    return np.lib.stride_tricks.sliding_window_view(P, W, axis=0).mean(-1)

def longest_run(mask):
    """Longest circular run of True per column."""
    m = np.concatenate([mask, mask]); best = np.zeros(mask.shape[1], int); cur = np.zeros_like(best)
    for row in m: cur = np.where(row, cur + 1, 0); best = np.maximum(best, cur)
    return np.minimum(best, mask.shape[0])

def call(a, seed):
    real = profiles(a); rng = np.random.default_rng(seed)
    null = np.stack([profiles(rng.permutation(a)) for _ in range(NPERM)])
    lo, hi = np.percentile(null, [0.5, 99.5], axis=0)
    run = np.maximum(longest_run(real > hi), longest_run(real < lo))
    return real, run >= RUN, run

Rp, cp, runp = call(paper, 0)
Rc, cc, runc = call(coast_ang, 1)
corr = np.array([np.corrcoef(Rp[:, j], Rc[:, j])[0, 1] if Rp[:, j].std() > 0 and Rc[:, j].std() > 0 else np.nan for j in range(len(genes))])
res = pd.DataFrame({"called_paper_order": cp, "called_coast_order": cc, "run_bins_paper": runp, "run_bins_coast": runc,
                    "peak_deg_paper": (Rp.argmax(0) + 0.5) * 360 / B, "peak_deg_coast": (Rc.argmax(0) + 0.5) * 360 / B,
                    "profile_r": corr}, index=genes)
tg = pd.concat([pd.read_csv(f"out/test_genes_{m}.csv", index_col=0)["significant"] for m in ["0305", "0525"]], axis=1).all(1)
res["called_coast_nb_both_mice"] = tg.reindex(genes).fillna(False).to_numpy()
res.to_csv("out/compare_paper_genes.csv")
pd.DataFrame(Rp, columns=genes).to_parquet("out/profiles_paper_order.parquet")
pd.DataFrame(Rc, columns=genes).to_parquet("out/profiles_coast_order.parquet")
pd.Series({"rho": r, "cut": cut, "dir": s}).to_csv("out/compare_cut.csv")
print(pd.crosstab(res["called_paper_order"], res["called_coast_order"]))
print(pd.crosstab(res["called_paper_order"], res["called_coast_nb_both_mice"]))
both = res[res["called_paper_order"] & res["called_coast_order"]]
d = np.abs(both["peak_deg_paper"] - both["peak_deg_coast"]); d = np.minimum(d, 360 - d)
print("profile r among genes called by paper order: median", res.loc[cp, "profile_r"].median().round(3), "| peak diff median deg", d.median())
