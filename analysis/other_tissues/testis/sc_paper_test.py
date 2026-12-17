"""The paper's gene test as they ran it: on single Sertoli cells, each given its tubule's Tubule Angle (Chakravorty 2026
Methods: log1p of counts normalised to 1,000; 6 deg bins; circular moving average over 5 bins; 1,000 angle shuffles;
99% band; called if outside it for >= 50 contiguous degrees). Approximates their Table S2, which we cannot download."""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
B, W, NPERM, RUN = 60, 5, 1000, 9
Xs, A, genes = [], [], None
for f in ["Dataset1_Untreated_WithPositions_WithLabels_raw.h5ad", "Dataset2_Untreated_WithPositions_WithLabels_raw.h5ad"]:
    a = ad.read_h5ad(f); a.var_names = a.var_names.str.lower()
    k = (a.obs["CellType"].astype(str) == "Sertoli").to_numpy() & a.obs["AngleFromOrder"].notna().to_numpy()
    a = a[k]; genes = a.var_names if genes is None else genes; a = a[:, genes]
    X = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    Xs.append(np.log1p(X / np.maximum(X.sum(1, keepdims=True), 1) * 1e3).astype(np.float32)); A.append(a.obs["AngleFromOrder"].to_numpy())
X, ang = np.vstack(Xs), np.concatenate(A)
print("Sertoli cells", X.shape)

def profiles(a):
    b = np.minimum((a // 6).astype(int), B - 1)
    H = sp.csr_matrix((np.ones(len(a), np.float32), (b, np.arange(len(a)))), shape=(B, len(a)))
    n = np.asarray(H.sum(1)); M = np.divide(H @ X, n, out=np.zeros((B, X.shape[1]), np.float32), where=n > 0)
    P = np.concatenate([M[-2:], M, M[:2]])
    return np.lib.stride_tricks.sliding_window_view(P, W, axis=0).mean(-1)

def longest_run(mask):
    m = np.concatenate([mask, mask]); best = np.zeros(mask.shape[1], int); cur = np.zeros_like(best)
    for row in m: cur = np.where(row, cur + 1, 0); best = np.maximum(best, cur)
    return np.minimum(best, mask.shape[0])

real = profiles(ang); rng = np.random.default_rng(0)
null = np.stack([profiles(rng.permutation(ang)) for _ in range(NPERM)])
lo, hi = np.percentile(null, [0.5, 99.5], axis=0)
run = np.maximum(longest_run(real > hi), longest_run(real < lo))
pd.DataFrame({"run_bins_sc": run, "called_sc": run >= RUN}, index=genes).to_csv("out/paper_test_single_cells.csv")
print("called on single cells:", (run >= RUN).sum())
