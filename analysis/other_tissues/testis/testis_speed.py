"""How fast does the Sertoli program change around the cycle? The paper converts order to evenly spaced angles, which
assumes, and so hides, any variation in rate. Tubule cross-sections are random time points (paper, Moran's I), so the
paper's Tubule Angle is a time axis; the rate is expression change per degree.
Model-free estimate (no COAST): per mouse, 12 windows of 30 deg of the paper's angle; centroid of log-normalised
Sertoli-enriched genes (>= 2x Sertoli vs germ cells, so spillover from the changing germ cells is excluded); speed =
distance between consecutive window centroids, de-noised by subtracting the split-half distance within windows
(sqrt(d^2 - noise^2)). Compared with COAST's coordinate gained per window."""
import numpy as np, pandas as pd, anndata as ad
u = ad.read_h5ad("out/untreated_fit.h5ad"); o = u.obs
C = u.layers["counts"]; C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
spec = pd.read_csv("out/sertoli_vs_germ.csv", index_col=0).iloc[:, 0].reindex(u.var_names)
keep = (spec > 1).to_numpy() & (C.sum(0) >= 200)
X = np.log1p(C / C.sum(1, keepdims=True) * 1e4)[:, keep]; X = (X - X.mean(0)) / X.std(0)
ang, t, m = o["AngleFromOrder"].to_numpy(), o["pseudostructure"].to_numpy(), o["sample"].to_numpy()
W = 30; edges = np.arange(0, 361, W); rng = np.random.default_rng(0); rows = []
for k in ["0305", "0525"]:
    s = m == k; idx = [np.flatnonzero(s & (ang >= lo) & (ang < hi)) for lo, hi in zip(edges[:-1], edges[1:])]
    cen = np.stack([X[i].mean(0) for i in idx])
    noise = []
    for i in idx:   # split-half distance: noise in a centroid of this size
        h = [np.linalg.norm(X[p[: len(p) // 2]].mean(0) - X[p[len(p) // 2:]].mean(0)) / 2 for p in (rng.permutation(i) for _ in range(200))]
        noise.append(np.mean(h))
    tmed = np.array([np.median(t[i]) for i in idx])
    for b in range(len(idx)):
        n = (b + 1) % len(idx); d = np.linalg.norm(cen[n] - cen[b]); nz = np.hypot(noise[b], noise[n])
        dt = abs(tmed[n] - tmed[b]); dt = min(dt, 1 - dt) if False else dt
        rows.append((k, f"{edges[b]}-{edges[b] + 2 * W}", len(idx[b]), np.sqrt(max(d ** 2 - nz ** 2, 0)), d, nz, dt))
r = pd.DataFrame(rows, columns=["mouse", "window_pair", "n", "speed", "raw_dist", "noise", "coast_step"])
r.to_csv("out/sertoli_speed.csv", index=False)
print("genes used:", keep.sum())
p = r.pivot(index="window_pair", columns="mouse", values="speed").reindex(r["window_pair"].unique())
p["coast_0305"] = r[r.mouse == "0305"].set_index("window_pair")["coast_step"]; p["coast_0525"] = r[r.mouse == "0525"].set_index("window_pair")["coast_step"]
print(p.round(2).to_string())
print("mouse agreement (speed):", round(np.corrcoef(p["0305"], p["0525"])[0, 1], 2),
      "| speed vs COAST step:", round(np.corrcoef(p[["0305", "0525"]].mean(1), p[["coast_0305", "coast_0525"]].mean(1))[0, 1], 2))
