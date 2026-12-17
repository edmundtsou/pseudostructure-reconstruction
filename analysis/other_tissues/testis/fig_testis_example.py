"""One gene COAST finds that the original analysis misses: Elf1 in Sertoli cells.
Left: per-tubule Sertoli expression along the pseudostructure, both mice, with COAST's NB GAM fit per mouse; rug = tubule
germ-cell stage. Right: the paper's own test (single Sertoli cells, Tubule Angle, 6 deg bins, 5-bin moving average,
99% band from 1,000 shuffles); it needs >= 50 contiguous degrees outside the band."""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import coast
plt.rcParams.update({"font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
G = "elf1"
STAGE = {"I-III": "#2a78d6", "IV-VI": "#eb6834", "VII-VIII": "#1baf7a", "IX-X": "#eda100", "XI-XII": "#e87ba4"}
MOUSE = {"0305": "#4d4d4d", "0525": "#b3b3b3"}
u = ad.read_h5ad("out/untreated_fit.h5ad"); germ = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"]
C = u.layers["counts"]; C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
cp = C[:, list(u.var_names).index(G)] / C.sum(1) * 1e4
fit = coast.tl.fit_curves(u, [G], sample_key="sample")
grid = fit.columns.astype(float)

# the paper's test on single Sertoli cells
v, ang = [], []
for f in ["Dataset1_Untreated_WithPositions_WithLabels_raw.h5ad", "Dataset2_Untreated_WithPositions_WithLabels_raw.h5ad"]:
    a = ad.read_h5ad(f); a.var_names = a.var_names.str.lower()
    k = (a.obs["CellType"].astype(str) == "Sertoli").to_numpy() & a.obs["AngleFromOrder"].notna().to_numpy()
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X); lib = np.asarray(X[k].sum(1)).ravel()
    v.append(np.log1p(np.asarray(X[k][:, list(a.var_names).index(G)].todense()).ravel() / np.maximum(lib, 1) * 1e3))
    ang.append(a.obs["AngleFromOrder"].to_numpy()[k])
v, ang = np.concatenate(v), np.concatenate(ang)
def prof(a):
    b = np.minimum((a // 6).astype(int), 59); s = np.bincount(b, v, 60); n = np.bincount(b, minlength=60)
    M = np.divide(s, n, out=np.zeros(60), where=n > 0); return np.convolve(np.r_[M[-2:], M, M[:2]], np.ones(5) / 5, "valid")
real = prof(ang); rng = np.random.default_rng(0)
lo, hi = np.percentile(np.stack([prof(rng.permutation(ang)) for _ in range(1000)]), [0.5, 99.5], 0)
def longest(mask):
    best = cur = 0
    for e in np.r_[mask, mask]: cur = cur + 1 if e else 0; best = max(best, cur)
    return min(best, 60)
run = max(longest(real > hi), longest(real < lo))

fig, axs = plt.subplots(1, 2, figsize=(4.6, 1.9), gridspec_kw={"wspace": 0.45, "left": 0.1, "right": 0.98, "top": 0.88, "bottom": 0.22})
ax = axs[0]
for m, col in MOUSE.items():
    k = (u.obs["sample"] == m).to_numpy()
    ax.scatter(u.obs["pseudostructure"][k], np.log2(np.maximum(cp[k], 0.5)), s=4, c=col, lw=0, alpha=0.8)
    ax.plot(grid, fit.loc[(m, G)].to_numpy(float), c=col, lw=1.6, label=f"Mouse {1 if m == '0305' else 2}")
    ax.plot(grid, fit.loc[(m, G)].to_numpy(float), c="k", lw=0.4)
yl = ax.get_ylim(); top = yl[1] + 0.06 * (yl[1] - yl[0])
st = germ.reindex(u.obs_names)
ax.scatter(u.obs["pseudostructure"], np.full(u.n_obs, top), marker="|", s=14, lw=0.6, c=[STAGE.get(s, "#ffffff") for s in st], clip_on=False)
ax.set_ylim(yl); ax.set_xlabel("Pseudostructure"); ax.set_ylabel(f"$\\it{{{G.capitalize()}}}$ (log2 CP10k)")
ax.legend(frameon=False, fontsize=5.5, loc="lower left", handlelength=1.2)
ax = axs[1]; x = np.arange(60) * 6 + 3
ax.fill_between(x, lo, hi, color="#d9d9d9", lw=0); ax.plot(x, real, c="#eb6834", lw=1.2)
out = (real > hi) | (real < lo); ax.scatter(x[out], real[out], s=6, c="#eb6834", zorder=3)
ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Tubule angle, Chakravorty (°)"); ax.set_ylabel("Single Sertoli cells (log1p)")
ax.text(0.03, 0.97, f"{run * 6}° outside band (needs ≥ 50°)", transform=ax.transAxes, va="top", fontsize=5.5)
for ax, l in zip(axs, "ab"): ax.text(-0.22, 1.08, l, transform=ax.transAxes, fontsize=9, weight="bold")
fig.savefig("out/fig_testis_example.png", dpi=300); fig.savefig("out/fig_testis_example.pdf")
print("run bins", run, "| fit fold change per mouse:", {m: round(2 ** (fit.loc[(m, G)].max() - fit.loc[(m, G)].min()), 2) for m in MOUSE},
      "| peak pseudostructure:", {m: round(grid[np.nanargmax(fit.loc[(m, G)].to_numpy(float))], 2) for m in MOUSE})
print(pd.crosstab(pd.cut(u.obs["pseudostructure"], 5), st))
