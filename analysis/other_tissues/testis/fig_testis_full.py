"""One figure, testis end to end: section -> tubule masks -> Sertoli per-tubule profiles -> UMAP and curve -> coordinate in
tissue -> check against stage -> genes along the axis -> partial coverage. Data: Chakravorty 2026 (seqFISH+)."""
import numpy as np, pandas as pd, anndata as ad, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from scipy.spatial import ConvexHull
import coast
plt.rcParams.update({"font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
UM = 0.103   # um per pixel: 6.5 um camera pixel / 63x objective
STAGE = {"I-III": "#2a78d6", "IV-VI": "#eb6834", "VII-VIII": "#1baf7a", "IX-X": "#eda100", "XI-XII": "#e87ba4"}
INTER = {"Leydig", "Peritubular", "Peritubular2", "Endothelial", "Macrophage", "Perivascular", "T-cell"}
cells = pd.read_parquet("out/cells_spatial.parquet"); cells = cells[cells["sample"] == "0525"].copy()
cells["x"] *= UM; cells["y"] *= UM
cells["group"] = np.where(cells["CellType"] == "Sertoli", "Sertoli", np.where(cells["CellType"].isin(INTER), "inter", "germ"))
u = ad.read_h5ad("out/untreated_fit.h5ad"); ps = u.obs["pseudostructure"]
germ = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"]
curves = pd.read_csv("out/curves_fig.csv", index_col=[0, 1])
stretch = pd.read_csv("out/stress_stretch.csv")
hulls = {}
for t, g in cells[~cells["tubule"].str.startswith("0_")].groupby("tubule"):
    if len(g) >= 10: P = g[["x", "y"]].to_numpy(); hulls[t] = P[ConvexHull(P).vertices]

def tissue(ax, sub=None, s=0.15):
    c = cells if sub is None else cells[cells["x"].between(*sub[0]) & cells["y"].between(*sub[1])]
    for grp, col, z in [("inter", "#d9d9d9", 1), ("germ", "#9a9a9a", 2), ("Sertoli", "#e34948", 3)]:
        e = c[c["group"] == grp]; ax.scatter(e["x"], e["y"], s=s, c=col, lw=0, rasterized=True, zorder=z)
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
def scalebar(ax, um, frac=0.06):
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); x = x0 + 0.05 * (x1 - x0); y = y0 + frac * (y1 - y0)
    ax.plot([x, x + um], [y, y], c="k", lw=1.5, solid_capstyle="butt", zorder=9)

fig = plt.figure(figsize=(7.2, 4.3))
gs = fig.add_gridspec(2, 4, wspace=0.35, hspace=0.35, left=0.03, right=0.99, top=0.97, bottom=0.13)
# a: whole section
ax = fig.add_subplot(gs[0, 0]); tissue(ax); scalebar(ax, 500)
# b: zoom with tubule masks
zx, zy = (1700, 2500), (1500, 2300)
ax.add_patch(plt.Rectangle((zx[0], zy[0]), zx[1] - zx[0], zy[1] - zy[0], fill=False, ec="k", lw=0.6, zorder=8))
ax = fig.add_subplot(gs[0, 1]); tissue(ax, (zx, zy), s=1.2)
inside = [h for h in hulls.values() if (h[:, 0].mean() > zx[0] - 150) & (h[:, 0].mean() < zx[1] + 150) & (h[:, 1].mean() > zy[0] - 150) & (h[:, 1].mean() < zy[1] + 150)]
ax.add_collection(PolyCollection(inside, facecolors="none", edgecolors="k", linewidths=0.6, zorder=5))
ax.set_xlim(*zx); ax.set_ylim(zy[1], zy[0]); scalebar(ax, 100)
# c: UMAP of per-tubule Sertoli profiles by mouse
ax = fig.add_subplot(gs[0, 2]); U = u.obsm["X_umap"]; rng = np.random.default_rng(0); o = rng.permutation(u.n_obs)
ax.scatter(*U[o].T, s=5, lw=0, c=np.where(u.obs["sample"].to_numpy()[o] == "0305", "#4d4d4d", "#b3b3b3"))
for lab, col in [("Mouse 1", "#4d4d4d"), ("Mouse 2", "#b3b3b3")]: ax.scatter([], [], s=8, c=col, label=lab)
ax.legend(frameon=False, loc="center", handletextpad=0.1, borderpad=0, fontsize=6); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
# d: UMAP with the curve, coloured by the coordinate
ax = fig.add_subplot(gs[0, 3]); from scipy.spatial import cKDTree
near = cKDTree(u.uns["coast"]["nodes"]).query(u.obsm[u.uns["coast"]["use_rep"]])[1]
N = np.array([np.median(U[near == k], 0) for k in range(len(u.uns["coast"]["nodes"])) if (near == k).any()])
ax.scatter(*U[o].T, s=5, lw=0, c=ps.to_numpy()[o], cmap="viridis", vmin=0, vmax=1)
ax.plot(*N.T, c="k", lw=0.9); ax.scatter(*N[[0, -1]].T, s=22, c="k", marker="o", zorder=5)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
# e: coordinate in tissue
ax = fig.add_subplot(gs[1, 0]); tissue(ax, s=0.1)
P, V = zip(*[(h, ps[t]) for t, h in hulls.items() if t in ps.index])
pc = PolyCollection(P, array=np.array(V), cmap="viridis", edgecolors="none", zorder=4); ax.add_collection(pc); scalebar(ax, 500)
cax = ax.inset_axes([0.62, -0.06, 0.36, 0.045]); cb = fig.colorbar(pc, cax=cax, orientation="horizontal", ticks=[0, 1])
cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=5.5, pad=1); cb.set_label("Pseudostructure", fontsize=5.5, labelpad=1)
# f: coordinate vs published stage angle, coloured by germ-cell stage
ax = fig.add_subplot(gs[1, 1]); d = u.obs.assign(germ=germ.reindex(u.obs_names))
for st, col in STAGE.items():
    e = d[d["germ"] == st]; ax.scatter(e["pseudostructure"], e["AngleFromOrder"], s=6, c=col, lw=0.3, edgecolors="white", label=st)
ax.set_xlabel("Pseudostructure"); ax.set_ylabel("Stage angle (°)"); ax.set_yticks([0, 120, 240, 360])
ax.legend(frameon=False, loc="lower right", fontsize=5.5, handletextpad=0.1, borderpad=0, labelspacing=0.2)
# g: genes along the axis (mean of the two mice), z-scored, ordered by peak
ax = fig.add_subplot(gs[1, 2]); M = curves.groupby(level=1).mean()
Z = M.sub(M.mean(1), axis=0).div(M.std(1), axis=0).dropna(); Z = Z.iloc[Z.to_numpy().argmax(1).argsort()]
im = ax.imshow(Z.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
cax = ax.inset_axes([0.64, 1.03, 0.34, 0.035]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-2, 0, 2])
cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=5.5, pad=1); cb.ax.xaxis.set_ticks_position("top"); cb.set_label("")
show = [g for g in ["notch1", "rora", "cux1", "axin2", "ccnd1", "gata1", "dmrt1", "tnfaip3"] if g in Z.index]
ax.set_yticks([list(Z.index).index(g) for g in show], [g.capitalize() for g in show], fontsize=5.5, style="italic"); ax.set_xticks([0, Z.shape[1] - 1], ["0", "1"])
ax.set_xlabel("Pseudostructure"); ax.spines[:].set_visible(False); ax.tick_params(length=0)
# h: partial coverage
ax = fig.add_subplot(gs[1, 3]); x = np.arange(len(stretch))
ax.bar(x - 0.19, stretch["joint_err"], 0.36, color="#2a78d6", label="Joint"); ax.bar(x + 0.19, stretch["alone_err"], 0.36, color="#bbbbbb", label="Alone")
ax.set_xticks(x, [a.replace("-", "–") for a in stretch["arc"]], fontsize=5.5, rotation=35, ha="right", rotation_mode="anchor"); ax.set_ylabel("Median |error|"); ax.set_xlabel("Stages removed (°)")
ax.legend(frameon=False, fontsize=6)
for (r, c_), l in zip([(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3)], "abcdefgh"):
    bb = gs[r, c_].get_position(fig); fig.text(bb.x0 - (0.06 if l == "g" else 0.025), bb.y1 + 0.005, l, fontsize=9, weight="bold", va="bottom")
fig.savefig("out/fig_testis_full.png", dpi=300); fig.savefig("out/fig_testis_full.pdf")
print("genes shown:", show)
