"""Supplementary figure: the Sertoli program does not advance at an even pace through the seminiferous epithelial cycle.
Top row, context: a section (mouse 0525) with tubules coloured by germ-cell stage; b UMAP of per-tubule Sertoli profiles
with the COAST curve; c the same curve in the space it is fitted in
(Harmonized PCs 1-2 of 50), its 50 ElPiGraph nodes, tubules coloured by germ-cell stage.
Bottom row: d same order: COAST rank vs the original's Tubule Angle (tubule sections are random time points, so the
angle is time). e the same tubules placed evenly (original) and by expression change (COAST), with tubule density
along each axis: crowded = slow change. f share of the cycle's expression change per 30 deg window; measured =
de-noised change between window centroids of Sertoli-enriched genes, no fitted coordinate (testis_speed.py); band =
range of the two mice. Strips: each tubule's germ-cell stage (germ_stage.py)."""
from scipy.spatial import ConvexHull, cKDTree
from matplotlib.collections import PolyCollection
import numpy as np, pandas as pd, anndata as ad, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
STAGE = {"I-III": "#2a78d6", "IV-VI": "#eb6834", "VII-VIII": "#1baf7a", "IX-X": "#eda100", "XI-XII": "#e87ba4"}
MOUSE = {"0305": ("#4d4d4d", "Mouse 1"), "0525": ("#b3b3b3", "Mouse 2")}
u = ad.read_h5ad("out/untreated_fit.h5ad"); o = u.obs
germ = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"].reindex(u.obs_names)
ang, t, m = o["AngleFromOrder"].to_numpy(), o["pseudostructure"].to_numpy(), o["sample"].to_numpy()
t0 = np.median(t[(ang < 10) | (ang > 350)]); s = (t0 - t) % 1            # ends of the open curve meet at the cut
pace = pd.read_csv("out/pace_coast_vs_modelfree.csv", dtype={"mouse": str})

def strip(ax):
    yl = ax.get_ylim(); y = yl[1] + 0.05 * (yl[1] - yl[0])
    ax.scatter(ang, np.full(len(ang), y), marker="|", s=14, lw=0.6, c=[STAGE.get(g, "#ffffff") for g in germ], clip_on=False)
    ax.set_ylim(yl)

UM = 0.103   # um per pixel (6.5 um camera pixel / 63x objective)
INTER = {"Leydig", "Peritubular", "Peritubular2", "Endothelial", "Macrophage", "Perivascular", "T-cell"}
cells = pd.read_parquet("out/cells_spatial.parquet"); cells = cells[cells["sample"] == "0525"].copy(); cells[["x", "y"]] *= UM
fig = plt.figure(figsize=(7.2, 4.7))
gs = fig.add_gridspec(2, 3, wspace=0.42, hspace=0.4, left=0.085, right=0.99, top=0.94, bottom=0.08, height_ratios=[1, 1.15])
# a: section, tubules filled by germ-cell stage
ax = fig.add_subplot(gs[0, 0])
ax.scatter(cells["x"], cells["y"], s=0.1, c=np.where(cells["CellType"].isin(INTER), "#e0e0e0", "#b0b0b0"), lw=0, rasterized=True)
P, C_ = [], []
for tb, g in cells[~cells["tubule"].str.startswith("0_")].groupby("tubule"):
    if len(g) >= 10 and tb in germ.index and germ[tb] in STAGE: p = g[["x", "y"]].to_numpy(); P.append(p[ConvexHull(p).vertices]); C_.append(STAGE[germ[tb]])
ax.add_collection(PolyCollection(P, facecolors=C_, edgecolors="none", zorder=3))
ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
bb = gs[0, 0].get_position(fig); ax.set_position([0.01, bb.y0 - 0.04, bb.x1 - 0.01 + 0.04, bb.height + 0.06])   # section uses the left margin and part of the gap
x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); ax.plot([x0 + 0.05 * (x1 - x0), x0 + 0.05 * (x1 - x0) + 500], [y0 + 0.04 * (y1 - y0)] * 2, c="k", lw=1.5, solid_capstyle="butt")
# b: UMAP with the COAST curve, coloured by the coordinate
ax = fig.add_subplot(gs[0, 1]); U = u.obsm["X_umap"]; o_ = np.random.default_rng(0).permutation(u.n_obs)
near = cKDTree(u.uns["coast"]["nodes"]).query(u.obsm[u.uns["coast"]["use_rep"]])[1]
N = np.array([np.median(U[near == k], 0) for k in range(len(u.uns["coast"]["nodes"])) if (near == k).any()])
sc_ = ax.scatter(*U[o_].T, s=5, lw=0, c=t[o_], cmap="viridis", vmin=0, vmax=1)
ax.plot(*N.T, c="k", lw=0.9); ax.scatter(*N[[0, -1]].T, s=18, c="k", zorder=5)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
cax = ax.inset_axes([0.3, 0.45, 0.4, 0.04]); cb = fig.colorbar(sc_, cax=cax, orientation="horizontal", ticks=[0, 1])
cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=5.5, pad=1); cb.set_label("Pseudostructure", fontsize=5.5, labelpad=1)
# c: the COAST curve (50 nodes) in Harmonized PC1-2, tubules by stage
ax = fig.add_subplot(gs[0, 2]); Hm = u.obsm["X_harmony"]
ax.scatter(Hm[o_, 0], Hm[o_, 1], s=5, lw=0, c=[STAGE.get(g, "#dddddd") for g in germ.to_numpy()[o_]], alpha=0.8)
Nd = u.uns["coast"]["nodes"][np.argsort(u.uns["coast"]["node_pseudostructure"])]   # the 50 ElPiGraph nodes, in curve order
ax.plot(Nd[:, 0], Nd[:, 1], c="k", lw=0.7); ax.scatter(Nd[:, 0], Nd[:, 1], s=5, c="k", zorder=5); ax.scatter(*Nd[[0, -1], :2].T, s=18, c="k", zorder=6)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("Harmonized PC1"); ax.set_ylabel("Harmonized PC2"); ax.set_aspect("equal", adjustable="datalim")
sub = gs[1, 1].subgridspec(2, 1, height_ratios=[0.6, 1], hspace=0.08)   # e: placement strip above tubule density
axs = [fig.add_subplot(gs[1, 0]), fig.add_subplot(sub[1]), fig.add_subplot(gs[1, 2])]
# shares of the cycle's total expression change per 30 deg window (window-boundary steps, both mice)
pace["meas"] = pace["speed"] / pace.groupby("mouse")["speed"].transform("sum")
pace["coast"] = pace["coast_step"]; pace["even"] = 1 / 12
pace["x"] = pace["boundary"].replace(0, 360)
METH = [("meas", "k", "Measured"), ("coast", "#2a78d6", "COAST"), ("even", "#eb6834", "scPrisma (even spacing)")]
wide = {k: pace.pivot(index="x", columns="mouse", values=k).sort_index() for k, _, _ in METH}
# d: same order: each tubule's rank under COAST (from stage-I onset) against its rank under the original (Tubule Angle)
ax = axs[0]; from scipy.stats import spearmanr, rankdata
rk = (rankdata(s) - 0.5) / len(s) * 360
for k_, (col, lab) in MOUSE.items():
    q = m == k_; ax.scatter(ang[q], rk[q], s=4, c=col, lw=0, label=lab, rasterized=True)
ax.plot([0, 360], [0, 360], c="#bbbbbb", lw=0.6, zorder=0)
dd = np.abs(ang - rk); dd = np.minimum(dd, 360 - dd)
ax.text(0.96, 0.04, f"median |Δ| = {np.median(dd):.0f}°", transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
ax.set_xlim(0, 360); ax.set_ylim(0, 360); ax.set_aspect("equal"); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_yticks([0, 90, 180, 270, 360])
ax.set_xlabel("Order, scPrisma (°)"); ax.set_ylabel("Order, COAST (°)"); ax.legend(frameon=False, fontsize=5.5, loc="upper left", handletextpad=0.1, markerscale=1.5); strip(ax)
# e: placement: the same tubules spaced evenly (original) and by expression change (COAST); density below
ax = axs[1]; po = (rankdata(ang) - 0.5) / len(ang) * 360; pc = s * 360; cs = np.array([STAGE.get(g, "#cccccc") for g in germ])
top = fig.add_subplot(sub[0]); sel = np.random.default_rng(0).permutation(len(s))[:300]
for i in sel:
    if abs(po[i] - pc[i]) < 180: top.plot([po[i], pc[i]], [1, 0], c=cs[i], lw=0.25, alpha=0.6)
top.scatter(po, np.ones_like(po), marker="|", s=25, c=cs, lw=0.4); top.scatter(pc, np.zeros_like(pc), marker="|", s=25, c=cs, lw=0.4)
top.set_xlim(0, 360); top.set_ylim(-0.2, 1.2); top.set_xticks([]); top.set_yticks([0, 1], ["COAST", "scPrisma"]); top.tick_params(length=0)
top.spines[["bottom", "left"]].set_visible(False)
bins = np.linspace(0, 360, 25)
for v, c_, ls in [(po, "#eb6834", "--"), (pc, "#2a78d6", "-")]:
    h_, _ = np.histogram(v, bins, density=True); ax.step(bins, np.r_[h_, h_[-1]] * 360, where="post", c=c_, lw=1.2, ls=ls)
ax.set_xlim(0, 360); ax.set_ylim(0, None); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Position along axis (°)"); ax.set_ylabel("Tubule density (relative)")
ax.legend([plt.Line2D([], [], c="#2a78d6"), plt.Line2D([], [], c="#eb6834", ls="--")], ["COAST", "scPrisma"], frameon=False, fontsize=5.5, loc="upper center", handlelength=1.6)
# f: germ-cell stage as the clock (independent of both orderings): change per unit time between consecutive stages,
# relative to an even pace (1). Stage duration = share of that mouse's tubules in the stage (random-time sampling).
ax = axs[2]; S = list(STAGE); C_ = u.layers["counts"]; C_ = C_.toarray() if hasattr(C_, "toarray") else np.asarray(C_)
spec = pd.read_csv("out/sertoli_vs_germ.csv", index_col=0).iloc[:, 0].reindex(u.var_names)
keep = (spec > 1).to_numpy() & (C_.sum(0) >= 200)
X = np.log1p(C_ / C_.sum(1, keepdims=True) * 1e4)[:, keep]; X = (X - X.mean(0)) / X.std(0)
gs_ = germ.to_numpy(); rng = np.random.default_rng(0); R = {"meas": [], "coast": [], "even": []}
for k_ in MOUSE:
    idx = [np.flatnonzero((m == k_) & (gs_ == st)) for st in S]; f = np.array([len(i) for i in idx]) / sum(len(i) for i in idx)
    dt = np.array([(f[b] + f[(b + 1) % 5]) / 2 for b in range(5)])
    cen = [X[i].mean(0) for i in idx]
    nz = [np.mean([np.linalg.norm(X[p[:len(p) // 2]].mean(0) - X[p[len(p) // 2:]].mean(0)) / 2 for p in (rng.permutation(i) for _ in range(200))]) for i in idx]
    d = np.array([np.sqrt(max(np.linalg.norm(cen[(b + 1) % 5] - cen[b]) ** 2 - nz[b] ** 2 - nz[(b + 1) % 5] ** 2, 0)) for b in range(5)])
    sm = np.array([np.angle(np.mean(np.exp(2j * np.pi * s[i]))) / (2 * np.pi) % 1 for i in idx]); ds = np.array([(sm[(b + 1) % 5] - sm[b]) % 1 for b in range(5)])   # circular mean: XI-XII straddles the 0/1 join
    am = np.array([np.median(po[i]) for i in idx]) / 360; da = np.array([(am[(b + 1) % 5] - am[b]) % 1 for b in range(5)])
    R["meas"].append(d / d.sum() / dt); R["coast"].append(ds / ds.sum() / dt); R["even"].append(da / da.sum() / dt)
xs = np.arange(5); off = {"meas": -0.17, "coast": 0.17}
for k, col, lab in METH[:2]:
    v = np.array(R[k]); ax.bar(xs + off[k], v.mean(0), 0.32, color=col, alpha=0.85 if k != "meas" else 0.75, lw=0)
    for row in v: ax.scatter(xs + off[k], row, s=5, c="white", edgecolors=col, lw=0.6, zorder=3)
ax.axhline(1, c="#eb6834", lw=1.2, ls="--")   # scPrisma spaces tubules evenly: even pace by construction
ax.set_xticks(xs, [f"{S[b]}→\n{S[(b + 1) % 5]}" for b in range(5)], fontsize=5.2); ax.set_xlim(-0.5, 4.5)
ax.set_ylabel("Expression distance per unit time\n(relative to even pace)")
ax.legend([plt.Rectangle((0, 0), 1, 1, color="k", alpha=0.75), plt.Rectangle((0, 0), 1, 1, color="#2a78d6"), plt.Line2D([], [], c="#eb6834", ls="--")], ["Direct: stage-to-stage change", "COAST", "scPrisma (even spacing)"], frameon=False, fontsize=5.5, loc="upper right", handlelength=1.4); ax.set_ylim(0, 2.1)
for b in range(5): print(S[b], "->", S[(b+1)%5], {k: np.round(np.array(R[k])[:, b], 2).tolist() for k in R})
h = [plt.Line2D([], [], marker="s", ls="", c=c, ms=4) for c in STAGE.values()]
fig.legend(h, list(STAGE), loc="upper center", ncol=5, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 1.0), handletextpad=0.1, columnspacing=0.8)
for k, l in enumerate("abcdef"):
    bb = gs[k // 3, k % 3].get_position(fig); fig.text(bb.x0 - 0.065, bb.y1 + (0.005 if k < 3 else 0.04), l, fontsize=9, weight="bold")
fig.savefig("out/fig_supp_testis_pace_stage.png", dpi=300); fig.savefig("out/fig_supp_testis_pace_stage.pdf")
