"""Supplementary figure: the testis seminiferous epithelial cycle (repeated tubules, known answer).
Top row: a section (mouse 0525) with tubules coloured by germ-cell stage; b the COAST curve (50 ElPiGraph nodes) in the
space it is fitted in (Harmonized PCs 1-2 of 50), tubules coloured by germ-cell stage; c partial coverage: stages
removed from mouse 1, which is placed jointly with mouse 2, error against the scPrisma angle (testis_partial_compare.py).
Bottom row: d same order: COAST rank vs the scPrisma Tubule Angle (tubule sections are random time points, so the
angle is time). e the same tubules placed evenly (scPrisma) and by expression change (COAST), with tubule density
along each axis: crowded = slow change. f expression distance per 30 deg window, fraction of the cycle total; direct =
de-noised change between window centroids of Sertoli-enriched genes, no fitted curve (testis_speed.py); COAST steps
from testis_cyclic.py; band = range of the two mice. Strips: each tubule's germ-cell stage (germ_stage.py)."""
from scipy.spatial import ConvexHull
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
# b: the COAST curve (50 nodes) in Harmonized PC1-2, the space it is fitted in; tubules by stage
ax = fig.add_subplot(gs[0, 1]); Hm = u.obsm["X_harmony"]; o_ = np.random.default_rng(0).permutation(u.n_obs)
ax.scatter(Hm[o_, 0], Hm[o_, 1], s=5, lw=0, c=[STAGE.get(g, "#dddddd") for g in germ.to_numpy()[o_]], alpha=0.8)
Nd = u.uns["coast"]["nodes"][np.argsort(u.uns["coast"]["node_pseudostructure"])]   # the 50 ElPiGraph nodes, in curve order
ax.plot(Nd[:, 0], Nd[:, 1], c="k", lw=0.7); ax.scatter(Nd[:, 0], Nd[:, 1], s=5, c="k", zorder=5); ax.scatter(*Nd[[0, -1], :2].T, s=18, c="k", zorder=6)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("Harmonized PC1"); ax.set_ylabel("Harmonized PC2"); ax.set_aspect("equal", adjustable="datalim")
# c: partial coverage (stability): stages removed from mouse 1, which is placed jointly with mouse 2; error of mouse 1
# against the scPrisma angle, read through mouse 2 (testis_partial_compare.py); whiskers = scPrisma seeds
ax = fig.add_subplot(gs[0, 2]); pc = pd.read_csv("out/partial_compare.csv", keep_default_na=False); pc["deg"] = pc["err"] * 360
pc = pc[pc["fit"].isin(["joint", "full"])]; arcs = ["None", "0-120", "120-240", "240-360", "60-240"]; xb = np.arange(len(arcs))
for off, (meth, col) in zip((-0.19, 0.19), [("COAST", "#2a78d6"), ("scPrisma", "#eb6834")]):
    g_ = pc[pc["method"] == meth].groupby("arc")["deg"]; med, lo_, hi_ = (g_.agg(f).reindex(arcs).to_numpy() for f in ("median", "min", "max"))
    ax.bar(xb + off, med, 0.36, color=col, label=meth)
    if meth == "scPrisma": ax.errorbar(xb + off, med, yerr=[med - lo_, hi_ - med], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
ax.set_xticks(xb, ["none"] + [a.replace("-", "–") for a in arcs[1:]], fontsize=4.8)
ax.set_ylabel("Stage error, mouse 1 (°)"); ax.set_xlabel("Stages removed from mouse 1 (°)"); ax.legend(frameon=False, fontsize=5.5, loc="upper left")
sub = gs[1, 1].subgridspec(2, 1, height_ratios=[0.6, 1], hspace=0.08)   # e: placement strip above tubule density
axs = [fig.add_subplot(gs[1, 0]), fig.add_subplot(sub[1]), fig.add_subplot(gs[1, 2])]
# shares of the cycle's total expression change per 30 deg window (window-boundary steps, both mice)
pace["meas"] = pace["speed"] / pace.groupby("mouse")["speed"].transform("sum")
pace["coast"] = pace["coast_step"]; pace["even"] = 1 / 12
pace["x"] = pace["boundary"].replace(0, 360)
METH = [("meas", "k", "Direct: window-to-window change"), ("coast", "#2a78d6", "COAST"), ("even", "#eb6834", "scPrisma (even spacing)")]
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
# f: share of expression change per 30 deg window
ax = axs[2]
for k, col, lab in METH:
    w = wide[k]; x = np.r_[0, w.index]; f_ = lambda fn: np.r_[fn(w.iloc[-1:], 1), fn(w, 1)]
    ax.fill_between(x, f_(np.min), f_(np.max), color=col, alpha=0.2, lw=0)
    ax.plot(x, f_(np.mean), c=col, lw=1.3, ls="--" if k == "even" else "-", marker="" if k == "even" else "o", ms=2.5)
ax.set_xlim(0, 360); ax.set_ylim(0, 0.235); ax.set_yticks([0, 0.05, 0.1, 0.15, 0.2]); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Tubule angle, scPrisma (°)")
ax.set_ylabel("Expression distance per 30°\n(fraction of cycle total)"); strip(ax)
ax.legend([plt.Line2D([], [], c=c_, ls="--" if k == "even" else "-") for k, c_, _ in METH], [l_ for _, _, l_ in METH], frameon=False, fontsize=5.5, loc="upper right", handlelength=1.6)
h = [plt.Line2D([], [], marker="s", ls="", c=c, ms=4) for c in STAGE.values()]
fig.legend(h, list(STAGE), loc="upper center", ncol=5, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 1.0), handletextpad=0.1, columnspacing=0.8)
for k, l in enumerate("abcdef"):
    bb = gs[k // 3, k % 3].get_position(fig); fig.text(bb.x0 - 0.065, bb.y1 + (0.005 if k < 3 else 0.04), l, fontsize=9, weight="bold")
fig.savefig("out/fig_supp_testis_pace.png", dpi=300); fig.savefig("out/fig_supp_testis_pace.pdf")
