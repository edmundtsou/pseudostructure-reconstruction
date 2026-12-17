"""One figure, testis end to end: section -> tubule masks -> Sertoli per-tubule profiles -> UMAP and curve -> coordinate in
tissue -> check against stage -> genes along the axis -> partial coverage. Data: Chakravorty 2026 (seqFISH+).
Comparison with the paper's own order (scPrisma Tubule Angle) and gene test: fig_testis_compare_data.py."""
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
cmp_genes = pd.read_csv("out/compare_paper_genes.csv", index_col=0)          # fig_testis_compare_data.py
prof_p, prof_c = pd.read_parquet("out/profiles_paper_order.parquet"), pd.read_parquet("out/profiles_coast_order.parquet")
cmp_cut = pd.read_csv("out/compare_cut.csv", index_col=0).iloc[:, 0]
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

fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(3, 4, wspace=0.35, hspace=0.42, left=0.03, right=0.99, top=0.955, bottom=0.08)
gs3 = fig.add_gridspec(3, 3, wspace=0.45, hspace=0.42, left=0.07, right=0.99, top=0.955, bottom=0.08)
fig.text(0.005, 0.995, "Mouse testis, seqFISH+ (Chakravorty et al., Cell 2026; figshare 10.6084/m9.figshare.27275226)", fontsize=6.5, va="top", color="#4d4d4d")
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
# f: coordinate vs the paper's Tubule Angle (scPrisma on whole tubules), coloured by germ-cell stage
ax = fig.add_subplot(gs[1, 1]); d = u.obs.assign(germ=germ.reindex(u.obs_names))
for st, col in STAGE.items():
    e = d[d["germ"] == st]; ax.scatter(e["pseudostructure"], e["AngleFromOrder"], s=6, c=col, lw=0.3, edgecolors="white", label=st)
ax.set_xlabel("Pseudostructure"); ax.set_ylabel("Tubule angle, Chakravorty (°)"); ax.set_yticks([0, 120, 240, 360])
ax.text(0.03, 0.03, f"ρ = {cmp_cut['rho']:.2f}", transform=ax.transAxes, fontsize=6)
ax.legend(frameon=False, loc="lower right", fontsize=5.5, handletextpad=0.1, borderpad=0, labelspacing=0.2)
# g, h: the same genes along COAST's order and along the paper's order, same smoother (paper's), same rows
both = cmp_genes[cmp_genes["called_paper_order"] & cmp_genes["called_coast_order"]].index
zs = lambda P: ((P - P.mean()) / P.std()).T
Zp, Zc = zs(prof_p[both]), zs(prof_c[both]); rows = Zp.to_numpy().argmax(1).argsort(); Zp, Zc = Zp.iloc[rows], Zc.iloc[rows]
show = [g for g in ["notch1", "sox9", "arhgap17", "gata4", "rora", "cux1"] if g in Zp.index]
cut, dirn = int(cmp_cut["cut"]), int(cmp_cut["dir"])
for k, (Z, xl) in enumerate([(Zc, "Pseudostructure rank"), (Zp, "Tubule angle, Chakravorty (°)")]):
    ax = fig.add_subplot(gs[1, 2 + k])
    im = ax.imshow(Z.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax.set_yticks([list(Z.index).index(g) for g in show], [g.capitalize() for g in show] if k == 0 else [], fontsize=5.5, style="italic")
    if k == 0: ax.set_xticks([-0.5, Z.shape[1] - 0.5], ["0", "1"])
    else:
        orig = [o for o in (0, 90, 180, 270) if 10 < (dirn * (o - cut)) % 360 < 350]
        ax.set_xticks([((dirn * (o - cut)) % 360) / 6 - 0.5 for o in orig], [str(o) for o in orig])
    ax.set_xlabel(xl); ax.spines[:].set_visible(False); ax.tick_params(length=0)
cax = ax.inset_axes([0.64, 1.03, 0.34, 0.035]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-2, 0, 2])
cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=5.5, pad=1); cb.ax.xaxis.set_ticks_position("top")
# i: peak position of each gene, paper's order vs COAST's order
ax = fig.add_subplot(gs3[2, 0]); b = cmp_genes.loc[both]
ax.scatter(b["peak_deg_paper"], b["peak_deg_coast"], s=4, c="#4d4d4d", lw=0, alpha=0.6, rasterized=True)
ax.plot([0, 360], [0, 360], c="#bbbbbb", lw=0.6, zorder=0); ax.set_xticks([0, 180, 360]); ax.set_yticks([0, 180, 360])
dpk = np.abs(b["peak_deg_paper"] - b["peak_deg_coast"]); dpk = np.minimum(dpk, 360 - dpk)
ax.text(0.42, 0.04, f"n = {len(b)}\nmedian |Δ| = {dpk.median():.0f}°\nmedian r = {b['profile_r'].median():.2f}", transform=ax.transAxes, va="bottom", fontsize=5.5)
ax.set_xlabel("Peak, paper's order (°)"); ax.set_ylabel("Peak, COAST order (°)")
# j: genes called: paper's test on each order, and COAST's own test (NB, both mice) against the paper's call
ax = fig.add_subplot(gs3[2, 1]); P = cmp_genes["called_paper_order"]
bars = [("Paper's test,\nCOAST order", cmp_genes["called_coast_order"]), ("COAST test\n(both mice)", cmp_genes["called_coast_nb_both_mice"])]
for y, (lab, q) in enumerate(bars):
    sh, po, co = (P & q).sum(), (P & ~q).sum(), (~P & q).sum(); x0 = 0
    for v, col, nm in [(sh, "#9a9a9a", "Shared"), (po, "#eb6834", "Paper order only"), (co, "#2a78d6", "COAST only")]:
        ax.barh(y, v, left=x0, color=col, height=0.6, label=nm if y == 0 else None); ax.text(x0 + v / 2, y + (0 if v > 120 else (-0.42 if nm == "Paper order only" else 0.42)), str(v), ha="center", va="center", fontsize=5.5, color="white" if v > 120 else "k"); x0 += v
ax.set_yticks([0, 1], [l for l, _ in bars], fontsize=5.5); ax.invert_yaxis(); ax.set_xlabel("Genes called")
ax.legend(frameon=False, fontsize=5.5, loc="upper right", handlelength=0.8, handletextpad=0.3); ax.set_xlim(0, 1600); ax.set_xticks([0, 500, 1000])
# k: partial coverage, COAST vs the original method (scPrisma + evenly spaced angles), both placing mouse 1 jointly with
# mouse 2; error against the paper's angle, read through mouse 2 (testis_partial_compare.py); whiskers = scPrisma seeds
ax = fig.add_subplot(gs3[2, 2]); pc = pd.read_csv("out/partial_compare.csv", keep_default_na=False); pc["deg"] = pc["err"] * 360
pc = pc[pc["fit"].isin(["joint", "full"])]; arcs = ["None", "0-120", "120-240", "240-360", "60-240"]; x = np.arange(len(arcs))
for off, (meth, col) in zip((-0.19, 0.19), [("COAST", "#2a78d6"), ("scPrisma", "#eb6834")]):
    g = pc[pc["method"] == meth].groupby("arc")["deg"]; med, lo_, hi_ = (g.agg(f).reindex(arcs).to_numpy() for f in ("median", "min", "max"))
    ax.bar(x + off, med, 0.36, color=col, label="COAST" if meth == "COAST" else "Chakravorty (scPrisma)")
    if meth == "scPrisma": ax.errorbar(x + off, med, yerr=[med - lo_, hi_ - med], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
ax.set_xticks(x, ["none"] + [a.replace("-", "–") for a in arcs[1:]], fontsize=5.5, rotation=35, ha="right", rotation_mode="anchor"); ax.set_ylabel("Stage error, mouse 1 (°)"); ax.set_xlabel("Stages removed from mouse 1 (°)")
ax.legend(frameon=False, fontsize=5.5, loc="upper left")
pos = [gs[0, c].get_position(fig) for c in range(4)] + [gs[1, c].get_position(fig) for c in range(4)] + [gs3[2, c].get_position(fig) for c in range(3)]
for bb, l in zip(pos, "abcdefghijk"):
    fig.text(bb.x0 - (0.06 if l in "gj" else 0.04 if l == "i" else 0.025), bb.y1 + 0.005, l, fontsize=9, weight="bold", va="bottom")
fig.savefig("out/fig_testis_full.png", dpi=300); fig.savefig("out/fig_testis_full.pdf")
print("genes shown:", show)
