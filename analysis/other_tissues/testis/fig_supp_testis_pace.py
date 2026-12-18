"""Supplementary figure: the Sertoli program does not advance at an even pace through the seminiferous epithelial cycle.
a COAST coordinate, measured from stage-I onset (paper angle 0), against the paper's Tubule Angle (time; tubule sections
are random time points). Dashed: even pace, which the original pipeline imposes by spacing tubules evenly.
b Model-free pace (no COAST): de-noised change between consecutive 30 deg windows of Sertoli-enriched genes
(testis_speed.py), plotted at the window boundary. c COAST step per window against the model-free pace.
Strips: each tubule's germ-cell stage (germ_stage.py)."""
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

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.2), gridspec_kw={"wspace": 0.42, "left": 0.085, "right": 0.99, "top": 0.8, "bottom": 0.2})
ax = axs[0]
for k, (col, lab) in MOUSE.items():
    q = m == k; ax.scatter(ang[q], s[q], s=4, c=col, lw=0, label=lab, rasterized=True)
ax.plot([0, 360], [0, 1], ls="--", c="k", lw=0.6); ax.set_xlim(0, 360); ax.set_ylim(-0.03, 1.03)
ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Tubule angle (°)"); ax.set_ylabel("Pseudostructure from stage I")
ax.legend(frameon=False, fontsize=5.5, loc="lower right", handletextpad=0.1, markerscale=1.5); strip(ax)
ax = axs[1]
for k, (col, lab) in MOUSE.items():
    d = pace[pace["mouse"] == k].sort_values("boundary"); x, y = d["boundary"].to_numpy(), d["speed"].to_numpy()
    ax.plot(np.r_[x, 360], np.r_[y, y[0]], c=col, lw=1.2, marker="o", ms=2.5)
ax.set_xlim(0, 360); ax.set_ylim(0, None); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Tubule angle (°)")
ax.set_ylabel("Expression change per 30° (a.u.)"); strip(ax)
ax = axs[2]
for k, (col, lab) in MOUSE.items():
    d = pace[pace["mouse"] == k]; ax.scatter(d["coast_step"], d["speed"], s=10, c=col, lw=0.3, edgecolors="white")
r = np.corrcoef(pace["coast_step"], pace["speed"])[0, 1]
ax.text(0.04, 0.96, f"r = {r:.2f}", transform=ax.transAxes, va="top", fontsize=6)
ax.set_xlabel("Pseudostructure step per 30°"); ax.set_ylabel("Expression change per 30° (a.u.)"); ax.set_ylim(0, None); ax.set_xlim(0, None)
h = [plt.Line2D([], [], marker="s", ls="", c=c, ms=4) for c in STAGE.values()]
fig.legend(h, list(STAGE), loc="upper center", ncol=5, frameon=False, fontsize=5.5, bbox_to_anchor=(0.36, 1.0), handletextpad=0.1, columnspacing=0.8)
for ax, l in zip(axs, "abc"): ax.text(-0.3, 1.13, l, transform=ax.transAxes, fontsize=9, weight="bold")
fig.savefig("out/fig_supp_testis_pace.png", dpi=300); fig.savefig("out/fig_supp_testis_pace.pdf")
