"""What COAST picks up that the original pipeline removes: the Sertoli program does not change at an even pace.
The paper spaces tubules evenly on 0-360 deg (assuming an even pace); COAST's coordinate is distance travelled in
expression, so plotted against time (the paper's angle; tubule sections are random time points) it bends where the
program speeds up or slows down. a: COAST coordinate vs time, per mouse; dashed = even pace. b: model-free check, no
COAST: de-noised distance between consecutive 30 deg window centroids of Sertoli-enriched genes (testis_speed.py)."""
import numpy as np, pandas as pd, anndata as ad, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
STAGE = {"I-III": "#2a78d6", "IV-VI": "#eb6834", "VII-VIII": "#1baf7a", "IX-X": "#eda100", "XI-XII": "#e87ba4"}
MOUSE = {"0305": "#4d4d4d", "0525": "#b3b3b3"}
u = ad.read_h5ad("out/untreated_fit.h5ad"); o = u.obs; germ = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"].reindex(u.obs_names)
cut = int(pd.read_csv("out/compare_cut.csv", index_col=0).iloc[:, 0]["cut"])
sp = pd.read_csv("out/sertoli_speed.csv", dtype={"mouse": str})
fig, axs = plt.subplots(1, 2, figsize=(4.6, 2.0), gridspec_kw={"wspace": 0.45, "left": 0.1, "right": 0.98, "top": 0.86, "bottom": 0.22})
# a: coordinate vs time from COAST's start (the cut), in the paper's angle
ax = axs[0]; time = (cut - o["AngleFromOrder"]) % 360
for k, col in MOUSE.items():
    s = (o["sample"] == k).to_numpy(); ax.scatter(time[s], o["pseudostructure"][s], s=4, c=col, lw=0, label=f"Mouse {1 if k == '0305' else 2}")
ax.plot([0, 360], [0, 1], ls="--", c="k", lw=0.6)
ax.set_xticks([(cut - a_) % 360 for a_ in (180, 90, 0, 270)], ["180", "90", "0", "270"]); ax.set_xlim(0, 360)
ax.set_xlabel("Tubule angle, Chakravorty (°)"); ax.set_ylabel("Pseudostructure"); ax.legend(frameon=False, fontsize=5.5, loc="upper left", handletextpad=0.1)
# b: model-free speed per window, both mice, stage strip on top
ax = axs[1]
for k, col in MOUSE.items():
    d = sp[sp["mouse"] == k]; mid = d["window_pair"].str.split("-").str[0].astype(int) + 30
    x = mid.to_numpy() % 360; o_ = np.argsort(x); ax.plot(np.r_[x[o_], 360], np.r_[d["speed"].to_numpy()[o_], d["speed"].to_numpy()[o_][0]], c=col, lw=1.2, marker="o", ms=2)
yl = ax.get_ylim(); top = yl[1] * 1.04
ax.scatter(o["AngleFromOrder"], np.full(u.n_obs, top), marker="|", s=14, lw=0.6, c=[STAGE.get(g, "#ffffff") for g in germ], clip_on=False)
ax.set_ylim(0, yl[1]); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_xlabel("Tubule angle, Chakravorty (°)"); ax.set_ylabel("Change per 30° (a.u.)")
for ax, l in zip(axs, "ab"): ax.text(-0.25, 1.1, l, transform=ax.transAxes, fontsize=9, weight="bold")
fig.savefig("out/fig_testis_speed.png", dpi=300); fig.savefig("out/fig_testis_speed.pdf")
