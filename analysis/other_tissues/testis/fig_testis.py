"""Extended Data panel: COAST on Sertoli-only tubule profiles (Chakravorty 2026 seqFISH+). a, coordinate vs the published stage angle,
coloured by germ-cell stage; b, one mouse missing part of the cycle: error of its tubules in the joint fit vs fitted alone."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
STAGE = {"I-III": "#2a78d6", "IV-VI": "#eb6834", "VII-VIII": "#1baf7a", "IX-X": "#eda100", "XI-XII": "#e87ba4"}
c = pd.read_csv("out/untreated_coast.csv", index_col=0)
s = pd.read_csv("out/stress_stretch.csv").dropna()
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.3), gridspec_kw={"width_ratios": [1, 1, 0.9]})
for a_, m in zip(ax[:2], ["0305", "0525"]):
    d = c[c["sample"].astype(str).str.zfill(4) == m]
    for st, col in STAGE.items():
        e = d[d["germ_stage"] == st]
        a_.scatter(e["pseudostructure"], e["AngleFromOrder"], s=9, c=col, edgecolors="white", linewidths=0.4, label=st)
    a_.set_xlabel("Pseudostructure"); a_.set_ylabel("Stage angle (°)"); a_.set_yticks([0, 90, 180, 270, 360]); a_.set_xlim(-0.03, 1.03)
ax[1].legend(frameon=False, markerscale=1.2, fontsize=6, loc="lower right", handletextpad=0.2)
x = np.arange(len(s))
ax[2].bar(x - 0.18, s["joint_err"], 0.34, color="#2a78d6", label="Joint")
ax[2].bar(x + 0.18, s["alone_err"], 0.34, color="#bbbbbb", label="Alone")
ax[2].set_xticks(x, [a.replace("-", "–") + "°" for a in s["arc"]]); ax[2].set_ylabel("Median |error|"); ax[2].set_xlabel("Arc removed")
ax[2].legend(frameon=False, fontsize=6)
fig.tight_layout(); fig.savefig("out/ext_testis.png", dpi=300); fig.savefig("out/ext_testis.pdf")
