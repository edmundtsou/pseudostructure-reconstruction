import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
exec(open("diag_liver.py").read().split("t = u.obs")[0])
t = u.obs["pseudostructure"].to_numpy(); y = u.obs["lobule_pos"].to_numpy(); lib = np.log10(np.asarray(u.layers["counts"].sum(1)).ravel())
arm = np.where(t < 0.45, "arm A (start)", np.where(t > 0.55, "arm B (end)", "middle"))
fig, ax = plt.subplots(1, 3, figsize=(21, 7))
for a_, v, nm in zip(ax, [t, y, lib], ["COAST coordinate", "geometric lobule position", "log10 counts"]):
    s = a_.scatter(u.obs["col"], -u.obs["row"], c=v, s=6, cmap="viridis"); a_.set_title(nm); a_.set_aspect("equal"); plt.colorbar(s, ax=a_)
fig.savefig("out/diag_map.png", dpi=70)
d = pd.DataFrame({"arm": arm, "truth": y, "lib": lib, "row": u.obs["row"], "col": u.obs["col"]})
print(d.groupby("arm").median().round(2))
import scanpy as sc
u.obs["arm"] = arm; sc.tl.rank_genes_groups(u, "arm", groups=["arm A (start)"], reference="arm B (end)", method="wilcoxon")
print("A>B", [x[0] for x in u.uns["rank_genes_groups"]["names"][:15]])
sc.tl.rank_genes_groups(u, "arm", groups=["arm B (end)"], reference="arm A (start)", method="wilcoxon")
print("B>A", [x[0] for x in u.uns["rank_genes_groups"]["names"][:15]])
