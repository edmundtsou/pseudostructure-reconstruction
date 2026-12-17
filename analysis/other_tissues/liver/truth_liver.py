import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
o = pd.read_parquet("out/bins_obs.parquet")
rc = o[["row", "col"]].to_numpy(float)
duct = o["bile_duct_size"].isin(["small duct", "large duct"]).to_numpy()
dt = cKDTree(rc[duct])
lum = o[o["lumen_cluster"].notna()]
ok = (lum["broad_anno"].notna() & (lum["broad_anno"] != "Low_UMI")).groupby(lum["lumen_cluster"]).mean() >= 0.5   # lumens inside sequenced tissue
lum = lum[lum["lumen_cluster"].isin(ok[ok].index)]
d_lum_duct = pd.Series(dt.query(lum[["row", "col"]].to_numpy(float))[0], index=lum.index).groupby(lum["lumen_cluster"]).min() * 8
central_ids = d_lum_duct[d_lum_duct > 100].index
print("lumens", d_lum_duct.size, "central (no duct within 100 um)", len(central_ids))
cen = lum["lumen_cluster"].isin(central_ids).to_numpy()
dP = dt.query(rc)[0] * 8; dC = cKDTree(lum[cen][["row", "col"]].to_numpy(float)).query(rc)[0] * 8
o["dP_um"], o["dC_um"] = dP, dC
o["lobule_pos"] = dP / (dP + dC)              # 0 portal -> 1 central
hep = o["broad_anno"] == "Hepatocytes"
o.to_parquet("out/bins_truth.parquet")
# sanity only: the authors' marker-based layers (1 pericentral .. 8 periportal) vs geometric position
lay = o.loc[hep, "zonation_layer"].str.extract(r"layer (\d)")[0].astype(float)
from scipy.stats import spearmanr
print("geometric position vs authors' marker layer:", spearmanr(o.loc[hep, "lobule_pos"], lay, nan_policy="omit").statistic)
fig, ax = plt.subplots(figsize=(11, 11))
h = o[hep]; ax.scatter(h["col"], -h["row"], c=h["lobule_pos"], s=.05, cmap="coolwarm", rasterized=True)
ax.scatter(o.loc[duct, "col"], -o.loc[duct, "row"], s=1, c="k"); c = lum[cen]; ax.scatter(c["col"], -c["row"], s=.3, c="lime")
ax.set_aspect("equal"); fig.savefig("out/truth_map.png", dpi=100)
