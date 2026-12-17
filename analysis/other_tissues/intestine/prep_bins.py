"""Label 8 um bins of the 10x mouse small-intestine Visium HD Swiss roll by compartment (marker panels; identity, not position genes)."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
a = sc.read_10x_h5("binned_outputs/square_008um/filtered_feature_bc_matrix.h5"); a.var_names_make_unique()
p = pd.read_parquet("binned_outputs/square_008um/spatial/tissue_positions.parquet").set_index("barcode").reindex(a.obs_names)
a.obs[["row", "col"]] = p[["array_row", "array_col"]].to_numpy()
a = a[np.asarray(a.X.sum(1)).ravel() >= 20].copy()
a.layers["counts"] = a.X.copy(); sc.pp.normalize_total(a, 1e4); sc.pp.log1p(a)
PANELS = {"epithelium": ["Epcam", "Cdh17", "Vil1", "Cdh1", "Cldn7"],
          "crypt": ["Olfm4", "Lgr5", "Lyz1", "Defa24", "Mptx2", "Ascl2", "Smoc2"],
          "muscle": ["Acta2", "Myh11", "Des", "Cnn1", "Actg2"],
          "immune": ["Ptprc", "Cd79a", "Cd19", "Cd3e", "Ms4a1"]}
for k, g in PANELS.items():
    sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=k, ctrl_size=50, random_state=0)
S = a.obs[list(PANELS)]; Z = (S - S.mean()) / S.std()
lab = Z.idxmax(1).where(Z.max(1) > 0.5, "other")
lab[(lab == "crypt")] = "crypt"; a.obs["compartment"] = lab
print(a.obs["compartment"].value_counts())
a.obs[["row", "col", "compartment"] + list(PANELS)].to_parquet("out/bins_compartment.parquet")
cols = {"epithelium": "#2a9d8f", "crypt": "#e76f51", "muscle": "#264653", "immune": "#e9c46a", "other": "#dddddd"}
fig, ax = plt.subplots(figsize=(12, 12))
for k, c in cols.items():
    m = a.obs["compartment"] == k; ax.scatter(a.obs.loc[m, "col"], -a.obs.loc[m, "row"], s=0.2, c=c, label=k, rasterized=True)
ax.set_aspect("equal"); ax.legend(markerscale=20); fig.savefig("out/compartments.png", dpi=110)
