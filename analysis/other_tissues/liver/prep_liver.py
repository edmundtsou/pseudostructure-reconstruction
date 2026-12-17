"""Human liver C107 (Hasan 2026 Sci Data, GSE311383): hepatocyte tiles + geometric lobule position.
Portal landmarks = bile-duct bins (connected cholangiocyte groups, from the authors' annotation); central landmarks = H&E lumens
(the authors' lumen detection) with no bile duct within 150 um. Truth per bin = d_portal / (d_portal + d_central)."""
import gzip, json, numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy import sparse, io
from scipy.spatial import cKDTree
S = "GSM9324328_C107_D1_binned_outputs_square_008um_"
X = io.mmread(gzip.open(S + "filtered_feature_bc_matrix_matrix.mtx.gz")).T.tocsr()
bc = pd.read_csv(S + "filtered_feature_bc_matrix_barcodes.tsv.gz", header=None)[0].to_numpy()
ft = pd.read_csv(S + "filtered_feature_bc_matrix_features.tsv.gz", header=None, sep="\t")
pos = pd.read_parquet(S + "spatial_tissue_positions.parquet").set_index("barcode").reindex(bc)
A = pd.read_csv("annotation_C107_8um_with_banksy.csv").set_index("bin").reindex(bc)
a = ad.AnnData(X, obs=pd.DataFrame(index=bc), var=pd.DataFrame(index=ft[1].to_numpy())); a.var_names_make_unique()
a.obs["row"], a.obs["col"] = pos["array_row"].to_numpy(), pos["array_col"].to_numpy()
for c in ["broad_anno", "final_anno", "bile_duct_size", "lumen_cluster", "bins_in_lumen", "zonation_layer"]: a.obs[c] = A[c].to_numpy()
rc = a.obs[["row", "col"]].to_numpy(float)
duct = a.obs["bile_duct_size"].isin(["small duct", "large duct"]).to_numpy()
print("duct bins", duct.sum(), "annotated lumen bins", a.obs["lumen_cluster"].notna().sum(), "bins_in_lumen values", a.obs["bins_in_lumen"].dropna().unique()[:5])
a.obs.to_parquet("out/bins_obs.parquet")
sparse.save_npz("out/X.npz", a.X.tocsr()); pd.Series(a.var_names).to_csv("out/genes.csv", index=False)
