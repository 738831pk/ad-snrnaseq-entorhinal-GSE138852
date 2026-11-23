import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

counts = pd.read_csv("data/GSE138852_counts.csv.gz", index_col=0)
cov = pd.read_csv("data/GSE138852_covariates.csv.gz", index_col=0)
assert counts.columns.equals(cov.index), "Cell IDs do not match in exact order!"

obs = pd.DataFrame(index=cov.index)
obs["condition"] = cov["oupSample.batchCond"].astype("category")
obs["cell_type"] = cov["oupSample.cellType"].astype("category")
obs["subclust_id"] = cov["oupSample.subclustID"].astype("category")
obs["subclust_cond"] = cov["oupSample.subclustCond"].astype("category")
obs["library"] = pd.Categorical([str(x).split("_", 1)[1] for x in cov.index])

X_int = sparse.csr_matrix(counts.T.to_numpy(dtype=np.int32))
adata = sc.AnnData(X=X_int.astype(np.float32), obs=obs, var=pd.DataFrame(index=counts.index))
adata.layers["counts"] = X_int

adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

print("=== ANNDATA SUMMARY ===")
print("Shape (cells x genes):", adata.shape)
print("obs columns:", list(adata.obs.columns))
print("\nobs head(3):\n", adata.obs.head(3))

print("\n=== CANONICAL MARKER PRESENCE ===")
markers = {
    "neuron": ["SNAP25", "RBFOX3", "SLC17A7", "GAD1"],
    "astro": ["GFAP", "AQP4"],
    "mg": ["AIF1", "P2RY12", "CX3CR1"],
    "oligo": ["MBP", "PLP1", "MOG"],
    "OPC": ["PDGFRA", "VCAN"],
    "endo": ["CLDN5", "FLT1", "PECAM1"],
}
for ct, glist in markers.items():
    present = [g for g in glist if g in adata.var_names]
    missing = [g for g in glist if g not in adata.var_names]
    print(f"{ct:7s} | present: {present} | missing: {missing}")

print("\n=== QC MEDIANS BY CELL TYPE ===")
print(adata.obs.groupby("cell_type", observed=False)[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].median().round(2))

print("\n=== QC MEDIANS BY LIBRARY ===")
print(adata.obs.groupby("library", observed=False)[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].median().round(2))

adata.write_h5ad("data/gse138852_raw.h5ad")
print("\nSaved: data/gse138852_raw.h5ad")
