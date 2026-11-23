import os
import numpy as np
import pandas as pd
import scanpy as sc

os.makedirs("data/pseudobulk", exist_ok=True)
adata = sc.read_h5ad("data/gse138852_processed.h5ad")

libs = ["AD1_AD2", "AD3_AD4", "AD5_AD6", "Ct1_Ct2", "Ct3_Ct4", "Ct5_Ct6"]
mat = {}
for lib in libs:
    idx = (adata.obs["library"] == lib).to_numpy()
    mat[lib] = np.asarray(adata.layers["counts"][idx].sum(axis=0)).ravel().astype(np.int64)

df = pd.DataFrame(mat, index=adata.var_names)
df.to_csv("data/pseudobulk/counts_synthetic_bulk.csv")

print("Saved: data/pseudobulk/counts_synthetic_bulk.csv", df.shape)
print("Total counts per library:")
print(df.sum())
