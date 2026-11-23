import os
import numpy as np
import pandas as pd
import scanpy as sc

MIN_CELLS = 10
os.makedirs("data/pseudobulk", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)

adata = sc.read_h5ad("data/gse138852_processed.h5ad")
libs = ["AD1_AD2", "AD3_AD4", "AD5_AD6", "Ct1_Ct2", "Ct3_Ct4", "Ct5_Ct6"]
lib_cond = (
    adata.obs[["library", "condition"]]
    .drop_duplicates()
    .set_index("library")["condition"]
    .loc[libs]
)

meta = pd.DataFrame({"library": libs, "condition": lib_cond.values})
meta.to_csv("data/pseudobulk/sample_metadata.csv", index=False)

cell_types = sorted(adata.obs["cell_type"].cat.categories.tolist())
summary_rows = []
included_cts = []
excluded_cts = []

for ct in cell_types:
    ct_mask = (adata.obs["cell_type"] == ct).to_numpy()
    mat = {}
    counts_per_lib = {}
    for lib in libs:
        idx = ct_mask & (adata.obs["library"] == lib).to_numpy()
        n_nuc = int(idx.sum())
        counts_per_lib[lib] = n_nuc
        summed = np.asarray(adata.layers["counts"][idx].sum(axis=0)).ravel().astype(np.int64)
        mat[lib] = summed

    passes = all(v >= MIN_CELLS for v in counts_per_lib.values())
    if passes:
        included_cts.append(ct)
    else:
        excluded_cts.append(ct)

    df_pb = pd.DataFrame(mat, index=adata.var_names)
    assert (df_pb.to_numpy() >= 0).all(), f"Negative counts in {ct}"

    for lib in libs:
        col = df_pb[lib]
        summary_rows.append({
            "cell_type": ct,
            "library": lib,
            "condition": str(lib_cond.loc[lib]),
            "n_nuclei": counts_per_lib[lib],
            "total_counts": int(col.sum()),
            "genes_gt0": int((col > 0).sum()),
            "genes_ge10": int((col >= 10).sum()),
            "included_in_de": passes,
        })

    if passes:
        df_pb.to_csv(f"data/pseudobulk/counts_{ct}.csv")

summary = pd.DataFrame(summary_rows)
summary.to_csv("results/tables/phase3_pseudobulk_summary.csv", index=False)

pd.set_option("display.max_columns", None)
pd.set_option("display.width", 200)
print("=== PSEUDOBULK INCLUSION (MIN_CELLS >= 10 IN ALL 6 LIBRARIES) ===")
print("Included:", included_cts)
print("Excluded:", excluded_cts)
print("\n=== PSEUDOBULK SUMMARY ===")
print(summary.to_string(index=False))

mg_pb = pd.read_csv("data/pseudobulk/counts_mg.csv", index_col=0)
print("\n=== CHECK counts_mg.csv ===")
print("Shape:", mg_pb.shape, "| Dtypes:", mg_pb.dtypes.unique().tolist())
print(mg_pb.head(5))
