import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

os.makedirs("results/figures", exist_ok=True)
sc.settings.verbosity = 1

adata = sc.read_h5ad("data/gse138852_raw.h5ad")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.layers["log1p"] = adata.X.copy()

markers = {
    "neuron": ["SNAP25", "RBFOX3", "SLC17A7", "GAD1"],
    "astro": ["GFAP", "AQP4"],
    "mg": ["AIF1", "P2RY12", "CX3CR1"],
    "oligo": ["MBP", "PLP1", "MOG"],
    "OPC": ["PDGFRA", "VCAN"],
    "endo": ["CLDN5", "FLT1"],
}
all_markers = [g for glist in markers.values() for g in glist]

print("=== MEAN LOG1P MARKER EXPRESSION (ALL 8 AUTHOR LABELS) ===")
expr = pd.DataFrame(
    adata[:, all_markers].X.toarray(),
    index=adata.obs_names,
    columns=all_markers,
)
expr["cell_type"] = adata.obs["cell_type"].values
pd.set_option("display.max_columns", None)
pd.set_option("display.width", 220)
print(expr.groupby("cell_type", observed=False).mean().round(2))

# Filter out author-flagged doublet and unID
keep = ~adata.obs["cell_type"].isin(["doublet", "unID"])
adata = adata[keep].copy()
adata.obs["cell_type"] = adata.obs["cell_type"].cat.remove_unused_categories()
print("\n=== AFTER REMOVING doublet & unID ===")
print("Shape:", adata.shape)
print(adata.obs["cell_type"].value_counts())

# HVGs -> PCA (on scaled HVGs only, keeping adata.X as log1p)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
adata_hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, n_comps=30, svd_solver="arpack", random_state=0)
adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
adata.uns["pca"] = adata_hvg.uns["pca"]

print("\nTop 5 PC variance ratios:", [round(float(x), 4) for x in adata.uns["pca"]["variance_ratio"][:5]])

sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, transformer="sklearn", random_state=0)
sc.tl.umap(adata, random_state=0)
sc.tl.leiden(adata, resolution=0.5, random_state=0, flavor="igraph", n_iterations=2)

print("\n=== LEIDEN x CELL_TYPE ===")
print(pd.crosstab(adata.obs["leiden"], adata.obs["cell_type"], margins=True))

print("\n=== LEIDEN x LIBRARY ===")
print(pd.crosstab(adata.obs["leiden"], adata.obs["library"], margins=True))

# Plot 1: Canonical marker dotplot (6 retained cell types)
dp = sc.pl.dotplot(
    adata,
    var_names=markers,
    groupby="cell_type",
    standard_scale="var",
    show=False,
    return_fig=True,
)
dp.savefig("results/figures/phase1_marker_dotplot.png", dpi=300, bbox_inches="tight")
plt.close("all")

# Plot 2: 4-panel UMAP (cell_type, condition, library, leiden)
fig, axes = plt.subplots(2, 2, figsize=(13, 10))
sc.pl.umap(adata, color="cell_type", ax=axes[0, 0], show=False, title="Author cell_type")
sc.pl.umap(adata, color="condition", ax=axes[0, 1], show=False, title="Condition (AD vs ct)")
sc.pl.umap(adata, color="library", ax=axes[1, 0], show=False, title="Library (batch check)")
sc.pl.umap(adata, color="leiden", ax=axes[1, 1], show=False, title="Leiden clusters (res=0.5)")
plt.tight_layout()
plt.savefig("results/figures/phase1_umap_overview.png", dpi=300, bbox_inches="tight")
plt.close("all")

adata.write_h5ad("data/gse138852_processed.h5ad")
print("\nSaved: data/gse138852_processed.h5ad")
print("Figures:", sorted(os.listdir("results/figures")))
