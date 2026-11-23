import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/figures", exist_ok=True)
sc.settings.verbosity = 1

adata = sc.read_h5ad("data/gse138852_processed.h5ad")
mg = adata[adata.obs["cell_type"] == "mg"].copy()
mg.obs["subclust_id"] = mg.obs["subclust_id"].cat.remove_unused_categories()
print("Microglia shape:", mg.shape)

# 1. Sub-cluster microglia (filter genes expressed in >=3 mg nuclei only for HVG/PCA)
counts_mat = mg.layers["counts"]
expressed = np.asarray((counts_mat > 0).sum(axis=0)).ravel() >= 3
mg_sub = mg[:, expressed].copy()
sc.pp.highly_variable_genes(mg_sub, n_top_genes=1000, flavor="seurat")
mg_hvg = mg_sub[:, mg_sub.var["highly_variable"]].copy()
sc.pp.scale(mg_hvg, max_value=10)
sc.tl.pca(mg_hvg, n_comps=20, svd_solver="arpack", random_state=0)

mg.obsm["X_pca"] = mg_hvg.obsm["X_pca"]
mg.uns["pca"] = mg_hvg.uns["pca"]
sc.pp.neighbors(mg, n_neighbors=10, n_pcs=15, transformer="sklearn", random_state=0)
sc.tl.umap(mg, random_state=0)
sc.tl.leiden(mg, resolution=0.5, random_state=0, flavor="igraph", n_iterations=2, key_added="mg_leiden")

print("\n=== MG_LEIDEN x CONDITION ===")
print(pd.crosstab(mg.obs["mg_leiden"], mg.obs["condition"], margins=True))

print("\n=== MG_LEIDEN x LIBRARY ===")
print(pd.crosstab(mg.obs["mg_leiden"], mg.obs["library"], margins=True))

print("\n=== MG_LEIDEN x AUTHOR SUBCLUST_ID ===")
print(pd.crosstab(mg.obs["mg_leiden"], mg.obs["subclust_id"], margins=True))

# 2. Library-level pseudobulk log2(CPM + 1) for the 9 present markers (n=3 vs 3, no pseudoreplication)
markers_present = ["TYROBP", "APOE", "C1QA", "C1QB", "C1QC", "SPP1", "LPL", "P2RY12", "CX3CR1"]
markers_missing = ["TREM2", "CD68", "CST7"]
print("\nAbsent markers (not in 10,850-gene matrix):", markers_missing)

libs = ["AD1_AD2", "AD3_AD4", "AD5_AD6", "Ct1_Ct2", "Ct3_Ct4", "Ct5_Ct6"]
ad_libs = ["AD1_AD2", "AD3_AD4", "AD5_AD6"]
ct_libs = ["Ct1_Ct2", "Ct3_Ct4", "Ct5_Ct6"]

pb_log2cpm = pd.DataFrame(index=markers_present, columns=libs, dtype=float)
for lib in libs:
    idx = (mg.obs["library"] == lib).to_numpy()
    lib_counts = np.asarray(mg.layers["counts"][idx].sum(axis=0)).ravel().astype(float)
    cpm = lib_counts / lib_counts.sum() * 1e6
    log2cpm = np.log2(cpm + 1.0)
    gene_map = pd.Series(log2cpm, index=mg.var_names)
    pb_log2cpm[lib] = gene_map.loc[markers_present]

rows = []
ad_mask = (mg.obs["condition"] == "AD").to_numpy()
ct_mask = (mg.obs["condition"] == "ct").to_numpy()

for g in markers_present:
    ad_v = pb_log2cpm.loc[g, ad_libs].to_numpy(dtype=float)
    ct_v = pb_log2cpm.loc[g, ct_libs].to_numpy(dtype=float)
    diff = float(ad_v.mean() - ct_v.mean())
    va, vc = float(ad_v.var(ddof=1)), float(ct_v.var(ddof=1))
    se = float(np.sqrt(va / 3.0 + vc / 3.0))
    if se > 0:
        df_w = ((va / 3.0 + vc / 3.0) ** 2) / (((va / 3.0) ** 2) / 2.0 + ((vc / 3.0) ** 2) / 2.0)
        t_crit = float(stats.t.ppf(0.975, df_w))
        ci_lo, ci_hi = diff - t_crit * se, diff + t_crit * se
        _, t_p = stats.ttest_ind(ad_v, ct_v, equal_var=False)
    else:
        ci_lo, ci_hi, t_p = diff, diff, np.nan
    _, u_p = stats.mannwhitneyu(ad_v, ct_v, alternative="two-sided", method="exact")

    g_idx = mg.var_names.get_loc(g)
    raw_g = np.asarray(mg.layers["counts"][:, g_idx].todense()).ravel()
    rows.append({
        "gene": g,
        "AD_mean_log2CPM": ad_v.mean(),
        "AD_sd": ad_v.std(ddof=1),
        "ct_mean_log2CPM": ct_v.mean(),
        "ct_sd": ct_v.std(ddof=1),
        "diff_log2CPM_AD_vs_ct": diff,
        "ci95_low": ci_lo,
        "ci95_high": ci_hi,
        "welch_t_p": t_p,
        "mwu_exact_p": u_p,
        "AD_pct_nuclei_expr": float((raw_g[ad_mask] > 0).mean() * 100.0),
        "ct_pct_nuclei_expr": float((raw_g[ct_mask] > 0).mean() * 100.0),
    })

res = pd.DataFrame(rows).sort_values("diff_log2CPM_AD_vs_ct", ascending=False)
res.to_csv("results/tables/phase2_mg_markers_library_level.csv", index=False)
pb_log2cpm.to_csv("results/tables/phase2_mg_markers_per_library_log2cpm.csv")

pd.set_option("display.max_columns", None)
pd.set_option("display.width", 220)
print("\n=== LIBRARY-LEVEL MG MARKER COMPARISON (n=3 AD vs n=3 ct, log2(CPM+1)) ===")
print(res.round(3).to_string(index=False))

# Mean log1p per de novo mg_leiden cluster (descriptive)
expr_df = pd.DataFrame(
    mg[:, markers_present].X.toarray(),
    index=mg.obs_names,
    columns=markers_present,
)
expr_df["mg_leiden"] = mg.obs["mg_leiden"].values
cl_means = expr_df.groupby("mg_leiden", observed=False).mean().round(2)
cl_means.to_csv("results/tables/phase2_mg_subcluster_markers_mean.csv")
print("\n=== MEAN LOG1P EXPRESSION BY MG_LEIDEN SUBCLUSTER ===")
print(cl_means)

# 3. Figures
fig, axes = plt.subplots(2, 2, figsize=(12, 10))
sc.pl.umap(mg, color="mg_leiden", ax=axes[0, 0], show=False, title="Microglia Leiden (res=0.5)")
sc.pl.umap(mg, color="condition", ax=axes[0, 1], show=False, title="Condition (AD vs ct)")
sc.pl.umap(mg, color="library", ax=axes[1, 0], show=False, title="Library (batch check)")
sc.pl.umap(mg, color="subclust_id", ax=axes[1, 1], show=False, title="Author subclust_id")
plt.tight_layout()
plt.savefig("results/figures/phase2_mg_umap.png", dpi=300, bbox_inches="tight")
plt.close("all")

dp = sc.pl.dotplot(
    mg,
    var_names=markers_present,
    groupby="mg_leiden",
    standard_scale="var",
    show=False,
    return_fig=True,
)
dp.savefig("results/figures/phase2_mg_markers_dotplot.png", dpi=300, bbox_inches="tight")
plt.close("all")

fig, ax = plt.subplots(figsize=(10, 4.8))
x = np.arange(len(markers_present))
ordered = res["gene"].tolist()
for i, g in enumerate(ordered):
    ad_v = pb_log2cpm.loc[g, ad_libs].to_numpy(dtype=float)
    ct_v = pb_log2cpm.loc[g, ct_libs].to_numpy(dtype=float)
    ax.scatter(np.full(3, i - 0.14), ad_v, color="#d62728", s=55, zorder=3,
               label="AD libraries (n=3)" if i == 0 else "")
    ax.scatter(np.full(3, i + 0.14), ct_v, color="#1f77b4", s=55, zorder=3,
               label="ct libraries (n=3)" if i == 0 else "")
    ax.hlines(ad_v.mean(), i - 0.28, i, color="#d62728", lw=2)
    ax.hlines(ct_v.mean(), i, i + 0.28, color="#1f77b4", lw=2)

ax.set_xticks(x)
ax.set_xticklabels(ordered, rotation=30, ha="right")
ax.set_ylabel("Microglia pseudobulk log2(CPM + 1)")
ax.set_title("Microglial marker expression per library (n=3 AD vs n=3 ct; TREM2/CD68/CST7 absent)")
ax.legend(frameon=False)
plt.tight_layout()
plt.savefig("results/figures/phase2_mg_markers_by_library.png", dpi=300, bbox_inches="tight")
plt.close("all")

mg.write_h5ad("data/gse138852_microglia.h5ad")
print("\nSaved: data/gse138852_microglia.h5ad")
print("Phase 2 figures:", sorted([f for f in os.listdir("results/figures") if f.startswith("phase2_")]))
