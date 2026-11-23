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

adata = sc.read_h5ad("data/gse138852_processed.h5ad")
print("Loaded:", adata.shape)

# 1. Library-level counts and percentages (11,884 retained nuclei)
counts_tbl = pd.crosstab(adata.obs["library"], adata.obs["cell_type"])
pct_tbl = counts_tbl.div(counts_tbl.sum(axis=1), axis=0) * 100.0

lib_cond = (
    adata.obs[["library", "condition"]]
    .drop_duplicates()
    .set_index("library")["condition"]
)
pct_out = pct_tbl.copy()
pct_out.insert(0, "condition", lib_cond.loc[pct_out.index])
pct_out.insert(1, "total_retained_nuclei", counts_tbl.sum(axis=1))
pct_out.to_csv("results/tables/phase2_celltype_proportions_by_library.csv")

pd.set_option("display.max_columns", None)
pd.set_option("display.width", 200)
print("\n=== PER-LIBRARY CELL-TYPE PERCENTAGES (RETAINED NUCLEI) ===")
print(pct_out.round(2))

# 2. Group summary across libraries (n = 3 AD vs n = 3 ct; exploratory only)
rows = []
ad_libs = lib_cond[lib_cond == "AD"].index
ct_libs = lib_cond[lib_cond == "ct"].index

for ct_name in counts_tbl.columns:
    ad_vals = pct_tbl.loc[ad_libs, ct_name].to_numpy()
    ct_vals = pct_tbl.loc[ct_libs, ct_name].to_numpy()
    _, t_p = stats.ttest_ind(ad_vals, ct_vals, equal_var=False)
    _, u_p = stats.mannwhitneyu(ad_vals, ct_vals, alternative="two-sided", method="exact")
    rows.append({
        "cell_type": ct_name,
        "AD_mean_pct": ad_vals.mean(),
        "AD_sd_pct": ad_vals.std(ddof=1),
        "ct_mean_pct": ct_vals.mean(),
        "ct_sd_pct": ct_vals.std(ddof=1),
        "diff_AD_minus_ct_pct": ad_vals.mean() - ct_vals.mean(),
        "welch_t_p": t_p,
        "mwu_exact_p": u_p,
    })

summary = pd.DataFrame(rows).sort_values("diff_AD_minus_ct_pct", ascending=False)
summary.to_csv("results/tables/phase2_celltype_composition_summary.csv", index=False)

print("\n=== COMPOSITION SUMMARY (n=3 AD vs n=3 ct; MWU min possible p=0.10) ===")
print(summary.round(3).to_string(index=False))

# 3. Plot per-library stacked bars + per-cell-type library dot plot
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
cell_types = ["oligo", "astro", "OPC", "neuron", "mg", "endo"]
lib_order = ["AD1_AD2", "AD3_AD4", "AD5_AD6", "Ct1_Ct2", "Ct3_Ct4", "Ct5_Ct6"]

pct_plot = pct_tbl.loc[lib_order, cell_types]
pct_plot.plot(kind="bar", stacked=True, ax=axes[0], colormap="tab10", width=0.75)
axes[0].set_ylabel("Percentage of retained nuclei (%)")
axes[0].set_xlabel("Library (pooled donors)")
axes[0].set_title("Cell-type composition per library")
axes[0].tick_params(axis="x", rotation=35)
axes[0].legend(title="cell_type", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)

x_pos = np.arange(len(cell_types))
for i, ct_name in enumerate(cell_types):
    ad_v = pct_tbl.loc[ad_libs, ct_name].to_numpy()
    ct_v = pct_tbl.loc[ct_libs, ct_name].to_numpy()
    axes[1].scatter(np.full(len(ad_v), i - 0.15), ad_v, color="#d62728", s=55, zorder=3,
                    label="AD (n=3)" if i == 0 else "")
    axes[1].scatter(np.full(len(ct_v), i + 0.15), ct_v, color="#1f77b4", s=55, zorder=3,
                    label="ct (n=3)" if i == 0 else "")
    axes[1].hlines(ad_v.mean(), i - 0.30, i, color="#d62728", lw=2)
    axes[1].hlines(ct_v.mean(), i, i + 0.30, color="#1f77b4", lw=2)

axes[1].set_xticks(x_pos)
axes[1].set_xticklabels(cell_types)
axes[1].set_ylabel("Percentage of retained nuclei (%)")
axes[1].set_title("Per-library proportions by condition (bars = mean)")
axes[1].legend(frameon=False)

plt.tight_layout()
plt.savefig("results/figures/phase2_celltype_composition.png", dpi=300, bbox_inches="tight")
plt.close("all")

# 4. Check Phase 2 microglial marker presence before sub-clustering
mg_markers = [
    "TREM2", "TYROBP", "APOE", "CD68",
    "C1QA", "C1QB", "C1QC", "CST7",
    "SPP1", "LPL", "P2RY12", "CX3CR1",
]
present = [g for g in mg_markers if g in adata.var_names]
missing = [g for g in mg_markers if g not in adata.var_names]
print("\n=== MICROGLIA MARKER PRESENCE ===")
print("Present:", present)
print("Missing:", missing)

mg = adata[adata.obs["cell_type"] == "mg"]
print(f"\nMicroglia nuclei: {mg.n_obs}")
print("\nAuthor mg subclust_id x condition:")
print(pd.crosstab(mg.obs["subclust_id"], mg.obs["condition"], margins=True))
print("\nAuthor mg subclust_id x library:")
print(pd.crosstab(mg.obs["subclust_id"], mg.obs["library"], margins=True))
