import numpy as np
import pandas as pd

print("=== 1. COVARIATES ===")
cov = pd.read_csv("data/GSE138852_covariates.csv.gz", index_col=0)
print("Shape:", cov.shape)
print("Columns:", list(cov.columns))
print("\nHead(3):\n", cov.head(3))
print("\nMissing values:\n", cov.isna().sum())

for col in cov.columns:
    print(f"\nValue counts [{col}]:")
    print(cov[col].value_counts(dropna=False))

print("\n=== 2. COUNTS ===")
counts = pd.read_csv("data/GSE138852_counts.csv.gz", index_col=0)
print("Shape (genes x cells):", counts.shape)
print("Dtypes:\n", counts.dtypes.value_counts())
print("\nTop-left 3x3:\n", counts.iloc[:3, :3])
print("\nFirst 10 gene names:", list(counts.index[:10]))
mt_genes = [g for g in counts.index if str(g).upper().startswith("MT-")]
print(f"MT- genes: {len(mt_genes)} | examples: {mt_genes[:5]}")

vals = counts.to_numpy()
n_na = int(np.isnan(vals).sum()) if np.issubdtype(vals.dtype, np.floating) else 0
finite = vals[~np.isnan(vals)] if n_na > 0 else vals
print("NaNs:", n_na)
print("Min:", float(finite.min()), "| Max:", float(finite.max()))
print("Any negative:", bool(np.any(finite < 0)))
print("All exact integers:", bool(np.all(finite == np.floor(finite))))
print("Example non-zero values:", finite[finite > 0][:10].tolist())

print("\n=== 3. ALIGNMENT & DUPLICATES ===")
print("Duplicate genes:", int(counts.index.duplicated().sum()))
print("Duplicate cells (counts):", int(counts.columns.duplicated().sum()))
print("Duplicate cells (cov):", int(cov.index.duplicated().sum()))
print("Cell IDs match exact order:", counts.columns.equals(cov.index))
print("Cell IDs match as set:", set(counts.columns) == set(cov.index))

print("\n=== 4. BARCODE SUFFIX (LIBRARY) & CROSS-TABS ===")
cov["library"] = [str(x).split("_", 1)[1] if "_" in str(x) else "NO_SUFFIX" for x in cov.index]
if "oupSample.batchCond" in cov.columns:
    print("\nLibrary x Condition:\n", pd.crosstab(cov["library"], cov["oupSample.batchCond"], margins=True))
if "oupSample.cellType" in cov.columns and "oupSample.batchCond" in cov.columns:
    print("\nCellType x Condition:\n", pd.crosstab(cov["oupSample.cellType"], cov["oupSample.batchCond"], margins=True))
if "oupSample.cellType" in cov.columns:
    print("\nLibrary x CellType:\n", pd.crosstab(cov["library"], cov["oupSample.cellType"], margins=True))
