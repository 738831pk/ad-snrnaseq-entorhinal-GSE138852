# Alzheimer's Disease Single-Nucleus RNA-seq & Pseudobulk Analysis (GSE138852)

Cell-type-resolved single-nucleus RNA-seq (snRNA-seq) analysis of human entorhinal cortex from **GSE138852** (Grubman et al., *Nature Neuroscience* 2019), paired with a synthetic whole-tissue bulk dilution test and cross-cohort comparison against lateral temporal lobe bulk RNA-seq (**GSE159699**, companion repository `ad-immune-deseq2`).

## Research Questions

1. Which brain cell types drive Alzheimer's disease (AD) transcriptional and neuroinflammatory changes when resolved from bulk tissue?
2. Do human AD microglia exhibit a canonical pro-inflammatory / DAM-like activation state in GSE138852 when tested at the library replicate level (avoiding cell-level pseudoreplication)?
3. How do whole-tissue bulk RNA-seq signals distort or dilute cell-type-specific transcriptional shifts?

## Dataset & Experimental Design

- **Source:** NCBI GEO **GSE138852** (post-mortem human entorhinal cortex snRNA-seq).
- **Matrix:** 13,214 nuclei × 10,850 genes (`11,884` retained after removing author-annotated `doublet` and `unID` nuclei).
- **Replication structure (`n = 3` vs `n = 3`):** Six 10x Chromium libraries (`AD1_AD2`, `AD3_AD4`, `AD5_AD6` vs `Ct1_Ct2`, `Ct3_Ct4`, `Ct5_Ct6`), each pooling nuclei from 2 donors. Because donor-level barcodes are not provided in the GEO matrix, all inferential tests treat **library (`n = 3` AD vs `n = 3` ct)** as the biological replicate.
- **Marker coverage:** 9 of 12 targeted microglial markers are present in the 10,850-gene matrix (`TYROBP`, `APOE`, `C1QA`, `C1QB`, `C1QC`, `SPP1`, `LPL`, `P2RY12`, `CX3CR1`); **`TREM2`, `CD68`, and `CST7` are absent**.

---

## Key Findings

### 1. Cell-Type Composition Shifts (Phase 2)

Across the 11,884 retained nuclei (`n = 3` AD vs `n = 3` ct pooled libraries; exact Mann–Whitney U minimum possible `p = 0.10`):

| Cell type | AD mean % (SD) | ct mean % (SD) | Diff (AD − ct) | Welch `p` | Exact MWU `p` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `oligo` | 77.55 (12.90) | 46.47 (5.53) | +31.07% | 0.037 | 0.10 |
| `astro` | 9.27 (4.99) | 26.19 (4.65) | -16.92% | 0.013 | 0.10 |
| `OPC` | 4.27 (4.23) | 13.95 (2.77) | -9.68% | 0.037 | 0.10 |
| `neuron` | 4.19 (0.47) | 7.32 (2.79) | -3.13% | 0.189 | 0.40 |
| `mg` | 3.61 (2.78) | 5.00 (1.66) | -1.39% | 0.507 | 0.40 |
| `endo` | 1.12 (1.67) | 1.07 (0.30) | +0.04% | 0.969 | 0.70 |

Because proportions sum to 100%, the large oligodendrocyte enrichment in AD libraries (63.4%–88.6% vs 40.5%–51.4% in controls) mechanically lowers relative fractions of astrocytes, OPCs, neurons, and microglia—likely reflecting white-matter sampling or nuclei isolation differences alongside pathology.

![Cell-type composition](results/figures/phase2_celltype_composition.png)

### 2. Microglial Sub-Clustering & Marker Shifts (Phase 2)

Sub-clustering the 449 microglial nuclei (`172` AD, `277` ct; Leiden `res = 0.5`) separates an AD-enriched `SPP1`/`APOE`-high cluster (`mg_leiden 0`: 64 AD, 16 ct) from a control-enriched `CX3CR1`-high homeostatic cluster (`mg_leiden 3`: 4 AD, 93 ct), though single-library batch concentration is prominent (`AD3_AD4` contributes 74/91 AD nuclei in cluster 1; `Ct3_Ct4` contributes 67/93 control nuclei in cluster 3).

At the library pseudobulk level (`log2(CPM + 1)`, `n = 3` vs `3`), AD microglia show higher **`SPP1`** (`+1.79`, 95% CI `[0.49, 3.09]`, Welch `p = 0.019`) and sparse **`LPL`** (`5.8%` AD vs `0.0%` ct nuclei), alongside reduced homeostatic **`CX3CR1`** (`-2.88`, 95% CI `[-4.51, -1.25]`, `p = 0.010`) and a downward trend in **`P2RY12`** (`-2.37`, `p = 0.095`). Complement (`C1QA/B/C`), `APOE`, and `TYROBP` show wide CIs spanning zero.

![Microglia markers by library](results/figures/phase2_mg_markers_by_library.png)

### 3. Library-Level Pseudobulk DE & GO BP Enrichment (Phase 3)

Raw counts were summed per `library × cell_type` for cell types with at least 10 nuclei in all 6 libraries (`endo` excluded: 5 nuclei in `AD1_AD2`, 2 in `AD3_AD4`). `DESeq2` (`~ condition`, `ct` reference, `apeglm` shrinkage; cutoffs `padj < 0.05` and `|log2FC| > 0.58`) and Wald-stat-ranked `clusterProfiler::gseGO` (`BP`, `set.seed(42)`) yielded:

| Cell type | Genes tested | Sig DE (up / down) | GSEA GO BP sig (act / sup) | Immune GSEA | Headline signals |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `astro` | 10,617 | 191 (86 / 105) | 84 (78 / 6) | 10 | `GFAP` (+1.99), `NEAT1` (+2.17); activated innate immune (+1.58) & protein folding (+2.06); suppressed glutamate signaling (-1.90) |
| `oligo` | 10,757 | 54 (28 / 26) | 25 (25 / 0) | 7 | `FKBP5` (+3.64), `NPTX2` (+4.85); activated unfolded protein (+2.09) & Type I interferon (+1.98) |
| `OPC` | 10,104 | 38 (26 / 12) | 27 (8 / 19) | 1 | `RBFOX1` (-1.62), `FKBP5` (+2.20); suppressed presynapse assembly (-2.23) |
| `mg` | 6,574 | 16 (12 / 4) | 103 (28 / 75) | 27 | `CD163` (+4.66), `DPYD` (+2.39), `FKBP5` (+2.60), `SPP1` (+1.35), `CX3CR1` (-2.34); **suppressed** chemokine signaling (-2.21 to -2.43); activated ER stress (+1.90) & mito ATP synthesis (+2.19) |
| `neuron` | 9,883 | 3 (0 / 3) | 43 (41 / 2) | 2 | `CCK`, `CXCL14`, `DLX6-AS1` down; oligodendrocyte dev. (+2.33, ambient RNA confounder); suppressed synapse assembly (-1.55) |

![Pseudobulk volcano](results/figures/phase3_pseudobulk_volcano.png)
![Top GSEA terms](results/figures/phase3_gsea_top_terms.png)

### 4. Bulk Dilution Test & Cross-Cohort Validation vs GSE159699 (Phase 4)

Summing all 11,884 GSE138852 nuclei per library into a **synthetic whole-tissue bulk** (`syn_bulk`) and comparing against companion Project 1 (**GSE159699**, lateral temporal lobe bulk RNA-seq, `AD vs Old`) demonstrated both bulk strengths and bulk failure modes:

| Dataset | Sig DE | vs GSE138852 `syn_bulk` (Spearman ρ, DE recovered) | vs Project 1 GSE159699 (Spearman ρ, DE recovered) | GSEA overlap w/ GSE159699 (same / opp) |
| :--- | :---: | :---: | :---: | :---: |
| `oligo` | 54 | 0.621 (29/54) | 0.184 (6/54) | 1 (1 / 0) |
| `astro` | 191 | 0.648 (121/191) | 0.136 (9/191) | 5 (4 / 1) |
| `OPC` | 38 | 0.487 (24/38) | 0.130 (3/38) | 3 (3 / 0) |
| `neuron` | 3 | 0.500 (3/3) | 0.124 (0/3) | 2 (2 / 0) |
| `mg` | 16 | 0.392 (14/16) | 0.019 (`p = 0.129`, 1/16) | 15 (2 / 13) |
| `syn_bulk` | 912 | 1.000 (912/912) | 0.174 (37/912) | 72 (60 / 12) |

- **Bulk captures cross-cohort synaptic decline & pan-glial stress:** `syn_bulk` and GSE159699 share 72 significant GO BP GSEA terms with **60/72 (83.3%) directionally concordant**, dominated by synaptic transmission/assembly loss (`NES = -2.02` to `-2.25` vs `-1.59` to `-2.09`). Pan-glial `FKBP5` and `NEAT1` replicate strongly in both cohorts.
- **Composition-driven false positives in bulk:** `syn_bulk` calls `912` DE genes (far more than any constituent cell type). For example, `AQP4` is unchanged inside astrocytes (`stat = +0.70`, NS) yet appears significantly downregulated in `syn_bulk` (`stat = -3.32`, `padj < 0.05`) purely due to lower astrocyte proportion in AD libraries.
- **Lineage averaging & dilution:** `APOE` trends upward in `mg` (`+0.74`, NS) but drops in `astro` (`-3.64`) and `OPC` (`-4.07`), producing net downregulation in both `syn_bulk` (`-4.16`) and GSE159699 (`-2.90`). Microglia represent less than 5% of nuclei; genome-wide `mg` Wald stats show near-zero correlation with GSE159699 bulk (`ρ = 0.019`), and only pan-glial `FKBP5` (1/16 `mg` DE genes) reaches significance in GSE159699.

![Bulk dilution heatmap](results/figures/phase4_dilution_heatmap.png)

---

## Confounders & Methodological Limitations

1. **Low statistical power & pooled donors (`n = 3` vs `3`):** Donor pooling prevents donor-level covariate adjustment (age, sex, PMI, APOE genotype) and limits exact non-parametric `p`-values to `>= 0.10`.
2. **Library-level batch effects:** Both global UMAP and microglial subclusters show strong single-library dominance (`AD3_AD4`, `Ct3_Ct4`).
3. **Ambient oligodendrocyte RNA in AD neurons:** `oligodendrocyte development` (`NES = +2.33`) and `glial cell development` (`+2.15`) top neuronal GSEA in AD, consistent with ambient RNA contamination from AD libraries containing 63%–89% oligodendrocytes.
4. **Mitochondrial / OXPHOS direction flip:** 13 of 15 shared `mg` vs GSE159699 GSEA pathways are flipped (OXPHOS activated in GSE138852 `mg`, suppressed in GSE159699 bulk). This tracks elevated `pct_counts_mt` in `AD1_AD2`/`AD5_AD6` (`0.90%–0.92%` vs `0.08%–0.33%` in controls) driving `MT-ATP6`/`MT-CYB` in nuclear RNA, whereas GSE159699 excluded `MT-` genes and captured nuclear-encoded OXPHOS decline.
5. **Shrinkage sensitivity on low-count microglial genes:** `apeglm` raised a line-search warning in `mg` and over-shrank non-top markers (`P2RY12`, `C1QA/B/C`, `APOE`, `TYROBP`) toward `0`; GSEA therefore ranked genes by unshrunken DESeq2 Wald `stat`.
6. **Shared proteostasis stress (`protein folding`):** Activated across all 5 cell types (`NES = 1.85–2.12`); with `n = 3` vs `3` pools, AD unfolded-protein stress cannot be cleanly separated from post-mortem or nuclei-isolation stress.

---

## Repository Structure

```text
ad-snrna-microglia/
├── envs/
│   ├── environment_sc.yml          # Python 3.11 + Scanpy single-cell environment
│   └── environment_r.yml           # R + DESeq2/apeglm/clusterProfiler environment
├── scripts/
│   ├── 00_inspect_data.py          # Phase 0: raw GEO schema & QC inspection
│   ├── 01_download_data.sh         # Download GSE138852 supplementary files from NCBI GEO
│   ├── 02_build_anndata_qc.py      # Phase 1: build AnnData, filter doublet/unID
│   ├── 03_preprocess_umap_validate.py # Phase 1: HVG, PCA, UMAP, Leiden, marker validation
│   ├── 04_composition_and_mg_check.py # Phase 2: library-level composition & marker check
│   ├── 05_microglia_subcluster.py  # Phase 2: 449-nuclei microglia sub-clustering & library stats
│   ├── 06_build_pseudobulk.py      # Phase 3: raw integer pseudobulk aggregation
│   ├── 07_pseudobulk_deseq2.R      # Phase 3: DESeq2 + apeglm across 5 cell types
│   ├── 08_pseudobulk_enrichment.R  # Phase 3: GO BP ORA & Wald-stat GSEA
│   ├── 09_build_synthetic_bulk.py  # Phase 4: whole-tissue synthetic bulk counts
│   └── 10_bulk_vs_pseudobulk.R     # Phase 4: dilution test & GSE159699 cross-cohort comparison
├── results/
│   ├── figures/                    # Phase 1–4 publication-resolution PNG figures
│   └── tables/                     # Phase 2–4 summary, DE, ORA, GSEA, and comparison CSVs
└── .gitignore                      # Excludes raw/processed data/ matrices and .h5ad files
