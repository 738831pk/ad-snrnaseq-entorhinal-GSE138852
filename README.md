# Alzheimer's Disease Single-Nucleus RNA-seq & Pseudobulk Analysis (GSE138852)

Cell-type-resolved single-nucleus RNA-seq (snRNA-seq) analysis of human entorhinal cortex nuclei from **GSE138852** (Grubman et al., *Nat Neurosci* 2019;22:2087-2097, `doi:10.1038/s41593-019-0539-4`), paired with a synthetic whole-tissue bulk dilution test and comparison against lateral temporal lobe whole-tissue bulk RNA-seq (**GSE159699**, companion repository [`ad-temporal-lobe-rnaseq-GSE159699`](https://github.com/738831pk/ad-temporal-lobe-rnaseq-GSE159699)).

## Research Questions

1. Which brain cell types show Alzheimer's disease (AD) transcriptional and neuroinflammatory changes when resolved from bulk tissue?
2. Do human AD microglia exhibit a canonical pro-inflammatory / DAM-like activation state in GSE138852 when tested at the library replicate level (avoiding cell-level pseudoreplication)?
3. How do cell-type-specific signals behave when summed into a synthetic entorhinal bulk profile (`syn_bulk`) and when compared with whole-tissue bulk RNA-seq from a different brain region (GSE159699)?

## Dataset & Experimental Design

- **Source:** NCBI GEO **GSE138852** (post-mortem human entorhinal cortex snRNA-seq; Grubman et al., *Nat Neurosci* 2019;22:2087-2097, `doi:10.1038/s41593-019-0539-4`).
- **Matrix & annotations:** 13,214 nuclei × 10,850 genes (`11,884` retained after removing author-annotated `doublet` and `unID` nuclei). Downstream analyses use the author-provided cell-type labels (`oligo`, `astro`, `OPC`, `neuron`, `mg`, `endo`) after checking canonical marker expression.
- **Replicate structure (`n = 3` vs `n = 3`):** Six 10x Chromium libraries (`AD1_AD2`, `AD3_AD4`, `AD5_AD6` vs `Ct1_Ct2`, `Ct3_Ct4`, `Ct5_Ct6`); library names (e.g. `AD1_AD2`) suggest two donors per library (inferred; donor IDs are not provided in the GEO files). Because each library contains only AD or only control nuclei and donor-level barcodes are absent, all inferential tests treat **library (`n = 3` AD vs `n = 3` ct)** as the replicate unit.
- **Marker coverage:** 9 of 12 targeted microglial markers are present in the 10,850-gene matrix (`TYROBP`, `APOE`, `C1QA`, `C1QB`, `C1QC`, `SPP1`, `LPL`, `P2RY12`, `CX3CR1`); **`TREM2`, `CD68`, and `CST7` are absent**.

---

## Key Findings

### 1. Cell-Type Composition Shifts (Phase 2)

Across the 11,884 retained nuclei (`n = 3` AD vs `n = 3` ct libraries; all composition tests and Welch `p`-values are **exploratory and uncorrected**; exact Mann–Whitney U minimum possible `p = 0.10`):

| Cell type | AD mean % (SD) | ct mean % (SD) | Diff (AD − ct) | Welch `p` | Exact MWU `p` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `oligo` | 77.55 (12.90) | 46.47 (5.53) | +31.07% | 0.037 | 0.10 |
| `astro` | 9.27 (4.99) | 26.19 (4.65) | -16.92% | 0.013 | 0.10 |
| `OPC` | 4.27 (4.23) | 13.95 (2.77) | -9.68% | 0.037 | 0.10 |
| `neuron` | 4.19 (0.47) | 7.32 (2.79) | -3.13% | 0.189 | 0.40 |
| `mg` | 3.61 (2.78) | 5.00 (1.66) | -1.39% | 0.507 | 0.40 |
| `endo` | 1.12 (1.67) | 1.07 (0.30) | +0.04% | 0.969 | 0.70 |

Because proportions sum to 100%, the large oligodendrocyte enrichment in AD libraries (63.4%–88.6% vs 40.5%–51.4% in controls) mechanically lowers relative fractions of astrocytes, OPCs, neurons, and microglia. Because nucleus proportions differ between libraries that are fully confounded with diagnosis, these fractions may reflect white-matter sampling or nuclei-isolation differences rather than true tissue proportions.

![Cell-type composition](results/figures/phase2_celltype_composition.png)

### 2. Microglial Sub-Clustering & Marker Shifts (Phase 2)

Sub-clustering the 449 microglial nuclei (`172` AD, `277` ct; Leiden `res = 0.5`) separates an AD-enriched `SPP1`/`APOE`-high cluster (`mg_leiden 0`: 64 AD, 16 ct) from a control-enriched `CX3CR1`-high homeostatic cluster (`mg_leiden 3`: 4 AD, 93 ct), though single-library batch concentration is prominent (`AD3_AD4` contributes 74/91 AD nuclei in cluster 1; `Ct3_Ct4` contributes 67/93 control nuclei in cluster 3).

In **exploratory, uncorrected** library-level marker tests (`log2(CPM + 1)`, `n = 3` vs `3`), AD microglia show higher **`SPP1`** (`+1.79`, 95% CI `[0.49, 3.09]`, uncorrected Welch `p = 0.019`), alongside reduced homeostatic **`CX3CR1`** (`-2.88`, 95% CI `[-4.51, -1.25]`, uncorrected Welch `p = 0.010`) and a downward trend in **`P2RY12`** (`-2.37`, `p = 0.095`). Complement (`C1QA/B/C`), `APOE`, and `TYROBP` show wide CIs spanning zero (`LPL` is detected in only `5.8%` of AD vs `0.0%` of control nuclei with DESeq2 `padj = NA`, and is omitted from headline claims).

![Microglia markers by library](results/figures/phase2_mg_markers_by_library.png)

### 3. Library-Level Pseudobulk DE & GO BP Enrichment (Phase 3)

Raw counts were summed per `library × cell_type` for cell types with at least 10 nuclei in all 6 libraries (`endo` excluded: 5 nuclei in `AD1_AD2`, 2 in `AD3_AD4`). `DESeq2` (`~ condition`, `ct` reference; cutoffs `padj < 0.05` and **unshrunken** `|log2FC| > 0.58`, matching companion Project 1, with `apeglm` shrunken estimates saved separately in `log2FoldChange_shrunk`) and Wald-stat-ranked `clusterProfiler::gseGO` (`BP`, `set.seed(42)`) yielded:

| Cell type | Genes tested | Sig DE (up / down) | ORA GO BP (up / down) | GSEA GO BP sig (act / sup) | Immune GSEA | Headline signals (unshrunken `log2FC` / GSEA `NES`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `astro` | 10,617 | 191 (86 / 105) | 10 / 1 | 84 (78 / 6) | 10 | `GFAP` (+2.07), `NEAT1` (+2.27); activated innate immune (+1.58) & protein folding (+2.06); suppressed glutamate signaling (-1.90) |
| `oligo` | 10,757 | 55 (28 / 27) | 0 / 0 | 25 (25 / 0) | 7 | `FKBP5` (+3.77); activated unfolded protein (+2.09) & Type I interferon (+1.98) |
| `OPC` | 10,104 | 38 (26 / 12) | 17 / 0 | 27 (8 / 19) | 1 | `RBFOX1` (-1.73), `FKBP5` (+2.40); suppressed presynapse assembly (-2.23) |
| `mg` | 6,574 | 21 (12 / 9) | 27 / 64 | 103 (28 / 75) | 27 | `CD163` (+5.03), `DPYD` (+2.57), `FKBP5` (+2.82), `SPP1` (+1.66), `CX3CR1` (-2.66); **suppressed** chemokine signaling (-2.21 to -2.43); activated ER stress (+1.90) & mito ATP synthesis (+2.19, `MT-`-dependent) |
| `neuron` | 9,883 | 3 (0 / 3) | 0 / 0 | 43 (41 / 2) | 2 | `CCK` (-2.20), `CXCL14` (-2.72), `DLX6-AS1` (-2.58) down; oligodendrocyte dev. (+2.33, ambient RNA confounder); suppressed synapse assembly (-1.55) |

**Sensitivity check (`MT-` gene removal, `scripts/11_sensitivity_no_mt_gsea.R`):** Removing all 11 mitochondrial-encoded (`MT-`) genes from the GSEA ranked lists drops all 9 significant positive OXPHOS/ETC/ATP-synthesis terms in `mg` to **0** (`103 -> 83` total GSEA terms), while ER-stress and protein-folding activation persist (`protein folding` `NES = +2.09`, `ER stress` `NES = +1.93`). In `neuron`, removing `MT-` genes shifts OXPHOS/ETC terms from `0` to **4 suppressed** nuclear-encoded terms (`NES = -1.79` to `-1.80`, `p.adjust = 0.029–0.046`; **post hoc, exploratory**). No OXPHOS/ETC terms were significant before or after `MT-` removal in `oligo`, `astro`, or `OPC`. Note also that `CD163` is commonly a perivascular/border-macrophage marker, so the author-labeled `mg` group may include non-microglial macrophages. Likewise, the 64 downregulated GO BP ORA terms in `mg` are driven by only 7 annotated genes (`CCK`, `CCL3`, `CD83`, `CX3CR1`, `LPAR6`, `OLR1`, `SRGN` out of 9 downregulated DE genes) mapping to heavily overlapping GO terms and are not treated as headline findings.

![Pseudobulk volcano](results/figures/phase3_pseudobulk_volcano.png)
![Top GSEA terms](results/figures/phase3_gsea_top_terms.png)

### 4. Bulk Dilution Test & Comparison with GSE159699 (bulk, lateral temporal lobe) (Phase 4)

Summing all 11,884 GSE138852 entorhinal cortex nuclei per library into a **synthetic whole-tissue bulk** (`syn_bulk`) and comparing against companion Project 1 (**GSE159699**, lateral temporal lobe whole-tissue bulk RNA-seq, `AD vs Old`, `861` sig DE genes [`428` up, `433` down] at `padj < 0.05` & unshrunken `|log2FC| > 0.58`; `415` GSEA GO BP terms) illustrates how pooled profiles behave across brain regions and RNA compartments (entorhinal cortex nuclei vs lateral temporal lobe whole-tissue RNA). Because `syn_bulk` is the sum of the same GSE138852 nuclei, DE recovery in `syn_bulk` holds by construction (a demonstration of pooling/dilution behaviour, not independent evidence):

| Dataset | Sig DE | vs GSE138852 `syn_bulk` (Spearman ρ, DE recovered) | vs Project 1 GSE159699 (Spearman ρ, DE recovered) | GSEA overlap w/ GSE159699 (same / opp) |
| :--- | :---: | :---: | :---: | :---: |
| `oligo` | 55 | 0.621 (30/55) | 0.184 (8/55) | 1 (1 / 0) |
| `astro` | 191 | 0.648 (121/191) | 0.136 (13/191) | 5 (4 / 1) |
| `OPC` | 38 | 0.487 (24/38) | 0.130 (4/38) | 3 (3 / 0) |
| `neuron` | 3 | 0.500 (3/3) | 0.124 (0/3) | 2 (2 / 0) |
| `mg` | 21 | 0.392 (19/21) | 0.019 (`p = 0.129`, 1/21) | 15 (2 / 13) |
| `syn_bulk` | 913 | 1.000 (913/913) | 0.174 (47/913) | 72 (60 / 12) |

- **Bulk captures synaptic decline & pan-glial stress across datasets:** `syn_bulk` (entorhinal cortex nuclei) and GSE159699 (lateral temporal lobe tissue) share 72 GO BP GSEA terms significant in both analyses, with **60/72 (83.3%) directionally concordant**, dominated by synaptic transmission/assembly loss (`NES = -2.02` to `-2.25` vs `-1.59` to `-2.09`). Because shared GSEA terms are restricted to those significant in both analyses and GO terms overlap heavily, these 72 terms are not independent findings. Pan-glial `FKBP5` and `NEAT1` are directionally consistent in both datasets.
- **Bulk-level DE is consistent with composition effects (and higher sequencing depth):** `syn_bulk` calls `913` DE genes (vs `3–191` per cell type), but `syn_bulk` also has much deeper total counts per library (`731,803–4,174,152`, median `2,028,609` vs e.g. `16,348–144,324` in `mg` and `31,876–290,962` in `neuron`), providing greater statistical power—so the larger DE count is not evidence of composition effects alone. For example, `AQP4` is unchanged inside astrocytes (`stat = +0.70`, NS) yet appears significantly downregulated in `syn_bulk` (`stat = -3.32`, `padj < 0.05`), consistent with the lower astrocyte proportion in AD libraries. Because nucleus proportions differ between libraries that are confounded with diagnosis, they may not reflect true tissue proportions.
- **Lineage averaging & dilution:** `APOE` trends upward in `mg` (`+0.74`, NS) but drops in `astro` (`-3.64`) and `OPC` (`-4.07`), consistent with net downregulation in both `syn_bulk` (`-4.16`) and GSE159699 (`-2.90`). Microglia represent less than 5% of nuclei; genome-wide `mg` Wald stats show near-zero correlation with GSE159699 bulk (`ρ = 0.019`), and only pan-glial `FKBP5` (1/21 `mg` DE genes) reaches significance in GSE159699.

![Bulk dilution heatmap](results/figures/phase4_dilution_heatmap.png)

---

## What This Shows and Does Not Show

**Answering Research Question 2 (Microglial DAM / pro-inflammatory activation in GSE138852):**

- **What this shows:**
  - At the library replicate level (`n = 3` AD vs `n = 3` ct), evidence for canonical DAM activation in GSE138852 microglia (`mg`) is **mixed and inconclusive**: exploratory, uncorrected library-level marker checks and pseudobulk DESeq2 show higher `SPP1` (`+1.66` unshrunken `log2FC`, `padj = 0.041`) and lower homeostatic `CX3CR1` (`-2.66`, `padj = 0.0083`)—partly DAM-like—whereas `C1QA/B/C`, `APOE`, and `TYROBP` are not significantly changed and chemokine-signaling GSEA pathways are suppressed (`NES = -2.21` to `-2.43`).
  - Moreover, `SPP1` is also significantly upregulated in `astro` and `OPC`, so its increase may reflect library, ambient-RNA, or shared stress effects rather than microglia-specific activation; combined with the absence of `TREM2`, `CD68`, and `CST7` from the 10,850-gene matrix and `n = 3` vs `3` libraries, the DAM question remains inconclusive.
  - In the summed entorhinal profile (`syn_bulk`), microglial DE genes stay detectable by construction (19/21 `mg` DE genes recovered in the same direction, including `SPP1`, `CX3CR1`, `CD163`, `SLC11A1`, and `FKBP5`), but they are not microglia-specific there (e.g., `SPP1` is also significant in `astro` and `OPC`), and they do not reproduce in GSE159699 bulk (`ρ = 0.019`, `p = 0.129`; different brain region and RNA compartment).
- **What this does not show:**
  - It **does not rule out** canonical DAM activation in human AD microglia: key DAM markers **`TREM2`, `CD68`, and `CST7` are absent** from the 10,850-gene GSE138852 matrix, and `n = 3` vs `n = 3` libraries has very low statistical power.
  - Because each library contains only AD or only control nuclei (**full library–diagnosis confounding**) and donor IDs are unavailable, observed shifts cannot be separated from library-level technical, sampling, or post-mortem effects.
  - Because `CD163` is commonly a perivascular/border-macrophage marker and cell labels are author-provided, signals in `mg` cannot be attributed exclusively to parenchymal microglia.

---

## Confounders & Methodological Limitations

1. **Full confounding of library batch and diagnosis (`n = 3` vs `3`):** Each library contains only AD or only control nuclei, so library batch and diagnosis are fully confounded; with `n = 3` vs `3` libraries, batch and disease effects cannot be separated. Furthermore, inferred donor pooling prevents donor-level covariate adjustment (age, sex, PMI, APOE genotype) and limits exact non-parametric `p`-values to `>= 0.10`.
2. **Single-library clustering dominance:** Both global UMAP and microglial subclusters show strong single-library concentration (`AD1_AD2`, `AD3_AD4`, `Ct3_Ct4`), and exploratory composition/marker tests (`n = 3` vs `3`) are uncorrected.
3. **Nuclei vs whole-tissue RNA & author cell-type labels:** Comparisons against GSE159699 cross both brain region (entorhinal cortex vs lateral temporal lobe) and RNA compartment (snRNA-seq nuclear RNA, enriched for pre-mRNA/intronic transcripts, vs whole-tissue bulk RNA). Cell-type definitions rely on the author-provided labels from GSE138852 rather than de novo reference mapping.
4. **Ambient oligodendrocyte RNA in AD neurons:** `oligodendrocyte development` (`NES = +2.33`) and `glial cell development` (`+2.15`) top neuronal GSEA in AD, consistent with ambient RNA contamination from AD libraries containing 63%–89% oligodendrocytes.
5. **Mitochondrial / OXPHOS direction flip (`MT-`-gene dependence):** 13 of 15 shared `mg` vs GSE159699 GSEA pathways have opposite signs (OXPHOS activated in GSE138852 `mg`, suppressed in GSE159699 bulk). Removing all 11 `MT-` genes eliminates all 9 positive OXPHOS/ETC terms in `mg` (`9 -> 0`) and uncovers 4 suppressed nuclear-encoded ETC terms in `neuron` (`0 -> 4`, `NES = -1.79` to `-1.80`; post hoc, exploratory). One hypothesis—consistent with higher `pct_counts_mt` in `AD1_AD2`/`AD5_AD6` (`0.90%–0.92%` vs `0.08%–0.33%` in controls) and the absence of `MT-` genes in GSE159699—is differential retention of cytoplasmic/mitochondrial reads across libraries. Notably, `AD3_AD4` has low `pct_counts_mt` (`0.12%`) like controls, so this pattern appears in only 2 of 3 AD libraries and may be library-specific; batch-diagnosis confounding prevents separating technical retention from biology.
6. **Shrinkage sensitivity on low-count microglial genes:** `apeglm` raised a line-search warning in `mg` and over-shrank non-top markers (`P2RY12`, `C1QA/B/C`, `APOE`, `TYROBP`, and 5 downregulated DE genes) toward `0`; DE thresholding therefore uses **unshrunken `log2FC`** (with `apeglm` estimates retained in `log2FoldChange_shrunk`) and GSEA ranks by unshrunken DESeq2 Wald `stat`.
7. **Shared pan-cell-type stress (`FKBP5`, `NEAT1`, `protein folding`):** `FKBP5`, `NEAT1`, and `protein folding` (`NES = 1.85–2.12`) shift upward across all 5 cell types from the same libraries, which is also consistent with a library-wide or post-mortem/nuclei-isolation stress effect that cannot be separated from AD biology at `n = 3` vs `3`.
8. **`NPTX2` caveat:** `NPTX2` is normally a neuronal gene, so its large oligodendrocyte signal (`log2FC = +5.08`, `padj = 6.2e-08`) may reflect ambient neuronal RNA (hypothesis, not tested). It is also up in `syn_bulk` (`+4.81`, `padj = 8.1e-15`) but down in GSE159699 bulk (`log2FC = -1.03`, `padj = 0.028`), the opposite direction, consistent with differences in brain region, RNA compartment and sample composition (not tested).

---

## Repository Structure

```text
ad-snrna-microglia/
├── envs/
│   ├── environment_sc.yml          # Python 3.11 + Scanpy single-cell environment
│   └── environment_r.yml           # R + DESeq2/apeglm/clusterProfiler environment
├── external/project1/
│   ├── DE_primary_excl2.csv        # GSE159699 bulk DE table (from ad-temporal-lobe-rnaseq-GSE159699)
│   ├── GSEA_GO_BP.csv              # GSE159699 bulk GO BP GSEA table
│   └── SOURCE.txt                  # Source repository commit hash
├── scripts/
│   ├── 00_inspect_data.py          # Phase 0: raw GEO schema & QC inspection
│   ├── 01_download_data.sh         # Download GSE138852 supplementary files from NCBI GEO
│   ├── 02_build_anndata_qc.py      # Phase 1: build AnnData, filter doublet/unID
│   ├── 03_preprocess_umap_validate.py # Phase 1: HVG, PCA, UMAP, Leiden, marker check
│   ├── 04_composition_and_mg_check.py # Phase 2: library-level composition & marker check
│   ├── 05_microglia_subcluster.py  # Phase 2: 449-nuclei microglia sub-clustering & library stats
│   ├── 06_build_pseudobulk.py      # Phase 3: raw integer pseudobulk aggregation
│   ├── 07_pseudobulk_deseq2.R      # Phase 3: DESeq2 + apeglm across 5 cell types
│   ├── 08_pseudobulk_enrichment.R  # Phase 3: GO BP ORA & Wald-stat GSEA
│   ├── 09_build_synthetic_bulk.py  # Phase 4: whole-tissue synthetic bulk counts
│   ├── 10_bulk_vs_pseudobulk.R     # Phase 4: dilution test & GSE159699 comparison
│   └── 11_sensitivity_no_mt_gsea.R # Sensitivity check: GSEA after removing MT- genes
├── results/
│   ├── figures/                    # Phase 1–4 publication-resolution PNG figures
│   └── tables/                     # Phase 2–4 summary, DE, ORA, GSEA, and comparison CSVs
└── .gitignore                      # Excludes raw/processed data/ matrices and .h5ad files
```

## Reproducibility

```bash
# 1. Create environments
conda env create -f envs/environment_sc.yml
conda env create -f envs/environment_r.yml

# 2. Download GSE138852 data into data/
bash scripts/01_download_data.sh

# 3. Phases 0–4 (Python single-cell & pseudobulk prep)
conda activate sc
python scripts/00_inspect_data.py
python scripts/02_build_anndata_qc.py
python scripts/03_preprocess_umap_validate.py
python scripts/04_composition_and_mg_check.py
python scripts/05_microglia_subcluster.py
python scripts/06_build_pseudobulk.py
python scripts/09_build_synthetic_bulk.py

# 4. Phases 3–4 (R pseudobulk DESeq2, GSEA, sensitivity check, and bulk comparison)
conda activate geo-de
Rscript scripts/07_pseudobulk_deseq2.R
Rscript scripts/08_pseudobulk_enrichment.R
Rscript scripts/11_sensitivity_no_mt_gsea.R
# Reads vendored GSE159699 tables from external/project1/ (no external repo path required)
Rscript scripts/10_bulk_vs_pseudobulk.R
```
