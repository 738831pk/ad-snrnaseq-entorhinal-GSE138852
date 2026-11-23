set.seed(42)
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

padj_cut <- 0.05
lfc_cut <- 0.58
cts <- c("oligo", "astro", "OPC", "neuron", "mg")
p1_de_path <- "/home/PK/ad-immune-deseq2/results/tables/DE_primary_excl2.csv"
p1_gsea_path <- "/home/PK/ad-immune-deseq2/results/tables/GSEA_GO_BP.csv"

# 1. Synthetic whole-tissue bulk DESeq2 (all 11,884 retained GSE138852 nuclei summed per library)
meta <- read.csv("data/pseudobulk/sample_metadata.csv", stringsAsFactors = FALSE)
meta$condition <- factor(meta$condition, levels = c("ct", "AD"))
rownames(meta) <- meta$library

syn_counts <- read.csv("data/pseudobulk/counts_synthetic_bulk.csv",
                       row.names = 1, check.names = FALSE)
stopifnot(all(colnames(syn_counts) == rownames(meta)))

keep <- rowSums(syn_counts) >= 10
dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(syn_counts[keep, , drop = FALSE]),
  colData = meta,
  design = ~ condition
)
dds <- DESeq(dds, quiet = TRUE)
res_raw <- results(dds, name = "condition_AD_vs_ct")
res_shrunk <- lfcShrink(dds, coef = "condition_AD_vs_ct", res = res_raw,
                        type = "apeglm", quiet = TRUE)

syn_de <- data.frame(
  gene = rownames(res_shrunk),
  baseMean = res_shrunk$baseMean,
  log2FoldChange = res_shrunk$log2FoldChange,
  lfcSE = res_shrunk$lfcSE,
  log2FoldChange_raw = res_raw$log2FoldChange,
  stat = res_raw$stat,
  pvalue = res_shrunk$pvalue,
  padj = res_shrunk$padj,
  stringsAsFactors = FALSE
)
syn_de <- syn_de[order(is.na(syn_de$padj), syn_de$padj, syn_de$pvalue), ]
write.csv(syn_de, "results/tables/phase4_DE_synthetic_bulk.csv", row.names = FALSE)

syn_up <- sum(!is.na(syn_de$padj) & syn_de$padj < padj_cut & syn_de$log2FoldChange > lfc_cut)
syn_dn <- sum(!is.na(syn_de$padj) & syn_de$padj < padj_cut & syn_de$log2FoldChange < -lfc_cut)
cat(sprintf("=== SYNTHETIC WHOLE-TISSUE BULK (GSE138852) ===\nTested: %d | Sig: %d (%d up, %d down)\n",
            nrow(syn_de), syn_up + syn_dn, syn_up, syn_dn))
cat("Top 10 synthetic bulk DE genes:\n")
print(head(syn_de[, c("gene", "baseMean", "log2FoldChange", "stat", "padj")], 10), row.names = FALSE)

# 2. Synthetic bulk GO BP GSEA
syn_valid <- syn_de[!is.na(syn_de$stat), ]
mapped <- suppressMessages(bitr(syn_valid$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
syn_m <- merge(syn_valid, mapped, by.x = "gene", by.y = "SYMBOL")
syn_m <- syn_m[order(-abs(syn_m$stat), syn_m$ENTREZID), ]
syn_m <- syn_m[!duplicated(syn_m$ENTREZID), ]
syn_m <- syn_m[order(-syn_m$stat, syn_m$ENTREZID), ]
gl_syn <- setNames(syn_m$stat, syn_m$ENTREZID)

set.seed(42)
syn_gsea <- as.data.frame(gseGO(
  geneList = gl_syn, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
  minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE
))
write.csv(syn_gsea, "results/tables/phase4_GSEA_GO_BP_synthetic_bulk.csv", row.names = FALSE)
cat(sprintf("\nSynthetic bulk GO BP GSEA sig terms: %d (%d act, %d sup)\n",
            nrow(syn_gsea), sum(syn_gsea$NES > 0), sum(syn_gsea$NES < 0)))
if (nrow(syn_gsea) > 0) {
  cat("Top 5 activated:\n")
  print(head(syn_gsea[syn_gsea$NES > 0, c("Description", "NES", "p.adjust")], 5), row.names = FALSE)
  cat("Top 5 suppressed:\n")
  print(head(syn_gsea[syn_gsea$NES < 0, c("Description", "NES", "p.adjust")], 5), row.names = FALSE)
}

# 3. Load Project 1 bulk (GSE159699) and all 5 GSE138852 cell-type DE tables
p1_de <- read.csv(p1_de_path, stringsAsFactors = FALSE)
p1_gsea <- read.csv(p1_gsea_path, stringsAsFactors = FALSE)

p1_sig_up <- p1_de$gene[!is.na(p1_de$padj) & p1_de$padj < padj_cut & p1_de$log2FC_shrunk > lfc_cut]
p1_sig_dn <- p1_de$gene[!is.na(p1_de$padj) & p1_de$padj < padj_cut & p1_de$log2FC_shrunk < -lfc_cut]
cat(sprintf("\n=== PROJECT 1 BULK (GSE159699, AD vs Old) ===\nTested: %d | Sig (padj<0.05 & |LFC|>0.58): %d (%d up, %d down) | GSEA GO BP: %d\n",
            nrow(p1_de), length(p1_sig_up) + length(p1_sig_dn), length(p1_sig_up), length(p1_sig_dn), nrow(p1_gsea)))

de_list <- list()
for (ct in cts) {
  de_list[[ct]] <- read.csv(paste0("results/tables/phase3_DE_", ct, ".csv"), stringsAsFactors = FALSE)
}
de_list[["syn_bulk"]] <- syn_de

# 4. Dilution & Cross-Cohort Quantitative Comparison
comp_rows <- list()
for (nm in c(cts, "syn_bulk")) {
  df <- de_list[[nm]]
  df_sig <- df[!is.na(df$padj) & df$padj < padj_cut & abs(df$log2FoldChange) > lfc_cut, ]
  n_sig <- nrow(df_sig)

  # Within-dataset: recovery in GSE138852 synthetic bulk
  m_syn <- merge(df, syn_de[, c("gene", "log2FoldChange", "stat", "padj")],
                 by = "gene", suffixes = c("_ct", "_syn"))
  m_syn_ok <- m_syn[!is.na(m_syn$stat_ct) & !is.na(m_syn$stat_syn), ]
  rho_syn <- suppressWarnings(cor(m_syn_ok$stat_ct, m_syn_ok$stat_syn, method = "spearman"))

  sig_in_syn <- merge(df_sig[, c("gene", "log2FoldChange", "stat")],
                      syn_de[, c("gene", "log2FoldChange", "stat", "padj")],
                      by = "gene", suffixes = c("_ct", "_syn"))
  rec_syn_same <- sum(!is.na(sig_in_syn$padj) & sig_in_syn$padj < padj_cut &
                      abs(sig_in_syn$log2FoldChange_syn) > lfc_cut &
                      sign(sig_in_syn$stat_ct) == sign(sig_in_syn$stat_syn))
  opp_syn_sig <- sum(!is.na(sig_in_syn$padj) & sig_in_syn$padj < padj_cut &
                     abs(sig_in_syn$log2FoldChange_syn) > lfc_cut &
                     sign(sig_in_syn$stat_ct) != sign(sig_in_syn$stat_syn))
  dir_syn_pct <- if (nrow(sig_in_syn) > 0) mean(sign(sig_in_syn$stat_ct) == sign(sig_in_syn$stat_syn), na.rm = TRUE) * 100 else NA

  # Cross-cohort: comparison against Project 1 (GSE159699) bulk
  m_p1 <- merge(df, p1_de[, c("gene", "log2FC_shrunk", "stat", "padj")],
                by = "gene", suffixes = c("_ct", "_p1"))
  m_p1_ok <- m_p1[!is.na(m_p1$stat_ct) & !is.na(m_p1$stat_p1), ]
  rho_p1 <- suppressWarnings(cor(m_p1_ok$stat_ct, m_p1_ok$stat_p1, method = "spearman"))
  rho_p1_p <- suppressWarnings(cor.test(m_p1_ok$stat_ct, m_p1_ok$stat_p1, method = "spearman")$p.value)

  sig_in_p1 <- merge(df_sig[, c("gene", "log2FoldChange", "stat")],
                     p1_de[, c("gene", "log2FC_shrunk", "stat", "padj")],
                     by = "gene", suffixes = c("_ct", "_p1"))
  rec_p1_same <- sum(!is.na(sig_in_p1$padj) & sig_in_p1$padj < padj_cut &
                     abs(sig_in_p1$log2FC_shrunk) > lfc_cut &
                     sign(sig_in_p1$stat_ct) == sign(sig_in_p1$stat_p1))
  dir_p1_pct <- if (nrow(sig_in_p1) > 0) mean(sign(sig_in_p1$stat_ct) == sign(sig_in_p1$stat_p1), na.rm = TRUE) * 100 else NA

  # GSEA GO BP overlap with Project 1
  g_path <- if (nm == "syn_bulk") "results/tables/phase4_GSEA_GO_BP_synthetic_bulk.csv" else paste0("results/tables/phase3_GSEA_GO_BP_", nm, ".csv")
  g_ct <- read.csv(g_path, stringsAsFactors = FALSE)
  g_ov <- merge(g_ct[, c("ID", "Description", "NES", "p.adjust")],
                p1_gsea[, c("ID", "NES", "p.adjust")],
                by = "ID", suffixes = c("_ct", "_p1"))
  g_same <- sum(sign(g_ov$NES_ct) == sign(g_ov$NES_p1))
  g_opp <- sum(sign(g_ov$NES_ct) != sign(g_ov$NES_p1))

  comp_rows[[nm]] <- data.frame(
    dataset = nm,
    n_sig_DE = n_sig,
    rho_vs_synBulk = round(rho_syn, 3),
    DE_recovered_synBulk_sameDir = rec_syn_same,
    DE_flipped_synBulk_sig = opp_syn_sig,
    DE_sameDir_synBulk_pct = round(dir_syn_pct, 1),
    shared_genes_P1 = nrow(m_p1_ok),
    rho_vs_P1_GSE159699 = round(rho_p1, 3),
    rho_P1_pval = signif(rho_p1_p, 3),
    DE_recovered_P1_sameDir = rec_p1_same,
    DE_sameDir_P1_pct = round(dir_p1_pct, 1),
    GSEA_overlap_P1 = nrow(g_ov),
    GSEA_P1_sameDir = g_same,
    GSEA_P1_oppDir = g_opp,
    stringsAsFactors = FALSE
  )
}

comp_df <- do.call(rbind, comp_rows)
write.csv(comp_df, "results/tables/phase4_bulk_vs_pseudobulk_summary.csv", row.names = FALSE)
cat("\n=== PHASE 4: BULK DILUTION & CROSS-COHORT SUMMARY ===\n")
print(comp_df, row.names = FALSE)

# 5. Track key markers (cell-type + microglia + top DE) across all 5 cell types, synthetic bulk, and Project 1
key_genes <- c(
  "SPP1", "CD163", "DPYD", "SLC11A1", "FKBP5", "CX3CR1", "P2RY12", "APOE", "C1QA", "C1QB", "C1QC", "TYROBP",
  "GFAP", "AQP4", "NEAT1", "MBP", "PLP1", "MOG", "SNAP25", "RBFOX3", "CCK", "CXCL14"
)

heat_rows <- list()
for (nm in c(cts, "syn_bulk", "P1_GSE159699")) {
  if (nm == "P1_GSE159699") {
    sub <- p1_de[p1_de$gene %in% key_genes, c("gene", "log2FC_shrunk", "stat", "padj")]
    colnames(sub)[2] <- "lfc"
  } else {
    sub <- de_list[[nm]][de_list[[nm]]$gene %in% key_genes, c("gene", "log2FoldChange", "stat", "padj")]
    colnames(sub)[2] <- "lfc"
  }
  sub$dataset <- nm
  heat_rows[[nm]] <- sub
}
heat_df <- do.call(rbind, heat_rows)
heat_df$sig_flag <- ifelse(!is.na(heat_df$padj) & heat_df$padj < padj_cut & abs(heat_df$lfc) > lfc_cut, "*", "")
write.csv(heat_df, "results/tables/phase4_key_markers_bulk_vs_celltypes.csv", row.names = FALSE)

# Print wide table of Wald stat + sig star for key markers
wide_lbl <- heat_df %>%
  mutate(val = ifelse(is.na(stat), "NA", paste0(sprintf("%.2f", stat), sig_flag))) %>%
  select(gene, dataset, val)
wide_mat <- reshape(as.data.frame(wide_lbl), idvar = "gene", timevar = "dataset", direction = "wide")
colnames(wide_mat) <- sub("^val\\.", "", colnames(wide_mat))
wide_mat <- wide_mat[match(key_genes, wide_mat$gene), c("gene", cts, "syn_bulk", "P1_GSE159699")]
cat("\n=== KEY MARKERS: DESEQ2 WALD STAT (* = padj<0.05 & |LFC|>0.58) ===\n")
print(wide_mat, row.names = FALSE)

# Print exact shared GSEA pathways between mg / astro / syn_bulk and Project 1
for (nm in c("mg", "astro", "oligo", "syn_bulk")) {
  g_path <- if (nm == "syn_bulk") "results/tables/phase4_GSEA_GO_BP_synthetic_bulk.csv" else paste0("results/tables/phase3_GSEA_GO_BP_", nm, ".csv")
  g_ct <- read.csv(g_path, stringsAsFactors = FALSE)
  g_ov <- merge(g_ct[, c("ID", "Description", "NES", "p.adjust")],
                p1_gsea[, c("ID", "NES", "p.adjust")],
                by = "ID", suffixes = c("_ct", "_p1"))
  if (nrow(g_ov) > 0) {
    g_ov <- g_ov[order(g_ov$p.adjust_ct), ]
    cat(sprintf("\n=== GSEA OVERLAP: %s vs P1 GSE159699 (%d shared; %d same dir, %d opp dir) ===\n",
                nm, nrow(g_ov), sum(sign(g_ov$NES_ct) == sign(g_ov$NES_p1)), sum(sign(g_ov$NES_ct) != sign(g_ov$NES_p1))))
    print(head(g_ov[, c("Description", "NES_ct", "NES_p1", "p.adjust_ct", "p.adjust_p1")], 8), row.names = FALSE)
  }
}

# Plot 1: Key markers heatmap (Wald stat, capped at +/- 6 for visual contrast)
heat_df$gene <- factor(heat_df$gene, levels = rev(key_genes))
heat_df$dataset <- factor(heat_df$dataset, levels = c(cts, "syn_bulk", "P1_GSE159699"))
heat_df$stat_cap <- pmax(pmin(heat_df$stat, 6), -6)

p_heat <- ggplot(heat_df, aes(x = dataset, y = gene, fill = stat_cap)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sig_flag), size = 4.2, vjust = 0.78) +
  scale_fill_gradient2(low = "#1f77b4", mid = "white", high = "#d62728", midpoint = 0,
                       limits = c(-6, 6), na.value = "grey90", name = "Wald stat\n(capped ±6)") +
  geom_vline(xintercept = 5.5, linewidth = 0.8, color = "black") +
  labs(
    title = "Cell-type signals vs whole-tissue synthetic bulk and GSE159699 bulk",
    subtitle = "* indicates padj < 0.05 & |apeglm log2FC| > 0.58; grey = not tested / low count",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid = element_blank())

ggsave("results/figures/phase4_dilution_heatmap.png", p_heat, width = 8.5, height = 7.5, dpi = 300)

# Plot 2: Recovery of cell-type DE genes in synthetic bulk & Project 1 bulk
rec_df <- comp_df %>%
  filter(dataset != "syn_bulk") %>%
  mutate(
    syn_pct = ifelse(n_sig_DE > 0, DE_recovered_synBulk_sameDir / n_sig_DE * 100, 0),
    p1_pct = ifelse(n_sig_DE > 0, DE_recovered_P1_sameDir / n_sig_DE * 100, 0)
  )

plot_rec <- rbind(
  data.frame(cell_type = rec_df$dataset, target = "GSE138852 synthetic bulk (same cohort)",
             pct = rec_df$syn_pct, label = paste0(rec_df$DE_recovered_synBulk_sameDir, "/", rec_df$n_sig_DE)),
  data.frame(cell_type = rec_df$dataset, target = "GSE159699 bulk (Project 1, LTL)",
             pct = rec_df$p1_pct, label = paste0(rec_df$DE_recovered_P1_sameDir, "/", rec_df$n_sig_DE))
)
plot_rec$cell_type <- factor(plot_rec$cell_type, levels = cts)

p_rec <- ggplot(plot_rec, aes(x = cell_type, y = pct, fill = target)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  geom_text(aes(label = label), position = position_dodge(width = 0.72), vjust = -0.35, size = 3) +
  scale_fill_manual(values = c("GSE138852 synthetic bulk (same cohort)" = "#2b5c8f",
                               "GSE159699 bulk (Project 1, LTL)" = "#e07b39")) +
  ylim(0, 108) +
  labs(
    title = "Fraction of cell-type DE genes recovered in bulk RNA-seq",
    subtitle = "Same-direction significance (padj < 0.05 & |log2FC| > 0.58) in bulk",
    x = "GSE138852 cell type", y = "% of cell-type DE genes recovered", fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

ggsave("results/figures/phase4_bulk_recovery.png", p_rec, width = 8, height = 4.8, dpi = 300)
cat("\nSaved plots: phase4_dilution_heatmap.png, phase4_bulk_recovery.png\n")
