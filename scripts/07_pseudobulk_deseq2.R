suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

meta <- read.csv("data/pseudobulk/sample_metadata.csv", stringsAsFactors = FALSE)
meta$condition <- factor(meta$condition, levels = c("ct", "AD"))
rownames(meta) <- meta$library

cts <- c("oligo", "astro", "OPC", "neuron", "mg")
padj_cut <- 0.05
lfc_cut <- 0.58

summary_list <- list()
volcano_list <- list()
mg_markers <- c("TYROBP", "APOE", "C1QA", "C1QB", "C1QC", "SPP1", "LPL", "P2RY12", "CX3CR1")

for (ct in cts) {
  counts <- read.csv(paste0("data/pseudobulk/counts_", ct, ".csv"),
                     row.names = 1, check.names = FALSE)
  stopifnot(all(colnames(counts) == rownames(meta)))

  keep <- rowSums(counts) >= 10
  dds <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts[keep, , drop = FALSE]),
    colData = meta,
    design = ~ condition
  )
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "condition_AD_vs_ct"
  stopifnot(coef_name %in% resultsNames(dds))

  res_raw <- results(dds, name = coef_name)
  res_shrunk <- lfcShrink(dds, coef = coef_name, res = res_raw,
                          type = "apeglm", quiet = TRUE)

  df <- data.frame(
    gene = rownames(res_raw),
    baseMean = res_raw$baseMean,
    log2FoldChange = res_raw$log2FoldChange,
    lfcSE = res_raw$lfcSE,
    log2FoldChange_shrunk = res_shrunk$log2FoldChange,
    lfcSE_shrunk = res_shrunk$lfcSE,
    stat = res_raw$stat,
    pvalue = res_raw$pvalue,
    padj = res_raw$padj,
    stringsAsFactors = FALSE
  )
  df <- df[order(is.na(df$padj), df$padj, df$pvalue), ]
  write.csv(df, paste0("results/tables/phase3_DE_", ct, ".csv"), row.names = FALSE)

  sig_padj <- sum(!is.na(df$padj) & df$padj < padj_cut)
  sig_up <- sum(!is.na(df$padj) & df$padj < padj_cut & df$log2FoldChange > lfc_cut)
  sig_down <- sum(!is.na(df$padj) & df$padj < padj_cut & df$log2FoldChange < -lfc_cut)

  summary_list[[ct]] <- data.frame(
    cell_type = ct,
    genes_tested = nrow(df),
    sig_padj_only = sig_padj,
    sig_up = sig_up,
    sig_down = sig_down,
    sig_total = sig_up + sig_down,
    stringsAsFactors = FALSE
  )

  cat(sprintf("\n=== %s (tested=%d | sig=%d: %d up, %d down) ===\n",
              ct, nrow(df), sig_up + sig_down, sig_up, sig_down))
  top_sig <- df[!is.na(df$padj) & df$padj < padj_cut & abs(df$log2FoldChange) > lfc_cut, ]
  if (nrow(top_sig) > 0) {
    print(head(top_sig[, c("gene", "baseMean", "log2FoldChange", "pvalue", "padj")], 8), row.names = FALSE)
  } else {
    cat("No genes pass padj<0.05 & |log2FC|>0.58. Top 5 by raw pvalue:\n")
    print(head(df[, c("gene", "baseMean", "log2FoldChange", "pvalue", "padj")], 5), row.names = FALSE)
  }

  if (ct == "mg") {
    cat("\n=== MICROGLIA TARGET MARKERS IN DESEQ2 (mg) ===\n")
    m_df <- df[df$gene %in% mg_markers, c("gene", "baseMean", "log2FoldChange", "log2FoldChange_shrunk", "lfcSE", "pvalue", "padj")]
    print(m_df, row.names = FALSE)
  }

  vdf <- df[!is.na(df$padj), ]
  vdf$cell_type <- ct
  vdf$status <- "NS"
  vdf$status[vdf$padj < padj_cut & vdf$log2FoldChange > lfc_cut] <- "Up in AD"
  vdf$status[vdf$padj < padj_cut & vdf$log2FoldChange < -lfc_cut] <- "Down in AD"
  volcano_list[[ct]] <- vdf
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, "results/tables/phase3_DE_summary.csv", row.names = FALSE)

cat("\n=== PHASE 3 PSEUDOBULK DE SUMMARY (n=3 AD vs n=3 ct) ===\n")
print(summary_df, row.names = FALSE)

# Plot 1: Faceted volcano
v_all <- do.call(rbind, volcano_list)
v_all$cell_type <- factor(v_all$cell_type, levels = cts)
v_all$neglog10p <- -log10(pmax(v_all$padj, 1e-300))

lab_df <- v_all %>%
  filter(status != "NS") %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = 5, with_ties = FALSE) %>%
  ungroup()
mg_extra <- v_all %>%
  filter(cell_type == "mg", gene %in% c("SPP1", "CX3CR1"))
lab_df <- bind_rows(lab_df, mg_extra) %>%
  distinct(cell_type, gene, .keep_all = TRUE)

p_vol <- ggplot(v_all, aes(x = log2FoldChange, y = neglog10p, color = status)) +
  geom_point(alpha = 0.55, size = 1.1) +
  scale_color_manual(values = c("Up in AD" = "#d62728", "Down in AD" = "#1f77b4", "NS" = "grey75")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.35, color = "grey40") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.35, color = "grey40") +
  geom_text_repel(data = lab_df, aes(label = gene), size = 2.6, box.padding = 0.45, point.padding = 0.25, force = 2, min.segment.length = 0, max.overlaps = 20, seed = 42, show.legend = FALSE) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 3) +
  labs(
    title = "Pseudobulk DESeq2 by cell type (AD vs ct, n=3 vs 3 pooled libraries)",
    subtitle = "Cutoffs: padj < 0.05 & |unshrunken log2FC| > 0.58",
    x = "Unshrunken log2 fold change (AD / ct)",
    y = "-log10(padj)",
    color = NULL,
    caption = "Note: y-axes differ per panel."
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

ggsave("results/figures/phase3_pseudobulk_volcano.png", p_vol, width = 11, height = 7, dpi = 300)

# Plot 2: DE count bar chart
bar_df <- rbind(
  data.frame(cell_type = summary_df$cell_type, direction = "Up in AD", count = summary_df$sig_up),
  data.frame(cell_type = summary_df$cell_type, direction = "Down in AD", count = -summary_df$sig_down)
)
bar_df$cell_type <- factor(bar_df$cell_type, levels = cts)

p_bar <- ggplot(bar_df, aes(x = cell_type, y = count, fill = direction)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = 0, linewidth = 0.4, color = "black") +
  scale_fill_manual(values = c("Up in AD" = "#d62728", "Down in AD" = "#1f77b4")) +
  labs(
    title = "Significant pseudobulk DE genes per cell type",
    subtitle = "DESeq2 (~ condition), n=3 AD vs n=3 ct pooled libraries; padj < 0.05 & |unshrunken log2FC| > 0.58",
    x = "Cell type",
    y = "Number of DE genes (+ up / - down in AD)",
    fill = NULL
  ) +
  theme_bw(base_size = 10)

ggsave("results/figures/phase3_de_counts.png", p_bar, width = 7.5, height = 4.5, dpi = 300)
cat("\nSaved plots: phase3_pseudobulk_volcano.png, phase3_de_counts.png\n")
