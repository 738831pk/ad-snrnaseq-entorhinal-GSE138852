set.seed(42)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

cts <- c("oligo", "astro", "OPC", "neuron", "mg")
padj_cut <- 0.05
lfc_cut <- 0.58
immune_pat <- "immune|inflam|cytokine|microglia|macrophage|leukocyte|complement|antigen|interferon|MHC|chemokine|phagocyt|T cell|B cell"

summary_rows <- list()
plot_rows <- list()

for (ct in cts) {
  df <- read.csv(paste0("results/tables/phase3_DE_", ct, ".csv"), stringsAsFactors = FALSE)
  df <- df[!is.na(df$stat), ]

  mapped <- suppressMessages(bitr(
    df$gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  ))
  df_m <- merge(df, mapped, by.x = "gene", by.y = "SYMBOL")
  df_m <- df_m[order(-abs(df_m$stat), df_m$ENTREZID), ]
  df_m <- df_m[!duplicated(df_m$ENTREZID), ]

  # 1. GO BP ORA (up and down separately against cell-type tested universe)
  universe_ids <- df_m$ENTREZID
  up_ids <- df_m$ENTREZID[!is.na(df_m$padj) & df_m$padj < padj_cut & df_m$log2FoldChange > lfc_cut]
  dn_ids <- df_m$ENTREZID[!is.na(df_m$padj) & df_m$padj < padj_cut & df_m$log2FoldChange < -lfc_cut]

  ora_all <- data.frame()
  for (dir_lbl in c("up_in_AD", "down_in_AD")) {
    gids <- if (dir_lbl == "up_in_AD") up_ids else dn_ids
    if (length(gids) >= 5) {
      eo <- enrichGO(
        gene = gids,
        universe = universe_ids,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05,
        readable = TRUE
      )
      eo_df <- as.data.frame(eo)
      if (nrow(eo_df) > 0) {
        eo_df$direction <- dir_lbl
        ora_all <- rbind(ora_all, eo_df)
      }
    }
  }
  write.csv(ora_all, paste0("results/tables/phase3_ORA_GO_BP_", ct, ".csv"), row.names = FALSE)

  n_ora_up <- sum(ora_all$direction == "up_in_AD")
  n_ora_dn <- sum(ora_all$direction == "down_in_AD")

  # 2. GO BP GSEA (ranked by Wald stat, deterministic seed per cell type)
  df_rank <- df_m[order(-df_m$stat, df_m$ENTREZID), ]
  gene_list <- df_rank$stat
  names(gene_list) <- df_rank$ENTREZID

  set.seed(42)
  gsea <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 15,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose = FALSE
  )
  gsea_df <- as.data.frame(gsea)
  write.csv(gsea_df, paste0("results/tables/phase3_GSEA_GO_BP_", ct, ".csv"), row.names = FALSE)

  n_gsea_act <- sum(gsea_df$NES > 0)
  n_gsea_sup <- sum(gsea_df$NES < 0)
  imm_df <- gsea_df[grepl(immune_pat, gsea_df$Description, ignore.case = TRUE), ]

  summary_rows[[ct]] <- data.frame(
    cell_type = ct,
    mapped_genes = nrow(df_m),
    ora_up_terms = n_ora_up,
    ora_down_terms = n_ora_dn,
    gsea_sig_total = nrow(gsea_df),
    gsea_activated = n_gsea_act,
    gsea_suppressed = n_gsea_sup,
    gsea_immune_terms = nrow(imm_df),
    stringsAsFactors = FALSE
  )

  cat(sprintf("\n================ %s (mapped=%d | ORA up=%d, down=%d | GSEA=%d: %d act, %d sup | immune=%d) ================\n",
              ct, nrow(df_m), n_ora_up, n_ora_dn, nrow(gsea_df), n_gsea_act, n_gsea_sup, nrow(imm_df)))

  if (nrow(gsea_df) > 0) {
    act <- gsea_df[gsea_df$NES > 0, ]
    act <- act[order(act$p.adjust, -act$NES), ]
    sup <- gsea_df[gsea_df$NES < 0, ]
    sup <- sup[order(sup$p.adjust, sup$NES), ]

    if (nrow(act) > 0) {
      cat("Top ACTIVATED GSEA terms:\n")
      print(head(act[, c("Description", "NES", "p.adjust")], 5), row.names = FALSE)
    }
    if (nrow(sup) > 0) {
      cat("Top SUPPRESSED GSEA terms:\n")
      print(head(sup[, c("Description", "NES", "p.adjust")], 5), row.names = FALSE)
    }
    if (nrow(imm_df) > 0) {
      cat("Immune-related GSEA terms (top 5):\n")
      imm_ord <- imm_df[order(imm_df$p.adjust), ]
      print(head(imm_ord[, c("Description", "NES", "p.adjust")], 5), row.names = FALSE)
    }

    top_plot <- rbind(head(act, 4), head(sup, 4))
    top_plot$cell_type <- ct
    plot_rows[[ct]] <- top_plot[, c("cell_type", "Description", "NES", "p.adjust")]
  }
}

sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, "results/tables/phase3_enrichment_summary.csv", row.names = FALSE)

cat("\n=== PHASE 3 ENRICHMENT SUMMARY ===\n")
print(sum_df, row.names = FALSE)

if (length(plot_rows) > 0) {
  p_df <- do.call(rbind, plot_rows)
  p_df$cell_type <- factor(p_df$cell_type, levels = cts)
  p_df$Direction <- ifelse(p_df$NES > 0, "Activated in AD", "Suppressed in AD")
  p_df$short_desc <- ifelse(nchar(p_df$Description) > 48,
                            paste0(substr(p_df$Description, 1, 45), "..."),
                            p_df$Description)
  p_df$label <- paste0(p_df$cell_type, " | ", p_df$short_desc)
  p_df <- p_df[order(p_df$cell_type, p_df$NES), ]
  p_df$label <- factor(p_df$label, levels = unique(p_df$label))

  p <- ggplot(p_df, aes(x = NES, y = label, fill = Direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = c("Activated in AD" = "#d62728", "Suppressed in AD" = "#1f77b4")) +
    facet_grid(cell_type ~ ., scales = "free_y", space = "free_y") +
    labs(
      title = "Top GO BP GSEA terms per cell type (pseudobulk AD vs ct)",
      subtitle = "Ranked by DESeq2 Wald stat (n=3 vs 3 pooled libraries; set.seed(42); padj < 0.05)",
      x = "Normalized Enrichment Score (NES)",
      y = NULL,
      fill = NULL
    ) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

  ggsave("results/figures/phase3_gsea_top_terms.png", p, width = 10, height = 9, dpi = 300)
  cat("\nSaved plot: results/figures/phase3_gsea_top_terms.png\n")
}
