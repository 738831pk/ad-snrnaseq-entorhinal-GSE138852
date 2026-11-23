set.seed(42)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
})

cts <- c("mg", "oligo", "astro", "OPC", "neuron")
oxphos_pat <- "oxidative phosphorylation|ATP synthesis|electron transport|respiratory chain|proton motive|aerobic respiration|cellular respiration"

summary_rows <- list()
mg_detail <- NULL

for (ct in cts) {
  df <- read.csv(paste0("results/tables/phase3_DE_", ct, ".csv"), stringsAsFactors = FALSE)
  df <- df[!is.na(df$stat), ]

  mt_genes <- df$gene[grepl("^MT-", df$gene)]
  df_nomt <- df[!grepl("^MT-", df$gene), ]

  mapped <- suppressMessages(bitr(
    df_nomt$gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  ))
  df_m <- merge(df_nomt, mapped, by.x = "gene", by.y = "SYMBOL")
  df_m <- df_m[order(-abs(df_m$stat), df_m$ENTREZID), ]
  df_m <- df_m[!duplicated(df_m$ENTREZID), ]
  df_rank <- df_m[order(-df_m$stat, df_m$ENTREZID), ]

  gene_list <- setNames(df_rank$stat, df_rank$ENTREZID)

  set.seed(42)
  gsea_nomt <- as.data.frame(gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 15,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose = FALSE
  ))

  orig <- read.csv(paste0("results/tables/phase3_GSEA_GO_BP_", ct, ".csv"), stringsAsFactors = FALSE)

  orig_ox <- orig[grepl(oxphos_pat, orig$Description, ignore.case = TRUE), ]
  nomt_ox <- if (nrow(gsea_nomt) > 0) gsea_nomt[grepl(oxphos_pat, gsea_nomt$Description, ignore.case = TRUE), ] else gsea_nomt

  summary_rows[[ct]] <- data.frame(
    cell_type = ct,
    mt_genes_removed = length(mt_genes),
    orig_gsea_total = nrow(orig),
    orig_gsea_act = sum(orig$NES > 0),
    orig_gsea_sup = sum(orig$NES < 0),
    noMT_gsea_total = nrow(gsea_nomt),
    noMT_gsea_act = if (nrow(gsea_nomt) > 0) sum(gsea_nomt$NES > 0) else 0,
    noMT_gsea_sup = if (nrow(gsea_nomt) > 0) sum(gsea_nomt$NES < 0) else 0,
    orig_oxphos_sig = nrow(orig_ox),
    noMT_oxphos_sig = nrow(nomt_ox),
    stringsAsFactors = FALSE
  )

  cat(sprintf("\n================ %s (MT- removed: %d [%s]) ================\n",
              ct, length(mt_genes), paste(mt_genes, collapse = ", ")))
  cat(sprintf("GSEA total: %d -> %d | OXPHOS/ETC/ATP-synth sig terms: %d -> %d\n",
              nrow(orig), nrow(gsea_nomt), nrow(orig_ox), nrow(nomt_ox)))

  if (nrow(orig_ox) > 0 || nrow(nomt_ox) > 0) {
    comp_ox <- merge(
      orig_ox[, c("ID", "Description", "NES", "p.adjust")],
      nomt_ox[, c("ID", "Description", "NES", "p.adjust")],
      by = c("ID", "Description"),
      all = TRUE,
      suffixes = c("_orig", "_noMT")
    )
    comp_ox <- comp_ox[order(is.na(comp_ox$p.adjust_noMT), comp_ox$p.adjust_orig), ]
    print(comp_ox, row.names = FALSE)
    if (ct == "mg") mg_detail <- comp_ox
  }

  if (ct == "mg") {
    write.csv(gsea_nomt, "results/tables/phase3_sensitivity_noMT_GSEA_mg.csv", row.names = FALSE)
    cat("\nTop 8 ACTIVATED GSEA terms in mg (no MT- genes):\n")
    act <- gsea_nomt[gsea_nomt$NES > 0, ]
    act <- act[order(act$p.adjust, -act$NES), ]
    print(head(act[, c("Description", "NES", "p.adjust")], 8), row.names = FALSE)
  }
}

sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, "results/tables/phase3_sensitivity_noMT_summary.csv", row.names = FALSE)
if (!is.null(mg_detail)) {
  write.csv(mg_detail, "results/tables/phase3_sensitivity_noMT_mg_oxphos.csv", row.names = FALSE)
}

cat("\n=== TASK 2 SUMMARY: GSEA BEFORE VS AFTER REMOVING MT- GENES ===\n")
print(sum_df, row.names = FALSE)
