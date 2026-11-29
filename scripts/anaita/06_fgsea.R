# =============================================================================
# 06_fgsea.R
# Preranked GSEA on the 50 mouse Hallmark gene sets for each contrast, using
# two rankings of protein-coding genes:
#   log2FoldChange - the authors' shared GSEA code (literal reproduction)
#   stat           - the DESeq2 Wald statistic, which weighs each fold change
#                    by its standard error (the group's test of how Table S1
#                    was produced)
#
# Inputs:  WORK_DIR/res_list.rds, gene_info.rds; mh.all.v2023.1.Mm.symbols.gmt
# Outputs: WORK_DIR/fgsea_results.rds
#          results/fgsea/anaita/fgsea_<ranking>_<contrast>.tsv, fgsea_summary.tsv
#
# Submit: sbatch -J an_06_fgsea scripts/anaita/run_r_step.sbatch 06_fgsea.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(fgsea)
  library(dplyr)
})

res_list  <- readRDS(file.path(WORK_DIR, "res_list.rds"))
gene_info <- readRDS(file.path(WORK_DIR, "gene_info.rds"))

# The authors' own gene set file, so set membership matches theirs exactly
# (msigdbr would supply a newer MSigDB release with different contents).
stopifnot(file.exists(HALLMARK_GMT))
hallmark <- gmtPathways(HALLMARK_GMT)
cat(sprintf("Loaded %d Hallmark gene sets\n", length(hallmark)))

# ---- Ranked gene list ---------------------------------------------------------
# Protein-coding genes only, as in the authors' script (they filter before
# ranking). fgsea matches on gene symbols, and several Ensembl IDs can share a
# symbol; one entry is kept per symbol, the one with the largest absolute score.
# This matches fgsea 1.32's own handling in Jacque's R 4.4.1 rerun.
build_ranks <- function(res, rank_by) {
  df <- data.frame(gene_id = rownames(res), score = res[[rank_by]])
  df <- merge(df, gene_info, by = "gene_id")
  df <- df[df$gene_type == "protein_coding" & !is.na(df$score) &
           !is.na(df$gene_name) & df$gene_name != "", ]
  n_before <- nrow(df)
  df <- df %>%
    group_by(gene_name) %>%
    slice_max(order_by = abs(score), n = 1, with_ties = FALSE) %>%
    ungroup()
  ranks <- sort(setNames(df$score, df$gene_name), decreasing = TRUE)
  attr(ranks, "n_duplicates_dropped") <- n_before - nrow(df)
  ranks
}

# ---- Run fgsea ------------------------------------------------------------------
# minSize = 15 and maxSize = 500 are the authors' settings; eps = 0 computes
# small p-values exactly. The seed is reset before every call so each result is
# reproducible on its own, regardless of how many calls ran before it.
run_one <- function(ranks) {
  set.seed(SEED)
  fgsea(pathways = hallmark, stats = ranks, eps = 0, minSize = 15, maxSize = 500)
}

# leadingEdge is a list column; collapse it to text so the table can be saved.
save_table <- function(res, path) {
  out <- as.data.frame(res)
  out$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  write_tsv(out[order(out$padj), ], path)
}

fgsea_results <- list()
summary_rows  <- list()

for (name in names(res_list)) {
  fgsea_results[[name]] <- list()
  for (rank_by in c("log2FoldChange", "stat")) {
    label <- if (rank_by == "stat") "stat" else "log2fc"
    ranks <- build_ranks(res_list[[name]], rank_by)
    res   <- run_one(ranks)

    fgsea_results[[name]][[label]] <- res
    save_table(res, file.path(OUT_FGSEA, sprintf("fgsea_%s_%s.tsv", label, name)))

    summary_rows[[paste(name, label)]] <- data.frame(
      contrast             = name,
      ranking              = label,
      genes_ranked         = length(ranks),
      duplicates_dropped   = attr(ranks, "n_duplicates_dropped"),
      pathways_tested      = nrow(res),
      pathways_padj_lt_005 = sum(res$padj < ALPHA, na.rm = TRUE)
    )
  }
}

fgsea_summary <- do.call(rbind, summary_rows)
write_tsv(fgsea_summary, file.path(OUT_FGSEA, "fgsea_summary.tsv"))
log_step("fgsea summary")
print(fgsea_summary, row.names = FALSE)

saveRDS(fgsea_results, file.path(WORK_DIR, "fgsea_results.rds"))
cat("\nSaved fgsea_results.rds to", WORK_DIR, "\n")
sessionInfo()
