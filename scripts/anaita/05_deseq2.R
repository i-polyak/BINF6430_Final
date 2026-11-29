# =============================================================================
# 05_deseq2.R
# Differential expression for the four time-point-vs-intact contrasts, using
# the published design ~ SV1 + condition on the 33-sample GEO set.
#
# Inputs:  WORK_DIR/txi.rds, coldata_final.rds, gene_info.rds
# Outputs: WORK_DIR/dds.rds, res_list.rds
#          results/deseq2/anaita/DE_33sample_<contrast>.tsv.gz
#          results/deseq2/anaita/DEG_summary.tsv, lowcount_audit.tsv
#
# Submit: sbatch -J an_05_deseq2 scripts/anaita/run_r_step.sbatch 05_deseq2.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(DESeq2)
})

txi       <- readRDS(file.path(WORK_DIR, "txi.rds"))
coldata   <- readRDS(file.path(WORK_DIR, "coldata_final.rds"))
gene_info <- readRDS(file.path(WORK_DIR, "gene_info.rds"))
stopifnot(identical(rownames(coldata), colnames(txi$counts)))

# ---- 1. Build the dataset ---------------------------------------------------------
# DESeqDataSetFromTximport keeps tximport's average-transcript-length offsets,
# which correct gene-level counts for differences in isoform usage.
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ SV1 + condition)

# ---- 2. Prefilter -------------------------------------------------------------------
# Same filter as the authors' mouse DE script (and Ildiko's and Jacque's runs):
# drop genes with a total of 1 read or fewer across all samples.
keep <- rowSums(counts(dds)) > 1
dds  <- dds[keep, ]
cat(sprintf("Genes after prefilter (rowSums > 1): %d\n", nrow(dds)))

# ---- 3. Fit -------------------------------------------------------------------------
# DESeq() defaults: Wald test, parametric dispersion fit, default Cook's
# distance handling and independent filtering. No fold-change shrinkage: the
# paper reports none, and shrinkage does not change padj or DEG counts.
dds <- DESeq(dds)
print(resultsNames(dds))

# ---- 4. Contrasts, tables, and low-count audit -----------------------------------
# Contrasts use the c("condition", level, reference) form because POA_intact is
# not the model's baseline level (PH_intact is).
#
# Low-count audit: with a continuous covariate (SV1) in the design, no two
# samples share identical design values, so DESeq2's Cook's-distance outlier
# check never has replicates to compare and flags nothing. The audit records
# how many significant calls rest on very few reads (descriptive only; it does
# not remove genes).
norm_counts <- counts(dds, normalized = TRUE)
top_share   <- apply(norm_counts, 1, max) / pmax(rowSums(norm_counts), 1e-12)

res_list      <- list()
deg_summary   <- list()
lowcount_rows <- list()

for (name in names(CONTRASTS)) {
  res <- results(dds, contrast = CONTRASTS[[name]], alpha = ALPHA)
  res_list[[name]] <- res

  tbl <- data.frame(gene_id = rownames(res), as.data.frame(res), row.names = NULL)
  tbl <- merge(tbl, gene_info, by = "gene_id", all.x = TRUE, sort = FALSE)
  tbl$top_sample_share <- unname(top_share[tbl$gene_id])
  tbl <- tbl[order(tbl$padj, na.last = TRUE), ]
  write_tsv(tbl, file.path(OUT_DESEQ2, sprintf("DE_33sample_%s.tsv.gz", name)))

  sig    <- !is.na(tbl$padj) & tbl$padj < ALPHA
  coding <- !is.na(tbl$gene_type) & tbl$gene_type == "protein_coding"
  low5   <- tbl$baseMean < 5

  deg_summary[[name]] <- data.frame(
    contrast                    = name,
    genes_tested                = nrow(tbl),
    deg_all                     = sum(sig),
    deg_protein_coding          = sum(sig & coding),
    deg_protein_coding_bm_ge5   = sum(sig & coding & !low5),
    deg_protein_coding_bm_lt5   = sum(sig & coding & low5)
  )

  deg <- tbl[sig, ]
  lowcount_rows[[name]] <- data.frame(
    contrast                 = name,
    pvalue_NA                = sum(is.na(res$pvalue)),
    deg_all                  = nrow(deg),
    deg_baseMean_lt5         = sum(deg$baseMean < 5),
    deg_baseMean_lt1         = sum(deg$baseMean < 1),
    deg_median_top_share     = round(median(deg$top_sample_share), 3),
    deg_top_share_gt_0.5     = sum(deg$top_sample_share > 0.5)
  )

  cat(sprintf("%-18s %4d DEGs (padj < %.2f), %3d protein-coding (%d with baseMean < 5)\n",
              name, sum(sig), ALPHA, sum(sig & coding), sum(sig & coding & low5)))
}

deg_summary <- do.call(rbind, deg_summary)
lowcount    <- do.call(rbind, lowcount_rows)
write_tsv(deg_summary, file.path(OUT_DESEQ2, "DEG_summary.tsv"))
write_tsv(lowcount,    file.path(OUT_DESEQ2, "lowcount_audit.tsv"))

log_step("DEG summary")
print(deg_summary, row.names = FALSE)
log_step("Low-count audit")
print(lowcount, row.names = FALSE)

# ---- 5. Save objects for fgsea and the comparison step ----------------------------
saveRDS(dds,      file.path(WORK_DIR, "dds.rds"))
saveRDS(res_list, file.path(WORK_DIR, "res_list.rds"))

cat("\nSaved dds.rds and res_list.rds to", WORK_DIR, "\n")
sessionInfo()
