# =============================================================================
# 09_lowcount_audit.R
# BINF6430 Final Project, Group 1: reproduction of Bloom et al. (2026), mouse arm
# Author: Ildiko Polyak
# Date:   2026-12-01
#
# Purpose
#   Low-count DEG audit, as suggested in Marcus's 11/16 repository review.
#   With the continuous SV1 in the design (~ SV1 + condition), DESeq2's Cook's
#   distance outlier check never applies (it needs samples that share identical
#   design values), so genes driven by reads in one or two samples are never
#   flagged. This script counts, for both DESeq2 runs:
#     - NA p-values (genes removed by the outlier check; expected 0)
#     - DEGs (padj < 0.05), all gene types and protein-coding
#     - DEGs resting on almost no reads (baseMean < 5)
#     - protein-coding DEGs with baseMean >= 5 (padj not recomputed)
#     - median share of a protein-coding DEG's normalized reads in its single
#       largest sample (about 0.03 = spread evenly over 33 samples; near 1 = one
#       sample carries the gene)
#   No models are refit; the script reads the saved DESeq2 objects and tables.
#
# Environment
#   R 4.2.3, Bioconductor 3.15, DESeq2 1.36.0
#
# Inputs (run 05 and 06 first)
#   BINF6430_DATA_DIR/DESeq2_results/dds.rds and DE_<comparison>_vs_intact.tsv      (30 samples)
#   BINF6430_DATA_DIR/DESeq2_results_33/dds33.rds and DE_<comparison>_vs_intact.tsv (33 samples)
#
# Outputs
#   BINF6430_DATA_DIR/DESeq2_results/lowcount_audit.tsv
#   BINF6430_DATA_DIR/DESeq2_results_33/lowcount_audit.tsv
# =============================================================================

# Project data folder: set once per computer, not in the scripts, e.g. in ~/.Rprofile:
#   Sys.setenv(BINF6430_DATA_DIR = "C:/path/to/your/data/folder")
data_dir <- Sys.getenv("BINF6430_DATA_DIR")
if (data_dir == "" || !dir.exists(data_dir))
  stop("Set BINF6430_DATA_DIR to the project data folder (see the comment above this line).")
library(DESeq2)

comparisons <- c("PH_14d", "PH_4m", "POA_14d", "POA_4m")

audit <- function(dds_file, de_dir) {
  dds <- readRDS(dds_file)
  nc  <- counts(dds, normalized = TRUE)
  top_share <- apply(nc, 1, max) / rowSums(nc)
  out <- t(sapply(comparisons, function(n) {
    de  <- read.delim(file.path(de_dir, paste0("DE_", n, "_vs_intact.tsv")))
    sig <- de[!is.na(de$padj) & de$padj < 0.05, ]
    pc  <- sig[sig$gene_type == "protein_coding", ]
    c(NA_pvalues            = sum(is.na(de$pvalue)),
      DEGs_all              = nrow(sig),
      DEGs_all_baseMean_lt5 = sum(sig$baseMean < 5),
      DEGs_pc               = nrow(pc),
      DEGs_pc_baseMean_lt5  = sum(pc$baseMean < 5),
      DEGs_pc_baseMean_ge5  = sum(pc$baseMean >= 5),
      median_top_share_pc   = round(median(top_share[pc$gene_id]), 2))
  }))
  data.frame(comparison = rownames(out), out, row.names = NULL)
}

runs <- list(
  list(label = "30-sample run (authors' SV1)", dds = "DESeq2_results/dds.rds",      dir = "DESeq2_results"),
  list(label = "33-sample run (recomputed SV1)", dds = "DESeq2_results_33/dds33.rds", dir = "DESeq2_results_33")
)

for (run in runs) {
  res <- audit(file.path(data_dir, run$dds), file.path(data_dir, run$dir))
  cat("\n", run$label, "\n", sep = "")
  print(res, row.names = FALSE)
  write.table(res, file.path(data_dir, run$dir, "lowcount_audit.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
# 2026-11-16 result:
#   30-sample: NA 0; DEGs_pc 19/56/30/55, of which baseMean < 5: 13/12/16/16
#   33-sample: NA 0; DEGs_pc 17/61/44/65, of which baseMean < 5: 9/11/27/29
#   protein-coding DEGs with baseMean >= 5 (33): 8/50/17/36

