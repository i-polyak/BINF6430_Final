# =============================================================================
# 04_sv1.R
# Recompute the surrogate variable SV1 for the 33-sample GEO set with SmartSVA,
# and check it against the authors' published SV1 for the 30 shared samples.
#
# The authors' mouse SVA code was not shared, so this follows their only
# available template, the human GTEx script
# (DifferentialGeneExpressionAnalysis_human.Rmd), with ~ condition in place of
# their ~ AGE as the biological variable to protect.
#
# Inputs:  WORK_DIR/txi.rds, metadata/anaita/samples_33.tsv,
#          metadata/anaita/authors_sv1_30.tsv
# Outputs: WORK_DIR/coldata_final.rds,
#          results/deseq2/anaita/sv1_33sample.tsv, sv1_summary.txt
#
# Submit: sbatch -J an_04_sv1 scripts/anaita/run_r_step.sbatch 04_sv1.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(DESeq2)     # estimateSizeFactorsForMatrix()
  library(SmartSVA)   # EstDimRMT(), smartsva.cpp()
})

# ---- 1. Counts and sample table ---------------------------------------------------
# Counts are rounded so that SVA filters on the same integer counts DESeq2 will
# model in 05; filtering unrounded counts admits genes whose total is only just
# above 1 before rounding.
txi        <- readRDS(file.path(WORK_DIR, "txi.rds"))
counts_raw <- round(txi$counts)

coldata <- read.delim(SAMPLE_SHEET, stringsAsFactors = FALSE)
rownames(coldata) <- coldata$SRR
coldata <- coldata[colnames(counts_raw), ]
stopifnot(identical(rownames(coldata), colnames(counts_raw)))
coldata$condition <- factor(coldata$condition)

log_step("Samples per condition")
print(table(coldata$condition))

# ---- 2. Filter and transform, as in the authors' script -----------------------
# The authors filter on total count > 1 and take log2 of the raw counts. Their
# script also computes size-factor-normalized counts but never uses them; that
# step is kept (as data_scaled_unused) so this reproduces what their code does.
keep            <- rowSums(counts_raw) > 1
counts_filtered <- counts_raw[keep, ]
cat(sprintf("Genes passing rowSums > 1: %d\n", nrow(counts_filtered)))

sf                 <- estimateSizeFactorsForMatrix(counts_filtered)
data_scaled_unused <- t(t(counts_filtered) / sf)
log2_data          <- as.matrix(log2(counts_filtered + 1))

# ---- 3. Model matrices ----------------------------------------------------------
# condition is the variable SVA must not absorb. Single model matrices are
# used; the authors' script re-wraps them, duplicating the intercept column,
# which has no statistical role (see decision log).
mod1 <- model.matrix(~ condition, data = coldata)
mod0 <- model.matrix(~ 1, data = coldata)

# ---- 4. Number of surrogate variables -----------------------------------------
# As in the authors' script: residualize against the full model, estimate the
# dimension with EstDimRMT, and add 1.
Y_resid <- t(resid(lm(t(log2_data) ~ mod1)))
n_sv    <- EstDimRMT(Y_resid, FALSE)$dim + 1
cat(sprintf("Estimated number of surrogate variables: %d\n", n_sv))

# ---- 5. SmartSVA ----------------------------------------------------------------
# B = 1000 and alpha = 1 are the authors' explicit settings. The seed is set
# immediately before the only call that uses random sampling.
set.seed(SEED)
sv_obj <- smartsva.cpp(log2_data, mod = mod1, mod0 = mod0,
                       B = 1000, alpha = 1, n.sv = n_sv)
SV1 <- setNames(sv_obj$sv[, 1], colnames(counts_raw))

# ---- 6. Check against the authors' published SV1 -----------------------------
# The sign of a surrogate variable is arbitrary, so a strong negative
# correlation is as good a match as a strong positive one.
authors <- read.delim(AUTHORS_SV1, stringsAsFactors = FALSE)
authors_sv1 <- setNames(authors$authors_SV1, authors$SRR)
shared  <- intersect(names(authors_sv1), names(SV1))
r_pearson  <- cor(authors_sv1[shared], SV1[shared])
r_spearman <- cor(authors_sv1[shared], SV1[shared], method = "spearman")
cat(sprintf("SV1 vs authors' SV1 (%d shared samples): Pearson %.4f, Spearman %.4f\n",
            length(shared), r_pearson, r_spearman))

# Mean SV1 per condition: shows whether SV1 tracks brain region, which the
# condition term already encodes.
sv1_by_condition <- tapply(SV1, coldata$condition, mean)
print(round(sv1_by_condition, 3))

# ---- 7. Save ----------------------------------------------------------------------
coldata$SV1       <- SV1[rownames(coldata)]
coldata$condition <- relevel(coldata$condition, ref = "PH_intact")
saveRDS(coldata, file.path(WORK_DIR, "coldata_final.rds"))

sv1_table <- data.frame(
  SRR         = rownames(coldata),
  condition   = as.character(coldata$condition),
  SV1         = coldata$SV1,
  authors_SV1 = unname(authors_sv1[rownames(coldata)])   # NA for the 3 GEO-only samples
)
write_tsv(sv1_table, file.path(OUT_DESEQ2, "sv1_33sample.tsv"))

writeLines(c(
  sprintf("genes used for SVA (rowSums > 1, rounded counts): %d", nrow(counts_filtered)),
  sprintf("estimated number of surrogate variables:          %d", n_sv),
  sprintf("model matrices:                                   single (no duplicated intercept)"),
  sprintf("seed:                                             %d", SEED),
  sprintf("shared samples with authors' SV1:                 %d", length(shared)),
  sprintf("correlation with authors' SV1, Pearson:           %.4f", r_pearson),
  sprintf("correlation with authors' SV1, Spearman:          %.4f", r_spearman),
  "",
  "mean SV1 by condition:",
  sprintf("  %-12s %7.3f", names(sv1_by_condition), sv1_by_condition)
), file.path(OUT_DESEQ2, "sv1_summary.txt"))

cat("\nSaved coldata_final.rds to", WORK_DIR, "\n")
sessionInfo()
