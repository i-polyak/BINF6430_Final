# =============================================================================
# 07a_inspect_supplement.R
# List the sheets and columns of the authors' supplemental tables S1–S3, so the
# comparison in 07b is written against their actual column names.
#
# Inputs:  jci.insight.207270.sdt1/2/3.xlsx (PAPER_DIR)
# Outputs: results/comparisons/anaita/supplement_inspection.txt
#
# Submit: sbatch -J an_07a_inspect_supplement scripts/anaita/run_r_step.sbatch 07a_inspect_supplement.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(readxl)
})

files   <- c(S1_GSEA = SUPP_S1, S2_DESeq2 = SUPP_S2, S3_expression = SUPP_S3)
out_txt <- file.path(OUT_COMP, "supplement_inspection.txt")

# Capture everything printed below into the text file as well as the job log.
sink(out_txt, split = TRUE)
for (label in names(files)) {
  path <- files[[label]]
  cat(sprintf("\n=== %s: %s ===\n", label, basename(path)))
  if (!file.exists(path)) { cat("FILE NOT FOUND\n"); next }
  for (sh in excel_sheets(path)) {
    df <- read_excel(path, sheet = sh, n_max = 3)
    cat(sprintf("\n-- sheet: %s --\n", sh))
    cat("columns:", paste(colnames(df), collapse = " | "), "\n")
    print(as.data.frame(df))
  }
}
sink()

sessionInfo()
