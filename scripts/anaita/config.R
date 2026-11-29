# config.R — shared paths and settings for Anaita's R scripts (03–08).
#
# Sourced at the top of every R script. The sbatch wrapper exports
# PROJECT_ROOT and DATA_ROOT (see config.sh); defaults apply when run by hand.

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = getwd())
DATA_ROOT    <- Sys.getenv("DATA_ROOT",
                           unset = file.path(Sys.getenv("HOME"), "binf6430_backup/final_project"))

# ---- Inputs tracked in git (small) -------------------------------------------
SAMPLE_SHEET <- file.path(PROJECT_ROOT, "metadata/anaita/samples_33.tsv")
AUTHORS_SV1  <- file.path(PROJECT_ROOT, "metadata/anaita/authors_sv1_30.tsv")

# ---- Inputs outside git (large, or the authors' files) -----------------------
REF_FASTA <- file.path(DATA_ROOT, "reference/gencode.vM30.transcripts.fa.gz")
REF_GTF   <- file.path(DATA_ROOT, "reference/gencode.vM30.annotation.gtf.gz")
QUANT_DIR <- file.path(DATA_ROOT, "quant/GSE288245")
PAPER_DIR <- file.path(DATA_ROOT, "paper")
HALLMARK_GMT <- file.path(PAPER_DIR, "mh.all.v2023.1.Mm.symbols.gmt")
SUPP_S1 <- file.path(PAPER_DIR, "jci.insight.207270.sdt1.xlsx")   # GSEA results
SUPP_S2 <- file.path(PAPER_DIR, "jci.insight.207270.sdt2.xlsx")   # DESeq2 results
SUPP_S3 <- file.path(PAPER_DIR, "jci.insight.207270.sdt3.xlsx")   # expression values

# ---- Intermediate R objects (outside git: dds.rds alone is several hundred MB)
WORK_DIR <- file.path(DATA_ROOT, "r_work_anaita")

# ---- Small text outputs committed to the repo --------------------------------
OUT_DESEQ2 <- file.path(PROJECT_ROOT, "results/deseq2/anaita")
OUT_FGSEA  <- file.path(PROJECT_ROOT, "results/fgsea/anaita")
OUT_COMP   <- file.path(PROJECT_ROOT, "results/comparisons/anaita")

for (d in c(WORK_DIR, OUT_DESEQ2, OUT_FGSEA, OUT_COMP)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ---- Analysis settings shared across scripts ---------------------------------
SEED  <- 6430   # group-agreed seed for the two steps that sample randomly
ALPHA <- 0.05   # FDR threshold used by the paper

# The four contrasts reported in the paper's Fig. 2 and Fig. 1D.
CONTRASTS <- list(
  PH_14d_vs_intact  = c("condition", "PH_14dOVX",  "PH_intact"),
  PH_4m_vs_intact   = c("condition", "PH_4mOVX",   "PH_intact"),
  POA_14d_vs_intact = c("condition", "POA_14dOVX", "POA_intact"),
  POA_4m_vs_intact  = c("condition", "POA_4mOVX",  "POA_intact")
)

# ---- Helpers -------------------------------------------------------------------
# Write a data frame as tab-separated text; gzip when the path ends in .gz.
write_tsv <- function(df, path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# Print a section banner so job logs are easy to scan.
log_step <- function(...) cat("\n---", ..., "---\n")

cat(sprintf("[config] %s | R %s | PROJECT_ROOT=%s | DATA_ROOT=%s\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), getRversion(),
            PROJECT_ROOT, DATA_ROOT))
