# Check the authors' GEO counts file (GSE288245_Navarro_counts.txt.gz)
# against Table S2 and our tximport counts (Marcus item 9).
# Run from the repo root:
#   Rscript scripts/jacque/check_geo_counts.R 2>&1 | tee logs/jacque/check_geo_counts_<date>.log

suppressPackageStartupMessages({
  library(readxl)
  library(DESeq2)
})

proj   <- Sys.getenv("PROJECT_ROOT", getwd())
data   <- Sys.getenv("DATA_ROOT", "/scratch/caldwell.ja/final_project")
outdir <- Sys.getenv("OUT_DIR", file.path(data, "results_r441"))

geo_file <- file.path(data, "geo", "GSE288245_Navarro_counts.txt.gz")
s2_file  <- file.path(data, "paper", "jci.insight.207270.sdt2.xlsx")
map_file <- file.path(proj, "metadata", "sample_mapping_GSE288245.tsv")

cat("git commit:", system("git rev-parse HEAD", intern = TRUE), "\n\n")

# ---- 1. Row count and gene IDs vs Table S2 ----
geo <- read.delim(geo_file, check.names = FALSE)
geo_ids <- sub("\\..*", "", geo$gene_id)
m <- as.matrix(geo[, -1])
rownames(m) <- geo_ids
s2 <- as.data.frame(read_excel(s2_file, sheet = "PH4mOVXvsPHintact"))

cat("== 1. Rows\n")
cat("GEO genes:", nrow(m), "| samples:", ncol(m), "\n")
cat("GEO IDs versioned:", any(grepl("\\.", geo$gene_id)),
    "| duplicated after stripping version:", sum(duplicated(geo_ids)), "\n")
cat("Table S2 (PH4mOVXvsPHintact) genes:", nrow(s2), "\n")
only_geo <- setdiff(geo_ids, s2$ensembl)
only_s2  <- setdiff(s2$ensembl, geo_ids)
cat("In GEO, not S2:", length(only_geo), head(only_geo, 10), "\n")
cat("In S2, not GEO:", length(only_s2), head(only_s2, 10), "\n\n")

# ---- 2. What kind of numbers ----
cat("== 2. Values\n")
cat("All whole numbers:", all(m == round(m)), "| min:", min(m),
    "| total:", sum(m), "\n\n")

# ---- 3a. GEO counts vs Table S2 baseMean (median-of-ratios, all 33) ----
cat("== 3a. GEO counts vs Table S2 baseMean\n")
sf <- estimateSizeFactorsForMatrix(round(m))
bm <- rowMeans(sweep(m, 2, sf, "/"))
k  <- intersect(names(bm), s2$ensembl)
b2 <- s2$baseMean[match(k, s2$ensembl)]
cat("Genes compared:", length(k),
    "| Spearman:", round(cor(bm[k], b2, method = "spearman"), 4),
    "| median ratio GEO/S2:", round(median(bm[k] / b2, na.rm = TRUE), 4), "\n\n")

# ---- 3b. GEO counts vs our txi$counts, sample by sample ----
cat("== 3b. GEO counts vs our txi$counts\n")
txi  <- readRDS(file.path(outdir, "txi.rds"))
ours <- txi$counts
rownames(ours) <- sub("\\..*", "", rownames(ours))
map  <- read.delim(map_file)
srr  <- map$SRR[match(colnames(m), map$library_name)]
genes <- intersect(rownames(m), rownames(ours))
cat("GEO columns matched to SRR:", sum(!is.na(srr)), "of", ncol(m),
    "| genes shared:", length(genes), "\n")

res <- data.frame(library = colnames(m), SRR = srr, spearman = NA,
                  pct_equal_rounded = NA, ratio_total = NA, max_abs_diff = NA)
for (i in seq_len(ncol(m))) {
  if (is.na(srr[i]) || !(srr[i] %in% colnames(ours))) next
  a <- m[genes, i]
  b <- ours[genes, srr[i]]
  res$spearman[i]          <- round(cor(a, b, method = "spearman"), 4)
  res$pct_equal_rounded[i] <- round(100 * mean(a == round(b)), 2)
  res$ratio_total[i]       <- round(sum(a) / sum(b), 4)
  res$max_abs_diff[i]      <- round(max(abs(a - b)), 2)
}
print(res, row.names = FALSE)

cat("\n== sessionInfo\n")
print(sessionInfo())

