# Check the authors' GEO counts file (GSE288245_Navarro_counts.txt.gz)
# against Table S2 and our tximport counts (Marcus item 9).
# The GEO file's gene_id column holds gene symbols, so matching is by gene name;
# names that occur more than once in a table are dropped from that comparison.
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

cat("git commit:", system("git rev-parse HEAD", intern = TRUE), "\n")
cat("uncommitted changes in scripts/jacque (blank = none):\n")
cat(system("git status --porcelain -- scripts/jacque", intern = TRUE), sep = "\n")
cat("\n")

uniq <- function(x) !(duplicated(x) | duplicated(x, fromLast = TRUE))

# ---- 1. Rows and gene names vs Table S2 ----
geo <- read.delim(geo_file, check.names = FALSE)
s2  <- as.data.frame(read_excel(s2_file, sheet = "PH4mOVXvsPHintact"))

cat("== 1. Rows\n")
cat("GEO rows:", nrow(geo), "| samples:", ncol(geo) - 1, "\n")
cat("Table S2 (PH4mOVXvsPHintact) rows:", nrow(s2), "\n")
cat("Names occurring more than once: GEO", sum(!uniq(geo$gene_id)),
    "| S2", sum(!uniq(s2$gene_name)), "\n")
cat("In GEO, not S2:", length(setdiff(geo$gene_id, s2$gene_name)),
    head(setdiff(geo$gene_id, s2$gene_name), 10), "\n")
cat("In S2, not GEO:", length(setdiff(s2$gene_name, geo$gene_id)),
    head(setdiff(s2$gene_name, geo$gene_id), 10), "\n\n")

geo <- geo[uniq(geo$gene_id), ]
m <- as.matrix(geo[, -1])
rownames(m) <- geo$gene_id

# ---- 2. What kind of numbers ----
cat("== 2. Values\n")
cat("All whole numbers:", all(m == round(m)), "| min:", min(m),
    "| zeros:", sum(m == 0), "| total:", sum(m), "\n")
cat("Column totals (min / median / max):",
    round(range(colSums(m))[1]), round(median(colSums(m))), round(range(colSums(m))[2]), "\n\n")

# ---- 3a. GEO values vs Table S2 baseMean (median-of-ratios, all 33) ----
cat("== 3a. GEO values vs Table S2 baseMean\n")
s2u <- s2[uniq(s2$gene_name), ]
sf  <- estimateSizeFactorsForMatrix(round(m))
cat("Size factors (min / max):", round(min(sf), 3), round(max(sf), 3), "\n")
bm  <- rowMeans(sweep(m, 2, sf, "/"))
k   <- intersect(names(bm), s2u$gene_name)
b2  <- s2u$baseMean[match(k, s2u$gene_name)]
cat("Genes compared:", length(k),
    "| Spearman:", round(cor(bm[k], b2, method = "spearman"), 4),
    "| median ratio GEO/S2:", round(median(bm[k] / b2, na.rm = TRUE), 4), "\n")
bm_raw <- rowMeans(m)
cat("Unnormalized row means vs S2 baseMean: Spearman",
    round(cor(bm_raw[k], b2, method = "spearman"), 4),
    "| median ratio:", round(median(bm_raw[k] / b2, na.rm = TRUE), 4), "\n\n")

# ---- 3b. GEO values vs our txi$counts, sample by sample ----
cat("== 3b. GEO values vs our txi$counts\n")
txi  <- readRDS(file.path(outdir, "txi.rds"))
ann  <- readRDS(file.path(outdir, "gene_annot_M30.rds"))
ours <- txi$counts
nm   <- ann$gene_name[match(rownames(ours), ann$gene_id)]
ours <- ours[!is.na(nm) & uniq(nm), ]
rownames(ours) <- nm[!is.na(nm) & uniq(nm)]

map   <- read.delim(map_file)
srr   <- map$SRR[match(colnames(m), map$library_name)]
genes <- intersect(rownames(m), rownames(ours))
cat("GEO columns matched to SRR:", sum(!is.na(srr)), "of", ncol(m),
    "| genes shared:", length(genes), "\n")

res <- data.frame(library = colnames(m), SRR = srr, spearman = NA,
                  ratio_total = NA, median_ratio = NA, pct_within_1 = NA)
for (i in seq_len(ncol(m))) {
  if (is.na(srr[i]) || !(srr[i] %in% colnames(ours))) next
  a <- m[genes, i]
  b <- ours[genes, srr[i]]
  res$spearman[i]     <- round(cor(a, b, method = "spearman"), 4)
  res$ratio_total[i]  <- round(sum(a) / sum(b), 4)
  res$median_ratio[i] <- round(median((a / b)[b >= 10]), 4)
  res$pct_within_1[i] <- round(100 * mean(abs(a - b) <= 1), 2)
}
print(res, row.names = FALSE)

cat("\n== sessionInfo\n")
print(sessionInfo())
