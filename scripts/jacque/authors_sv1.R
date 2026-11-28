# Build the authors'-SV1 sample table: our 30 matched samples with the authors' SV1
# (from their GitHub sampleTable_SVs.txt), and correlate their SV1 with ours.
# Run via authors_sv1.sh; paths come from environment variables.

proj    <- Sys.getenv("PROJECT_ROOT")
authors <- Sys.getenv("AUTHORS_REPO")
stopifnot(nzchar(proj), nzchar(authors))
svdir   <- file.path(proj, "results/deseq2/jacque/r441/sva")

# authors' SV1 (row names are library names)
auth <- read.delim(file.path(authors,
                             "Differential Gene Expression Analysis/Mouse/sampleTable_SVs.txt"),
                   row.names = 1)
auth$library <- rownames(auth)
cat("Authors' samples:", nrow(auth), "\n")

# Ildiko's mapping: library name -> SRR
map <- read.delim(file.path(proj, "metadata/sample_mapping_GSE288245.tsv"))
map <- map[!is.na(map$SRR) & map$SRR != "", c("SRR", "library_name")]

j <- merge(auth, map, by.x = "library", by.y = "library_name")
cat("Authors' samples matched to an SRR:", nrow(j), "\n")
cat("Authors' samples with no SRR:", paste(setdiff(auth$library, j$library), collapse = ", "), "\n\n")

# correlate with our SV1
for (v in c("matched", "allGEO")) {
  ours <- read.delim(file.path(svdir, paste0("sampleTable_SVs_", v, ".txt")))
  x <- merge(j[, c("SRR", "condition", "SV1")], ours[, c("sample", "condition", "SV1")],
             by.x = "SRR", by.y = "sample", suffixes = c(".authors", ".ours"))
  cat(sprintf("%-17s shared: %d | condition labels agree: %d | Pearson r: %.3f | Spearman: %.3f\n",
              v, nrow(x), sum(x$condition.authors == x$condition.ours),
              cor(x$SV1.authors, x$SV1.ours),
              cor(x$SV1.authors, x$SV1.ours, method = "spearman")))
}

# new SV table: matched 30 samples, authors' SV1
base <- read.delim(file.path(svdir, "sampleTable_SVs_matched.txt"))
base <- base[, c("sample", "condition", "region", "batch", "animal", "in_authors_analysis")]
base$SV1 <- j$SV1[match(base$sample, j$SRR)]
stopifnot(!any(is.na(base$SV1)))

out <- file.path(svdir, "sampleTable_SVs_authorsSV1.txt")
write.table(base, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote:", out, "with", nrow(base), "samples\n")

cat("\n== sessionInfo\n")
print(sessionInfo())
