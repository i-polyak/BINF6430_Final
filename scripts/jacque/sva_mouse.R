# SVA (SmartSVA) on the mouse data, following the authors' human-data recipe.
# Usage (via sva_mouse.sh):  Rscript scripts/jacque/sva_mouse.R matched|allGEO|allGEO_no97
# Paths come from environment variables set in env_r441.sh.

library(SmartSVA)
library(isva)

args <- commandArgs(trailingOnly = TRUE)
set_name <- if (length(args) > 0) args[1] else "matched"   # "matched" or "allGEO"

proj   <- Sys.getenv("PROJECT_ROOT")
outdir <- Sys.getenv("OUT_DIR")                                # large intermediates (txi.rds)
stopifnot(nzchar(proj), nzchar(outdir))
svdir  <- file.path(proj, "results/deseq2/jacque/r441/sva")   # small outputs, committed
dir.create(svdir, recursive = TRUE, showWarnings = FALSE)

txi <- readRDS(file.path(outdir, "txi.rds"))
samples <- read.delim(file.path(proj, "scripts/jacque/samplekey.txt"), header = TRUE)
stopifnot(identical(colnames(txi$counts), samples$sample))

# choose sample set
# choose sample set
drop_no97 <- "SRR32153997"   # L534_5_S5, PH 14d; decision log 2026-11-28
if (set_name == "matched") {
  keep <- samples$in_authors_analysis
} else if (set_name == "allGEO") {
  keep <- rep(TRUE, nrow(samples))
} else if (set_name == "allGEO_no97") {
  stopifnot(sum(samples$sample == drop_no97) == 1)
  keep <- samples$sample != drop_no97
} else {
  stop("Unknown sample set: ", set_name)
}
samples <- samples[keep, ]
counts  <- txi$counts[, keep]
cat("Sample set:", set_name, "|", ncol(counts), "samples\n")

# filter, then log2 of unscaled counts (authors' recipe)
counts <- counts[rowSums(counts) > 1, ]
log2c  <- as.matrix(log2(counts + 1))
cat("Genes used for SVA:", nrow(log2c), "\n")

samples$condition <- factor(samples$condition)
mod1 <- model.matrix(~condition, data = samples)
mod0 <- model.matrix(~1, data = samples)

# number of SVs (authors' recipe: EstDimRMT + 1)
Y.r  <- t(resid(lm(t(log2c) ~ mod1)))
n.sv <- EstDimRMT(Y.r, FALSE)$dim + 1
cat("Generating", n.sv, "SVs\n")

set.seed(6430)
sv.obj <- smartsva.cpp(log2c, mod = mod1, mod0 = mod0, B = 1000, alpha = 1, n.sv = n.sv)

sv <- as.data.frame(sv.obj$sv)
colnames(sv) <- paste0("SV", 1:n.sv)
out <- cbind(samples, sv)

write.table(out, file.path(svdir, paste0("sampleTable_SVs_", set_name, ".txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# diagnostics: what does SV1 track?
sink(file.path(svdir, paste0("SV1_diagnostics_", set_name, ".txt")), split = TRUE)
cat("Seed: 6430 | n.sv:", n.sv, "\n")
r2 <- function(f) round(summary(lm(f, data = out))$r.squared, 3)
cat("\nR-squared of SV1 explained by:\n")
cat("  batch:    ", r2(SV1 ~ batch), "\n")
cat("  region:   ", r2(SV1 ~ region), "\n")
cat("  condition:", r2(SV1 ~ condition), "\n")
cat("\nSV1 mean by condition:\n"); print(round(tapply(out$SV1, out$condition, mean), 3))
sink()

cat("\n== sessionInfo\n")
print(sessionInfo())
