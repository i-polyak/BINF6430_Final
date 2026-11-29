
# tximport: kallisto -> gene-level counts (GENCODE vM30), same call as the authors.
# Run via tximport_mouse.sh; all paths come from environment variables.

library(tximport)

proj     <- Sys.getenv("PROJECT_ROOT")
data     <- Sys.getenv("DATA_ROOT")
quantdir <- Sys.getenv("QUANT_DIR")
outdir   <- Sys.getenv("OUT_DIR")
stopifnot(nzchar(proj), nzchar(data), nzchar(quantdir), nzchar(outdir))

# samples
samples <- read.delim(file.path(proj, "scripts/jacque/samplekey.txt"), header = TRUE)
files <- file.path(quantdir, samples$sample, "abundance.h5")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

# tx2gene from GENCODE vM30 GTF (transcript lines only)
gtf <- read.delim(file.path(data, "refs/gencode.vM30.annotation.gtf.gz"),
                  header = FALSE, comment.char = "#", quote = "",
                  stringsAsFactors = FALSE)
tx <- gtf[gtf$V3 == "transcript", ]

get_attr <- function(x, key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", x)

tx2gene <- data.frame(TXNAME = get_attr(tx$V9, "transcript_id"),
                      GENEID = get_attr(tx$V9, "gene_id"))

gene_annot <- unique(data.frame(gene_id   = get_attr(tx$V9, "gene_id"),
                                gene_name = get_attr(tx$V9, "gene_name"),
                                gene_type = get_attr(tx$V9, "gene_type")))

# tximport (same call as authors)
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreAfterBar = TRUE)

# large outputs -> DATA_ROOT (not in git)
saveRDS(txi, file.path(outdir, "txi.rds"))
saveRDS(gene_annot, file.path(outdir, "gene_annot_M30.rds"))
write.table(txi$abundance, file.path(outdir, "unadjusted_TPMs.txt"),
            sep = "\t", quote = FALSE)

# small summary -> repo (committed)
summary_lines <- c(
  paste("date:", format(Sys.time())),
  paste("quant dir:", quantdir),
  paste("samples:", length(files)),
  paste("transcripts in tx2gene:", nrow(tx2gene)),
  paste("genes in annotation:", nrow(gene_annot)),
  paste("gene x sample count matrix:", paste(dim(txi$counts), collapse = " x ")),
  paste("total counts:", format(sum(txi$counts), big.mark = ","))
)
writeLines(summary_lines, file.path(proj, "results/jacque/tximport/tximport_summary.txt"))
cat(summary_lines, sep = "\n")

cat("\n== sessionInfo\n")
print(sessionInfo())
