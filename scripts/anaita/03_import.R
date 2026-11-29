# =============================================================================
# 03_import.R
# Build the transcript-to-gene map and gene annotation from GENCODE vM30, then
# summarize kallisto's transcript abundances to gene-level counts with tximport.
#
# Inputs:  kallisto abundance.h5 (33 samples), GENCODE vM30 transcript FASTA
#          and GTF, metadata/anaita/samples_33.tsv
# Outputs: WORK_DIR/txi.rds, WORK_DIR/gene_info.rds,
#          results/deseq2/anaita/import_summary.txt
#
# Submit: sbatch -J an_03_import scripts/anaita/run_r_step.sbatch 03_import.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(tximport)
  library(rhdf5)   # tximport reads kallisto's abundance.h5 through rhdf5
})

# ---- 1. Transcript-to-gene map from the FASTA headers --------------------------
# GENCODE headers are pipe-delimited: transcript|gene|...|transcript_name|
# gene_name|length|biotype|. Field 1 is the transcript ID, field 2 the gene ID.
# TXNAME is stored without its version so it matches the IDs that
# tximport(ignoreTxVersion = TRUE) produces in section 3.
log_step("Building tx2gene from FASTA headers")
headers <- sub("^>", "", readLines(pipe(sprintf("zcat %s | grep '^>'", shQuote(REF_FASTA)))))
fields  <- strsplit(headers, "|", fixed = TRUE)
tx2gene <- data.frame(
  TXNAME = sub("\\..*", "", vapply(fields, `[`, "", 1)),
  GENEID = vapply(fields, `[`, "", 2),
  stringsAsFactors = FALSE
)
stopifnot(!anyDuplicated(tx2gene$TXNAME))   # no two transcripts differ only by version
cat(sprintf("tx2gene: %d transcripts -> %d genes\n",
            nrow(tx2gene), length(unique(tx2gene$GENEID))))

# ---- 2. Gene annotation from the GTF's gene-level rows -------------------------
# gene_type is a gene-level attribute in GENCODE, so it is read from the GTF's
# "gene" rows (one row per gene) rather than derived from transcript biotypes.
# This uses the same annotation release as the kallisto index (vM30).
log_step("Reading gene-level annotation from the GTF")
gtf_cmd   <- sprintf("zcat %s | awk -F'\\t' '$3 == \"gene\"'", shQuote(REF_GTF))
gene_rows <- read.delim(pipe(gtf_cmd), header = FALSE, quote = "",
                        comment.char = "", stringsAsFactors = FALSE)
get_attr  <- function(x, key) sub(sprintf('.*%s "([^"]+)".*', key), "\\1", x)

gene_info <- data.frame(
  gene_id   = get_attr(gene_rows$V9, "gene_id"),
  gene_name = get_attr(gene_rows$V9, "gene_name"),
  gene_type = get_attr(gene_rows$V9, "gene_type"),
  stringsAsFactors = FALSE
)
stopifnot(!anyDuplicated(gene_info$gene_id))
cat(sprintf("gene_info: %d genes, %d protein-coding\n",
            nrow(gene_info), sum(gene_info$gene_type == "protein_coding")))

# ---- 3. tximport ------------------------------------------------------------------
# Samples are taken from the sample sheet, so a missing or extra kallisto
# folder stops the run instead of silently changing the sample set.
log_step("Running tximport")
samples <- read.delim(SAMPLE_SHEET, stringsAsFactors = FALSE)
files   <- setNames(file.path(QUANT_DIR, samples$SRR, "abundance.h5"), samples$SRR)
missing <- files[!file.exists(files)]
if (length(missing) > 0) stop("Missing abundance.h5 for: ", paste(names(missing), collapse = ", "))

# kallisto stores each target's full GENCODE header as its ID. ignoreTxVersion
# splits each ID at its first ".", which for these headers removes the version
# and all the pipe-delimited fields after it, leaving the bare transcript ID.
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreTxVersion = TRUE)
cat(sprintf("txi$counts: %d genes x %d samples\n", nrow(txi$counts), ncol(txi$counts)))

# Every imported gene should have an annotation row; report any that do not.
unannotated <- setdiff(rownames(txi$counts), gene_info$gene_id)
cat(sprintf("Imported genes without a GTF annotation row: %d\n", length(unannotated)))

# ---- 4. Save ----------------------------------------------------------------------
saveRDS(txi,       file.path(WORK_DIR, "txi.rds"))
saveRDS(gene_info, file.path(WORK_DIR, "gene_info.rds"))

writeLines(c(
  sprintf("run date:                     %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("transcripts in tx2gene:       %d", nrow(tx2gene)),
  sprintf("genes in tx2gene:             %d", length(unique(tx2gene$GENEID))),
  sprintf("genes in GTF annotation:      %d", nrow(gene_info)),
  sprintf("protein-coding genes (GTF):   %d", sum(gene_info$gene_type == "protein_coding")),
  sprintf("samples imported:             %d", ncol(txi$counts)),
  sprintf("genes in txi$counts:          %d", nrow(txi$counts)),
  sprintf("total estimated counts:       %.0f", sum(txi$counts)),
  sprintf("imported genes not in GTF:    %d", length(unannotated))
), file.path(OUT_DESEQ2, "import_summary.txt"))

cat("\nSaved txi.rds and gene_info.rds to", WORK_DIR, "\n")
sessionInfo()
