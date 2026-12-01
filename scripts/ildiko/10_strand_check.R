# =============================================================================
# 10_strand_check.R
# BINF6430 Final Project, Group 1: reproduction of Bloom et al. (2026), mouse arm
# Author: Ildiko Polyak
# Date:   2026-12-01
#
# Purpose
#   Strand check for the paper's headline gene, as suggested in Marcus's 11/16
#   repository review. We quantified unstranded although the libraries are
#   reverse-stranded (strand test: 89.8% unstranded, 88.3% --rf-stranded,
#   3.6% --fr-stranded). Unstranded quantification matters most where genes
#   overlap on opposite strands. This script reports where Gm28040 and Kiss1 lie
#   in GENCODE vM30, their strands, and how much each Gm28040 gene overlaps Kiss1.
#   If they overlap on the same strand, stranded quantification cannot separate
#   their reads; kallisto assigns them by sequence instead.
#
# Environment
#   R 4.2.3, Bioconductor 3.15, rtracklayer 1.56.1
#
# Input
#   BINF6430_DATA_DIR/inputs/gencode.vM30.annotation.gtf.gz
#
# Output
#   BINF6430_DATA_DIR/supplement_comparisons/strand_check_Gm28040_Kiss1.tsv
# =============================================================================

# Project data folder: set once per computer, not in the scripts, e.g. in ~/.Rprofile:
#   Sys.setenv(BINF6430_DATA_DIR = "C:/path/to/your/data/folder")
data_dir <- Sys.getenv("BINF6430_DATA_DIR")
if (data_dir == "" || !dir.exists(data_dir))
  stop("Set BINF6430_DATA_DIR to the project data folder (see the comment above this line).")

gtf <- rtracklayer::import(file.path(data_dir, "inputs", "gencode.vM30.annotation.gtf.gz"))
g   <- gtf[gtf$type == "gene" & gtf$gene_name %in% c("Gm28040", "Kiss1")]
rm(gtf)

genes <- data.frame(
  gene      = g$gene_name,
  gene_id   = g$gene_id,
  gene_type = g$gene_type,
  chr       = as.character(GenomicRanges::seqnames(g)),
  start     = GenomicRanges::start(g),
  end       = GenomicRanges::end(g),
  strand    = as.character(GenomicRanges::strand(g))
)

# Overlap of each gene with Kiss1 (bp), and whether they share a strand
kiss <- genes[genes$gene == "Kiss1", ]
stopifnot(nrow(kiss) == 1)
genes$overlap_with_Kiss1_bp <- pmax(0, pmin(genes$end, kiss$end) - pmax(genes$start, kiss$start) + 1)
genes$overlap_with_Kiss1_bp[genes$gene == "Kiss1"] <- NA
genes$same_strand_as_Kiss1  <- ifelse(genes$gene == "Kiss1", NA,
                                      genes$chr == kiss$chr & genes$strand == kiss$strand)

print(genes, row.names = FALSE)
write.table(genes, file.path(data_dir, "supplement_comparisons", "strand_check_Gm28040_Kiss1.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
# 2026-11-16 result: Gm28040 (ENSMUSG00000115958, ENSMUSG00000098306) and Kiss1
# (ENSMUSG00000116158) all on chr1, + strand; Kiss1 (133,249,613-133,257,639)
# lies almost entirely within both Gm28040 genes. Same-strand overlap.
