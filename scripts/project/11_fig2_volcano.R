# =============================================================================
# 11_fig2_volcano.R
# Our version of Fig. 2: volcano plots of protein-coding genes for the four
# time-point-vs-intact contrasts, and the protein-coding DEG counts beside the
# paper's. Reads existing DESeq2 tables only; no analysis is rerun.
#
# Usage (via 11_fig2_volcano.sh): Rscript scripts/project/11_fig2_volcano.R [set] [design]
#   defaults: allGEO sv1 (the primary run)
# Inputs:  results/project/deseq2/DE_<set>_<design>/DEtable_<contrast>.txt
#          metadata/fig2_labelled_genes.tsv (optional; see below)
# Outputs: results/project/figures/Fig2_volcano_<set>_<design>.{pdf,png}
#          results/project/figures/Fig2_DEG_counts_<set>_<design>.tsv
# =============================================================================

# Add a personal library (default $HOME/binf6430_r441_lib) ahead of the
# shared one, so ggplot2 can be found there without changing R_LIBS_USER
# for every other script in this folder. See "First-time setup" in README.md.
.libPaths(c(Sys.getenv("FIGURE_LIB", unset = file.path(Sys.getenv("HOME"), "binf6430_r441_lib")), .libPaths()))

suppressPackageStartupMessages(library(ggplot2))

args        <- commandArgs(trailingOnly = TRUE)
set_name    <- if (length(args) > 0) args[1] else "allGEO"
design_name <- if (length(args) > 1) args[2] else "sv1"
run         <- paste0("DE_", set_name, "_", design_name)

proj   <- Sys.getenv("PROJECT_ROOT", getwd())
indir  <- file.path(proj, "results/project/deseq2", run)
figdir <- file.path(proj, "results/project/figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

contrasts <- c(PH_14dOVX_vs_intact  = "PH 14d vs intact",
               PH_4mOVX_vs_intact   = "PH 4m vs intact",
               POA_14dOVX_vs_intact = "POA 14d vs intact",
               POA_4mOVX_vs_intact  = "POA 4m vs intact")
paper_fig2 <- c(13, 82, 14, 70)   # protein-coding DEGs reported in the paper's Fig. 2

# Genes to label. Matched by Ensembl ID, because GENCODE vM30 has two genes
# named Gm28040; the paper's is ENSMUSG00000115958 (confirmed in Table S2).
# If metadata/fig2_labelled_genes.tsv exists (column ensembl_id, no version),
# those genes are labelled; otherwise the 10 most significant protein-coding
# DEGs with baseMean >= 5 in each contrast. Gm28040 is always labelled.
HEADLINE   <- "ENSMUSG00000115958"
label_file <- file.path(proj, "metadata/fig2_labelled_genes.tsv")
label_ids  <- if (file.exists(label_file)) read.delim(label_file)$ensembl_id else NULL

rows   <- list()
counts <- list()
for (i in seq_along(contrasts)) {
  ct <- names(contrasts)[i]
  f  <- file.path(indir, paste0("DEtable_", ct, ".txt"))
  if (!file.exists(f)) stop("Missing DE table: ", f)
  d <- read.delim(f, row.names = 1)
  d$ensembl <- sub("\\..*", "", rownames(d))
  d <- d[which(d$gene_type == "protein_coding" & !is.na(d$padj)), ]

  sig  <- d$padj < 0.05
  low  <- d$baseMean < 5
  d$class <- ifelse(sig & !low, "padj < 0.05",
             ifelse(sig & low,  "padj < 0.05, baseMean < 5", "not significant"))

  top <- d[sig & !low, ]
  top <- top$ensembl[order(top$padj)][seq_len(min(10, nrow(top)))]
  chosen  <- if (is.null(label_ids)) top else label_ids
  d$label <- ifelse(d$ensembl %in% c(chosen, HEADLINE), d$gene_name, NA)
  d$contrast <- contrasts[[ct]]
  rows[[ct]] <- d[, c("ensembl", "gene_name", "baseMean", "log2FoldChange",
                      "padj", "class", "label", "contrast")]

  counts[[ct]] <- data.frame(contrast = ct,
                             deg_protein_coding = sum(sig),
                             deg_pc_baseMean_ge5 = sum(sig & !low),
                             deg_pc_baseMean_lt5 = sum(sig & low),
                             paper_fig2 = paper_fig2[i])
}
df <- do.call(rbind, rows)
df$contrast <- factor(df$contrast, levels = contrasts)
df$class    <- factor(df$class, levels = c("padj < 0.05", "padj < 0.05, baseMean < 5",
                                           "not significant"))

counts <- do.call(rbind, counts)
write.table(counts, file.path(figdir, sprintf("Fig2_DEG_counts_%s_%s.tsv", set_name, design_name)),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(counts, row.names = FALSE)

# ---- Plot -------------------------------------------------------------------------
# Significant genes resting on very few reads (baseMean < 5) are shown in a
# separate colour: with SV1 in the design, DESeq2's outlier check flags none of them.
p <- ggplot(df, aes(x = log2FoldChange, y = -log10(padj), colour = class)) +
  geom_point(size = 0.8, alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  geom_text(aes(label = label), na.rm = TRUE, size = 2.5, vjust = -0.6,
            colour = "black", check_overlap = TRUE) +
  scale_colour_manual(values = c("padj < 0.05" = "firebrick",
                                 "padj < 0.05, baseMean < 5" = "orange",
                                 "not significant" = "grey70"), name = NULL) +
  facet_wrap(~ contrast, scales = "free") +
  labs(x = "log2 fold change", y = "-log10(adjusted p-value)",
       title = sprintf("Protein-coding genes, %s (%s)", set_name, design_name)) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom")

out <- file.path(figdir, sprintf("Fig2_volcano_%s_%s", set_name, design_name))
ggsave(paste0(out, ".pdf"), p, width = 9, height = 8)
ggsave(paste0(out, ".png"), p, width = 9, height = 8, dpi = 300)
cat("Saved", paste0(out, ".pdf"), "and .png\n")

cat("\n== sessionInfo\n")
print(sessionInfo())
