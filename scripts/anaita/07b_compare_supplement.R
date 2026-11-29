# =============================================================================
# 07b_compare_supplement.R
# Compare this run's results with the authors' supplemental tables:
#   Part A - fgsea results (both rankings) vs Table S1 (GSEA)
#   Part B - DESeq2 results vs Table S2 (DESeq2)
#
# Both Spearman and Pearson correlations are reported. Spearman works on ranks,
# so it is not dominated by the very large fold changes of low-count genes;
# Pearson is kept so results can be compared with earlier reports.
#
# Inputs:  WORK_DIR/fgsea_results.rds, res_list.rds; sdt1.xlsx, sdt2.xlsx
# Outputs: results/comparisons/anaita/
#            gsea_vs_S1_summary.tsv, gsea_vs_S1_pathways.tsv,
#            s1_pathway_name_corrections.tsv, deseq2_vs_S2_summary.tsv
#
# Submit: sbatch -J an_07b_compare_supplement scripts/anaita/run_r_step.sbatch 07b_compare_supplement.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
})

cor2 <- function(x, y, method) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  round(cor(x[ok], y[ok], method = method), 4)
}

# =============================================================================
# Part A: GSEA vs Table S1
# =============================================================================
fgsea_results <- readRDS(file.path(WORK_DIR, "fgsea_results.rds"))
s1 <- read_excel(SUPP_S1, sheet = "TableS1")

# S1's Comparison labels contain irregular spacing (e.g. "POA 14d vs  intact").
s1$Comparison_norm <- gsub("\\s+", " ", trimws(s1$Comparison))
s1_labels <- c(
  PH_14d_vs_intact  = "PH 14d vs intact",
  PH_4m_vs_intact   = "PH 4m vs intact",
  POA_14d_vs_intact = "POA 14d vs intact",
  POA_4m_vs_intact  = "POA 4m vs intact"
)
stopifnot(all(s1_labels %in% s1$Comparison_norm))

# Bring MSigDB names (HALLMARK_G2M_CHECKPOINT) and S1's title-case names
# (G2/M Checkpoint) to one form for matching.
normalize_pathway <- function(x) {
  x <- toupper(x)
  x <- sub("^HALLMARK_", "", x)
  x <- gsub("[-/]", "", x)
  x <- gsub("_DOWN$", "_DN", x)
  gsub("[ _]+", "_", x)
}

# Spelling errors in S1's pathway names, identified by inspection. They are
# corrected only for matching and written out so they stay visible. S1 also
# lists "MTORC2_SIGNALING", which is not a Hallmark set; it is mapped to
# MTORC1_SIGNALING, the only mTORC Hallmark set.
s1_corrections <- c(
  ANGIOGENSIS                  = "ANGIOGENESIS",
  BILD_ACID_METABOLISM         = "BILE_ACID_METABOLISM",
  INFLAMMATORY_REPONSE         = "INFLAMMATORY_RESPONSE",
  P53_PATHWAYS                 = "P53_PATHWAY",
  PI3K_ATK_MTOR_SIGNALING      = "PI3K_AKT_MTOR_SIGNALING",
  TNF_ALPHA_SIGNALING_VIA_NK_B = "TNFA_SIGNALING_VIA_NFKB",
  MTORC2_SIGNALING             = "MTORC1_SIGNALING"
)
write_tsv(data.frame(as_written_normalized = names(s1_corrections),
                     matched_to = unname(s1_corrections)),
          file.path(OUT_COMP, "s1_pathway_name_corrections.tsv"))

normalize_s1 <- function(x) {
  x <- normalize_pathway(x)
  ifelse(x %in% names(s1_corrections), s1_corrections[x], x)
}

gsea_summary  <- list()
gsea_pathways <- list()

for (name in names(s1_labels)) {
  theirs <- s1 %>%
    filter(Comparison_norm == s1_labels[[name]]) %>%
    transmute(pathway   = normalize_s1(Pathway),
              S1_name   = Pathway,
              S1_NES    = `Normalized Enrichment Score`,
              S1_padj   = adjusted_pvalue)

  for (label in c("stat", "log2fc")) {
    ours <- fgsea_results[[name]][[label]]
    ours <- data.frame(pathway = normalize_pathway(ours$pathway),
                       our_NES = ours$NES, our_padj = ours$padj)
    m <- inner_join(ours, theirs, by = "pathway")

    unmatched_ours   <- setdiff(ours$pathway, m$pathway)
    unmatched_theirs <- setdiff(theirs$pathway, m$pathway)
    if (length(unmatched_theirs) > 0) {
      cat(sprintf("%s / %s: S1 pathways not matched: %s\n",
                  name, label, paste(unmatched_theirs, collapse = ", ")))
    }

    our_sig   <- !is.na(m$our_padj) & m$our_padj < ALPHA
    their_sig <- !is.na(m$S1_padj)  & m$S1_padj  < ALPHA

    gsea_summary[[paste(name, label)]] <- data.frame(
      contrast          = name,
      ranking           = label,
      pathways_matched  = nrow(m),
      NES_spearman      = cor2(m$our_NES, m$S1_NES, "spearman"),
      NES_pearson       = cor2(m$our_NES, m$S1_NES, "pearson"),
      sig_ours          = sum(our_sig),
      sig_S1            = sum(their_sig),
      sig_both          = sum(our_sig & their_sig),
      sig_S1_only       = sum(!our_sig & their_sig),
      sig_ours_only     = sum(our_sig & !their_sig)
    )
    gsea_pathways[[paste(name, label)]] <- data.frame(contrast = name, ranking = label, m)
  }
}

gsea_summary <- do.call(rbind, gsea_summary)
write_tsv(gsea_summary, file.path(OUT_COMP, "gsea_vs_S1_summary.tsv"))
write_tsv(do.call(rbind, gsea_pathways), file.path(OUT_COMP, "gsea_vs_S1_pathways.tsv"))
log_step("GSEA vs Table S1")
print(gsea_summary, row.names = FALSE)

# =============================================================================
# Part B: DESeq2 vs Table S2
# =============================================================================
res_list <- readRDS(file.path(WORK_DIR, "res_list.rds"))

s2_sheets <- c(
  PH_14d_vs_intact  = "PH14dOVXvsPHintact",
  PH_4m_vs_intact   = "PH4mOVXvsPHintact",
  POA_14d_vs_intact = "POA14dOVXvsPOAintact",
  POA_4m_vs_intact  = "POA4mOVXvsPOAintact"
)
stopifnot(all(s2_sheets %in% excel_sheets(SUPP_S2)))

deseq2_summary <- list()

for (name in names(s2_sheets)) {
  theirs <- as.data.frame(read_excel(SUPP_S2, sheet = s2_sheets[[name]]))
  theirs$gene <- sub("\\..*", "", theirs$ensembl)          # drop version for joining
  ours <- as.data.frame(res_list[[name]])
  ours$gene <- sub("\\..*", "", rownames(ours))

  keep_cols <- intersect(c("gene", "baseMean", "log2FoldChange", "stat", "padj",
                           "gene_type", "significant"), colnames(theirs))
  m <- merge(ours[, c("gene", "baseMean", "log2FoldChange", "stat", "padj")],
             theirs[, keep_cols], by = "gene", suffixes = c("_ours", "_S2"))
  # merge() only suffixes columns present in both; S2-only columns keep their names.
  pc <- !is.na(m$gene_type) & m$gene_type == "protein_coding"

  our_deg <- pc & !is.na(m$padj_ours) & m$padj_ours < ALPHA
  s2_deg  <- pc & !is.na(m$padj_S2)   & m$padj_S2   < ALPHA
  has_sig <- "significant" %in% colnames(m)
  s2_flag <- if (has_sig) pc & tolower(m$significant) == "yes" else rep(NA, nrow(m))

  bm_ok <- "baseMean_S2" %in% colnames(m)
  deseq2_summary[[name]] <- data.frame(
    contrast                 = name,
    genes_matched            = nrow(m),
    baseMean_spearman        = if (bm_ok) cor2(m$baseMean_ours, m$baseMean_S2, "spearman") else NA,
    stat_spearman            = cor2(m$stat_ours, m$stat_S2, "spearman"),
    stat_pearson             = cor2(m$stat_ours, m$stat_S2, "pearson"),
    lfc_spearman             = cor2(m$log2FoldChange_ours, m$log2FoldChange_S2, "spearman"),
    lfc_pearson              = cor2(m$log2FoldChange_ours, m$log2FoldChange_S2, "pearson"),
    lfc_pearson_S2bm_ge10    = if (bm_ok) cor2(m$log2FoldChange_ours[m$baseMean_S2 >= 10],
                                               m$log2FoldChange_S2[m$baseMean_S2 >= 10], "pearson") else NA,
    pc_stat_spearman         = cor2(m$stat_ours[pc], m$stat_S2[pc], "spearman"),
    pc_deg_ours              = sum(our_deg),
    pc_deg_S2_padj           = sum(s2_deg),
    pc_deg_both_padj         = sum(our_deg & s2_deg),
    pc_deg_S2_significant    = if (has_sig) sum(s2_flag, na.rm = TRUE) else NA,
    pc_deg_both_significant  = if (has_sig) sum(our_deg & s2_flag, na.rm = TRUE) else NA
  )
}

deseq2_summary <- do.call(rbind, deseq2_summary)
write_tsv(deseq2_summary, file.path(OUT_COMP, "deseq2_vs_S2_summary.tsv"))
log_step("DESeq2 vs Table S2")
print(deseq2_summary, row.names = FALSE)

sessionInfo()
