# =============================================================================
# 11_fig1D_asterisk_check.R
# BINF6430 Final Project, Group 1: reproduction of Bloom et al. (2026), mouse arm
# Author: Ildiko Polyak
# Date:   2026-12-03
#
# Purpose
#   Check whether the significance asterisks in the published Figure 1D match the
#   authors' own Table S1. Fig. 1D legend: * adjusted P < 0.05, ** < 0.01,
#   *** < 0.001. The asterisks were transcribed by eye from the published figure
#   (26 pathways x 4 comparisons) into fig1D_published_asterisks.tsv; each cell is
#   compared with the asterisk level implied by Table S1's adjusted p-value.
#   NES is reported alongside because the figure's colors appear to follow S1.
#
# Environment
#   R 4.2.3, readxl 1.4.3
#
# Inputs (BINF6430_DATA_DIR/inputs/)
#   fig1D_published_asterisks.tsv   asterisks read from the published Fig. 1D
#                                   ("-" = no asterisk)
#   supplemental table 1.xlsx       authors' mouse GSEA results (Table S1)
#
# Output (BINF6430_DATA_DIR/supplement_comparisons/)
#   fig1D_asterisks_vs_S1.tsv       one row per cell (104): figure asterisks, S1 padj,
#                                   S1 asterisks, S1 NES, and whether they match
# =============================================================================

# Project data folder: set once per computer, not in the scripts, e.g. in ~/.Rprofile:
#   Sys.setenv(BINF6430_DATA_DIR = "C:/path/to/your/data/folder")
data_dir <- Sys.getenv("BINF6430_DATA_DIR")
if (data_dir == "" || !dir.exists(data_dir))
  stop("Set BINF6430_DATA_DIR to the project data folder (see the comment above this line).")
inputs <- file.path(data_dir, "inputs")

library(readxl)

fig <- read.delim(file.path(inputs, "fig1D_published_asterisks.tsv"),
                  colClasses = "character", check.names = FALSE)
s1  <- as.data.frame(read_excel(file.path(inputs, "supplemental table 1.xlsx")))
stopifnot(nrow(fig) == 26)

# Match pathway names: remove spaces and punctuation, then map the figure's names to
# Table S1's spellings where S1 has typos ("Angiogensis", "Inflammatory Reponse",
# "mTORC2 signaling", "p53 Pathways", "TNF_alpha Signaling via NK_B").
key <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
to_s1 <- c(ANGIOGENESIS = "ANGIOGENSIS", INFLAMMATORYRESPONSE = "INFLAMMATORYREPONSE",
           MTORC1SIGNALING = "MTORC2SIGNALING", P53PATHWAY = "P53PATHWAYS",
           TNFALPHASIGNALINGVIANFKB = "TNFALPHASIGNALINGVIANKB")
fig$s1_key <- key(fig$pathway)
fig$s1_key <- ifelse(fig$s1_key %in% names(to_s1), to_s1[fig$s1_key], fig$s1_key)
s1$s1_key  <- key(s1$Pathway)
stopifnot(all(fig$s1_key %in% s1$s1_key))

columns <- c(PH_14d = "PH 14d vs intact", PH_4m = "PH 4m vs intact",
             POA_14d = "POA 14d vs  intact", POA_4m = "POA 4m vs intact")   # S1 has a double space
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "-")))

# One row per figure cell
out <- do.call(rbind, lapply(names(columns), function(col) {
  s <- s1[s1$Comparison == columns[[col]], ]
  s <- s[match(fig$s1_key, s$s1_key), ]
  data.frame(pathway = fig$pathway, comparison = col,
             figure_asterisks = fig[[col]],
             S1_padj = signif(s$adjusted_pvalue, 3),
             S1_asterisks = stars(s$adjusted_pvalue),
             S1_NES = round(s$`Normalized Enrichment Score`, 3),
             match = fig[[col]] == stars(s$adjusted_pvalue))
}))

fig_sig <- out$figure_asterisks != "-"
s1_sig  <- out$S1_asterisks != "-"
cat("Cells:", nrow(out), "\n")
cat("Significant in the figure:", sum(fig_sig), "| in Table S1:", sum(s1_sig),
    "| in both:", sum(fig_sig & s1_sig), "\n")
cat("Cells where the asterisk level differs:", sum(!out$match), "\n")
cat("Rows (pathways) with at least one differing cell:",
    length(unique(out$pathway[!out$match])), "of 26\n")
# 2026-12-03 result: 104 cells; figure 36, S1 39, both 21; 44 cells differ; 21 of 26 rows

cat("\nCells where one source shows significance and the other does not:\n")
print(out[fig_sig != s1_sig, c("pathway", "comparison", "figure_asterisks", "S1_padj", "S1_NES")],
      row.names = FALSE)

write.table(out, file.path(data_dir, "supplement_comparisons", "fig1D_asterisks_vs_S1.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
