# =============================================================================
# 08_heatmap.R
# Fig. 1D-style heatmap of Hallmark NES (stat ranking) for the four contrasts,
# with asterisks for adjusted p-value thresholds.
#
# Based on the authors' plotting code (GeneSetEnrichmentAnalysis.Rmd), with two
# changes:
#   - Colour scale: theirs, colorRamp2(c(0, 1.25, 2.5), ...), starts at 0, so
#     every negative NES is drawn in the same colour as NES = 0. A symmetric
#     scale centred on 0 is used so negative enrichment is visible.
#   - Axis titles: theirs label the rows "Condition" after transposing the
#     matrix to pathways-as-rows; titles here match the orientation.
# The group's presentation figure follows the design agreed in the decision log.
#
# Inputs:  WORK_DIR/fgsea_results.rds
# Outputs: results/fgsea/anaita/Heatmap_Mouse_GSEA_Hallmark_33sample.pdf
#
# Submit: sbatch -J an_08_heatmap scripts/anaita/run_r_step.sbatch 08_heatmap.R
# =============================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts/anaita/config.R"))

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

fgsea_results <- readRDS(file.path(WORK_DIR, "fgsea_results.rds"))
column_labels <- c(PH_14d_vs_intact = "PH 14d", PH_4m_vs_intact = "PH 4m",
                   POA_14d_vs_intact = "POA 14d", POA_4m_vs_intact = "POA 4m")

# ---- NES and padj matrices: rows = pathways, columns = contrasts -------------
pathways <- fgsea_results[[1]]$stat$pathway
nes  <- matrix(NA_real_, length(pathways), length(column_labels),
               dimnames = list(pathways, column_labels))
padj <- nes
for (name in names(column_labels)) {
  res <- fgsea_results[[name]]$stat
  res <- res[match(pathways, res$pathway), ]
  nes[, column_labels[[name]]]  <- res$NES
  padj[, column_labels[[name]]] <- res$padj
}
rownames(nes) <- rownames(padj) <- gsub("_", " ", sub("^HALLMARK_", "", pathways))
cat(sprintf("%d pathways x %d contrasts; NES range %.2f to %.2f\n",
            nrow(nes), ncol(nes), min(nes, na.rm = TRUE), max(nes, na.rm = TRUE)))

# ---- Plot -----------------------------------------------------------------------
lim     <- max(abs(nes), na.rm = TRUE)
col_fun <- colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"))

stars <- function(p) {
  if (is.na(p)) "" else if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < ALPHA) "*" else ""
}

ht <- Heatmap(nes,
              name = "NES", col = col_fun,
              column_title = "Contrast (vs intact)", row_title = "Hallmark pathway",
              cluster_rows = FALSE, cluster_columns = FALSE,
              column_names_rot = 45,
              row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 10),
              cell_fun = function(j, i, x, y, w, h, fill) {
                grid.text(stars(padj[i, j]), x, y, gp = gpar(fontsize = 9))
              })

out_pdf <- file.path(OUT_FGSEA, "Heatmap_Mouse_GSEA_Hallmark_33sample.pdf")
pdf(out_pdf, width = 8, height = 11)
draw(ht, column_title = "* padj < 0.05   ** < 0.01   *** < 0.001",
     column_title_side = "bottom", column_title_gp = gpar(fontsize = 9))
dev.off()

cat("Saved", out_pdf, "\n")
sessionInfo()
