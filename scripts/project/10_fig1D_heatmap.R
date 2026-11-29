# =============================================================================
# 10_fig1D_heatmap.R
# Our version of Fig. 1D: Hallmark NES for the four time-point-vs-intact
# contrasts, with the Wald-statistic ranking and the authors' log2FC ranking
# side by side. Reads existing fgsea tables only; no analysis is rerun.
#
# Usage (via 10_fig1D_heatmap.sh): Rscript scripts/project/10_fig1D_heatmap.R [set] [design]
#   defaults: allGEO sv1 (the primary run)
# Inputs:  results/project/fgsea/DE_<set>_<design>/GSEA_{stat,lfc}/GSEA_<contrast>.txt
#          metadata/fig1D_pathways.txt (optional; see below)
# Outputs: results/project/figures/Fig1D_NES_heatmap_<set>_<design>.{pdf,png}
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
indir  <- file.path(proj, "results/project/fgsea", run)
figdir <- file.path(proj, "results/project/figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

contrasts <- c(PH_14dOVX_vs_intact  = "PH 14d",
               PH_4mOVX_vs_intact   = "PH 4m",
               POA_14dOVX_vs_intact = "POA 14d",
               POA_4mOVX_vs_intact  = "POA 4m")
rankings  <- c(stat = "Wald statistic ranking",
               lfc  = "log2 fold change ranking (authors' code)")

# ---- Read NES and padj for every contrast x ranking ---------------------------
rows <- list()
for (rk in names(rankings)) {
  for (ct in names(contrasts)) {
    f <- file.path(indir, paste0("GSEA_", rk), paste0("GSEA_", ct, ".txt"))
    if (!file.exists(f)) stop("Missing fgsea table: ", f)
    g <- read.delim(f)
    rows[[paste(rk, ct)]] <- data.frame(pathway = g$pathway, NES = g$NES, padj = g$padj,
                                        contrast = contrasts[[ct]], ranking = rankings[[rk]])
  }
}
df <- do.call(rbind, rows)

# ---- Pathway set and order -----------------------------------------------------
# If metadata/fig1D_pathways.txt exists (one HALLMARK_ name per line, in the
# published figure's order, top to bottom), only those pathways are drawn so the
# figure can be compared row by row with the paper. Otherwise all are drawn.
order_file <- file.path(proj, "metadata/fig1D_pathways.txt")
if (file.exists(order_file)) {
  keep <- trimws(readLines(order_file))
  keep <- keep[nzchar(keep) & !startsWith(keep, "#")]
  missing <- setdiff(keep, df$pathway)
  if (length(missing) > 0) warning("Not found in fgsea output: ", paste(missing, collapse = ", "))
  df <- df[df$pathway %in% keep, ]
  levels_top_down <- keep[keep %in% df$pathway]
  cat("Pathways drawn (from fig1D_pathways.txt):", length(levels_top_down), "\n")
} else {
  levels_top_down <- sort(unique(df$pathway))
  cat("Pathways drawn (all tested):", length(levels_top_down), "\n")
}
df$pathway  <- factor(df$pathway, levels = rev(levels_top_down))
df$contrast <- factor(df$contrast, levels = contrasts)
df$ranking  <- factor(df$ranking, levels = rankings)

# ---- Colour scale and significance marks ------------------------------------------
# Fixed -4 to +4 scale (the published legend's range), so a colour means the same
# NES in our figure and the paper's; values beyond it are drawn at the limit.
df$NES_plot <- pmax(pmin(df$NES, 4), -4)
df$stars <- ifelse(is.na(df$padj), "",
            ifelse(df$padj < 0.001, "***",
            ifelse(df$padj < 0.01,  "**",
            ifelse(df$padj < 0.05,  "*", ""))))
cat(sprintf("NES range: %.2f to %.2f\n", min(df$NES, na.rm = TRUE), max(df$NES, na.rm = TRUE)))

p <- ggplot(df, aes(x = contrast, y = pathway, fill = NES_plot)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = stars), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       limits = c(-4, 4), na.value = "grey85", name = "NES") +
  facet_wrap(~ ranking) +
  scale_y_discrete(labels = function(x) gsub("_", " ", sub("^HALLMARK_", "", x))) +
  labs(x = NULL, y = NULL,
       title = sprintf("Hallmark GSEA, %s (%s)", set_name, design_name),
       caption = "* padj < 0.05   ** < 0.01   *** < 0.001; NES beyond ±4 drawn at the limit") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

h <- max(5, 0.18 * length(levels_top_down) + 2)
out <- file.path(figdir, sprintf("Fig1D_NES_heatmap_%s_%s", set_name, design_name))
ggsave(paste0(out, ".pdf"), p, width = 9, height = h)
ggsave(paste0(out, ".png"), p, width = 9, height = h, dpi = 300)
cat("Saved", paste0(out, ".pdf"), "and .png\n")

cat("\n== sessionInfo\n")
print(sessionInfo())
