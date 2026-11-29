# One-time setup for the figure scripts (10_fig1D_heatmap.R, 11_fig2_volcano.R).
# Installs the packages Jacque's original analysis environment did not need.
# Run once per account before the figure scripts, using the same dated CRAN
# snapshot as the rest of the R 4.4.1 environment.
#
# Usage:
#   module load R/4.4.1
#   Rscript scripts/project/00c_install_figure_deps.R
# Installs into $HOME/binf6430_r441_lib by default (same path the figure
# scripts add to .libPaths()); set FIGURE_LIB first to use a different path.

lib <- Sys.getenv("FIGURE_LIB", unset = file.path(Sys.getenv("HOME"), "binf6430_r441_lib"))
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

cran_snapshot <- "https://packagemanager.posit.co/cran/__linux__/rhel9/2025-04-01"
options(repos = c(CRAN = cran_snapshot))

needed <- c("ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) install.packages(missing, lib = lib)

for (p in needed) cat(sprintf("%-10s %s\n", p,
  if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
