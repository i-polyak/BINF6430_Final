# Install R packages for Jacque's pipeline: R 4.4.1 (Explorer module), 
# Bioconductor 3.20, CRAN pinned to a dated snapshot so installs are repeatable.
#
# Run this script from the repo root:
#   module load R/4.4.1
#   export R_LIBS_USER=<real path from readlink>/Rlib_r4.4.1_bioc3.20
#   Rscript scripts/jacque/install_r441.R 2>&1 | tee logs/jacque/install_r441_$(date +%Y%m%d).log
#

lib <- Sys.getenv("R_LIBS_USER")
if (lib == "") stop("Set R_LIBS_USER before running")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

# Dated CRAN snapshot (Posit Package Manager, RHEL9 binaries) from Bioconductor 3.20's lifetime
cran_snapshot <- "https://packagemanager.posit.co/cran/__linux__/rhel9/2025-04-01"
options(repos = c(CRAN = cran_snapshot),
	        HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
					          paste(getRversion(), R.version["platform"], R.version["arch"], R.version["os"])))

if (!requireNamespace("BiocManager", quietly = TRUE))
	  install.packages("BiocManager", lib = lib)

pkgs <- c("DESeq2", "tximport", "rhdf5", "fgsea",
	            "SmartSVA", "isva",
		              "data.table", "ggplot2", "readxl", "scales")

BiocManager::install(pkgs, version = "3.20", ask = FALSE, update = FALSE, lib = lib)

# Check: everything loads, and the Bioconductor/CRAN mix is consistent
cat("\nBioconductor version:", as.character(BiocManager::version()), "\n")
for (p in pkgs) cat(sprintf("%-12s %s\n", p,
			      if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
print(BiocManager::valid(lib.loc = lib))

# Record exactly what is installed
ip <- installed.packages(lib.loc = lib)[, c("Package", "Version")]
write.table(ip, "environment/jacque/r441_bioc320_packages.tsv",
	                sep = "\t", quote = FALSE, row.names = FALSE)
sessionInfo()
