#!/bin/bash
#SBATCH --job-name=fig1D_heatmap
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/project/fig1D_heatmap_%j.out

# Draws the figure from existing results in results/project/ (no analysis rerun).
# Submit from the repo root: sbatch scripts/project/10_fig1D_heatmap.sh [set] [design]
# Default: allGEO sv1 (the primary run).

conda deactivate 2>/dev/null || true

source "$SLURM_SUBMIT_DIR/scripts/project/00_env_r441.sh"

# Override R_LIBS_USER (set above to Jacque's /courses/ library, which
# other accounts can't read) with a per-account personal library instead.
# These figure scripts have one extra dependency (ggplot2) the original
# analysis scripts never needed; see 00c_install_figure_deps.R and the
# "First-time setup" section of README.md. Scoped to these two wrappers
# only -- 06-12 still use Jacque's library as before.
export R_LIBS_USER="${FIGURE_LIB:-$HOME/binf6430_r441_lib}"

Rscript scripts/project/10_fig1D_heatmap.R "$@"
