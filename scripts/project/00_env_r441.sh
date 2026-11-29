# Shared setup for the final pipeline's R jobs: R 4.4.1 (Explorer module), Bioconductor 3.20.
# Sourced by each wrapper; not run on its own.
# Wrappers are submitted from the repo root:  sbatch scripts/project/<wrapper>.sh
# Any path below can be overridden by exporting it before sbatch.

conda deactivate 2>/dev/null || true
module load R/4.4.1
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-$SLURM_SUBMIT_DIR}"
DATA_ROOT="${DATA_ROOT:-/scratch/caldwell.ja/final_project}"
R_LIBS_USER="${R_LIBS_USER:-/courses/BINF6430.202710/students/caldwell.ja/6430/final_proj/lib/Rlib_r4.4.1_bioc3.20}"
QUANT_DIR="${QUANT_DIR:-$DATA_ROOT/kallisto/quant}"
OUT_DIR="${OUT_DIR:-$DATA_ROOT/results_r441}"
export PROJECT_ROOT DATA_ROOT R_LIBS_USER QUANT_DIR OUT_DIR

cd "$PROJECT_ROOT"
mkdir -p "$OUT_DIR"

echo "== Run record"
date
echo "host: $(hostname)   job: $SLURM_JOB_ID   name: $SLURM_JOB_NAME"
echo "PROJECT_ROOT=$PROJECT_ROOT"
echo "DATA_ROOT=$DATA_ROOT"
echo "R_LIBS_USER=$R_LIBS_USER"
echo "QUANT_DIR=$QUANT_DIR"
echo "OUT_DIR=$OUT_DIR"
echo "git commit: $(git rev-parse HEAD)"
echo "uncommitted changes in scripts/project (blank = none):"
git status --porcelain -- scripts/project
module list 2>&1
echo "Rscript: $(which Rscript)"
Rscript --version 2>&1 | head -1
Rscript -e 'cat("libPaths:", .libPaths(), sep="\n  ")'
echo "== End run record"
