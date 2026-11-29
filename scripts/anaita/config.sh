# config.sh — shared settings for Anaita's pipeline (sourced, not executed).
#
# Every sbatch script sources this file so paths are defined in one place.
# Override any value by exporting it before submitting, e.g.
#   DATA_ROOT=/scratch/lashley.an/final_project sbatch ...
#
# Large inputs and intermediates live under DATA_ROOT (outside git).
# Scripts, small results, and logs live under PROJECT_ROOT (the repo clone).

# Repo clone. Jobs are submitted from the repo root, so this resolves there.
PROJECT_ROOT="${PROJECT_ROOT:-$(git rev-parse --show-toplevel 2>/dev/null || pwd)}"

# Large, untracked data: reference, kallisto outputs, paper files, R objects.
DATA_ROOT="${DATA_ROOT:-$HOME/binf6430_backup/final_project}"

# Raw reads were downloaded by Jacque; they are read from her scratch, not copied.
READS_DIR="${READS_DIR:-/scratch/caldwell.ja/final_project/data/GSE288245/fastq}"

# R environment: Bioconductor RELEASE_3_15 container + renv project library.
SIF="${SIF:-$HOME/bioc315.sif}"
RENV_PROJECT="${RENV_PROJECT:-$HOME/binf6430_repro_env}"

# Conda environment holding kallisto 0.48.0.
CONDA_ENV_QUANT="${CONDA_ENV_QUANT:-BINF6430-ovx-quant}"

LOG_DIR="$PROJECT_ROOT/logs/anaita"

# Bind any of these host paths that exist, so the container can read them.
APPTAINER_BINDS=""
for p in /scratch /courses; do
  [ -d "$p" ] && APPTAINER_BINDS="${APPTAINER_BINDS:+$APPTAINER_BINDS,}$p"
done

export PROJECT_ROOT DATA_ROOT READS_DIR SIF RENV_PROJECT CONDA_ENV_QUANT LOG_DIR APPTAINER_BINDS

# Print a run header into the job log: who, where, which commit, which inputs.
print_run_header() {
  echo "=== run header ==================================================="
  echo "date:         $(date -Is)"
  echo "host:         $(hostname)"
  echo "job id:       ${SLURM_JOB_ID:-interactive}"
  echo "partition:    ${SLURM_JOB_PARTITION:-n/a}"
  echo "PROJECT_ROOT: $PROJECT_ROOT"
  echo "DATA_ROOT:    $DATA_ROOT"
  echo "git commit:   $(git -C "$PROJECT_ROOT" rev-parse --verify -q HEAD 2>/dev/null || echo unknown)"
  if [ -n "$(git -C "$PROJECT_ROOT" status --porcelain --untracked-files=no 2>/dev/null)" ]; then
    echo "git status:   UNCOMMITTED CHANGES to tracked files (results may not match the commit above)"
  else
    echo "git status:   clean"
  fi
  echo "=================================================================="
}
