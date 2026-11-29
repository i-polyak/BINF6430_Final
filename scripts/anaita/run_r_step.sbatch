#!/bin/bash
# =============================================================================
# run_r_step.sbatch
# Run one R step (03–08) inside the Bioconductor 3.15 container with the renv
# library. Replaces the six per-step submit scripts, which were identical apart
# from the script name.
#
# Submit from the repo root, naming the job after the step:
#   mkdir -p logs/anaita
#   sbatch -J an05_deseq2 scripts/anaita/run_r_step.sbatch 05_deseq2.R
# To run 03 -> 08 in order, use submit_r_steps.sh instead.
# =============================================================================
#SBATCH --partition=courses
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=logs/anaita/%x_%j.out
#SBATCH --error=logs/anaita/%x_%j.err

set -uo pipefail   # no -e: the R exit status is captured and returned below

STEP="${1:?usage: sbatch -J <job-name> scripts/anaita/run_r_step.sbatch <script.R>}"
source scripts/anaita/config.sh
print_run_header

SCRIPT="$PROJECT_ROOT/scripts/anaita/$STEP"
[ -f "$SCRIPT" ] || { echo "ERROR: $SCRIPT not found" >&2; exit 2; }

# Record which container image ran. The image is too large for git, so its
# checksum is the record that identifies it.
echo "container:    $SIF"
echo "sha256:       $(sha256sum "$SIF" | cut -d' ' -f1)"
echo "renv project: $RENV_PROJECT"
echo "step:         $STEP"

# Pass the repo and data locations into the container.
export APPTAINERENV_PROJECT_ROOT="$PROJECT_ROOT"
export APPTAINERENV_DATA_ROOT="$DATA_ROOT"

# --pwd sets R's start directory to the renv project, so its .Rprofile
# activates the locked package library exactly as in the original runs. The
# script itself is the repo copy, and it finds the repo through PROJECT_ROOT.
apptainer exec \
  ${APPTAINER_BINDS:+--bind "$APPTAINER_BINDS"} \
  --pwd "$RENV_PROJECT" \
  "$SIF" Rscript "$SCRIPT"
status=$?

echo "Rscript exit status: $status"
exit "$status"   # a failed R step now makes the Slurm job FAILED, not COMPLETED
