#!/bin/bash
# =============================================================================
# submit_r_steps.sh
# Submit R steps 03 -> 08 as a Slurm dependency chain: each step starts only
# if the previous one exited successfully (afterok), so a failure stops the chain.
#
# Run from the repo root on the login node:
#   bash scripts/anaita/submit_r_steps.sh            # all steps, 03 -> 08
#   bash scripts/anaita/submit_r_steps.sh 05         # start at step 05
# =============================================================================
set -euo pipefail
mkdir -p logs/anaita

WRAPPER=scripts/anaita/run_r_step.sbatch
STEPS=(
  "03:03_import.R"
  "04:04_sv1.R"
  "05:05_deseq2.R"
  "06:06_fgsea.R"
  "07a:07a_inspect_supplement.R"
  "07b:07b_compare_supplement.R"
  "08:08_heatmap.R"
)
START="${1:-03}"

prev=""
started=false
for entry in "${STEPS[@]}"; do
  num="${entry%%:*}"
  script="${entry#*:}"
  [ "$num" = "$START" ] && started=true
  $started || continue

  dep=${prev:+--dependency=afterok:$prev}
  jobid=$(sbatch --parsable -J "an_${script%.R}" $dep "$WRAPPER" "$script")
  echo "submitted $script as job $jobid ${prev:+(after $prev)}"
  prev="$jobid"
done

$started || { echo "No step named '$START'." >&2; exit 1; }
