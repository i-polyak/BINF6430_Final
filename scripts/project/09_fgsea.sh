#!/bin/bash
#SBATCH --job-name=fgsea_mouse
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/project/fgsea_mouse_%j.out

source "$SLURM_SUBMIT_DIR/scripts/project/00_env_r441.sh"

# With no arguments: the original 18 runs.
# With arguments: set:design:rank triples, e.g. allGEO_no97:sv1:stat
if [ $# -eq 0 ]; then
  # our DESeq2 runs, two rankings each
  for set in matched allGEO; do
    for design in sv1 none batch; do
      for r in stat lfc; do
        Rscript scripts/project/09_fgsea.R "$set" "$design" "$r"
      done
    done
  done
  Rscript scripts/project/09_fgsea.R authorsSV1 sv1 stat
  Rscript scripts/project/09_fgsea.R authorsSV1 sv1 lfc

  # the authors' Table S2, four rankings
  for r in lfc stat lfc_bm10 signp; do
    Rscript scripts/project/09_fgsea.R paperS2 none "$r"
  done
else
  for run in "$@"; do
    IFS=: read -r s d k <<< "$run"
    Rscript scripts/project/09_fgsea.R "$s" "$d" "$k"
  done
fi

