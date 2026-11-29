#!/bin/bash
#SBATCH --job-name=run_all_project
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/project/run_all_%j.out

# =============================================================================
# run_all.sbatch
# Runs every R step of the final pipeline in order, as one job, from the
# existing kallisto output (steps 01–05 are not rerun).
#
# Not needed to produce the committed results: those were produced by Jacque's
# runs and copied in with collect_final_results.sh. This script exists so the
# whole analysis can be reproduced from the repo with one command:
#   mkdir -p logs/project && sbatch scripts/project/run_all.sbatch
# Any step failing stops the job.
# =============================================================================
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
mkdir -p logs/project

S=scripts/project
DE_RUNS=(matched:sv1 matched:none matched:batch
         allGEO:sv1 allGEO:none allGEO:batch
         authorsSV1:sv1
         allGEO_no97:sv1 allGEO_no97:none allGEO_no97:batch)
NO97_GSEA=(allGEO_no97:sv1:stat allGEO_no97:sv1:lfc
           allGEO_no97:none:stat allGEO_no97:none:lfc
           allGEO_no97:batch:stat allGEO_no97:batch:lfc)

step() { echo; echo "######## $* ($(date))"; }

step "06 tximport";                 bash $S/06_import.sh
step "07 SVA";                      bash $S/07_sv1.sh matched allGEO allGEO_no97
step "07b authors' SV1";            bash $S/07b_authors_sv1.sh
step "08 DESeq2";                   bash $S/08_deseq2.sh "${DE_RUNS[@]}"
step "12 comparison with Table S2"; bash $S/12_compare_supplement.sh "${DE_RUNS[@]}"
step "09 fgsea (original 18 runs)"; bash $S/09_fgsea.sh
step "09 fgsea (no97 runs)";        bash $S/09_fgsea.sh "${NO97_GSEA[@]}"
step "10 Fig. 1D heatmap";          bash $S/10_fig1D_heatmap.sh allGEO sv1
step "11 Fig. 2 volcano";           bash $S/11_fig2_volcano.sh allGEO sv1

echo; echo "run_all finished $(date)"
