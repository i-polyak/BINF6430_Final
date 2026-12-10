#!/bin/bash
#SBATCH --job-name=star_aln_genome
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=logs/jacque/gm28040_star_align_genome_%j.out

# Gm28040/Kiss1 junction check, step 3b: align 5 samples to the whole-genome STAR index.
# Strict settings, unique mappers only, few mismatches.:
#   --outFilterMultimapNmax 1         keep uniquely mapped reads only
#   --outFilterMismatchNoverReadLmax 0.04   at most ~2 mismatches per 51-base read
#   --alignSJDBoverhangMin 8          a junction read must extend >= 8 bases past an
#                                     annotated junction (default 3)
# Output per sample: SJ.out.tab (junction counts) and a sorted, indexed BAM.
# Submit from the repo root: sbatch scripts/jacque/gm28040_star/03b_star_align_genome.sh [SRR ...]
set -euo pipefail
conda deactivate 2>/dev/null || true
module load star/2.7.11b
module load samtools/1.21

IDX_DIR="${IDX_DIR:-/scratch/caldwell.ja/final_project/star_genome/index}"
FQ_DIR="${FQ_DIR:-/scratch/caldwell.ja/final_project/data/GSE288245/fastq}"
OUT_DIR="${OUT_DIR:-/scratch/caldwell.ja/final_project/star_genome/align}"

SAMPLES=("$@")
if [ ${#SAMPLES[@]} -eq 0 ]; then
  SAMPLES=(SRR32153997 SRR32154000 SRR32154025 SRR32154023 SRR32154022)
fi

echo "== Run record"
date
echo "host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "git commit: $(git rev-parse HEAD)"
echo "uncommitted changes in scripts/jacque (blank = none):"
git status --porcelain -- scripts/jacque
STAR --version
samtools --version | head -1
echo "samples: ${SAMPLES[*]}"
echo "== End run record"

for s in "${SAMPLES[@]}"; do
  echo "== $s"
  mkdir -p "$OUT_DIR/$s"
  STAR --runThreadN 16 \
       --genomeDir "$IDX_DIR" \
       --readFilesIn "$FQ_DIR/${s}_1.fastq.gz" "$FQ_DIR/${s}_2.fastq.gz" \
       --readFilesCommand zcat \
       --outFileNamePrefix "$OUT_DIR/$s/" \
       --outSAMtype BAM SortedByCoordinate \
       --outFilterMultimapNmax 1 \
       --outFilterMismatchNoverReadLmax 0.04 \
       --alignSJDBoverhangMin 8
  samtools index "$OUT_DIR/$s/Aligned.sortedByCoord.out.bam"
  grep -E "Number of input reads|Uniquely mapped reads %" "$OUT_DIR/$s/Log.final.out"
done

