#!/bin/bash
# Gm28040/Kiss1 junction check, step 1: chr1 reference for STAR.
# Downloads GRCm39 chromosome 1 (Ensembl 107, matching GENCODE vM30),
# renames the sequence "1" -> "chr1" to match the GENCODE GTF,
# and makes a chr1-only copy of the GTF.
# Run from the repo root: bash scripts/jacque/gm28040_star/01_get_chr1_ref.sh
set -euo pipefail

REF_DIR="${REF_DIR:-/scratch/caldwell.ja/final_project/star_chr1/ref}"
GTF_IN="${GTF_IN:-/scratch/caldwell.ja/final_project/refs/gencode.vM30.annotation.gtf.gz}"
URL="https://ftp.ensembl.org/pub/release-107/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.chromosome.1.fa.gz"

mkdir -p "$REF_DIR"
cd "$REF_DIR"

if [ ! -s Mus_musculus.GRCm39.dna.chromosome.1.fa.gz ]; then
  wget "$URL"
fi
zcat Mus_musculus.GRCm39.dna.chromosome.1.fa.gz | sed '1s/^>.*/>chr1/' > chr1.fa
zcat "$GTF_IN" | awk -F'\t' '/^#/ || $1=="chr1"' > chr1.gtf

echo "== check"
head -1 chr1.fa
grep -c ">" chr1.fa
wc -l chr1.gtf
md5sum Mus_musculus.GRCm39.dna.chromosome.1.fa.gz chr1.fa chr1.gtf
