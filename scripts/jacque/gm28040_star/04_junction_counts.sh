#!/bin/bash
# Gm28040/Kiss1 junction check, step 4: count reads across each gene's unique
# first-exon junction, from STAR SJ.out.tab (whole-genome alignments, 03b) (intron coordinates, chr1, + strand).
# SJ.out.tab columns: 1 chr, 2 intron start, 3 intron end, 4 strand, 5 motif,
#   6 annotated, 7 unique reads, 8 multimapping reads, 9 max overhang.
# Run from the repo root: bash scripts/jacque/gm28040_star/04_junction_counts.sh
set -euo pipefail

ALN_DIR="${ALN_DIR:-/scratch/caldwell.ja/final_project/star_genome/align}"
KEY="${KEY:-scripts/jacque/samplekey.txt}"
OUT="${OUT:-results/jacque/gm28040_star/junction_counts.tsv}"
mkdir -p "$(dirname "$OUT")"

printf "sample\tcondition\tjunction\tintron\tunique_reads\tmax_overhang\n" > "$OUT"
for d in "$ALN_DIR"/SRR*; do
  s=$(basename "$d")
  c=$(awk -F'\t' -v s="$s" '$1==s{print $2}' "$KEY")
  awk -F'\t' -v s="$s" -v c="$c" '
    BEGIN {
      lab["133251787-133254872"]="Gm28040_exon1_195286"
      lab["133249715-133254947"]="Kiss1_exon1_007433"
      lab["133237650-133254872"]="Gm28040_exon1_193888"
      lab["133237650-133254947"]="Gm28040_exon1_194044"
      lab["133255079-133257093"]="shared_exon2_exon3"
      for (k in lab) seen[k]=0
    }
    $1=="chr1" { k=$2"-"$3; if (k in lab) { print s"\t"c"\t"lab[k]"\t"k"\t"$7"\t"$9; seen[k]=1 } }
    END { for (k in lab) if (!seen[k]) print s"\t"c"\t"lab[k]"\t"k"\t0\t0" }
  ' "$d/SJ.out.tab" | sort -t$'\t' -k3,3 >> "$OUT"
done
column -t -s$'\t' "$OUT"

