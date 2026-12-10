#!/bin/bash
# Gm28040/Kiss1 junction check, step 5: list EVERY junction (annotated or novel) that
# splices into shared exon 2 at either acceptor site:
#   intron end 133254872 (acceptor 133,254,873; Gm28040 annotation)
#   intron end 133254947 (acceptor 133,254,948; Kiss1 annotation)
# From STAR SJ.out.tab (whole-genome alignments, 03b). Column 6: 1 = annotated, 0 = novel.
# Run from the repo root: bash scripts/jacque/gm28040_star/05_exon2_acceptor_junctions.sh
set -euo pipefail

ALN_DIR="${ALN_DIR:-/scratch/caldwell.ja/final_project/star_genome/align}"
KEY="${KEY:-scripts/jacque/samplekey.txt}"
OUT="${OUT:-results/jacque/gm28040_star/exon2_acceptor_junctions.tsv}"
mkdir -p "$(dirname "$OUT")"

printf "sample\tcondition\tintron\tdonor_exon_end\tacceptor\tannotated\tunique_reads\tmax_overhang\n" > "$OUT"
for d in "$ALN_DIR"/SRR*; do
  s=$(basename "$d")
  c=$(awk -F'\t' -v s="$s" '$1==s{print $2}' "$KEY")
  awk -F'\t' -v s="$s" -v c="$c" '
    $1=="chr1" && ($3==133254872 || $3==133254947) {
      print s"\t"c"\t"$2"-"$3"\t"($2-1)"\t"($3+1)"\t"$6"\t"$7"\t"$9
    }' "$d/SJ.out.tab" >> "$OUT"
done
column -t -s$'\t' "$OUT"

