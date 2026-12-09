# Gm28040 / Kiss1 splice-junction check (STAR)

Question: in the PH, do RNA-seq reads support Gm28040's own first exon, Kiss1's first exon,
or only the exons the two genes share? kallisto cannot separate them: the Gm28040
transcript that carries the signal (ENSMUST00000195286) shares its two downstream exons
with Kiss1, and one Kiss1 transcript (ENSMUST00000178033) lies entirely within them.
A splice-aware aligner places reads on the genome, so reads crossing each gene's unique
first-exon junction can be counted directly.

## Scripts (run from the repo root, in order)

| Step | Script | What it does |
|---|---|---|
| 1b | 01b_get_genome_ref.sh | Downloads the GENCODE M30 GRCm39 primary assembly (names match the vM30 GTF) |
| 2b | 02b_star_index_genome.sh | Builds the STAR whole-genome index with vM30 junctions (sjdbOverhang 50 for 51-base reads) |
| 3b | 03b_star_align_genome.sh | Aligns 5 samples; unique mappers only, few mismatches; writes SJ.out.tab and a sorted BAM per sample |
| 4 | 04_junction_counts.sh | Counts reads across the five junctions of interest → results/jacque/gm28040_star/junction_counts.tsv |

Samples: SRR32153997 (PH 14 d, outlier); PH intact SRR32154000, SRR32154025;
PH 14 d SRR32154023, SRR32154022.

## Superseded (kept for the record)

01_get_chr1_ref.sh, 02_star_index_chr1.sh, 03_star_align_chr1.sh: the chr1-only approach.
Abandoned because reads from other chromosomes made STAR too slow (~10M reads/hour;
job 12537551 cancelled). See docs/jacque/notebook.md, 2026-12-09.

## Requirements

Explorer modules star/2.7.11b and samtools/1.21; ~40 GB memory for the index and alignment jobs.


