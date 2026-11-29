# results/comparisons/anaita

Comparisons of Anaita's results with the authors' supplemental tables,
produced by `scripts/anaita/07a_inspect_supplement.R` and `07b_compare_supplement.R`.

| File | Contents |
|---|---|
| `supplement_inspection.txt` | sheets and column names of Tables S1–S3 |
| `gsea_vs_S1_summary.tsv` | per contrast and ranking: pathways matched, NES Spearman and Pearson, significance agreement |
| `gsea_vs_S1_pathways.tsv` | per pathway: our NES and padj beside Table S1's |
| `s1_pathway_name_corrections.tsv` | misspelled pathway names in Table S1 and the Hallmark set each was matched to |
| `deseq2_vs_S2_summary.tsv` | per contrast: baseMean, Wald statistic, and log2FC correlations; protein-coding DEG overlap |

How the comparisons are scored:

- Both Spearman and Pearson correlations are given. Spearman uses ranks, so it
  is not dominated by the very large fold changes of low-count genes. Pearson on
  log2FC across all genes is dominated by them, so `lfc_pearson_S2bm_ge10`
  repeats it for genes with Table S2 baseMean ≥ 10.
- DEG overlap is counted for protein-coding genes against two definitions of the
  authors' DEGs: padj < 0.05 in Table S2, and Table S2's `significant` column,
  which is what the paper's Fig. 2 counts.
- Table S1 lists "MTORC2 signaling", which is not a Hallmark gene set; it is
  matched to MTORC1 signaling and listed in `s1_pathway_name_corrections.tsv`.
