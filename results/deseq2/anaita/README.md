# results/deseq2/anaita

Import, surrogate-variable, and differential-expression outputs from Anaita's
run: 33 GEO samples, design `~ SV1 + condition`, SV1 recomputed with SmartSVA.
Produced by `scripts/anaita/03_import.R`, `04_sv1.R`, and `05_deseq2.R`.

| File | Contents |
|---|---|
| `import_summary.txt` | tx2gene size, GTF gene and protein-coding counts, tximport dimensions, total counts |
| `sv1_33sample.tsv` | recomputed SV1 per sample, with the authors' SV1 for the 30 shared samples |
| `sv1_summary.txt` | genes used, number of surrogate variables, correlation with the authors' SV1, mean SV1 by condition |
| `DE_33sample_<contrast>.tsv.gz` | full DESeq2 results per contrast, with gene name, gene type, and `top_sample_share` |
| `DEG_summary.tsv` | DEGs at padj < 0.05: all genes, protein-coding, and protein-coding split at baseMean 5 |
| `lowcount_audit.tsv` | NA p-values, DEGs with baseMean < 5 and < 1, share of each DEG's reads in its top sample |

Contrasts: `PH_14d_vs_intact`, `PH_4m_vs_intact`, `POA_14d_vs_intact`, `POA_4m_vs_intact`.

Notes for reading these files:

- `top_sample_share` is the fraction of a gene's normalized reads that fall in
  its single highest sample. Values near 1 mean one sample drives the gene.
- The baseMean split and the low-count audit are descriptive. They show how
  many significant calls rest on very few reads; they do not remove genes or
  change the adjusted p-values.
- With SV1 in the design, DESeq2's Cook's-distance outlier check flags no genes
  (`pvalue_NA` = 0), because no two samples share identical design values.
- Gene types come from the GENCODE vM30 GTF gene rows. The paper's Fig. 2 counts
  match Table S2's `significant` column rather than padj < 0.05, so the
  comparison with the paper is in `results/comparisons/anaita/`.
