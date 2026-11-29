# results/fgsea/anaita

Gene set enrichment results from Anaita's run, produced by
`scripts/anaita/06_fgsea.R` and `08_heatmap.R`.

| File | Contents |
|---|---|
| `fgsea_log2fc_<contrast>.tsv` | fgsea with genes ranked by log2 fold change (the authors' shared code) |
| `fgsea_stat_<contrast>.tsv` | fgsea with genes ranked by the DESeq2 Wald statistic |
| `fgsea_summary.tsv` | genes ranked, duplicate symbols dropped, pathways tested, pathways at padj < 0.05 |
| `Heatmap_Mouse_GSEA_Hallmark_33sample.pdf` | NES heatmap, stat ranking, all tested Hallmark pathways |

Settings: 50 mouse Hallmark gene sets from the authors' file
`mh.all.v2023.1.Mm.symbols.gmt`; protein-coding genes only; one entry per gene
symbol (largest absolute score); `minSize = 15`, `maxSize = 500`, `eps = 0`;
`set.seed(6430)` before every fgsea call. `leadingEdge` is written as a
semicolon-separated list of gene symbols.

Why two rankings: the authors' shared code ranks by log2 fold change, which
finds almost no significant pathways and does not reproduce Table S1. Ranking
by the Wald statistic, which weighs each fold change by its uncertainty,
reproduces Table S1 closely for most contrasts. Both are reported.

The heatmap uses a symmetric colour scale centred on 0 so negative NES values
are visible. The figure used in the group presentation follows the design
agreed in `docs/decision_log.md`.
