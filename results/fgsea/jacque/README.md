## Current results: `r441/` (R 4.4.1 rerun, fgsea 1.32.4)
- `r441/DE_<set>_<design>/GSEA_<rank>/`: files as described below, including
  pathway_name_map.txt (Table S1 name -> Hallmark set, with edit distance). Runs as in
  deseq2/jacque/r441, including allGEO_no97 (stat and lfc).
- `r441/paperS2/<rank>/`: GSEA on Table S2 under fgsea 1.32.4
- `r441/gsea_summary_diff_vs_baseline.txt`: R 4.4.1 vs baseline
- fgsea 1.32 rejects duplicate gene names, so one entry per symbol is kept
  (largest |score|; 18 dropped per contrast).
- Not yet regenerated for r441: GSEA_all_runs_stat.txt and figures/ (collect_gsea.R and
  nes_heatmap.R still use baseline paths).

## Baseline (R 4.2.1 container, fgsea 1.22)
The run folders at this level, paperS2/, GSEA_all_runs_stat.txt and figures/ are the
original runs; the description below applies to both.
