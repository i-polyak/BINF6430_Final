# Logs (Jacque)

## Index by job ID

R 4.2.1 baseline (seed 6430):
- tximport_11840148.out (11839350, 11839420: earlier attempts); sva_mouse_11875470.out;
  authors_sv1.log; deseq2_mouse_11875700.out; compare_paper_11875701.out;
  fgsea_mouse_11875823.out
- earlier_runs/: logs from runs before the seed-6430 set

R 4.4.1 rerun from the repo clone (each log starts with a run record and ends with sessionInfo()):
- tximport_12199835.out (12199171, 12199621, 12199754: failed setup attempts)
- sva_mouse_12204566.out; authors_sv1_12204808.out; deseq2_mouse_12205025.out;
  compare_paper_12205250.out; fgsea_mouse_12206417.out (12205817: failed, duplicate
  gene symbols under fgsea 1.32)

allGEO_no97 sensitivity test (Table S1 hypothesis):
- sva_mouse_12225914.out; deseq2_mouse_12226424.out; compare_paper_12226843.out
  (12226841: cancelled, typo); fgsea_mouse_12227045.out

Other:
- install_r441_20261127.log: R 4.4.1 library install
- download_geo_counts_20261127.log, check_geo_counts_20261129.log: GEO counts file
- kallisto/: index and quantification logs

## Baseline seed-6430 runs (original description)

Output from the seed-6430 runs, in pipeline order.

- `sva_mouse_11875470.out`: SVA for matched and allGEO; includes SV1 R² against
  batch, region, and condition
- `authors_sv1.log`: joining the authors' SV1 to our samples (33 authors' samples,
  30 matched to an SRR, 3 controls with no SRR) and correlation with our SV1
- `deseq2_mouse_11875700.out`: DESeq2, all 7 runs
- `compare_paper_11875701.out`: gene-level comparison to Table S2, all 7 runs
- `fgsea_mouse_11875823.out`: Hallmark GSEA, all 7 runs × stat and lfc rankings
