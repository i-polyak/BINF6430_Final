# DESeq2 results (Jacque)

## Current results: `r441/` (R 4.4.1 rerun, from the repo clone)
- `r441/sva/`: sampleTable_SVs_<set>.txt and SV1_diagnostics_<set>.txt for matched, allGEO,
  allGEO_no97 (sva_mouse.R), and sampleTable_SVs_authorsSV1.txt (authors_sv1.R)
- `r441/DE_<set>_<design>/`: DEtable_<contrast>.txt (full DE tables, in the repo),
  DEG_summary.txt (DEG counts vs Figure 2), lowcount_audit.txt (NA p-values, DEGs with
  baseMean < 5 and < 1, median share of a DEG's reads in its top sample)
- Runs: matched and allGEO × sv1/none/batch; authorsSV1_sv1; allGEO_no97 × sv1/none/batch
  (Table S1 sensitivity test)
- dds.rds objects are not in git ($OUT_DIR on Explorer). Job logs: logs/jacque/.

## Baseline (R 4.2.1 container)
Everything below describes the original R 4.2.1 runs, kept for comparison.

## In this folder
`sva/`: sample tables with surrogate variables, one row per sample
- `sampleTable_SVs_matched.txt`, `sampleTable_SVs_allGEO.txt`: from sva_mouse.R (SmartSVA with
  standard model matrices ~condition vs ~1, on log2(counts + 1) of genes with total counts > 1,
  seed 6430)
- `sampleTable_SVs_authorsSV1.txt`: the authors' published SV1 (from `sampleTable_SVs.txt` in
  their GitHub repo), joined to our samples by SRR; 30 samples (authors_sv1.R)

SV1 diagnostics (R² of SV1 against batch, region, and condition) are in
`logs/jacque/sva_mouse_11875470.out`.

## Not in this folder: the full DE tables
The DE tables (7 runs × 6 contrasts, ~230 MB) are too large for GitHub. They are on Explorer at
`/scratch/caldwell.ja/final_project/results/DE_<set>_<design>/DEtable_<contrast>.txt`
and can be regenerated exactly

