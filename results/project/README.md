# results/project — final results

Results and figures used in the final report and presentation, from the
pipeline in `scripts/project/`. They were produced by Jacque's R 4.4.1 runs and
copied here without rerunning by `scripts/project/collect_final_results.sh`;
`PROVENANCE.txt` records when, from which folders, and at which commit.
Job logs for those runs are in `logs/jacque/`.

| Folder | Contents |
|---|---|
| `tximport/` | `tximport_summary.txt`: samples, transcripts, genes, matrix size, total counts |
| `sva/` | `sampleTable_SVs_<set>.txt` (sample sheet plus surrogate variables), `SV1_diagnostics_<set>.txt` |
| `deseq2/DE_<set>_<design>/` | `DEtable_<contrast>.txt`, `DEG_summary.txt`, `lowcount_audit.txt` |
| `comparisons/DE_<set>_<design>/` | `comparison_to_paper.txt`: agreement with Table S2 and DEG overlap |
| `fgsea/DE_<set>_<design>/GSEA_<rank>/` | fgsea tables, comparison with Table S1, pathway name map |
| `fgsea/paperS2/<rank>/` | fgsea run on the authors' own Table S2 |
| `figures/` | `Fig1D_NES_heatmap_allGEO_sv1_paper26.pdf` (the 26 pathways in the published Fig. 1D), `Fig1D_NES_heatmap_allGEO_sv1_all.pdf` (all tested pathways), Fig. 2 volcano plots with DEG counts |

Primary analysis: `allGEO` (all 33 GEO samples), design `~ SV1 + condition`
(`DE_allGEO_sv1`). Sensitivity analyses: `matched` and `authorsSV1` (the 30
samples shared with the authors' GitHub files), designs `none` and `batch`, and
`allGEO_no97` (SRR32153997 removed). Contrasts: each OVX time point vs intact
within region, plus 4 months vs 14 days.
