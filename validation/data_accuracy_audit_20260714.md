# Current-results manuscript data accuracy audit

- Authoritative source: the current-results `no_bias_pipeline` rerun snapshot documented in this repository and the accompanying Supplementary Data S1-S8.
- Checks: 70
- Passed: 70
- Failed: 0

| Status | Item | Observed | Expected |
|---|---|---|---|
| PASS | Retained target rows | 357 | 357 |
| PASS | Unique target genes | 178 | 178 |
| PASS | PAL retained rows | 178 | 178 |
| PASS | PAL unique genes | 128 | 128 |
| PASS | PCA retained rows | 179 | 179 |
| PASS | PCA unique genes | 123 | 123 |
| PASS | Experimental-evidence rows | 12 | 12 |
| PASS | Prediction-only rows | 345 | 345 |
| PASS | Accepted disease source rows | 4385 | 4385 |
| PASS | Disease-context genes | 3505 | 3505 |
| PASS | Disease intersection genes | 73 | 73 |
| PASS | Brain-vascular genes | 35 | 35 |
| PASS | Brain-vascular rows | 36 | 36 |
| PASS | Exact layer partition (disease/shared/brain/neither) | (52, 21, 14, 91) | (52, 21, 14, 91) |
| PASS | Cell-context row counts | {'brain_endothelial': 32, 'brain_endothelial_capillary': 2, 'brain_endothelial_venous': 1, 'brain_pericyte': 1} | {'brain_endothelial': 32, 'brain_endothelial_capillary': 2, 'brain_endothelial_venous': 1, 'brain_pericyte': 1} |
| PASS | Enabled omics target sets | 9 | 9 |
| PASS | disease_layer__disease_phenotype_string nodes | 73 | 73 |
| PASS | disease_layer__disease_phenotype_string connected nodes | 62 | 62 |
| PASS | disease_layer__disease_phenotype_string edges | 107 | 107 |
| PASS | cell_layer__brain_endothelial_string nodes | 32 | 32 |
| PASS | cell_layer__brain_endothelial_string connected nodes | 21 | 21 |
| PASS | cell_layer__brain_endothelial_string edges | 19 | 19 |
| PASS | Formal enrichment retained terms | 952 | 952 |
| PASS | Formal enrichment PPI/WGCNA split | (940, 12) | (940, 12) |
| PASS | Successful enrichment lists | 5 | 5 |
| PASS | Enrichment filters in retained data | max FDR=0.0499673; min hits=3; term size=11-499 | FDR<=0.05; hits>=3; term size 10-500 |
| PASS | cell_layer_brain_endothelial__AX001 | (15, 13, 2.693928555096733e-09, 130.5102) | (15, 13, 2.693929e-09, 130.5102) |
| PASS | cell_layer_brain_endothelial__AX002 | (14, 12, 1.5951328159015608e-06, 83.8114) | (14, 12, 1.595133e-06, 83.8114) |
| PASS | cell_layer_brain_endothelial__AX003 | (9, 11, 0.0019742253970452, 32.2091) | (9, 11, 0.001974225, 32.2091) |
| PASS | cell_layer_brain_endothelial__AX004 | (1, 4, 0.0298337255320688, 3.5416) | (1, 4, 0.02983373, 3.5416) |
| PASS | Consolidated disease PI3K-family term records | 184 | 184 |
| PASS | Consolidated disease PI3K-family unique genes | 28 | 28 |
| PASS | Consolidated disease PI3K-family strength | 359.2412 | 359.2412 |
| PASS | Disease top-10 order | ['ESR1', 'IGF1R', 'EP300', 'CDK2', 'PTGS2', 'PIK3CD', 'GSK3B', 'ADRB2', 'ADRA2C', 'EGFR'] | manuscript order |
| PASS | Brain-endothelial top-10 order | ['GSK3B', 'EP300', 'PTGS2', 'ACHE', 'MMP9', 'IGF1R', 'DYRK1A', 'ADRB2', 'PIK3CD', 'ADRB1'] | manuscript/Figure 3 order |
| PASS | Figure 3 multi_evidence_rank_score | max delta=0 | <=5e-05 |
| PASS | Figure 3 best_omics_abs_log2FC | max delta=4.93e-05 | <=5e-05 |
| PASS | Figure 3 best_omics_padj | max delta=1.56e-06 | <=5e-06 |
| PASS | Figure 3 ppi_degree | max delta=0 | <=0 |
| PASS | Figure 3 best_abs_kME | max delta=4.5e-05 | <=5e-05 |
| PASS | Figure 3 pathway_formal_hit_count | max delta=0 | <=0 |
| PASS | BMEC PCA samples | 12 | 12 |
| PASS | BMEC PCA explained variance | (19.188280301874762, 14.64886079777433) | (19.1883, 14.6489) |
| PASS | WGCNA M001 statistics | (np.int64(476), np.float64(0.990971410192967), np.float64(4.6537580638625103e-10), np.float64(1.90804080618363e-08)) | 476; .990971; 4.653758e-10; 1.908041e-8 |
| PASS | Directional signature statistics | (np.int64(11), np.int64(12), np.float64(-0.0274571886014147), np.float64(0.4100641775822812), np.float64(0.5247057272784117)) | 11,12,-.0274572,.410064,.524706 |
| PASS | PROGENy PI3K statistics | (np.float64(-0.643145357795578), np.float64(0.74803342961435), np.float64(0.805574462661608)) | -.643145,.748033,.805574 |
| PASS | No PROGENy pathway FDR-significant | minimum FDR=0.283073; statuses={'not_significant': 54, 'nominal_active': 2} | all FDR > 0.05 |
| PASS | No independent replication tier | {'not_independent_single_source'} | {'not_independent_single_source'} |
| PASS | Workbook S1_TargetEvidence exact source mirror | 357 data rows, 15 columns | 357 rows; exact cell values |
| PASS | Workbook S2_DiseaseContext exact source mirror | 3505 data rows, 16 columns | 3505 rows; exact cell values |
| PASS | Workbook S3_OmicsRegistry exact source mirror | 17 data rows, 22 columns | 17 rows; exact cell values |
| PASS | Workbook S4_DiseaseIntersect exact source mirror | 73 data rows, 11 columns | 73 rows; exact cell values |
| PASS | Workbook S5_CellIntersect exact source mirror | 36 data rows, 19 columns | 36 rows; exact cell values |
| PASS | Workbook S6_NetworkEvidence exact source mirror | 36 data rows, 53 columns | 36 rows; exact cell values |
| PASS | Workbook S7_Enrichment exact source mirror | 952 data rows, 33 columns | 952 rows; exact cell values |
| PASS | Workbook S8_Ranking exact source mirror | 109 data rows, 63 columns | 109 rows; exact cell values |
| PASS | Manuscript statement present: 357 retained compound-target rows | True | True |
| PASS | Manuscript statement present: 3,505 genes | True | True |
| PASS | Manuscript statement present: Seventy-three genes | True | True |
| PASS | Manuscript statement present: 35 genes | True | True |
| PASS | Manuscript statement present: r = 0.991 | True | True |
| PASS | Manuscript statement present: 1.91 × 10−8 | True | True |
| PASS | Manuscript statement present: 952 priority terms | True | True |
| PASS | Manuscript statement present: 940 were derived | True | True |
| PASS | Manuscript statement present: 12 from contextual WGCNA | True | True |
| PASS | Manuscript statement present: 11 Alzheimer disease and 12 control | True | True |
| PASS | Manuscript statement present: delta −0.643 | True | True |
| PASS | Manuscript statement present: FDR = 0.806 | True | True |
| PASS | Manuscript enrichment inequality | FDR ≤ present=True; FDR < present=False | use ≤ consistently |
| PASS | Manuscript enrichment list-size eligibility | True | True |
