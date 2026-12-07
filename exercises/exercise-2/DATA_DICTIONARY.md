# Exercise 2 data dictionary

## Units and axes

- Expression matrices: **genes in rows, cells in columns**, numeric `log2(CPM + 1)`.
- Coordinate matrices: **cells in rows, dimensions in columns**; PCA has 30 columns, t-SNE/UMAP have two.
- Metadata: one row per retained cell, exactly aligned to the merged expression columns and embedding rows by `cell_id`.
- `cell_id`: patient-qualified barcode, such as `PT-3232:ACCCTCTCGCTA`. Never join by the short barcode alone across patients.

## Input manifest

`sample_id`, `file`, `genes`, `cells`, `normalization`, `denominator`, `qc_policy`, `md5` define each input file. The six files preserve different feature lists; merge only the exact shared IDs. The source-count manifest documents original GEO inputs from Exercise 1 and does not imply those raw-count files are duplicated here.

## Main metadata fields

| Field | Meaning |
|---|---|
| `cell_id` | Unique cell identifier, preserved from Exercise 1. |
| `sample_id` | Patient/sample identity; a batch proxy, not an experimentally isolated technical batch. |
| `total_umi`, `detected_genes`, `mito_umi`, `mito_pct` | Original full-library QC values, before feature restriction. |
| `exclude_primary` | Always FALSE in this exercise's retained-cell inputs. |
| `predicted_doublet`, `doublet_score` | Frozen prior predictions, not rerun or additionally excluded. |
| `review_high_complexity`, `review_stress`, other review flags | Inherited review flags, not automatically interpreted as bad cells. |
| `inferred_cell_type` | Frozen paper-informed teaching inference; seven categories including Unresolved. |
| `comparison_group` | Tumor-like, Non-tumor-like or Unknown; expression-based proxies only. |
| `label_origin`, `label_method`, `label_reason` | Inherited derivation/provenance, unchanged. |
| `original_cluster_id`, `original_cell_type` | Empty because original per-cell assignments were not recovered. |
| `original_assignment_recovered` | FALSE. |
| `reanalysis_cluster_id` | Inherited R01-R20 IDs from the earlier reanalysis, not new Exercise 2 clusters. |
| `inferred_cluster_program` | Inherited interpretation of that reanalysis community. |
| `malignancy_validation` | Documents absence of independent malignant-status validation. |
| `in_heatmap_1000` | Membership of the accepted fixed heatmap subset. |

## Diagnostic fields

- `other_patient_fraction`: average fraction of 15 PCA-space neighbors belonging to another patient.
- `same_inferred_type_fraction`: among resolved focal cells, fraction of resolved neighbors sharing that inherited type. Cells with no resolved neighbors are excluded from the average.
- `evaluated_known_cells`: number of focal cells contributing to the preceding statistic.
- `centroid_variance_fraction`: between-patient centroid sum of squares divided by total sum of squares over the retained 30 PCs.
- `neighbor_retention_vs_before`: fraction of the original 15-neighbor set preserved in the adjusted representation, averaged over cells.

None of these is an independently validated accuracy score, calibrated probability, or evidence of technical batch removal alone.

## Exercise 3 handoff

`coordinates.rds` includes IDs, all before/after coordinates, and settings. `cell_metadata.csv.gz` adds `exercise2_primary_qc_pass=TRUE` and `exercise2_new_cell_type_assignment=FALSE`. `normalized_matrix_manifest.csv` contains paths relative to the handoff folder; it points back to unmodified input expression. No corrected-expression matrix replaces the original assay.
