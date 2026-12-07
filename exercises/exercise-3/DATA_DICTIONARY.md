# Exercise 3 data dictionary

## A's normalized input matrices

`data/A/normalized/PT-*_logcpm.rds`: ordinary numeric matrices. Rows are deposited gene identifiers; columns are `patient:barcode` cell IDs. Values are unchanged `log2(CPM + 1)` from Exercise 1. Sample gene sets differ. All 9,506 primary-QC-passed cells are present across the six files. Cells are ordered and matched by ID, not row position alone.

`data/A/coordinates.rds`: a plain list with `cell_id`, `before`, `after`, `settings`, and `source`. Each branch contains PCA (9,506 x 30), TSNE (9,506 x 2), and UMAP (9,506 x 2). Its row order matches metadata exactly.

## A metadata

- `cell_id`, `sample_id`: preserved identifiers.
- `total_umi`, `detected_genes`, `mito_umi`, `mito_pct`: inherited metrics computed using all deposited sample features.
- QC fields, `predicted_doublet`, `doublet_score`, and `doublet_origin`: frozen earlier diagnostics. They are not new predictions from Exercise 3.
- `inferred_cell_type`, `comparison_group`, `label_origin`, `label_method`, `label_reason`, `malignancy_validation`: inherited teaching inferences and their limits.
- `original_cluster_id`, `original_cell_type`: missing. Original source memberships were not recovered.
- `reanalysis_cluster_id`, `inferred_cluster_program`: prior teaching analysis, not author cluster numbers.
- `teaching_group`: new concise broad mapping, without changing the source fields.
- `automatic_label`: new profile-match result, including `Ambiguous` and `Unassigned`.
- `best_reference`, `runner_up`: top two eligible B profiles, even when the rule abstains.
- `reference_similarity`: Spearman correlation; not a probability.
- `margin`: best minus runner-up correlation.
- `detected_support`: matching-panel genes detected for the best class.
- `automatic_reason`, `automatic_label_origin`: explicit decision and source of the new proposal.

## B source and extracted data

The original `GSE165897_cellInfo_HGSOC.tsv.gz` is preserved. `cell_type` is EOC, Immune, or Stromal; `cell_subtype` contains the finer author-deposited labels. `sample`, `patient_id`, `treatment_phase`, `anatomical_location`, `nCount_RNA`, `nFeature_RNA`, and `percent.mt` remain unchanged.

`marker_counts.rds` contains:

- `counts`: integer matrix, 87 marker/context genes x 51,786 cells. These are original deposited values, not normalized values or simulated counts.
- `full_library_umi`: total UMI counts across all 32,847 deposited gene rows, in the same cell order.
- `full_detected_genes`: count of positive entries across the full deposited matrix.
- `deposited_gene_ids`, `n_full_genes`: full source feature universe.
- `source_file`, `source_md5`: source provenance.

Generated B metadata adds `full_library_umi`, `recomputed_detected_genes`, `metadata_umi_difference`, and `teaching_group`. A difference from supplied `nCount_RNA` is preserved rather than repaired by altering one of the inputs.

## Marker panel and missingness

`marker_panel.csv` columns:

- `gene`: requested symbol.
- `panel`: intended lineage or contextual program.
- `role`: `reference_match`, `check_only`, or `context_only`.
- `source_id`: interpretation-context pointers in `sources.csv`, not a claim that the authors supplied this classifier.
- `note`: limitations of the selected panel.

The matcher uses 28 genes available in every A cell and every reference profile. Other marker genes remain visible for checking when measured. `gene_availability.csv` records per-sample exact names and missingness. Unavailable rows are not equivalent to zero. There is no arbitrary alias correction, zero-filling, or imputation.

## Signature outputs

Rows: gene symbols. Columns: broad teaching groups or explicitly named sample/patient strata.

- `*_mean.csv`: sample-within-patient, then patient-balanced mean log-CPM.
- `*_detection.csv`: analogous mean fraction of cells with expression > 0.
- `*_measured_patients.csv`: number of patients contributing a finite measurement for each gene/group; can differ by gene.
- `*_support.csv`: total group cells, cells in eligible strata, eligible patients, eligible samples.
- `*_sample_means.csv` and `*_patient_means.csv`: intermediate values behind the summary.
- Stratum IDs are joined to explicit metadata tables, not interpreted by ambiguous string parsing.

At least five cells are required per sample/group stratum. This rule controls a summary's support; it is not additional cell QC and does not remove cells from the explorer or metadata.

## Gradient outputs

The gradient subset is the 1,225 cells previously labeled Fibroblast-like. `score` is the mean of ACTA2 and TAGLN original log-CPM. `MYL9` is a separate companion check, `total_umi` an inherited measurement, and `predicted_doublet` an inherited model flag. Per-patient correlations are descriptive, not trajectory or treatment-effect estimates.

## Precision

RDS inputs and CSV numerical outputs retain their R numeric precision. The optional HTML rounds interactive values for size and readability. Only the plot color range is clipped; scores, signatures and correlations never use clipped display values.

## Paired heatmaps (v1.1)

`R/heatmaps.R` defines `signature_heatmap_genes()` (26 marker genes), `align_signature()`, `prepare_signature_heatmaps()`, `plot_signature_heatmaps()`, and `write_signature_heatmaps()`.

`output/data/signature_heatmaps.rds` includes `genes`, `groups` (union), `common_groups` (intersection excluding Unresolved), matrices in `mean`, `detection`, `relative`, and `patients`, original group `support`, `joint_center`, `joint_sd`, `joint_gene_order`, `joint_gene_tree`, and `mean_limit`.

`heatmap_values_long.csv` has one record per study/gene/group (572 rows):
- `study`, `gene`, `group`: explicit keys, never inferred from figure positions.
- `mean_logCPM`: the unchanged patient-balanced signature mean.
- `detection_percent`: the original signature detection fraction multiplied by 100.
- `relative_joint_z`: `(mean_logCPM - joint_center) / joint_sd`, from shared group profiles in both studies. Values outside the color range remain in the export.
- `measured_patients`: finite gene-level contributors; NA when the group is unavailable.
- `eligible_group_patients`: all eligible patients for that group, regardless of gene coverage.
- `missing_status`: Measured, No eligible labeled group, or No available gene measurement. Invariant relative rows can be NA even where mean measurements exist.
- `incomplete_coverage`: whether fewer patients contribute that gene than are eligible for the group. NA for groups without support.

The per-study relative matrices contain the union of groups, but the relative heatmap displays only the six shared groups. Joint scaling always uses those six groups from each study (12 profile columns). Separate A/B scaling, imputation and new cell labeling are not performed. Existing inputs and original analysis-result fields are unchanged.
