# Exercise 1 data dictionary

## Identity and source columns

| Field | Definition |
|---|---|
| `cell_id` | Globally unique `sample_id:barcode`, preserving the deposited barcode. |
| `sample_id` | Original patient/sample identifier, e.g. PT-3232. |
| `accession` / `gsm` | Original GEO sample accession in the relevant manifest. |
| `total_umi` | UMI sum across all deposited genes in that original sample. |
| `full_library_umi` | The same full-library total, explicitly carried with the 1,000-cell matrix as its normalization denominator. |
| `detected_genes` | Number of deposited genes with count greater than zero. |
| `mito_umi`, `mito_pct` | Mitochondrial UMI sum and its percent of total UMIs, using `^MT[.-]`. |
| `deposited_gene_rows` | Number of feature rows in the original sample matrix. |

## QC decisions

| Field | Definition |
|---|---|
| `low_umi`, `low_genes`, `high_mito` | Sample-specific primary exclusion flags. |
| `exclude_primary` | Logical OR of the three primary flags. TRUE means excluded under this policy, not confirmed nonviability. |
| `pass_qc` | Earlier frozen equivalent of `!exclude_primary` in the inherited metadata. |
| `high_umi`, `high_genes` | Separate upper-tail diagnostics. |
| `review_high_complexity` | TRUE only when both high-UMI and high-gene flags are TRUE. Not a confirmed doublet. |
| `stress_score` | Mean log2(CPM + 1) across FOS, JUN, JUNB, ATF3, DUSP1, HSPA1A, HSPA1B, IER2. |
| `review_stress` | Stress score above its within-sample three-MAD upper bound, with at least three panel genes detected. Review only. |
| `top_gene`, `top_gene_pct` | Most abundant deposited gene and fraction of all UMIs assigned to it. Not an ambient-RNA diagnosis. |
| `doublet_score`, `predicted_doublet` | Frozen scDblFinder score and call from the prior broad-rate setting. Neither is ground truth. |
| `doublet_assumed_2pct`, `doublet_assumed_8pct` | Prior calls under alternate assumed rates. |
| `doublet_origin` | Explicit description of the inherited model output; not a base-R refit. |
| `exclude_plus_doublets` | Optional OR of primary exclusion and predicted doublet. |
| `review_only` | Primary-QC retained cell with a high-complexity, stress, or model-doublet review flag. |
| `action`, `exclusion_reason`, `review_reason` | Human-readable decision and supporting flag names. |
| `in_heatmap_1000` | Membership of the fixed normalization subset. |

## Teaching labels and selected subset

`original_cluster_id` and `original_cell_type` are missing. `original_assignment_recovered` is FALSE. Missing original annotation must not be interpreted as a negative marker or non-tumor status.

`reanalysis_cluster_id`, `inferred_cluster_program`, and `inferred_cell_type` are new reanalysis fields. `comparison_group` is Tumor-like, Non-tumor-like, or Unknown; only the first two enter the frozen 500 + 500 subset. `label_origin`, `label_method`, `label_reason`, and `malignancy_validation` state the scope of the inference. These fields are defined in greater detail in `data/metadata/metadata_dictionary.csv`.

The 1,000-cell matrix columns and `input/cell_metadata_1000.csv` rows have exactly the same cell IDs and order. The RDS and CSV contain the same integer counts. Rows are 16,041 common deposited gene IDs. An unavailable gene in this common set is not an observed zero. The two normalization denominators/reference values are:

- `full_library_umi`: cell-specific original total over all deposited genes.
- `input/normalization_reference.csv`: 2,651 UMIs, the cohort-wide primary-QC median used only for the median-depth comparison; strict CPM uses 1,000,000.

## Missingness and overlap

Blank original annotation fields remain unknown. Unknown inferred types are not automatically converted to Non-tumor-like. QC flags can overlap; report unions for exclusions, not the sum of flag counts. Do not interpret a zero count as proven biological absence.
