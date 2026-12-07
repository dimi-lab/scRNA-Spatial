# Packaging changes

Source: the supplied `datasetA_qc_complete.zip`, including the accepted 1,000-cell heatmaps and all-cell QC workflow. Sample-level metadata and the saved GEO SOFT record were retained from the earlier supplied `exercise1_clean_complete.zip`.

## Retained without changing values

- Six original compressed count files, all prepared metadata, the exact 1,000-cell input matrices, normalization reference, gene panels, frozen QC tables, and prior scDblFinder scores.
- Primary QC decisions and formula definitions; the heatmap subset and inferred labels.
- Expected-result tables and PNG figures from the accepted analysis.

## Packaging-only code changes

- Removed all HTML/CSS/JavaScript files and HTML rendering dependencies from the course workflow.
- Renamed the QC entry point to `run_qc_analysis()` to reflect figure/table output.
- Split the original heatmap plotting function from the HTML builder; kept its analytical inputs and plotting specifications.
- Stopped the standard QC run from rewriting frozen input metric CSVs.
- Added a graphics-device fallback when Cairo is unavailable.
- Added `run_all.R`, a line-by-line one-sample starter, and a plain-R primary-QC full-cohort normalization exporter with a manifest for Exercise 2.
- Adapted tests to the non-HTML output contract, and added handoff checks.
- Moved metadata generation and optional doublet refitting into `instructor/`; neither is called by the student runner.
- Added repository documentation, `.gitignore`, and `.gitattributes`.

## Not newly performed

Original author barcode labels were not recovered. No new label preparation, scDblFinder fit, ambient correction, imputation, or batch correction was performed during packaging. The full raw-count student replay and validation are recorded separately in this folder.
