# Exercise 4 optional spatial transcriptomics example

Open **START_HERE.html**, then click **Open the interactive SP1 report**. You can also open `GSE211956_SP1_teaching_report.html` directly in a browser. No R, Python, Git, or software installation is required. External references require internet access; the report itself works offline.

Browse one ovarian cancer spatial section from GSE211956 / GSM6506110, SP1 / P1. Compare tissue, UMAP and t-SNE; inspect QC and selected genes; then browse the paired single-cell reference heatmaps. Spots may contain multiple cells, and expression clusters are not validated cell-type assignments.

## Included files

- The original self-contained HTML report and `SP1_report.md` with study attribution and methods.
- `data/`: three original embedded report-data JSON blocks; the report's 38-gene raw-count and normalized display matrices for 2,940 imported spots as gzipped CSVs; and coordinates for 2,884 retained spots.
- `metadata/`: spot QC/coordinates, sample and reference summaries, and the source report hash.
- `source/`: the report's three embedded JavaScript components and stylesheet, extracted for inspection. The standalone HTML already includes these components and runs without rebuilding.
- `MANIFEST_SHA256.csv`: file sizes and SHA-256 checksums for this bundle.

These are prepared report values, which retain the precision embedded in the supplied report. They are not the full-transcriptome source count matrix. The parent R analysis workflow and separately mentioned analysis data pack were not supplied. No analysis was rerun to create these exports.

Credit Denisenko et al. (2024), Nature Communications 15:2860, DOI: https://doi.org/10.1038/s41467-024-47271-y. See `SP1_report.md` for full attribution and interpretation limits.
