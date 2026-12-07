# Exercise 2 - Dimension reduction and sample / batch effects

**Course:** BMB 6600, Transcription, Chromatin, and Epigenetics  
**Study:** Dataset A, GSE147082 (Olalekan et al., Cell Reports, 2021)  
**Input:** Exercise 1's six unchanged `log2(CPM + 1)` matrices, 9,506 QC-passed cells  
**Software:** base R for data handling, variance ranking, PCA, adjustment, clustering and plots; Bioconductor `scater` for t-SNE/UMAP and `BiocNeighbors` for neighbor diagnostics  
**Scope:** dimension reduction and before/after sample adjustment. No new QC, normalization, cell typing, differential expression or trajectory analysis.

The instructor's self-contained HTML is supplied **separately**. This repository folder contains the data, metadata, R scripts, Markdown documentation, saved results, and an optional report builder. The main student workflow creates figures and tables, not HTML.

## Learning objectives

The exercise follows slide 20 of the supplied *Single cell/spatial level analysis* lecture:

1. **Produce PCA, t-SNE and UMAP of normalized cells.** Learn why genes are rows of the expression matrix but cells are rows of a PCA input, what PC loadings and explained variance mean, and why t-SNE/UMAP start from 30 PCs rather than from a two-dimensional plot.
2. **Color the same coordinates by patient and cell type.** Recognize patient-associated structure, unequal recovered-cell mixtures, and the difference between a cluster and a biological label.
3. **Compare before and after batch correction.** Hold cells, features, parameters and color keys fixed; examine both patient mixing and the preservation of expression-based teaching labels.

**Adaptation to the source slide:** the lecture asks for original-study cell types. Original barcode-level assignments were not recovered. This exercise therefore carries forward the explicitly accepted, paper-informed reanalysis labels from Exercise 1. They are not silently represented as author-provided types. The lecture illustrates Seurat/Harmony; the executable classroom method here is instead an intentionally simple, transparent linear sample adjustment. It does not reproduce either algorithm.

## 1. Start here

Extract the package and set the R/RStudio working directory to `Exercise_2_course`.

### Fit the complete exercise

```r
# One-time installation, only when packages are not already installed:
source("install_dependencies.R")

# Normal use:
source("run_all.R")
```

Alternatively, run `Rscript run_all.R`. Installation requires internet access; the analysis itself reads local files only. It neither downloads nor overwrites the source data. Run `START_HERE.R` line by line for a shorter teaching walkthrough.

### Inspect the essential operations

```r
source("exercise2.R")
input <- read_exercise2()
features <- select_variable_genes(input, n_genes = 2000)
x <- read_selected_genes(input, features$genes)

pca_before <- run_pca(x)
before <- embed_cells(pca_before$x)

adjusted <- adjust_sample_means(x, input$metadata$sample_id)
pca_after <- run_pca(adjusted)
after <- embed_cells(pca_after$x)
```

The student-facing functions are in `exercise2.R`. Longer plotting and export helpers are separated under `R/`; the functions above are the actual executed operations, not pseudocode.

### Plot the supplied results without installing packages

```r
source("replot_saved.R")
```

This base-R-only route reads the **previously computed coordinates and PCA models** under `expected_results/` and recreates the figures. It does not refit t-SNE, UMAP, PCA, or the adjustment and must not be described as a new analytical run. Its outputs go to `replayed/`, separate from a new fit in `output/`.

## 2. Exact input data and continuity with Exercise 1

The original study is:

Olalekan S, Xie B, Back R, Eckart H, Basu A. *Characterizing the tumor microenvironment of metastatic ovarian cancer by single-cell transcriptomics.* Cell Reports. 2021;35:109165. DOI: https://doi.org/10.1016/j.celrep.2021.109165. GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147082.

These are omental metastatic **patient tissue** samples, not cultured cell lines. The deposited 9,885 cells were already selected by the original processing. Exercise 1's primary sample-specific QC excludes 379 cells and retains the following:

| Sample | GEO sample | Input gene rows | Cells retained |
|---|---|---:|---:|
| PT-3232 | GSM4416534 | 19,297 | 1,038 |
| PT-5150 | GSM4416535 | 24,776 | 1,199 |
| PT-6885 | GSM4416536 | 24,063 | 1,038 |
| PT-4806 | GSM4416537 | 26,499 | 1,084 |
| PT-3401 | GSM4416538 | 32,024 | 3,312 |
| PT-2834 | GSM4416539 | 26,221 | 1,835 |
| **Total** | | | **9,506** |

The cohort has differing histologies and prior-treatment statuses. Sample metadata preserve those source statements. Patient and sample identity are the same grouping here; there are no separate, replicated technical batch labels with which to disentangle patient biology from handling effects.

### Input files

- `data/normalized/PT-*_logcpm.rds`: six plain base-R matrices, genes by cells. Each is a byte-identical copy of the corresponding Exercise 1 handoff output. Normalization is `log2(1 + 1e6 * count / full_original_cell_UMI_total)`.
- `data/metadata/input_manifest.csv`: relative paths, dimensions, normalization definition, QC policy and MD5 checksums. `provenance/exercise1_handoff_manifest.csv` retains the upstream manifest.
- `data/metadata/cell_metadata.csv`: all 9,506 retained cells, QC measurements/review flags, frozen labels and their origin, patient/sample attributes, and `batch_proxy`.
- `data/metadata/shared_gene_ids.txt`: 16,041 genes present in all six original feature sets. Missing genes are **not filled with zero**.
- `data/metadata/heatmap_cells_1000.csv`: the exact accepted 500 tumor-like + 500 non-tumor-like cells from Exercise 1, used only for the optional hierarchical-heatmap illustration. The main embeddings use **all 9,506 cells**, not this enriched subset.
- `data/metadata/original_counts_manifest.csv`: sources/checksums for the six raw-count files in Exercise 1. Raw counts are not duplicated in Exercise 2 and are not replaced by adjusted values.

To import a newly regenerated but matching Exercise 1 handoff, use the optional `instructor/import_exercise1.R` function with an explicit Exercise 1 folder. It checks source hashes and preserves the frozen labels; it does not download or infer data.

All cells use full `sample_id:barcode` keys. Matrix columns and metadata rows are checked by exact IDs and exact order. **Do not recompute CPM after selecting shared or variable genes:** the original full-library denominator has already been used.

### Frozen cell-type metadata

`inferred_cell_type` and `comparison_group` are paper-informed, marker-supported teaching inferences prepared before this exercise. `original_cluster_id` and `original_cell_type` remain missing; `original_assignment_recovered` remains `FALSE`. `reanalysis_cluster_id`, `label_origin`, `label_method` and `label_reason` retain the distinction.

No labels are recomputed here. No label is supplied to feature ranking, PCA, t-SNE, UMAP or sample adjustment. Labels only color plots and support explicitly non-independent interpretation. `Unresolved` is kept visible, not treated as non-tumor. An expression-based tumor-like label is not an independently validated malignant status.

The primary QC population remains unchanged. Optional predicted-doublet flags are retained as review metadata; this exercise does not silently apply the additional doublet-exclusion policy.

## 3. Analytical choices

### Shared and variable genes

Within each sample, calculate each shared gene's variance in the original log-CPM values. Average those variances with **equal weight for each of the six samples**, rank once, and select 2,000 genes. Gene name breaks ties. This reduces preferential selection of genes varying only between patients, but is a simple variance ranking, **not** a mean-variance or technical-noise model. It does not make the selected features batch-free.

Use that exact gene list for both representations. There is no post-correction reselection to improve appearance.

### PCA

Use `stats::prcomp(t(x), center=TRUE, scale.=FALSE, rank.=30)`. Genes are centered, not divided by their standard deviations. The retained coordinates describe the same 2,000 genes for all cells. PCA signs are oriented reproducibly by each component's largest absolute loading; signs are not biological directions.

Both branches undergo a new PCA. A PC axis after adjustment is therefore not necessarily the same axis before adjustment. Explained variance is a fraction of the selected expression matrix's **own** variance in that branch, not total genome-wide variance.

### t-SNE and UMAP

Use `scater::calculateTSNE()` and `scater::calculateUMAP()` on all 30 PCs. These call the established **Rtsne** and **uwot** implementations, respectively; they are not home-written approximations. The direct teaching interface is Bioconductor, while those engines are CRAN dependencies.

Fixed settings are in `config.R`: seed 6600; t-SNE perplexity 30, theta 0.5 and 1,000 iterations; UMAP 30 neighbors, minimum distance 0.3, Euclidean metric and 500 epochs. Single-threaded nonlinear fitting reduces avoidable nondeterminism. Software versions and numerical-library differences can still affect an embedding; there is no promise of bitwise equality across computers.

Independently fitted 2D maps may rotate, reflect or rescale. Do not interpret a point's screen displacement between before/after panels as a cell trajectory, and do not compare inter-island distances as calibrated expression distances.

### Transparent linear sample adjustment

For gene g and cell c in sample s, define:

```text
adjusted[g,c] = logCPM[g,c] - mean(logCPM[g,cells_in_s])
                           + mean(logCPM[g,all_cells])
```

This is a sample-intercept residualization with the global gene mean restored. It removes each sample's gene mean. It neither learns anchors nor corrects cell-type-specific batch effects, and **is not** Seurat, Harmony, MNN or an automatically validated integration method.

Because samples have unequal cell mixtures and genuine patient biology, subtracting their means can remove or distort biological signal. The equalized sample means are a **mathematical consequence**, not evidence that a technical artifact was successfully identified. No cell-type covariate is fitted to force label separation. This is intentionally a sensitivity analysis students can inspect, not a recommended universal preprocessing step for ovarian cancer cohorts.

Adjusted values can be negative. They are not counts, do not preserve measured zeros, and are not used to claim detection, loss of expression, or differential expression. Original normalized assays and counts remain separate.

### Hierarchical heatmaps (optional bridge from Exercise 1)

For the fixed 1,000-cell subset, cluster Euclidean distances between 30-PC scores with `hclust(..., method="ward.D2")`. The displayed 19 available cancer/lineage genes use the **before-adjustment full-cohort gene means and SDs as a common display reference** in both heatmaps. Display clipping at +/-3 does not enter clustering. Patient and inferred-group strips are provided. A third heatmap holds the original column order fixed. CD79A is not available in the shared input and is excluded, not filled with zeros.

## 4. Read the diagnostics correctly

`output/tables/neighborhood_summary.csv` reports 20-neighbor summaries in **30-PC space**, not in UMAP/t-SNE:

- The average fraction of neighbors from another patient. Patient mixing alone is not an accuracy score.
- The proportion of known-label neighbor pairs sharing the same frozen teaching label. Pairs involving `Unresolved` are excluded and the evaluable edge fraction is reported. Because the labels came from expression, this is internal consistency, not independent cell-type validation.
- The fraction of coordinate variance associated with sample means. Near-zero after mean subtraction is guaranteed by the operation and is not a success metric.

Per-cell values, per-sample boxplots and patient-by-type counts accompany the means. A visually cleaner embedding does not outweigh population distortions or unidentifiable biology-versus-batch effects. The report presents the realized results rather than tuning parameters to guarantee an improvement.

## 5. Outputs and the handoff to Exercise 3

| Output | Meaning |
|---|---|
| `output/figures/` | 19 figures: patient/type embeddings, PCA summaries, sample composition, patient-mixing diagnostics, and hierarchical heatmaps. |
| `output/data/coordinates.rds` | Plain list: before/after, each with 30 PC scores and 2D t-SNE/UMAP coordinates; exact cell row names. |
| `output/data/pca_models.rds` | Centers, loadings, scores and standard deviations for the two PCAs. |
| `output/data/sample_adjustment_parameters.rds` | Original sample and global gene means; the adjustment can be inverted. |
| `output/data/adjusted_selected_genes.rds` | Explicitly labeled adjusted log-expression, not an observed or count assay. Generated on demand, not included among compact saved outputs. |
| `output/tables/` | Selected genes, variances, PC loadings, coordinates, diagnostics, parameters and tests. |
| `output/exercise3/exercise3_handoff.rds` | Exact cells, frozen metadata, both representations, feature list and paths/checksums for the unchanged normalized inputs. |
| `output/exercise3/cell_metadata.csv` | Same retained-cell metadata for Exercise 3. |

**Exercise 3 uses original normalized expression for gene-level fact-checking.** Either coordinate representation can organize a plot, but sample-adjusted expression must not replace the measured-expression evidence. The handoff preserves both alternatives instead of declaring correction validated. Raw counts, when needed, come from the unchanged Exercise 1 source files using the supplied manifest.

To use the supplied, already computed handoff without refitting, read `expected_results/exercise3/exercise3_handoff.rds`. Paths in its manifest are relative to this course directory; keep `data/` alongside it.

## 6. Repository and reproducibility notes

This folder can be placed at `exercises/exercise-2/` in the course GitHub repository. It is independent of a machine-specific absolute path. Inputs and expected results are tracked; newly generated `output/` and `replayed/` are ignored. The input normalizations are duplicated here intentionally so Exercise 2 is independently usable; they remain exact Exercise 1 outputs, not a different pipeline.

The tested environment is R 4.5.3 / Bioconductor 3.22, consistent with Exercise 1, not a claim to use the newest release. Exact versions are in `provenance/sessionInfo.txt`. See `DATA_DICTIONARY.md`, `NOTICE.md`, `MANIFEST_SHA256.csv`, and `tests/check_results.R`. Integrity and mathematical tests do not validate the teaching cell labels or identify true technical batches.

The separately supplied HTML can be regenerated after a full run:

```r
source("instructor/build_report.R")
build_report("output", "exercise2_report.html")
```

## Sources

- Lecture: Chen Wang, *Single cell/spatial level analysis*, BMB 6600, supplied lecture dated December 8, 2026, slides 10-20, especially the three purposes on slide 20. The lecture is not redistributed.
- Primary study and GEO: DOI and accession above. Original sample attributes and annotation-provenance details are inherited from the accepted Exercise 1 package.
- Luecken MD, Theis FJ. *Current best practices in single-cell RNA-seq analysis: a tutorial.* Molecular Systems Biology (2019), 15:e8746. https://doi.org/10.15252/msb.20188746.
- R PCA documentation: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/prcomp.html.
- scater documentation: https://bioconductor.org/packages/release/bioc/vignettes/scater/inst/doc/overview.html.
- Bioconductor OSCA, correction assumptions and interpretation: https://bioconductor.org/books/3.22/OSCA.multisample/integrating-datasets.html.
