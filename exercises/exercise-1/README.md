# Exercise 1 - Single-cell RNA-seq QC and normalization

**Materials:** Single-cell and spatial transcriptomics courses and training  
**Dataset A:** GSE147082, ovarian cancer omental metastatic samples  
**Starting population:** 9,885 deposited cells from six patient samples  
**Student software:** base R only; no additional package installation  
**Deliverables:** R figures, QC decisions, normalized matrices, and a defined handoff to Exercise 2

The instructor's HTML reference report is deliberately **not included**. This folder contains the student-facing R code, source count files, frozen teaching metadata, and expected results. It runs offline after extraction. No source data are downloaded or rewritten by the standard workflow.

## Learning objectives

This exercise follows the three purposes on slide 9 of Chen Wang's *Single cell/spatial level analysis* lecture:

1. **Check per-cell library size.** Inspect observed UMI totals, detected genes, and mitochondrial percentages; connect each quantity to entries in a gene-by-cell count matrix.
2. **Determine how many cells pass QC.** Apply an explicit sample-specific rule, show flagged cells alongside retained cells, distinguish exclusion from review, and inspect the consequences of alternative policies.
3. **Compare cells before and after normalization.** Separate library-size scaling from a logarithmic transformation; inspect the same 500 tumor-like and 500 non-tumor-like cells in matched heatmaps.

PCA, t-SNE/UMAP, batch correction, and new cell typing are **not student tasks in Exercise 1**. The hierarchical heatmaps are a limited normalization illustration requested for this exercise. Previously prepared cell-type proxies are supplied as annotations; their derivation is documented separately for instructors.

## 1. Start here

Extract the ZIP. In R or RStudio, set the working directory to the extracted `Exercise_1_course` folder. Check that `data/`, `input/`, and `run_all.R` are visible. There are no machine-specific absolute paths in the student workflow.

### First inspect one sample

Open `START_HERE.R` and run it line by line. Its essential operations are:

```r
source("qc_cells.R")
x <- read_cell_counts("data/raw/GSM4416534_PT-3232.csv.gz", "PT-3232")
q <- cell_metrics(x, "PT-3232")
f <- flag_cells(q)
table(f$cells$exclude_primary)
kept <- filter_cell_matrix(x, f$cells, policy = "primary")
normalized <- log_cpm(kept)
```

For this sample, the supplied rule gives 1,038 retained and 64 excluded cells. `START_HERE.R` also plots flagged cells beside passing cells, with the mitochondrial cutoff shown.

### Reproduce the complete exercise

```r
source("run_all.R")
```

Alternatively, run `Rscript run_all.R` from a terminal in this folder. This recomputes QC from all six original count matrices, recreates the accepted heatmaps, exports primary-QC normalized matrices, and runs the checks. Figures are PNG/SVG files, not embedded in an HTML report.

### Run the parts separately

```r
# All-cell QC from original counts.
source("qc_cells.R")
qc <- run_qc_analysis(recompute_metrics = TRUE)

# A faster plot replay from the supplied, frozen QC metric table.
# This does NOT recompute the metrics from the original count files.
qc <- run_qc_analysis(recompute_metrics = FALSE)

# Heatmaps of the fixed 1,000-cell comparison.
source("exercise1_compare.R")
heatmaps <- run_exercise1_comparison()

# Export the primary-QC inputs for the NEXT exercise.
source("scripts/export_normalized.R")
handoff <- export_normalized_samples(qc$cells)
```

The executed environment is recorded under `provenance/`. Student functions use the base R distribution, including `stats`, `graphics`, `grDevices`, `utils`, and `tools`. Dense matrices are processed one patient at a time in the full-cohort export. The optional instructor doublet-refit script is the only route requiring Bioconductor packages; the standard exercise does not run it.

## 2. Data sources and exact starting datasets

### Original study

Olalekan S, Xie B, Back R, Eckart H, Basu A. **Characterizing the tumor microenvironment of metastatic ovarian cancer by single-cell transcriptomics.** *Cell Reports*. 2021;35:109165. DOI: [10.1016/j.celrep.2021.109165](https://doi.org/10.1016/j.celrep.2021.109165).

**Repository:** [NCBI GEO GSE147082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147082).

The six gzipped CSV files in `data/raw/` are the unchanged deposited processed count matrices used in the preceding exercise. Each row is a deposited gene identifier and each column a retained cell barcode. They are **not** FASTQ reads or complete unfiltered droplet matrices. These are patient tissue samples, not cultured cell lines.

| Patient/sample | GEO accession | Deposited gene rows | Deposited cells |
|---|---|---:|---:|
| PT-3232 | GSM4416534 | 19,297 | 1,102 |
| PT-5150 | GSM4416535 | 24,776 | 1,244 |
| PT-6885 | GSM4416536 | 24,063 | 1,071 |
| PT-4806 | GSM4416537 | 26,499 | 1,108 |
| PT-3401 | GSM4416538 | 32,024 | 3,451 |
| PT-2834 | GSM4416539 | 26,221 | 1,909 |
| **Total cells** | | | **9,885** |

`data/metadata/input_manifest.csv` records exact filenames, original download URLs, dimensions, byte sizes, MD5, and SHA-256. The workflow checks the original-file MD5 values. `sample_metadata.csv` and the saved GEO SOFT file retain study-level context. The cohort includes different histologies and prior-treatment statuses; do not describe it as six uniformly untreated HGSOC samples.

### Distinguish the three input layers

| Layer | Files | Meaning |
|---|---|---|
| **Original measurements** | `data/raw/GSM*.csv.gz` | Unchanged deposited count values; all six samples. |
| **Prepared full-cohort teaching metadata** | `data/metadata/`, `qc/input/` | Prior QC measurements, paper-informed reanalysis annotations, and frozen doublet-model outputs. These are not all author-supplied metadata. |
| **Frozen normalization subset** | `input/` | Plain integer matrix, 16,041 shared genes x 1,000 cells; exactly 500 tumor-like and 500 non-tumor-like cells; same-order metadata and full-library denominators. Both RDS and gzipped CSV are supplied. |

**Cell identities are exact `sample_id:barcode` keys.** Join by these keys, not by row position or short plotting labels. Original gene names are preserved: mitochondrial names include `MT.CO1`, so the mitochondrial pattern is `^MT[.-]`, not just `^MT-`.

### Important annotation disclaimer

The original barcode-level cluster memberships and per-cell types were **not recovered**. The labels in this package are **new, paper-informed, marker-supported teaching inferences**. The original paper supplies biological context, not these barcode assignments.

- `original_cluster_id` and `original_cell_type` remain missing; `original_assignment_recovered` is `FALSE`.
- `reanalysis_cluster_id` uses new IDs R01-R20, not the paper's original cluster numbering.
- `inferred_cell_type`, `comparison_group`, `label_origin`, `label_method`, and `label_reason` document the teaching interpretation.
- `Tumor-like` and `Non-tumor-like` are expression-based proxies, not independently verified malignant/benign status. `Unknown` cells are not automatically non-tumor.
- Labels were prepared from normalized expression, so agreement with them is **not an independent test** that normalization improves cell-type accuracy.

The exact 1,000 cells are frozen from the prior accepted comparison, selected with seed 6600 proportionally across patient-by-inferred-type strata within each group. They are not reselected to make the plots look better.

## 3. QC: exclude, review, and retain

Calculate total UMI counts, detected genes, and mitochondrial percentage using **all deposited genes within each original sample**. Different samples have different feature sets; calculating QC after reducing to shared genes or a marker panel changes the denominator.

The primary policy is sample-specific:

- Low UMI: `log10(total_umi)` below its median minus three MADs.
- Few detected genes: `log10(detected_genes)` below its median minus three MADs.
- High mitochondrial fraction: mitochondrial percentage above its median plus three MADs.

R's `mad()` uses its default consistency factor. These are transparent teaching rules, not universal thresholds or experimental confirmation of cell death. High UMI **and** high detected-gene counts, an exploratory eight-gene stress score, and predicted doublets are separate review flags.

| Rule / branch | Expected result with frozen inputs |
|---|---:|
| Low-UMI exclusions | 0 |
| Low-detected-gene exclusions | 0 |
| High-mitochondrial exclusions | 379 |
| **Primary-QC retained cells** | **9,506** |
| High-complexity review flag | 129 |
| Stress-high review flag | 0 |
| Frozen model-predicted doublets | 1,233 |
| **Retained after primary QC plus optional predicted-doublet removal** | **8,292** |

Flags overlap: 19 predicted doublets also have a primary exclusion. Do not add overlapping counts. No cells were simulated and no thresholds were tuned to force examples of absent failures.

The doublet scores were previously computed with `scDblFinder` and are reused, not refitted by base R. The primary model used an explicitly broad rate setting; results under assumed 2% and 8% rates are also provided. They are model predictions, not confirmed doublets or calibrated probabilities. The eight-gene stress score is exploratory; stress-associated expression can be biological.

The accepted 1,000-cell subset passes primary QC, but **139** of its cells carry a model doublet flag. The heatmaps do not silently remove or replace them. Applying the optional additional policy to this subset leaves 861 cells, not a new balanced 500 + 500 comparison.

**Not supported by these inputs:** genuine empty-droplet calling, direct ambient-profile measurement from empty droplets, or validation of doublets. No ambient-RNA-corrected matrix is claimed here.

## 4. Normalization and the matched heatmaps

For cell `c`, let `L[c]` be its UMI total across **all originally deposited genes**, including genes outside the shared subset.

```r
CPM <- sweep(counts, 2, full_library_umi / 1e6, "/")
logCPM <- log2(CPM + 1)
```

The all-cell handoff uses `log2(CPM + 1)`. For the primary before/after heatmap, a median-depth reference also makes the numerical color scale comparable:

```r
before <- log2(counts + 1)  # Log compression, without library-size scaling.
scaled <- sweep(counts, 2, full_library_umi / 2651, "/")
after <- log2(scaled + 1)
```

The 2,651-UMI reference is the median across all 9,506 primary-QC-passed cells, established before selecting the 1,000-cell subset. The display includes raw UMI counts, log-UMI, median-depth log-counts, strict log-CPM, and an after-view in the exact before-order. Trees use Euclidean distance and Ward.D2 on expression, not on annotation labels. Rows use the same fixed marker-panel order. No row-wise z-scoring is applied.

The panel has five cancer genes plus 15 lineage/context genes. Nineteen are available in the shared input; **CD79A is unavailable and omitted, not replaced by zeros**. Normalization preserves observed zeros and does not recover transcripts that were not detected.

Equal CPM totals are a mathematical consequence of scaling, not evidence that biological structure improved. The exercise therefore also shows depth-associated structure and matched heatmaps. Descriptive neighbor/label agreement is not independent accuracy, because the labels were inferred from normalized expression. Library depth can have both technical and biological contributions.

## 5. Outputs and Exercise 2 handoff

Running `run_all.R` generates:

| Output | Use |
|---|---|
| `qc/output/figures/` | Seven QC figures, including flagged cells, shared-axis before/after filtering, and policy comparisons. |
| `qc/output/tables/cell_decisions.csv` | All 9,885 cells with measurements, exclusion/review reasons, frozen inferred types, and explicit policies. |
| `qc/output/tables/keep_primary_cell_ids.txt` | The 9,506-cell primary selection. |
| `qc/output/tables/keep_plus_doublets_cell_ids.txt` | The separate 8,292-cell optional selection. |
| `output/figures/` | Five accepted normalization heatmaps, PNG and SVG. |
| `output/tables/` | Exact plotted values, cell orders, and descriptive diagnostics. |
| `output/logcpm_1000_shared_genes.rds` | Strict log-CPM of the selected 1,000 cells and 16,041 shared genes. |
| `output/normalized/*_logcpm.rds` | Six plain R matrices, all sample-specific gene rows, 9,506 primary-QC cells in total. |
| `output/tables/exercise2_input_manifest.csv` | Exact matrix filenames, dimensions, normalization definition, policy, and checksums. |
| `output/tables/exercise2_cell_metadata.csv` | Matching retained-cell metadata for the full primary-QC handoff. |
| `output/shared_gene_ids.txt` | The 16,041 common genes, for a later explicitly defined merge. |

The matrices in `output/normalized/` are the starting inputs for **Exercise 2**, not the older scran-normalized objects from earlier reports. They are generated on demand rather than duplicated in the course ZIP. Never substitute column sums of the shared-gene matrix for the original full-library denominators.

```r
manifest <- read.csv("output/tables/exercise2_input_manifest.csv")
first_sample <- readRDS(manifest$file[1])
metadata <- read.csv("output/tables/exercise2_cell_metadata.csv")
stopifnot(identical(colnames(first_sample),
  metadata$cell_id[metadata$sample_id == manifest$sample_id[1]]))
```

The `expected_results/` folder contains selected tables and figures from the accepted analysis for comparison. It is not substituted for computation. The tests in `tests/` check IDs, formulas, flags, count preservation, selections, and handoff dimensions.

## 6. Course repository layout and publication

The folder can be placed at `exercises/exercise-1/` in a course repository; run the scripts from that folder. The included `.gitignore` excludes generated outputs, R session files, and ZIPs while retaining the source count files, frozen inputs, code, and expected results. The `.gitattributes` file keeps R/text files as text and compressed data as binary.

The standard workflow is deliberately separate from `instructor/`, which contains the earlier label-preparation algorithm and an optional Bioconductor doublet-refit wrapper. Neither is needed to complete this exercise. Read `instructor/README.md` before executing either, particularly because regenerating labels can change frozen metadata.

See `DATA_DICTIONARY.md` for key fields, `NOTICE.md` for source/attribution boundaries, and `provenance/package_changes.md` for what changed during packaging. The HTML reference, its JavaScript/CSS, and report-rendering helpers are excluded.

## References and provenance

- **Primary data and study:** Olalekan et al. (2021), DOI above; [GEO GSE147082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147082). Exact file URLs and hashes are in `data/metadata/input_manifest.csv`.
- **Course objectives:** Chen Wang, *Single cell/spatial level analysis*, scRNA-Spatial lecture supplied for this exercise, dated December 8, 2026; slides 6-9, especially the three purposes on slide 9. The lecture PDF is not redistributed in this package.
- **Workflow reading:** Luecken MD, Theis FJ. *Current best practices in single-cell RNA-seq analysis: a tutorial*. Molecular Systems Biology (2019), 15:e8746. [DOI: 10.15252/msb.20188746](https://doi.org/10.15252/msb.20188746). The tutorial is context; the simplified code and thresholds here are explicitly defined teaching choices, not a reproduction of its full pipeline.
- **Optional doublet method:** [scDblFinder Bioconductor documentation](https://bioconductor.org/packages/scDblFinder/). The frozen run's exact versions are recorded in `qc/input/session_doublets.txt`.

This package preserves the previous accepted measurements and labels. Packaging did not newly recover author annotations, rerun scDblFinder, or establish independent malignant status.
