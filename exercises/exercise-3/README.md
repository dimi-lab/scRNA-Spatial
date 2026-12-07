# Exercise 3 - Cell typing, signatures, and marker fact-checking

**Version:** 1.1 - side-by-side signature heatmaps

**Materials:** Single-cell and spatial transcriptomics courses and training  
**Primary handoff:** Dataset A (GSE147082), the same 9,506 retained cells and normalized matrices from Exercise 2  
**Comparison/reference:** Dataset B (GSE165897), an 87-gene extract for all 51,786 deposited cells, with source-provided annotations  
**Student software:** base R only; no package installation or internet access is required  
**Instructor reference:** standalone HTML, distributed separately from this course ZIP

## Purposes

Slide 24 of the supplied *Single cell/spatial level analysis* lecture defines three purposes:

1. Produce cell-type signatures in Study A and Study B and compare them.
2. Fact-check key cell-type genes in t-SNE plots.
3. Check gradients.

This exercise follows that organization. It also includes an optional, transparent automatic starting hypothesis: match A cells to profiles defined by B's deposited cell annotations, then inspect supporting and competing markers. The automatic rule and marker panels are **teaching implementations**, not methods specified by the lecture and not a recreation of either original study's classifier.

The previous exercise's sample-adjusted coordinates organize A's cells. **Original normalized expression supplies the gene-level evidence.** Adjusted expression values are not used to decide whether a transcript was detected.

## Quick start

Extract the ZIP and set the R/RStudio working directory to `Exercise_3_course`.

```r
source("START_HERE.R")  # Short, inspectable operations and example plots
```

Or reproduce all results:

```r
source("run_all.R")
```

The complete route writes figures, tables, an analysis result object, and validation results under `output/`. It does not download data, refit embeddings, change QC decisions, or regenerate the instructor HTML.

To regenerate the separate HTML after running the analysis:

```r
source("instructor/build_report.R")
build_report(out = "exercise3.html")
```

`exercise3.R` contains the principal analysis functions; `R/plots.R` contains the original plotting helpers; `R/heatmaps.R` adds the paired A/B heatmaps. The core functions are `read_exercise3()`, `make_signatures()`, `match_reference()`, `compare_signatures()`, `plot_gene()`, and `check_gradient()`. `START_HERE.R` exposes the operations without requiring the report builder.

The executed environment is R 4.5.3. All new preparation, analysis, plotting, and HTML-generation operations are base R. A's frozen coordinates were generated in Exercise 2 using base-R PCA and Bioconductor `scater` for t-SNE/UMAP, as documented there. **They are not base-R reimplementations of t-SNE/UMAP and are not refitted in this exercise.**

## 1. Clearly defined inputs

### Study A: continue the exact Exercise 2 handoff

**Study:** Olalekan et al. (2021), *Characterizing the tumor microenvironment of metastatic ovarian cancer by single-cell transcriptomics*, Cell Reports 35:109165. DOI: [10.1016/j.celrep.2021.109165](https://doi.org/10.1016/j.celrep.2021.109165).  
**Repository:** [GEO GSE147082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147082).

The six original sample matrices contain 9,885 deposited cells. Exercise 1's primary QC policy retained 9,506. This exercise uses those exact 9,506 cells and **does not apply the optional doublet exclusion**. The inherited predicted-doublet flags remain available for inspection.

| Input | Definition |
|---|---|
| `data/A/normalized/PT-*_logcpm.rds` | Six unchanged, full sample-specific normalized matrices from Exercise 2. They preserve original gene lists and use `log2(CPM + 1)`. |
| `data/A/cell_metadata.csv.gz` | Frozen Exercise 2 metadata: barcodes, patients, QC values, inferred labels, label provenance, and prior reanalysis clusters. |
| `data/A/coordinates.rds` | Exact before/after PCA (30 components), t-SNE, and UMAP coordinates from the executed Exercise 2 result. |
| `data/metadata/marker_panel.csv` | Explicit 87-gene teaching panel, with matching/check/context roles. |

The normalization denominator is each cell's full library over **all deposited genes within that sample**, not the displayed marker panel or shared genes. The six matrices are copied byte-for-byte; there is no renormalization of A.

For a gene requested with a standard symbol, `resolve_gene()` tries an exact match, then the documented R punctuation conversion (`HLA-DRA` to `HLA.DRA`). It does not guess aliases. Missing rows remain `NA`. For example, CD79A is measured in five A samples but absent from PT-2834's deposited gene list. It was absent from the all-six shared-gene intersection in Exercise 2; that does not mean it is absent in all six sample matrices.

### Study B: independently deposited expression and cell labels

**Study:** Zhang et al. (2022), *Longitudinal single-cell RNA-seq analysis reveals stress-promoted chemoresistance in metastatic ovarian cancer*, Science Advances 8:eabm1831. DOI: [10.1126/sciadv.abm1831](https://doi.org/10.1126/sciadv.abm1831).  
**Repository:** [GEO GSE165897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165897).

The processed cohort comprises 51,786 cells from 22 samples and 11 patients. B is a reference/comparison here, **not a treatment-effect analysis**. Both sampling phases contribute to the descriptive signatures. Anatomical location, treatment phase, patient and original subtype metadata remain as deposited; they are not reconciled against other records.

| Input | Definition |
|---|---|
| `data/B/GSE165897_cellInfo_HGSOC.tsv.gz` | Unchanged GEO metadata file, including `cell`, `sample`, `patient_id`, `treatment_phase`, `anatomical_location`, `cell_type`, `cell_subtype`, and supplied QC measures. |
| `data/B/marker_counts.rds` | Exact 87-gene count extract for **all** deposited cells, full-library UMI totals, full detected-gene totals, all 32,847 source gene IDs, source filename and source MD5. No sampling of cells. |

The original full transcriptome file is **not bundled**; its compact extract is sufficient for every student analysis. `instructor/extract_B_panel.R` streams the full source file once in base R, saving panel rows while accumulating totals across all genes. `instructor/rebuild_B_input.R` downloads the pinned source files and executes that extraction. The source URLs and checksums are included in `provenance/source_downloads.csv`.

B's panel is normalized using:

```r
logCPM_B <- log2(sweep(panel_counts, 2, full_library_umi / 1e6, "/") + 1)
```

The denominator is **not** `colSums(panel_counts)`. The recomputed total differs from deposited `nCount_RNA` for 9,581 barcodes, by at most 132 UMIs. The source values and recomputed values are retained separately. We use the actual deposited matrix's total, and do not silently overwrite the source measurement.

Both studies provide already-selected cells. This exercise cannot recover discarded cells or redo empty-droplet calling.

## 2. Labels and provenance: three different objects

### Inherited A labels

`inferred_cell_type` is the **paper-informed reanalysis interpretation accepted in the earlier exercises**. Original author barcode-to-cluster and barcode-to-cell-type assignments were not recovered. Consequently, `original_cluster_id` and `original_cell_type` remain missing, while `reanalysis_cluster_id` identifies the earlier teaching analysis.

Mapping to concise comparison groups:

| Inherited A label | Teaching group |
|---|---|
| Cancer epithelial-like | Epithelial |
| Fibroblast-like | Fibroblast |
| Macrophage/myeloid-like | Myeloid |
| T-cell-like | T |
| Plasma-B-cell-like | Plasma |
| Endothelial-like | Endothelial |
| Unresolved | Unresolved |

The shorter word **Epithelial** intentionally avoids a new malignant-status assertion. None of the new automatic procedures establish cancer status, copy-number changes, mutations, or a tumor-specific lineage.

### B's deposited annotations

The original `cell_type` has three broad categories (EOC, Immune, Stromal). The more informative deposited `cell_subtype` is mapped as follows:

| Deposited B subtype(s) | Teaching group |
|---|---|
| EOC_C1 through EOC_C12 | Epithelial |
| CAF-1, CAF-2, CAF-3 | Fibroblast |
| Macrophages, DC-1, DC-2, pDC | Myeloid |
| T-cells | T |
| B-cells | B |
| Plasma-cells | Plasma |
| Endothelial | Endothelial |
| NK, ILC | NK_ILC |
| Mast-cells | Mast |
| Mesothelial | Mesothelial |

These are deliberate broad-group merges, **not evidence that the merged subtypes are equivalent**. The source columns remain unchanged. B's source annotations are not independent ground truth for A.

### New automatic A proposals

`automatic_label`, `best_reference`, `reference_similarity`, `runner_up`, `margin`, `detected_support`, and `automatic_reason` are **new results**. They never overwrite inherited labels. `automatic_label_origin` explicitly identifies the base-R reference-profile matching rule.

## 3. Objective 1: signatures, comparison, and an automatic starting hypothesis

### A signature uses more than one cell and more than one gene

`make_signatures()` calculates, per gene:

- Mean original normalized expression.
- Fraction of cells with positive original normalized expression (equivalent to detected counts for these non-imputed inputs).

A sample-by-group stratum needs at least five cells. Sample summaries are averaged equally within a patient; patient summaries are then averaged equally within the group. This avoids weighting a patient simply by the number of recovered cells. Missing measurements are omitted, not counted as zeros. The exact number of measured patients is exported for every gene/group.

`Unresolved` is displayed as an unclassified mixture, not declared a cell type. It is excluded from the between-study type-correlation matrix. These means are **not pseudobulk count tests** and produce no differential-expression P values.

### Compare A and B with aligned heatmaps (v1.1)

```r
source("R/heatmaps.R")
h <- prepare_signature_heatmaps(A, B)
plot_signature_heatmaps(h, view = "mean")
plot_signature_heatmaps(h, view = "detection")
plot_signature_heatmaps(h, view = "relative")
# Optional: a single joint gene order for both panels.
plot_signature_heatmaps(h, view = "relative", cluster_genes = TRUE)
```

The new heatmaps use **the same 26 marker genes as the dot plots** and the same previously computed patient-balanced signatures. They do not change cells, normalization, labels, automatic proposals, or embeddings. Each column is a **group signature**, not a single cell. Both A and B are visible at once.

| View | Quantity and comparison rule |
|---|---|
| Mean expression | Patient-balanced mean of original `log2(CPM + 1)`; the same 0-to-maximum color range in both studies. This is a mean of log-transformed values, not the log of a pooled mean. |
| Detection frequency | Patient-balanced fraction of cells with positive measured expression, displayed as 0-100% with identical colors. It is not a pooled percentage across all cells. |
| Relative gene patterns | Six shared, resolved groups, giving 12 profiles across both studies. Each gene is centered and standardized **once across those 12 profiles**, using R's sample standard deviation. No independent within-study scaling is used. The display caps colors at -2/+2; exported values remain unclipped. |
| Optional joint clustering | One Ward (`ward.D2`) tree of Euclidean distances between complete standardized gene profiles supplies a common gene order. Columns stay in the same group order. Unavailable or invariant rows are not zero-filled for clustering. |

The mean and detection views align the union of 11 broad categories. A has no separately assigned B, NK/ILC, Mast, or Mesothelial category in the inherited labels; B has no Unresolved category. These slots stay **NA**, shown as gray hatching. This is missing label coverage, not evidence of biological absence. White is measured zero. A cross marks an unavailable gene measurement within an existing group. Hollow dots mark incomplete patient coverage, for example CD79A in some A groups. Patient counts above the columns are the number of eligible patients for the group; the exported values give gene-specific counts.

The six shared groups in the relative view are Epithelial, T, Plasma, Myeloid, Fibroblast, and Endothelial. Unresolved is omitted because it is a review mixture, not a defined type. If a row has no variability in the joint reference, its standardized values remain NA rather than being silently set to zero.

**Reading exercise:** compare EPCAM/KRT18/KRT19, CD3D/TRAC, and LYZ/LST1 across their expected groups; inspect CD74 across multiple groups; compare COL1A1/DCN with CALB2/UPK3B in the fibroblast/mesothelial context. Switch to detection frequency to see whether mean patterns accompany broad detection or a more restricted distribution. Relative plots remove gene-level average magnitude and emphasize patterns. A weak signal can look prominent after standardization, and specificity must also be checked against groups omitted from the shared-group view; they are not differential-expression tests or a calibrated comparison across technologies. The display panel includes matching genes, so it is not independent annotation validation.

`run_all.R` now creates all four figures and their underlying tables. To add only the heatmaps to an existing installation, run:

```r
source("ADD_HEATMAPS.R")
```

That shortcut reads your executed `output/data/exercise3_results.rds`; if absent, it explicitly reports that it reads the bundled `reference/exercise3_results.rds`. It never silently reruns a classifier. The complete route still recomputes signatures from the unchanged inputs.

The HTML adds mean/detection/relative tabs, shows both studies together in each tab, offers the optional jointly ordered view, and embeds a CSV download of exact values and coverage. Its original plots and gene explorer remain available.

### Compare using check-only genes

`compare_signatures()` computes Spearman correlations between the A and B mean profiles over available `check_only` genes. The executed comparison uses 29 genes. Those genes are withheld from the automatic matcher below, but they are **not independent of all source-study or inherited-label decisions**. The correlation is descriptive correspondence across a chosen marker panel, not accuracy or formal replication.

A deliberately unresolved observation is retained: A's inherited fibroblast-like profile correlates with B's mesothelial profile at approximately 0.74, versus 0.70 with B's CAF-derived fibroblast profile. This motivates inspecting companion markers and patients; it does not justify relabeling every A fibroblast-like cell as mesothelial.

### Automatic reference matching

`match_reference()` implements this transparent teaching rule:

1. Keep prespecified `reference_match` genes available for every A cell and all reference profiles. There are 28 in this run.
2. Reference classes need at least two eligible B patients and at least two available matching-panel genes. Mast has no matching genes available in every A sample, so it is **not eligible for this automatic rule**. That does not establish an absence of mast cells in A.
3. For each A cell, calculate Spearman correlation across matching genes with each B patient-balanced profile.
4. Require a best similarity of at least 0.30, a best-minus-runner-up difference of at least 0.05, and at least two detected matching markers for the proposed group.
5. Use `Unassigned` for low/insufficient evidence and `Ambiguous` for close competing matches. Retain the top two hypotheses and reasons even when abstaining.

These settings are fixed educational choices, not calibrated posterior probabilities or estimated error rates. This is **not SingleR**, does not reproduce its marker selection/fine-tuning/pruning, and is not claimed as an equivalent method. [The OSCA annotation chapter](https://bioconductor.org/books/3.21/OSCA.basic/cell-type-annotation.html) is provided as further reading for full reference-based annotation.

The method is deliberately challenged by sparse data, overlapping programs, different technologies, missing reference states, and uncertain inherited labels. A reference match is a starting hypothesis to inspect, not a reason to force an identity. The report shows the failures and abstentions instead of tuning the rule to maximize concordance with A's inherited labels.

## 4. Objective 2: gene-level and type-level fact-checking

`plot_gene()` places a gene's **original log-CPM value** on frozen coordinates. A plot change cannot make a new transcript measurement. The full source value remains in the data; only the top 2% of positive values are clipped for the color display. Zero means not detected. `NA` means unavailable in the relevant sample and is drawn differently.

Work through EPCAM with keratins/PAX8, CD3D with CD3E/TRAC, LYZ with LST1/TYROBP, and COL1A1 with DCN/LUM and competing mesothelial markers. CD74 is an intentionally non-unique example that spans several inherited groups in the observed data. A single marker can reflect a state, contamination, or mixed profiles as well as lineage. Doublet flags are retained as review information and are not newly used to exclude cells.

TP53/BRCA1/BRCA2/MYC/KRAS are context genes, not typing features. Expression does not establish a mutation or malignant status. Negative results for a lowly expressed gene are not conclusive evidence against a type.

The interactive reference HTML can switch genes, before/after embeddings, patient colors, inherited labels, and automatic proposals while preserving cell identity. Its values are rounded to three decimals for display; R inputs retain full precision. B contributes signatures but **no new B embedding is fitted** in this exercise.

## 5. Objective 3: expression programs and gradients

The prespecified example uses all 1,225 inherited fibroblast-like A cells. The score is the mean of original ACTA2 and TAGLN log-CPM values. It is viewed on the same frozen full-cohort adjusted PCA and t-SNE coordinates; the display is a subset of existing coordinates, not a newly fitted embedding.

MYL9 is inspected as a companion gene **not used in the score**. Within each represented patient, the exercise reports Spearman correlations between the score and MYL9, and between the score and original library depth. Patient distributions are shown separately. These summaries describe coexpression and potential confounding; no P values, pseudotime, directionality, or transition rates are inferred.

Calling the axis a contractile-expression score is an interpretation of the chosen panel. Its definition does not prove differentiation, fibroblast-to-mesothelial conversion, or a chemotherapy mechanism. Inherited-label uncertainty, patient differences, and technical variation remain relevant.

## Outputs

| Location | Contents |
|---|---|
| `output/figures/` | Signature dot plots, four side-by-side A/B heatmaps, check-gene comparison, profile dendrogram, inherited/proposed label maps, marker maps, uncertainty plot, and within-lineage gradient diagnostics. |
| `output/tables/A_cell_metadata.csv.gz` | A's preserved metadata plus broad groups and new proposals. |
| `output/tables/B_cell_metadata.csv.gz` | B's original metadata plus broad mapping and recomputed denominator fields. |
| `output/tables/A_*` and `B_*` | Group, sample, and patient-level signatures, detection fractions, support counts, measured-patient counts. |
| `output/tables/gene_availability.csv` | Requested gene, source identifier, and availability in each sample. |
| `output/tables/heatmap_values_long.csv` | Exact heatmap values, gene-specific coverage, missingness, and eligible-group patient counts. |
| `output/tables/heatmap_[A/B]_[mean/detection/relative/patients].csv` | Aligned 26-gene x 11-group matrices; detection is a percentage. |
| `output/tables/heatmap_joint_scaling.csv` | The joint mean and standard deviation used for each gene. |
| `output/tables/heatmap_joint_gene_order.txt` | Shared hierarchical gene order for the optional view. |
| `output/data/signature_heatmaps.rds` | Plain base-R heatmap data, metadata, shared scales, and optional joint tree. |
| `output/tables/automatic_match_genes.txt` | Exact genes used for automatic matching. |
| `output/tables/comparison_check_genes.txt` | Exact separate genes used for between-study comparison. |
| `output/tables/reference_eligibility.csv` | Reference-panel coverage and excluded classes. |
| `output/tables/gradient_*` | Exact cells, program score, companion gene, depth, and per-patient checks. |
| `output/data/exercise3_results.rds` | Plain base-R list of results, not a Seurat/SCE object. |
| `output/sessionInfo.txt` | Actual environment record. |

There is no required new preprocessing handoff: original A expression and coordinates remain unchanged. Future exercises should not treat automatic proposals as recovered author labels. Optional downstream analysis should preserve label provenance and uncertainty.

## Reproducibility and course repository use

The folder can live at `exercises/exercise-3/`. Keep its internal paths intact. The core inputs are bundled, so Exercises 1 and 2 do not have to be rerun. The largest binary inputs are the six already-accepted A matrices. `provenance/input_checksums.csv` records input hashes; `MANIFEST_SHA256.csv` records the release's files. Original source-download hashes are recorded separately.

`reference/` contains executed results and figures, not a cache silently substituted for computation. `run_all.R` recomputes the signatures, automatic calls, comparisons and gradient analyses from the included inputs. Tests check alignment, missingness, source-label preservation, separation of matching/check genes, and output invariants. The optional instructor source-rebuild scripts are separate from the short student workflow.

The HTML report is not in the course ZIP. The optional HTML source template and builder are included under `instructor/` for editing. The lecture PDF is not redistributed.

## Sources and interpretation notes

The lecture specifies objectives and terminology, not these numeric thresholds, panel memberships or classification decisions. Additional marker context is linked in `data/metadata/sources.csv`. Marker panels are analyst-selected illustrations, not purported unique or exhaustive definitions.

- Olalekan et al. (2021), [study DOI](https://doi.org/10.1016/j.celrep.2021.109165), [GSE147082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147082).
- Zhang et al. (2022), [full article](https://pmc.ncbi.nlm.nih.gov/articles/PMC8865800/), [GSE165897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165897).
- [B count source](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165897/suppl/GSE165897_UMIcounts_HGSOC.tsv.gz) and [unchanged B metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165897/suppl/GSE165897_cellInfo_HGSOC.tsv.gz).
- [Ovarian lineage-marker context](https://pmc.ncbi.nlm.nih.gov/articles/PMC10770164/).
- [Mesothelial/stromal overlap context](https://pmc.ncbi.nlm.nih.gov/articles/PMC8268616/).
- [OSCA reference-based annotation](https://bioconductor.org/books/3.21/OSCA.basic/cell-type-annotation.html), further reading rather than the implemented algorithm.

Publicly deposited datasets retain their original attribution and applicable terms. This package does not assert a new blanket license over third-party data. See `NOTICE.md`.

### Inherited metadata files

Additional files retained in `data/metadata/` (the old inference panels, original-count manifest, paper-interpretation key, shared-gene list, and fixed heatmap IDs) document the earlier exercises. They are **not** the active input manifest or the new matching panel. The active panel is `marker_panel.csv`, source-label harmonization is `broad_group_mapping.csv`, and current input checksums are in `provenance/input_checksums.csv`.
