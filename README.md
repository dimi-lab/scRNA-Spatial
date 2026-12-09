# Single-cell and spatial transcriptomics

**Course companion materials for teaching single-cell and spatial transcriptomics analytics.**

[Repository](https://github.com/dimi-lab/scRNA-Spatial) · [Lecture slides and supplementary material (PDF)](lectures/quantitative-single-cell-spatial-transcriptomics.pdf) · [Setup instructions](docs/QUICKSTART.md) · [Instructor guide](docs/INSTRUCTOR_GUIDE.md)

## Download an exercise

**Click one ZIP below, save it, and extract all files. No Git account or cloning is needed.** Each exercise is a standalone download.

| Exercise | Direct ZIP download | What is included |
|---|---|---|
| **1 · QC and normalization** | **[Download Exercise 1 ZIP — 37 MB](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-1.zip)** | Prepared counts and metadata, R source code, instructions, and reference figures/results |
| **2 · Dimension reduction and sample effects** | **[Download Exercise 2 ZIP — 63 MB](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-2.zip)** | Normalized input data and metadata, R source code, instructions, and reference figures/results |
| **3 · Cell typing and marker checks** | **[Download Exercise 3 ZIP — 58 MB](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-3.zip)** | Prepared Study A/B data and metadata, R source code, instructions, and reference figures/results |
| **4 · Spatial example (optional)** | **[Download Exercise 4 ZIP — 10 MB](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-4-spatial.zip)** | SP1 browser report, prepared report data/metadata, HTML/JavaScript source, and a browsing guide |

For **Exercises 1–3**, open the extracted folder in R/RStudio and start with `START_HERE.R`. For **Exercise 4**, double-click `START_HERE.html`; no installation is required.

| scRNA-seq animation | Manifold explorer |
| :---: | :---: |
| [<img src="assets/figures/scrna-animation-teaser.jpg" width="420" alt="Screenshot of a cell, bead, primers, and enzymes within a droplet">](modules/scrna-animation/README.md) | [<img src="assets/figures/klein-bottle-teaser.jpg" width="420" alt="Screenshot of the Klein bottle surface and walker marker">](modules/klein-bottle/README.md) |
| Tissue, sorting, and molecular capture | A two-dimensional surface shown in three dimensions |

## Materials

- [Single-cell scaling](modules/scaling/README.md): reported experimental study sizes and model-training corpus sizes, 2009–2026.
- [scRNA-seq procedure animation](modules/scrna-animation/README.md): tissue, FACS, capture, cell barcodes, UMIs, and the count matrix.
- [Exercise 1: QC and normalization](exercises/exercise-1/README.md).
- [Exercise 2: dimension reduction and sample effects](exercises/exercise-2/README.md).
- [Exercise 3: cell typing and marker checks](exercises/exercise-3/README.md).
- [Exercise 4 (optional): one spatial transcriptomics example](exercises/optional-spatial/README.md).
- [Manifold teaser: Klein bottle](modules/klein-bottle/README.md).

The animation guides explain how to open the browser lessons. The 3D animations require WebGL support.

## Single-cell scaling

[![Reported experimental study sizes and model-training corpus sizes, 2009–2026](assets/figures/scaling-overview.png)](modules/scaling/figures/single_cell_scaling_2026_overview.png)

Experimental studies and aggregated training corpora have different denominators and are shown separately. The supplied snapshot has an evidence cutoff of December 6, 2026 and includes no fitted growth law. [Sources and methods](modules/scaling/README.md).

## Exercise 1: QC and normalization

**[Download Exercise 1 ZIP — prepared data, metadata, R code, and results (37 MB)](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-1.zip)**

Calculate library sizes, detected genes, and mitochondrial percentages for **9,885 cells** from six ovarian cancer omental samples (GSE147082). The supplied primary QC policy retains **9,506 cells**. Compare a fixed 1,000-cell subset before and after normalization.

[![QC before and after primary filtering](assets/figures/exercise-1-qc.png)](exercises/exercise-1/expected_results/qc/figures/04_before_after.png)

[![Normalized marker heatmap with the original cell order retained](assets/figures/exercise-1-normalization.png)](exercises/exercise-1/expected_results/heatmaps/figures/03_after_fixed_order.png)

The heatmap uses median-depth log-counts; the full Exercise 2 handoff uses `log2(CPM + 1)` with full-library denominators. Tumor-like labels are teaching inferences.

**[Instructions and code](exercises/exercise-1/README.md)** · Base R

## Exercise 2: dimension reduction and sample effects

**[Download Exercise 2 ZIP — prepared data, metadata, R code, and results (63 MB)](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-2.zip)**

Compare PCA, t-SNE, and UMAP for the same **9,506 cells** before and after linear sample adjustment. Inspect patient-associated structure, library depth, cell mixtures, and parameter sensitivity.

[![PCA before and after sample adjustment, colored by patient](assets/figures/exercise-2-pca.png)](exercises/exercise-2/expected_results/figures/pca_before_patient.png)

Each fit has its own axes. Patient mixing alone does not establish biological accuracy. The exercise uses an explicit linear adjustment, not Seurat or Harmony.

**[Instructions and code](exercises/exercise-2/README.md)** · R with `scater` and `BiocNeighbors`; base-R replay available

## Exercise 3: cell typing and marker checks

**[Download Exercise 3 ZIP — prepared data, metadata, R code, and results (58 MB)](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-3.zip)**

Compare Study A's **9,506 cells** with an **87-gene extract of 51,786 cells** from Study B (GSE165897). Build patient-balanced signatures, inspect marker expression, and check gradients.

[![Study A and Study B mean-expression signature heatmaps](assets/figures/exercise-3-signatures.png)](exercises/exercise-3/reference/figures/heatmaps_AB_mean.png)

[![EPCAM expression over the supplied t-SNE coordinates](assets/figures/exercise-3-markers.png)](exercises/exercise-3/reference/figures/gene_EPCAM.png)

Study A's inherited teaching labels, Study B's deposited annotations, and automatic proposals have different provenance. Missing measurements remain explicit.

**[Instructions and code](exercises/exercise-3/README.md)** · Base R

## Exercise 4 (optional): one spatial transcriptomics example

**[Download Exercise 4 ZIP — report, prepared view data/metadata, and HTML/JavaScript source (10 MB)](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-4-spatial.zip)**

Browse **SP1**, one 10x Visium ovarian cancer section from **GSE211956**, in the supplied interactive report. Compare tissue overlays, QC, gene expression, UMAP/t-SNE, and single-cell reference heatmaps. The report contains 2,884 retained spots and six expression clusters.

[<img src="assets/figures/spatial-sp1-overview.jpg" width="600" alt="SP1 expression clusters over the supplied H&E tissue image">](exercises/optional-spatial/README.md)

**[Browsing guide](exercises/optional-spatial/README.md)** · **[HTML report](exercises/optional-spatial/GSE211956_SP1_teaching_report.html)** · **[Sample and methods notes](exercises/optional-spatial/SP1_report.md)**

Browsing only: extract the ZIP and open `START_HERE.html` in a browser. No installation is required. The prepared data cover the report's display panel; the full source count matrix and parent R workflow are not part of this browsing example. Spots can contain multiple cells; expression clusters are not validated cell-type assignments.

## Run the R exercises

Download **Exercise 1, 2, or 3** above and use **Extract All** to unpack the complete ZIP. In RStudio, choose **Session → Set Working Directory → Choose Directory** and select the extracted `Exercise_1_course`, `Exercise_2_course`, or `Exercise_3_course` folder. Then run:

```r
source("START_HERE.R")  # Walkthrough
# Or, for the complete workflow:
source("run_all.R")
```

Each exercise includes its own inputs and saved reference results. Exercise 2 requires a one-time `source("install_dependencies.R")` if its packages are missing. To replay its saved plots using base R only, use `source("REPLAY_PLOTS.R")`.
