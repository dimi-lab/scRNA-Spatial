# Single-cell and spatial transcriptomics

Materials for courses and training in quantitative analysis of single-cell and spatial transcriptomics.

[Repository](https://github.com/dimi-lab/scRNA-Spatial) · [Lecture slides (PDF)](lectures/quantitative-single-cell-spatial-transcriptomics.pdf) · [Setup instructions](docs/QUICKSTART.md) · [Instructor guide](docs/INSTRUCTOR_GUIDE.md)

| scRNA-seq animation | Manifold explorer |
| :---: | :---: |
| [<img src="assets/figures/scrna-animation-teaser.jpg" width="420" alt="Screenshot of a cell, bead, primers, and enzymes within a droplet">](modules/scrna-animation/README.md) | [<img src="assets/figures/klein-bottle-teaser.jpg" width="420" alt="Screenshot of the Klein bottle surface and walker marker">](modules/klein-bottle/README.md) |
| Tissue, sorting, and molecular capture | A two-dimensional surface shown in three dimensions |

## Materials

1. [Single-cell scaling](modules/scaling/README.md): reported experimental study sizes and model-training corpus sizes, 2009–2026.
2. [scRNA-seq procedure animation](modules/scrna-animation/README.md): tissue, FACS, capture, cell barcodes, UMIs, and the count matrix.
3. [Exercise 1: QC and normalization](exercises/exercise-1/README.md).
4. [Exercise 2: dimension reduction and sample effects](exercises/exercise-2/README.md).
5. [Exercise 3: cell typing and marker checks](exercises/exercise-3/README.md).
6. [Manifold teaser: Klein bottle](modules/klein-bottle/README.md).

The HTML animations run in a browser. GitHub's file viewer shows their source; use the local preview below or GitHub Pages to run them.

## Single-cell scaling

[![Reported experimental study sizes and model-training corpus sizes, 2009–2026](assets/figures/scaling-overview.png)](modules/scaling/figures/single_cell_scaling_2026_overview.png)

Experimental studies and aggregated training corpora have different denominators and are shown separately. The supplied snapshot has an evidence cutoff of December 6, 2026 and includes no fitted growth law. [Sources and methods](modules/scaling/README.md).

## Exercise 1: QC and normalization

Calculate library sizes, detected genes, and mitochondrial percentages for **9,885 cells** from six ovarian cancer omental samples (GSE147082). The supplied primary QC policy retains **9,506 cells**. Compare a fixed 1,000-cell subset before and after normalization.

[![QC before and after primary filtering](assets/figures/exercise-1-qc.png)](exercises/exercise-1/expected_results/qc/figures/04_before_after.png)

[![Normalized marker heatmap with the original cell order retained](assets/figures/exercise-1-normalization.png)](exercises/exercise-1/expected_results/heatmaps/figures/03_after_fixed_order.png)

The heatmap uses median-depth log-counts; the full Exercise 2 handoff uses `log2(CPM + 1)` with full-library denominators. Tumor-like labels are teaching inferences.

**[Instructions and code](exercises/exercise-1/README.md)** · Base R

## Exercise 2: dimension reduction and sample effects

Compare PCA, t-SNE, and UMAP for the same **9,506 cells** before and after linear sample adjustment. Inspect patient-associated structure, library depth, cell mixtures, and parameter sensitivity.

[![PCA before and after sample adjustment, colored by patient](assets/figures/exercise-2-pca.png)](exercises/exercise-2/expected_results/figures/pca_before_patient.png)

Each fit has its own axes. Patient mixing alone does not establish biological accuracy. The exercise uses an explicit linear adjustment, not Seurat or Harmony.

**[Instructions and code](exercises/exercise-2/README.md)** · R with `scater` and `BiocNeighbors`; base-R replay available

## Exercise 3: cell typing and marker checks

Compare Study A's **9,506 cells** with an **87-gene extract of 51,786 cells** from Study B (GSE165897). Build patient-balanced signatures, inspect marker expression, and check gradients.

[![Study A and Study B mean-expression signature heatmaps](assets/figures/exercise-3-signatures.png)](exercises/exercise-3/reference/figures/heatmaps_AB_mean.png)

[![EPCAM expression over the supplied t-SNE coordinates](assets/figures/exercise-3-markers.png)](exercises/exercise-3/reference/figures/gene_EPCAM.png)

Study A's inherited teaching labels, Study B's deposited annotations, and automatic proposals have different provenance. Missing measurements remain explicit.

**[Instructions and code](exercises/exercise-3/README.md)** · Base R

## Run the exercises

Download the repository with **Code → Download ZIP** and extract it, or clone it:

```bash
git clone https://github.com/dimi-lab/scRNA-Spatial.git
cd scRNA-Spatial
```

In R/RStudio, set the working directory to `exercises/exercise-1`, `exercises/exercise-2`, or `exercises/exercise-3`, then run:

```r
source("START_HERE.R")  # Walkthrough
# Or, for the complete workflow:
source("run_all.R")
```

Each exercise includes its own inputs and saved reference results. Exercise 2 requires a one-time `source("install_dependencies.R")` if its packages are missing. To replay its saved plots using base R only, use `source("REPLAY_PLOTS.R")`.

## Preview the browser pages

The preview includes the animations, exercise guides, figures, and standalone exercise downloads. Python 3.10+ is sufficient; no Python packages are needed for the site tools.

```bash
python scripts/build_site.py
python -m http.server 8000 --bind 127.0.0.1 --directory _site
```

Open <http://127.0.0.1:8000>. The 3D animations need WebGL support. [GitHub Pages setup](docs/PUBLISHING.md).

## Data and reproducibility

The three coding exercises use scRNA-seq; the lecture also covers spatial transcriptomics. The procedure animation uses a separate constructed teaching model.

Source code, data, and reference results retain their supplied provenance. The [import manifest](provenance/import-manifest.json), [Git configuration overrides](provenance/repository-overrides.json), and [figure sources](assets/figures/README.md) document the integration. See [validation](docs/VALIDATION.md) for checks performed and [NOTICE.md](NOTICE.md) for attribution and reuse.

```bash
python scripts/check_repository.py
python scripts/build_site.py
python scripts/check_repository.py --site _site
```
