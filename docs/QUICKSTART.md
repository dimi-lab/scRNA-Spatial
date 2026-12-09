# Student quick start

Choose **one exercise ZIP** from the table below. Save it, use **Extract All**, and keep the extracted folder intact. You do not need a Git account or to clone the repository.

| Exercise | Download | Extracted folder | Start with |
|---|---|---|---|
| 1: QC and normalization | [Exercise 1 ZIP](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-1.zip) | `Exercise_1_course` | `START_HERE.R` in R/RStudio |
| 2: Dimension reduction and sample effects | [Exercise 2 ZIP](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-2.zip) | `Exercise_2_course` | `START_HERE.R` in R/RStudio |
| 3: Cell typing and marker checks | [Exercise 3 ZIP](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-3.zip) | `Exercise_3_course` | `START_HERE.R` in R/RStudio |
| 4: Spatial example (optional) | [Exercise 4 ZIP](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-4-spatial.zip) | `Exercise_4_spatial` | Double-click `START_HERE.html` |

## Exercises 1 through 3

The ZIPs include prepared data, metadata, R source code, instructions, and saved reference figures/results. Each exercise can be used independently.

1. Download and extract the chosen ZIP.
2. Open R or RStudio. In RStudio, choose **Session → Set Working Directory → Choose Directory** and select the extracted exercise folder. It should contain `START_HERE.R` and `run_all.R`.
3. Open `START_HERE.R` and work through it, or run the walkthrough using the command below.

```r
source("START_HERE.R")
```

For the complete workflow instead, run:

```r
source("run_all.R")
```

Use the walkthrough or the complete workflow as appropriate; executing both may repeat computation.

**Exercises 1 and 3:** base R only. **Exercise 2:** install missing dependencies before class using `source("install_dependencies.R")` with internet access. Its base-R replay, `source("REPLAY_PLOTS.R")`, draws the supplied saved results without refitting PCA, t-SNE, UMAP, or adjustment.

The reference runs used R 4.5.3; exact environments are recorded in the exercise packages. Embeddings can differ across numerical libraries and software versions. If a file is missing, check that you extracted the whole ZIP and that `file.exists("START_HERE.R")` returns `TRUE` in R.

## Exercise 4 optional spatial example

Extract the fourth ZIP and double-click **START_HERE.html**. Follow its link to the standalone SP1 report. No R, Python, Git, or installation is required for browsing.

Compare the same spots across tissue, UMAP, and t-SNE; inspect QC and gene overlays; then browse the paired reference heatmaps. The bundle includes prepared report data and metadata, selected-gene CSV exports, and the HTML/JavaScript source. Those exports cover the report's display panel; the full-transcriptome source matrix and parent R analysis workflow were not supplied. See the bundle README and sample note for details.

## Discussion prompts

- **Exercise 1:** explain your QC policy and how library-size scaling differs from a log transform.
- **Exercise 2:** compare the same cells by patient and teaching type before/after adjustment; explain a tradeoff that patient mixing alone cannot resolve.
- **Exercise 3:** support or question a proposed label using signatures and individual markers; describe missing evidence.
- **Exercise 4:** compare an embedding with tissue context and distinguish a spot's expression from a single-cell identity.

Use your instructor's assignment requirements for submission.

## Browser animations

The [procedure animation guide](../modules/scrna-animation/README.md) and [Klein bottle guide](../modules/klein-bottle/README.md) explain how to open those separate HTML lessons. Their 3D views need WebGL support. Site build and preview instructions for maintainers are in [Publishing](PUBLISHING.md).
