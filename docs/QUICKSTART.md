# Student quick start

Download and extract the repository, or download an individual exercise bundle from the built course site. Keep each exercise folder intact. Paths below start at the repository root.

## Browser lessons

Open the HTML directly, or run the local preview:

```bash
python scripts/build_site.py
python -m http.server 8000 --bind 127.0.0.1 --directory _site
```

Visit http://127.0.0.1:8000. The scaling lesson works offline. The procedure lesson needs WebGL 2, and the Klein bottle needs WebGL. External reference links need internet access. No npm install or JavaScript build is required.

## R exercises

Use R or RStudio. Set the working directory to the exercise folder before sourcing a script. For example, from the repository root:

```r
setwd("exercises/exercise-1")
source("START_HERE.R")
```

If using RStudio's menus, choose **Session → Set Working Directory → Choose Directory**, and select the exercise folder. Check `file.exists("START_HERE.R")` returns `TRUE`.

| Exercise | Folder | Walkthrough | Complete workflow | Requirements |
|---|---|---|---|---|
| 1 | `exercises/exercise-1` | `source("START_HERE.R")` | `source("run_all.R")` | Base R |
| 2 | `exercises/exercise-2` | `source("START_HERE.R")` | `source("run_all.R")` | R + scater + BiocNeighbors |
| 3 | `exercises/exercise-3` | `source("START_HERE.R")` | `source("run_all.R")` | Base R |

The walkthrough and complete workflow are alternatives. Running both may repeat expensive computation. Exercise 2 installs missing packages with `source("install_dependencies.R")`; do this before class with internet access. Its saved-result replay, `source("REPLAY_PLOTS.R")`, uses base R and does not refit the analyses.

The supplied reference runs used R 4.5.3; use the package-specific recorded environment when numerical reproducibility matters. Newer or different numerical libraries may change embeddings. Dense matrices need available RAM; no universal runtime or memory minimum was established by this integration.

## Optional spatial example

After Exercise 3, [browse the SP1 spatial transcriptomics example](../exercises/optional-spatial/README.md). Download and open its [standalone HTML report](../exercises/optional-spatial/GSE211956_SP1_teaching_report.html) in a browser. No R, Python, or installation is required for this optional exercise.

Compare the same spots across tissue, UMAP, and t-SNE; inspect QC and gene overlays; then browse the paired reference heatmaps. This example uses GSE211956, a separate dataset from the three R exercises.

## What to turn in

Use your instructor's assignment requirements. Suggested discussion prompts:

1. **Exercise 1:** state your exclusion policy, report retained cells, distinguish review flags from exclusions, and explain how library-size scaling differs from a log transform.
2. **Exercise 2:** compare the same cells by patient and teaching type before/after adjustment; explain a tradeoff that patient mixing alone cannot resolve.
3. **Exercise 3:** support or question a proposed label using signatures and individual markers; distinguish matching genes from check-only genes and describe missing evidence.

## Troubleshooting

- **File not found in R:** check `getwd()` and that the full exercise folder was extracted.
- **Missing R package:** use Exercise 2's installer. Exercises 1 and 3 need no extra student packages.
- **Exercise 2 cannot install packages during class:** use `REPLAY_PLOTS.R`, and identify your output as a replay of supplied results.
- **Blank 3D lesson:** use a desktop browser with the required WebGL support. Check the lesson's failure message; external citations are optional for running it.
- **Want to inspect results first:** see `expected_results/` in Exercises 1–2 and `reference/` in Exercise 3.

