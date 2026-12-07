# Optional instructor preparation - not part of the student workflow

The student workflow consumes the fixed labels and doublet scores as supplied metadata. It does not refit them.

## Rebuild paper-informed teaching labels

`prepare_metadata.R` contains the prior base-R preparation: 1,000 variable log-CPM genes, 30 PCs, Ward.D2 clustering with a fixed 20-cluster cut, analyst marker panels, and per-cell support/conflict rules. It writes NEW R01-R20 clusters, not original author memberships, and samples 500 cells per inferred group with seed 6600.

Run only in a **separate working copy**: it overwrites prepared metadata and the selected subset. Changing environment or rules can alter those inputs. It requires the six original count files, and can be more memory-intensive than the student exercise.

```r
source("instructor/prepare_metadata.R")
prepare_metadata()
```

This optional preparation was not rerun during course packaging. Its source and previous session record are retained for transparency. Students do not need to study or execute PCA/clustering/typing in Exercise 1.

## Optional doublet refit

`refit_doublets.R` is the runnable wrapper using the original per-sample count files and requiring Matrix, SingleCellExperiment, scDblFinder, and BiocParallel. Install packages in a separate Bioconductor environment as appropriate; the original session is in `qc/input/session_doublets.txt`.

```r
source("instructor/refit_doublets.R")
refit_doublets()
```

It writes to `qc/refitted_doublets/` and does **not** silently replace `qc/input/doublet_cell_audit.csv`. A refit is not part of `run_all.R`. The wrapper was syntax-checked, not executed during course packaging. New results require review and an explicit metadata update before adoption.

`archive/03_doublets_original.R` preserves the original executed script as an audit artifact. It refers to its earlier project's helpers and prepared SCE objects and is **not** a standalone entry point in this course directory. Use the wrapper above for a refit from the files supplied here.

## Interpretation boundary

These samples are Drop-seq, and the finest available capture proxy in the exercise is the original sample file. Do not treat a borrowed platform default as an experimentally established doublet rate. Broad and alternate assumed-rate predictions are hypotheses. The original author barcode annotations and independent malignant status remain unavailable.
