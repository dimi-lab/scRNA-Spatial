# Run from the extracted Exercise_1_course directory:
#   source('run_all.R')
# or from a terminal in that directory: Rscript run_all.R
# Student workflow: base R only; no HTML, internet or package installation needed.
stopifnot(file.exists('data/metadata/input_manifest.csv'))
source('qc_cells.R')
qc <- run_qc_analysis(recompute_metrics=TRUE)
source('exercise1_compare.R')
heatmaps <- run_exercise1_comparison()
source('scripts/export_normalized.R')
handoff <- export_normalized_samples(qc$cells)
source('tests/test_qc.R')
source('tests/test_heatmaps.R')
source('tests/test_handoff.R')
message('Exercise 1 complete: QC figures/tables, 1000-cell heatmaps, and Exercise 2 inputs. No HTML generated.')
