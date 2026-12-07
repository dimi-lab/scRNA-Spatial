# Generate the new A/B comparisons without rerunning the automatic matcher.
# Run from the Exercise_3_course working directory. Base R only.
source('R/heatmaps.R')
result_file <- 'output/data/exercise3_results.rds'
if (!file.exists(result_file)) {
  # The bundled, executed result is an explicit shortcut for this display-only update.
  # source('run_all.R') instead to recompute every result from the original inputs.
  result_file <- 'reference/exercise3_results.rds'
  message('Reading the bundled reference signatures; no cell-level analysis is rerun.')
}
result <- readRDS(result_file)
heatmaps <- write_signature_heatmaps(result$A_signature,result$B_signature)
message('Side-by-side heatmaps and their exact values are in output/figures and output/tables.')
