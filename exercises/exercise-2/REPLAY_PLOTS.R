# BASE-R figure replay from executed saved results. This does NOT refit embeddings.
# Useful for a classroom demonstration before installing scater.
source('scripts/plot_results.R')
result <- readRDS('expected_results/exercise2_results.rds')
dir.create('replay/tables',recursive=TRUE,showWarnings=FALSE)
plot_exercise2(result,out='replay')
message('Saved-result plots are in replay/figures; no new analysis was fitted.')
