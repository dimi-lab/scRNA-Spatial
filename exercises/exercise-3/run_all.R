# Run from Exercise_3_course. No package installation is required.
source('exercise3.R')
exercise3 <- run_exercise3()
source('tests/check_results.R')
check_results(exercise3$input,exercise3$result)
source('R/heatmaps.R')
source('tests/check_heatmaps.R')
check_heatmaps(exercise3$result$A_signature,exercise3$result$B_signature,
               readRDS('output/data/signature_heatmaps.rds'))
