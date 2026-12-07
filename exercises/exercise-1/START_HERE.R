# EXERCISE 1: QC TO NORMALIZATION
# Set the working directory to the extracted Exercise_1_course folder.
# Start with one sample and inspect each operation.
source('qc_cells.R')
x <- read_cell_counts('data/raw/GSM4416534_PT-3232.csv.gz','PT-3232')
q <- cell_metrics(x,'PT-3232')
f <- flag_cells(q)
head(f$cells[,c('cell_id','total_umi','detected_genes','mito_pct','exclusion_reason')])
table(f$cells$exclude_primary)  # FALSE = 1038, TRUE = 64 with the frozen policy.

# Plot flagged cells beside passing cells; do not erase them from the QC display.
plot(f$cells$total_umi, f$cells$mito_pct, log='x', pch=16,
     xlab='Total UMIs', ylab='Mitochondrial percentage')
points(f$cells$total_umi[f$cells$exclude_primary],
       f$cells$mito_pct[f$cells$exclude_primary], pch=17, col='red')
abline(h=f$thresholds$max_mito,lty=2)

kept <- filter_cell_matrix(x,f$cells,policy='primary')
normalized <- log_cpm(kept)
stopifnot(identical(normalized==0,kept==0))  # No imputation.

# After examining this example, reproduce all six samples and accepted heatmaps:
# source('run_all.R')
#
# Heatmaps only, from the frozen 500 + 500 teaching subset:
# source('exercise1_compare.R')
# heatmaps <- run_exercise1_comparison()
