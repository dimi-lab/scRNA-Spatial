# Exercise 3: short teaching steps. Run from this folder in R/RStudio.
source('exercise3.R')
x <- read_exercise3()

# 1. Produce patient-balanced signatures from normalized expression.
A <- make_signatures(x$A$expression, x$A$metadata$teaching_group,
                     x$A$metadata$sample_id)
B <- make_signatures(x$B$expression, x$B$metadata$teaching_group,
                     x$B$metadata$patient_id, x$B$metadata$sample)
round(A$mean[c('EPCAM','CD3D','LYZ','COL1A1'), ], 2)
round(100*A$detection[c('EPCAM','CD3D','LYZ','COL1A1'), ], 1)

# Compare the same genes and groups in side-by-side A/B heatmaps.
source('R/heatmaps.R')
h <- prepare_signature_heatmaps(A, B)
plot_signature_heatmaps(h, view='mean')       # Shared log-CPM color scale
plot_signature_heatmaps(h, view='detection')  # Shared 0-100% detection scale
plot_signature_heatmaps(h, view='relative')   # One joint gene-standardization
# plot_signature_heatmaps(h, view='relative', cluster_genes=TRUE)
# Gray cells are unavailable groups/measurements, not biological absence.

# Optional automatic starting hypothesis using B's deposited annotations.
# Similarities are not probabilities. Unknown and ambiguous cells stay visible.
proposed <- match_reference(x$A$expression, B$mean, x$panel)
table(proposed$calls$automatic_label)
head(proposed$calls)

# 2. Fact-check a gene on the FROZEN post-adjustment t-SNE coordinates.
# Color comes from ORIGINAL log-CPM, not corrected gene values.
source('R/plots.R')
plot_gene(x$A$coordinates$after$TSNE, x$A$expression['EPCAM', ],
          title='EPCAM: original log-CPM on adjusted t-SNE', axes=c('t-SNE 1','t-SNE 2'))
# Compare CD3D, LYZ, COL1A1, CD74, PAX8, and the availability of CD79A.

# Compare signatures using genes withheld from the automatic match.
comparison <- compare_signatures(A$mean[, colnames(A$mean)!='Unresolved'],
                                 B$mean, x$panel$gene[x$panel$role=='check_only'])
round(comparison$correlation, 2)

# 3. Inspect an expression gradient within the inherited fibroblast-like group.
gradient <- check_gradient(x$A$expression, x$A$metadata)
gradient$by_patient
# ACTA2/TAGLN define the score; MYL9 is a separate corroborating gene.
# Patient and library-depth associations can challenge an interpretation.
# This is not a trajectory, time direction, or proof of a subtype transition.

# Reproduce every figure/table: source('run_all.R')
