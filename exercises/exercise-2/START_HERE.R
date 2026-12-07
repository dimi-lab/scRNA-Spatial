# Exercise 2: run these lines in RStudio from the Exercise_2_course directory.
# First-time package installation: source('install_dependencies.R')
source('exercise2.R')
source('scripts/plot_results.R')

# 1. Input: six matrices produced by Exercise 1, not raw counts or old scran results.
input <- read_inputs()
input$manifest[, c('sample_id','genes','cells','normalization')]
table(input$meta$inferred_cell_type)  # Frozen teaching labels, NOT author truth.

# 2. Select the same feature set for BOTH representations.
features <- choose_genes(input, n=1000)
x <- merge_gene_rows(input, features$genes)
dim(x)                        # 1000 genes x 9506 retained cells.
identical(colnames(x),input$meta$cell_id)

# 3. PCA of normalized cells. Transpose: cells become observations (rows).
before <- fit_pca(x, n_pcs=30)
head(before$variance_fraction)
pal <- make_palettes(input$meta)
plot_embedding(before$scores,input$meta,'sample_id',pal$patient,
               'Normalized cells: PCA',c('PC 1','PC 2'))
plot_embedding(before$scores,input$meta,'inferred_cell_type',pal$type,
               'Same PCA, inherited teaching labels',c('PC 1','PC 2'))

# 4. t-SNE / UMAP: use the same 30 PCs, not just PC1-PC2.
tsne_before <- fit_tsne(before$scores)
umap_before <- fit_umap(before$scores)
plot_embedding(tsne_before,input$meta,'sample_id',pal$patient,'Before: t-SNE')
plot_embedding(umap_before,input$meta,'inferred_cell_type',pal$type,'Before: UMAP')

# 5. Simple sample-mean adjustment, with NO cell-type labels supplied.
adjustment <- adjust_sample_means(x,input$meta$sample_id)
after <- fit_pca(adjustment$expression,n_pcs=30)
tsne_after <- fit_tsne(after$scores)
umap_after <- fit_umap(after$scores)
plot_embedding(umap_after,input$meta,'sample_id',pal$patient,'After: UMAP')
plot_embedding(umap_after,input$meta,'inferred_cell_type',pal$type,'After: UMAP')

# 6. Check changes in the 30-D neighborhoods, not only the appearance in 2-D.
check_neighborhoods(before$scores,input$meta)$summary
check_neighborhoods(after$scores,input$meta)$summary
# More patient mixing is not automatically better. Patient and biology are confounded.
# The inherited expression-derived labels are not independent validation labels.

# To generate every figure, table, sensitivity example, and Exercise 3 handoff:
# source('run_all.R')
