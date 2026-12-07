# Exercise 2: normalized cells -> PCA / t-SNE / UMAP -> sample adjustment.
# Run from the Exercise_2_course directory. Core objects are ordinary R matrices.
# Base R handles data, feature selection, PCA, adjustment and graphics.
# scater supplies the t-SNE / UMAP interfaces; their engines are Rtsne / uwot.

read_inputs <- function(root = '.') {
  manifest <- read.csv(file.path(root, 'data/metadata/input_manifest.csv'),
                       stringsAsFactors = FALSE)
  meta <- read.csv(gzfile(file.path(root, 'data/metadata/cell_metadata.csv.gz')),
                   stringsAsFactors = FALSE)
  genes <- readLines(file.path(root, 'data/metadata/shared_gene_ids.txt'))
  stopifnot(nrow(meta) == 9506L, !anyDuplicated(meta$cell_id),
            !any(meta$exclude_primary), length(genes) == 16041L)
  paths <- file.path(root, manifest$file)
  if (!all(file.exists(paths))) stop('A normalized input file is missing.')
  stopifnot(identical(unname(tools::md5sum(paths)), manifest$md5))
  list(manifest = manifest, meta = meta, genes = genes, paths = paths)
}

# Equal weight for each patient's within-sample log-CPM variance.
# This simple ranking is NOT a fitted biological-variance model.
choose_genes <- function(input, n = 1000L) {
  v <- matrix(NA_real_, length(input$genes), length(input$paths),
              dimnames = list(input$genes, input$manifest$sample_id))
  for (i in seq_along(input$paths)) {
    x <- readRDS(input$paths[i])
    stopifnot(all(input$genes %in% rownames(x)),
      identical(colnames(x), input$meta$cell_id[
        input$meta$sample_id == input$manifest$sample_id[i]]))
    y <- x[input$genes, , drop = FALSE]
    # E[Y^2] - E[Y]^2, adjusted to the sample variance.
    v[, i] <- pmax(0, (rowMeans(y^2) - rowMeans(y)^2) * ncol(y)/(ncol(y)-1))
    rm(x, y); invisible(gc(FALSE))
  }
  avg <- rowMeans(v)
  ranked <- order(-avg, names(avg))  # Alphabetical tie-break is deterministic.
  selected <- ranked[avg[ranked] > 0][seq_len(n)]
  stopifnot(!anyNA(selected))
  list(genes = rownames(v)[selected],
       statistics = data.frame(gene = rownames(v), mean_within_sample_variance = avg,
         selected = seq_len(nrow(v)) %in% selected, v, check.names = FALSE))
}

# Read only requested rows into the merged matrix; never fill missing genes with 0.
merge_gene_rows <- function(input, genes) {
  pieces <- vector('list', length(input$paths))
  for (i in seq_along(input$paths)) {
    x <- readRDS(input$paths[i])
    stopifnot(all(genes %in% rownames(x)))
    pieces[[i]] <- x[genes, , drop = FALSE]
    rm(x); invisible(gc(FALSE))
  }
  merged <- do.call(cbind, pieces)
  stopifnot(identical(colnames(merged), input$meta$cell_id),
            all(is.finite(merged)), all(merged >= 0))
  merged
}

# Cell rows, gene columns: transpose the gene-by-cell matrix before prcomp().
# Center genes but do not force every gene to unit variance.
fit_pca <- function(log_expression, n_pcs = 30L) {
  stopifnot(n_pcs < min(dim(log_expression)))
  fit <- stats::prcomp(t(log_expression), center = TRUE, scale. = FALSE,
                       rank. = n_pcs)
  total_variance <- sum(fit$sdev^2)
  list(scores = fit$x, loadings = fit$rotation, center = fit$center,
       variance_fraction = fit$sdev[seq_len(n_pcs)]^2 / total_variance,
       total_variance = total_variance)
}

# An inspectable linear adjustment: subtract each sample's gene mean,
# then add the equally weighted mean of the six sample means.
# Patient is a batch PROXY here. No cell-type labels enter this operation.
# This is not Seurat, Harmony or MNN, and it can remove genuine biology.
adjust_sample_means <- function(log_expression, sample_id) {
  stopifnot(ncol(log_expression) == length(sample_id), !anyNA(sample_id))
  indices <- split(seq_along(sample_id), sample_id)
  sample_means <- vapply(indices, function(j) rowMeans(log_expression[, j, drop=FALSE]),
                         numeric(nrow(log_expression)))
  reference <- rowMeans(sample_means)
  adjusted <- log_expression
  for (s in names(indices)) {
    j <- indices[[s]]
    offset <- sample_means[, s] - reference
    adjusted[, j] <- sweep(log_expression[, j, drop=FALSE], 1, offset, '-')
  }
  # Negative adjusted values are allowed; do NOT truncate them to zero.
  list(expression = adjusted, sample_means = sample_means, reference = reference)
}

fit_tsne <- function(pcs, perplexity = 30, seed = 6602L) {
  if (!requireNamespace('scater', quietly = TRUE))
    stop('Install scater using install_dependencies.R before fitting t-SNE.')
  stopifnot(nrow(pcs) > 3 * perplexity + 1)
  set.seed(seed)
  z <- scater::calculateTSNE(pcs, transposed = TRUE, pca = FALSE,
       perplexity = perplexity, theta = 0.5, max_iter = 1000, num_threads = 1)
  rownames(z) <- rownames(pcs)
  z
}

fit_umap <- function(pcs, neighbors = 30L, min_dist = 0.3, seed = 6602L) {
  if (!requireNamespace('scater', quietly = TRUE))
    stop('Install scater using install_dependencies.R before fitting UMAP.')
  set.seed(seed)
  z <- scater::calculateUMAP(pcs, transposed = TRUE, n_neighbors = neighbors,
       min_dist = min_dist, metric = 'euclidean', n_epochs = 500,
       n_threads = 1, n_sgd_threads = 1, verbose = FALSE)
  rownames(z) <- rownames(pcs)
  z
}

# QC flags and labels are carried forward, never used for fitting embeddings.
# k-nearest neighbors are computed in 30-D PCA, NOT in a 2-D UMAP/t-SNE plot.
check_neighborhoods <- function(pcs, meta, k = 15L) {
  stopifnot(identical(rownames(pcs), meta$cell_id))
  nn <- BiocNeighbors::findKNN(pcs, k = k,
             BNPARAM = BiocNeighbors::KmknnParam())$index
  n <- nrow(pcs)
  patient <- matrix(meta$sample_id[nn], nrow = n)
  type <- matrix(meta$inferred_cell_type[nn], nrow = n)
  known <- !is.na(meta$inferred_cell_type) & meta$inferred_cell_type != 'Unresolved'
  neighbor_known <- !is.na(type) & type != 'Unresolved'
  same <- type == meta$inferred_cell_type
  agreement <- rowSums(same & neighbor_known) / rowSums(neighbor_known)
  agreement[!known | rowSums(neighbor_known) == 0] <- NA_real_
  centered <- sweep(pcs, 2, colMeans(pcs), '-')
  ss_between <- sum(vapply(split(seq_len(n),meta$sample_id), function(j)
                       length(j) * sum(colMeans(centered[j,,drop=FALSE])^2), numeric(1)))
  per_cell <- data.frame(cell_id = meta$cell_id,
     other_patient_fraction = rowMeans(patient != meta$sample_id),
     same_inferred_type_fraction = agreement,
     known_neighbor_count = rowSums(neighbor_known))
  list(indices = nn, per_cell = per_cell,
       summary = data.frame(other_patient_fraction = mean(per_cell$other_patient_fraction),
         same_inferred_type_fraction = mean(agreement, na.rm=TRUE),
         evaluated_known_cells = sum(is.finite(agreement)),
         centroid_variance_fraction = ss_between / sum(centered^2)))
}

# Main workflow. Report generation is separate from numerical analysis.
run_exercise2 <- function(out = 'output', run_sensitivity = TRUE) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  dir.create(file.path(out,'tables'), showWarnings=FALSE)
  dir.create(file.path(out,'data'), showWarnings=FALSE)
  input <- read_inputs()
  message('Select 1,000 genes using within-patient variance.')
  selected <- choose_genes(input, 1000L)
  write.csv(selected$statistics, file.path(out,'tables/gene_selection.csv'),row.names=FALSE)
  writeLines(selected$genes, file.path(out,'tables/embedding_genes.txt'))
  x <- merge_gene_rows(input, selected$genes)
  message('Fit PCA before and after linear sample adjustment.')
  correction <- adjust_sample_means(x, input$meta$sample_id)
  pca <- list(before = fit_pca(x), after = fit_pca(correction$expression))
  reduced <- list()
  for (stage in names(pca)) {
    message('Fit t-SNE and UMAP: ',stage)
    reduced[[stage]] <- list(PCA = pca[[stage]]$scores,
       TSNE = fit_tsne(pca[[stage]]$scores), UMAP = fit_umap(pca[[stage]]$scores))
  }
  message('Calculate local-neighborhood diagnostics.')
  diagnostic <- lapply(pca, function(p) check_neighborhoods(p$scores,input$meta))
  metrics <- do.call(rbind,lapply(names(diagnostic), function(nm)
       cbind(representation=nm, diagnostic[[nm]]$summary)))
  common <- vapply(seq_len(ncol(x)),function(i)
     length(intersect(diagnostic$before$indices[i,],diagnostic$after$indices[i,]))/15,
     numeric(1))
  metrics$neighbor_retention_vs_before <- c(1,mean(common))
  write.csv(metrics,file.path(out,'tables/diagnostics.csv'),row.names=FALSE)
  write.csv(data.frame(component=seq_len(30),
    before=pca$before$variance_fraction,after=pca$after$variance_fraction),
    file.path(out,'tables/pca_variance.csv'),row.names=FALSE)
  for (stage in names(reduced)) {
    write.csv(diagnostic[[stage]]$per_cell,
       file.path(out,'tables',paste0('neighbors_',stage,'.csv')),row.names=FALSE)
    for (method in names(reduced[[stage]])) {
      z <- reduced[[stage]][[method]]
      write.csv(data.frame(cell_id=rownames(z),z),file.path(out,'tables',
        paste0(tolower(method),'_',stage,'.csv')),row.names=FALSE)
    }
  }
  ids <- readLines('data/metadata/heatmap1000_cell_ids.txt')
  idx <- match(ids,input$meta$cell_id)
  stopifnot(length(idx)==1000L,!anyNA(idx))
  trees <- lapply(pca,function(p) hclust(dist(p$scores[idx,,drop=FALSE]),method='ward.D2'))
  for (stage in names(trees)) write.csv(data.frame(position=1:1000,
      cell_id=ids[trees[[stage]]$order]), file.path(out,'tables',
      paste0('heatmap_order_',stage,'.csv')),row.names=FALSE)
  panel <- read.csv('data/metadata/teaching_gene_panel.csv', stringsAsFactors=FALSE)
  symbol_col <- intersect(c('gene','gene_symbol','symbol','Gene'),names(panel))[1]
  panel_genes <- panel[[symbol_col]]
  # Resolve ONLY an exact deposited symbol or the punctuation change already in Exercise 1.
  deposited <- vapply(panel_genes,function(g) {
    candidates <- c(g,gsub('-','.',g,fixed=TRUE))
    found <- candidates[candidates %in% input$genes]
    if(length(found)) found[1] else NA_character_
  }, character(1))
  present <- !is.na(deposited)
  panel_x <- merge_gene_rows(input,unname(deposited[present]))
  panel_adj <- adjust_sample_means(panel_x,input$meta$sample_id)$expression
  heatmaps <- list(before=panel_x[,idx,drop=FALSE],after=panel_adj[,idx,drop=FALSE],
                    gene_symbols=panel_genes[present],metadata=input$meta[idx,,drop=FALSE],
                    trees=trees)
  write.csv(data.frame(gene=panel_genes,deposited_gene=deposited,present=present),
            file.path(out,'tables/heatmap_gene_availability.csv'),row.names=FALSE,na='')
  sensitivity <- NULL
  if (isTRUE(run_sensitivity)) {
    message('Parameter sensitivity: same frozen 1,000 cells, baseline PCA coordinates.')
    small_pc <- pca$before$scores[idx,,drop=FALSE]
    sensitivity <- list(TSNE_p15=fit_tsne(small_pc,perplexity=15),
        TSNE_p50=fit_tsne(small_pc,perplexity=50),
        UMAP_n10=fit_umap(small_pc,neighbors=10),
        UMAP_n50=fit_umap(small_pc,neighbors=50))
  }
  result <- list(metadata=input$meta,genes=selected$genes,pca=pca,
      reduced=reduced,metrics=metrics,neighbor_diagnostics=diagnostic,
      heatmaps=heatmaps,sensitivity=sensitivity,settings=list(n_features=1000L,
      n_pcs=30L,seed=6602L,perplexity=30,neighbors=30L,min_dist=0.3,
      adjustment='Unsupervised linear sample-mean adjustment; sample_id is a batch proxy',
      normalization='Frozen Exercise 1 log2(CPM + 1); no renormalization'))
  saveRDS(result,file.path(out,'data/exercise2_results.rds'),compress='gzip')
  # Only selected-gene adjusted expression: it is not a replacement raw-count assay.
  saveRDS(list(genes=selected$genes,cell_id=input$meta$cell_id,
    normalized=x,adjusted=correction$expression),
    file.path(out,'data/embedding_gene_expression.rds'),compress='gzip')
  write.csv(input$meta,file.path(out,'tables/cell_metadata.csv'),row.names=FALSE,na='')
  write.csv(cbind(gene=selected$genes,correction$sample_means),
    file.path(out,'tables/sample_gene_means.csv'),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
  source('scripts/plot_results.R')
  plot_exercise2(result,out)
  source('scripts/export_exercise3.R')
  export_exercise3(result,input,out)
  message('Exercise 2 complete: ',nrow(input$meta),' cells. No new cell typing was performed.')
  invisible(result)
}
