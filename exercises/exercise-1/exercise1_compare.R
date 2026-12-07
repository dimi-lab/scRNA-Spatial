# Exercise 1 add-on. Base R only. Run from this folder:
# source('exercise1_compare.R'); run_exercise1_comparison()
# Labels are NEW paper-informed inferences, NOT recovered original memberships.

# 1. Read exact, barcode-linked inputs; fail rather than silently reorder metadata.
read_inputs <- function(input_dir='input') {
  counts <- readRDS(file.path(input_dir,'counts_1000_shared_genes.rds'))
  metadata <- read.csv(file.path(input_dir,'cell_metadata_1000.csv'),
                       stringsAsFactors=FALSE,check.names=FALSE)
  panel <- read.csv(file.path(input_dir,'teaching_gene_panel.csv'),stringsAsFactors=FALSE)
  reference <- read.csv(file.path(input_dir,'normalization_reference.csv'))$reference_depth[1]
  stopifnot(is.matrix(counts),is.numeric(counts),ncol(counts)==1000L,
    identical(colnames(counts),metadata$cell_id),!anyDuplicated(metadata$cell_id),
    all(table(metadata$comparison_group)==500L),all(metadata$pass_qc),
    !anyNA(counts),all(counts>=0),all(counts==round(counts)),
    all(metadata$full_library_umi>=colSums(counts)),
    all(!metadata$original_assignment_recovered))
  list(counts=counts,metadata=metadata,panel=panel,reference_depth=reference)
}

# 2. Use totals across ALL deposited genes, not sums across this common-gene matrix.
# reference_depth=1e6 gives CPM; using the cohort median gives median-depth counts.
normalize_counts <- function(counts, full_library_umi, reference_depth=1e6) {
  stopifnot(length(full_library_umi)==ncol(counts),
    all(is.finite(full_library_umi)),all(full_library_umi>0),
    length(reference_depth)==1L,is.finite(reference_depth),reference_depth>0)
  sweep(counts,2,full_library_umi/reference_depth,'/')
}

# 3. Clustering uses only expression, NEVER the inferred cell-type annotation.
cluster_cells <- function(expression) {
  stopifnot(is.matrix(expression),ncol(expression)>=2L,all(is.finite(expression)))
  hclust(dist(t(expression)),method='ward.D2')
}

# 4. Descriptive checks, not independent cell-type accuracy or causal estimates.
# Depth association is restricted to pairs sharing BOTH patient and inferred type.
compare_diagnostics <- function(expression, metadata, neighbors=10L) {
  d <- as.matrix(dist(t(expression)))
  depth_diff <- abs(outer(log10(metadata$full_library_umi),
                         log10(metadata$full_library_umi),'-'))
  stratum <- paste(metadata$sample_id,metadata$inferred_cell_type,sep='|')
  ok <- upper.tri(d) & outer(stratum,stratum,'==')
  rho <- suppressWarnings(cor(d[ok],depth_diff[ok],method='spearman'))
  diag(d) <- Inf
  agreement <- vapply(seq_len(nrow(d)),function(i) {
    j <- order(d[i,])[seq_len(neighbors)]
    mean(metadata$comparison_group[j]==metadata$comparison_group[i])
  },numeric(1))
  c(within_patient_type_pairs=sum(ok),distance_depth_spearman=rho,
    same_inferred_group_neighbor_fraction=mean(agreement))
}

# Main classroom workflow: the supplied inferred labels are FROZEN across all views.
run_exercise1_comparison <- function(input_dir='input',out='output') {
  a <- read_inputs(input_dir)
  x <- a$counts; m <- a$metadata
  # Explicitly exclude unavailable genes; never replace unmeasured features by zero.
  panel <- a$panel[a$panel$gene %in% rownames(x),,drop=FALSE]
  shown <- x[panel$gene,,drop=FALSE]
  normalized <- normalize_counts(shown,m$full_library_umi,a$reference_depth)
  cpm <- normalize_counts(shown,m$full_library_umi,1e6)
  expression <- list(raw=shown,before=log2(shown+1),
                     after=log2(normalized+1),logcpm=log2(cpm+1))
  stopifnot(identical(expression$before==0,expression$after==0),
    identical(expression$before==0,expression$logcpm==0))
  trees <- lapply(expression,cluster_cells)
  metrics <- do.call(rbind,lapply(expression,compare_diagnostics,metadata=m))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(out,'figures'),showWarnings=FALSE)
  dir.create(file.path(out,'tables'),showWarnings=FALSE)
  write.csv(metrics,file.path(out,'tables/descriptive_diagnostics.csv'))
  write.csv(panel,file.path(out,'tables/displayed_genes.csv'),row.names=FALSE)
  for(n in names(expression)) write.csv(expression[[n]],file.path(out,'tables',paste0(n,'_panel.csv')))
  write.csv(data.frame(display_order=seq_len(nrow(m)),m),
            file.path(out,'tables/selected_1000_cells.csv'),row.names=FALSE,na='')
  comp <- as.data.frame(table(m$sample_id,m$comparison_group)); names(comp)<-c('patient','inferred_group','cells')
  write.csv(comp,file.path(out,'tables/patient_by_inferred_group.csv'),row.names=FALSE)
  row_order <- seq_len(nrow(shown))
  for(n in names(trees)) write.csv(data.frame(rank=seq_len(nrow(m)),cell_id=m$cell_id[trees[[n]]$order]),
     file.path(out,'tables',paste0(n,'_column_order.csv')),row.names=FALSE)
  saveRDS(list(expression=expression,clustering=trees,metadata=m,
    normalization_reference=a$reference_depth,normalization_denominator='All deposited genes per original sample',
    row_order=row_order,label_origin='New paper-informed inference, NOT original barcode memberships'),
    file.path(out,'comparison_results.rds'),compress='gzip')
  # Preserve strict log-CPM as a separate matrix for the original exercise handoff.
  full_logcpm <- log2(normalize_counts(x,m$full_library_umi,1e6)+1)
  saveRDS(full_logcpm,file.path(out,'logcpm_1000_shared_genes.rds'),compress='gzip')
  source('scripts/heatmap_plots.R',local=TRUE)
  make_heatmap_plots(expression,trees,m,panel,metrics,a$reference_depth,out)
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  message('Created heatmaps and result tables for the same 500 + 500 cells under ',out,'.')
  invisible(list(metadata=m,expression=expression,metrics=metrics,clustering=trees))
}
if(sys.nframe()==0L) run_exercise1_comparison()
