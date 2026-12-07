# Base-R checks. Run from the project root.
source('exercise1_compare.R')
a <- read_inputs(); m <- a$metadata; x <- a$counts
r <- readRDS('output/comparison_results.rds')
all_m <- read.csv('data/metadata/cell_metadata_updated.csv',stringsAsFactors=FALSE)
checks <- c(
  input_1000_cells=ncol(x)==1000L,
  input_16041_genes=nrow(x)==16041L,
  labels_500_each=all(table(m$comparison_group)==500L),
  ids_unique=!anyDuplicated(m$cell_id),
  counts_ids_match=identical(colnames(x),m$cell_id),
  source_ids_missing=all(is.na(m$original_cluster_id)|m$original_cluster_id==''),
  source_types_missing=all(is.na(m$original_cell_type)|m$original_cell_type==''),
  no_false_recovery_claim=all(!m$original_assignment_recovered),
  reanalysis_prefix=all(grepl('^R[0-9]{2}$',m$reanalysis_cluster_id)),
  all_selected_qc_pass=all(m$pass_qc),
  full_metadata_9885=nrow(all_m)==9885L,
  unchanged_qc_pass=sum(all_m$pass_qc)==9506L,
  unchanged_qc_flags=sum(!all_m$pass_qc)==379L,
  unknowns_not_selected=all(m$comparison_group!='Unknown'),
  all_metadata_no_source_claim=all(!all_m$original_assignment_recovered),
  median_reference_prespecified=a$reference_depth==median(all_m$total_umi[all_m$pass_qc]),
  full_library_denominator=all(m$full_library_umi==m$total_umi),
  denominator_not_panel_sum=all(m$full_library_umi>=colSums(x)),
  original_counts_integer=all(x==round(x)),
  output_metadata_matches=identical(m$cell_id,r$metadata$cell_id),
  zero_pattern_unchanged=identical(r$expression$before==0,r$expression$after==0),
  zero_pattern_cpm_unchanged=identical(r$expression$before==0,r$expression$logcpm==0),
  gene_order_unchanged=identical(rownames(r$expression$before),rownames(r$expression$after)),
  cell_order_unchanged=identical(colnames(r$expression$before),colnames(r$expression$after)),
  displayed_19_genes=nrow(r$expression$raw)==19L,
  unavailable_CD79A_not_zero_filled=!'CD79A'%in%rownames(r$expression$raw),
  direct_formula_before=max(abs(r$expression$before-log2(r$expression$raw+1)))==0,
  direct_formula_after=max(abs(r$expression$after-log2(normalize_counts(r$expression$raw,m$full_library_umi,a$reference_depth)+1)))==0,
  direct_formula_cpm=max(abs(r$expression$logcpm-log2(normalize_counts(r$expression$raw,m$full_library_umi,1e6)+1)))==0,
  raw_panel_from_input=identical(r$expression$raw,x[rownames(r$expression$raw),,drop=FALSE]),
  strict_cpm_full_dimensions=identical(dim(readRDS('output/logcpm_1000_shared_genes.rds')),dim(x)),
  cluster_orders_valid=all(vapply(r$clustering,function(h) identical(sort(h$order),seq_len(1000L)),logical(1))),
  fixed_order_exported=identical(read.csv('output/tables/before_column_order.csv')$cell_id,m$cell_id[r$clustering$before$order]),
  figures_exist=all(file.exists(file.path('output/figures',c('01_before.png','02_after.png','03_after_fixed_order.png','04_raw.png','05_logcpm.png')))),
  no_html_generated=!file.exists('output/report.html')
)
source('instructor/prepare_metadata.R')
checks <- c(checks, selection_reproducible=identical(select_500_each(all_m)$cell_id,m$cell_id))
# Prove panel counts are unchanged original measurements, not generated values.
manifest <- read.csv('data/metadata/input_manifest.csv')
if(dir.exists('data/raw') && all(file.exists(file.path('data/raw',manifest$filename)))) {
 for(i in seq_len(nrow(manifest))) {
   file <- file.path('data/raw',manifest$filename[i])
   checks[paste0('original_md5_',manifest$sample_id[i])] <- unname(tools::md5sum(file))==manifest$md5[i]
 }
}
write.csv(data.frame(check=names(checks),passed=unname(checks)),'output/validation_heatmaps.csv',row.names=FALSE)
print(checks)
stopifnot(all(checks))
cat('\n',length(checks),' checks passed.\n',sep='')
