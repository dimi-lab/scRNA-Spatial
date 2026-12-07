# Test the generated PRIMARY-QC handoff (not the optional doublet-exclusion branch).
manifest <- read.csv('output/tables/exercise2_input_manifest.csv',stringsAsFactors=FALSE)
metadata <- read.csv('output/tables/exercise2_cell_metadata.csv',stringsAsFactors=FALSE)
q <- read.csv('qc/output/tables/cell_decisions.csv',stringsAsFactors=FALSE)
checks <- c(six_matrices=nrow(manifest)==6L,
            retained_9506=sum(manifest$cells)==9506L && nrow(metadata)==9506L,
            unique_ids=!anyDuplicated(metadata$cell_id),
            correct_cell_order=identical(metadata$cell_id,q$cell_id[!q$exclude_primary]),
            no_extra_doublet_exclusion=sum(metadata$predicted_doublet)==1214L)
for(i in seq_len(nrow(manifest))) {
  x <- readRDS(manifest$file[i]); m <- metadata[metadata$sample_id==manifest$sample_id[i],,drop=FALSE]
  checks[paste0('dimensions_',manifest$sample_id[i])] <- identical(dim(x),as.integer(c(manifest$genes[i],manifest$cells[i])))
  checks[paste0('cell_ids_',manifest$sample_id[i])] <- identical(colnames(x),m$cell_id)
  checks[paste0('finite_nonnegative_',manifest$sample_id[i])] <- all(is.finite(x)) && all(x>=0)
  # Summing the BACK-TRANSFORMED full-gene CPM gives 1e6, not summing log values.
  checks[paste0('backtransform_total_',manifest$sample_id[i])] <- max(abs(colSums(2^x-1)-1e6))<1e-6
  checks[paste0('md5_',manifest$sample_id[i])] <- unname(tools::md5sum(manifest$file[i]))==manifest$md5[i]
  rm(x);invisible(gc(FALSE))
}
write.csv(data.frame(check=names(checks),passed=unname(checks)),
          'output/validation_handoff.csv',row.names=FALSE)
stopifnot(all(checks));message(length(checks),' handoff checks passed.')
