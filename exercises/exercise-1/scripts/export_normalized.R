# Export the PRIMARY-QC handoff to Exercise 2. All deposited gene rows are retained.
# Run from the course folder after source('qc_cells.R'). This is base R only.
export_normalized_samples <- function(decisions=NULL, out='output') {
  if (is.null(decisions)) {
    decisions <- read.csv('qc/output/tables/cell_decisions.csv', stringsAsFactors=FALSE)
  }
  mf <- read.csv('data/metadata/input_manifest.csv', stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(decisions$cell_id), nrow(decisions)==9885L)
  dir.create(file.path(out,'normalized'),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
  manifest <- list(); retained <- list(); features <- list()
  for (i in seq_len(nrow(mf))) {
    sid <- mf$sample_id[i]
    file <- file.path('data/raw',mf$filename[i])
    stopifnot(unname(tools::md5sum(file))==mf$md5[i])
    message('Export primary-QC log-CPM: ',sid)
    x <- read_cell_counts(file,sid)
    idx <- match(colnames(x),decisions$cell_id)
    stopifnot(!anyNA(idx), all(colSums(x)==decisions$total_umi[idx]))
    keep <- !decisions$exclude_primary[idx]
    x <- x[,keep,drop=FALSE]
    z <- log_cpm(x)
    stopifnot(identical(z==0,x==0), identical(dimnames(z),dimnames(x)), all(is.finite(z)))
    path <- file.path(out,'normalized',paste0(sid,'_logcpm.rds'))
    saveRDS(z,path,compress='gzip')
    manifest[[i]] <- data.frame(sample_id=sid, file=path, genes=nrow(z),cells=ncol(z),
      normalization='log2(CPM + 1)',denominator='All deposited genes in each original sample',
      qc_policy='Primary sample-specific three-MAD policy; predicted doublets not additionally excluded',
      md5=unname(tools::md5sum(path)),stringsAsFactors=FALSE)
    retained[[i]] <- decisions[idx[keep],,drop=FALSE]
    features[[i]] <- rownames(z)
    rm(x,z); invisible(gc(FALSE))
  }
  handoff <- do.call(rbind,manifest)
  meta <- do.call(rbind,retained); rownames(meta) <- NULL
  shared <- Reduce(intersect,features)
  stopifnot(sum(handoff$cells)==9506L, nrow(meta)==9506L, length(shared)==16041L,
            !any(meta$exclude_primary), !anyDuplicated(meta$cell_id))
  write.csv(handoff,file.path(out,'tables/exercise2_input_manifest.csv'),row.names=FALSE)
  write.csv(meta,file.path(out,'tables/exercise2_cell_metadata.csv'),row.names=FALSE,na='')
  writeLines(shared,file.path(out,'shared_gene_ids.txt'))
  message('Exercise 2 handoff: ',nrow(meta),' cells in six plain R matrices.')
  invisible(handoff)
}
