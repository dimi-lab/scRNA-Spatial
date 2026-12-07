# Course workflow: outputs are figures/tables, not HTML. Frozen inputs are never rewritten.
build_qc <- function(recompute_metrics=TRUE) {
  dir.create('qc/output/figures',recursive=TRUE,showWarnings=FALSE)
  dir.create('qc/output/tables',recursive=TRUE,showWarnings=FALSE)
  mf <- read.csv('data/metadata/input_manifest.csv',stringsAsFactors=FALSE)
  old <- read.csv('data/metadata/cell_metadata_updated.csv',stringsAsFactors=FALSE)
  if (recompute_metrics) {
    all <- limits <- list()
    for (i in seq_len(nrow(mf))) {
      id <- mf$sample_id[i]; file <- file.path('data/raw',mf$filename[i])
      stopifnot(unname(tools::md5sum(file))==mf$md5[i])
      message('QC from all original genes: ',id)
      x <- read_cell_counts(file,id)
      z <- flag_cells(cell_metrics(x,id))
      rm(x); gc(FALSE)
      all[[i]] <- z$cells; limits[[i]] <- z$thresholds
    }
    q <- do.call(rbind,all); lim <- do.call(rbind,limits)
  } else {
    q <- read.csv('qc/input/recomputed_cell_metrics.csv',stringsAsFactors=FALSE)
    lim <- read.csv('qc/input/recomputed_thresholds.csv',stringsAsFactors=FALSE)
  }
  # Frozen model output from the previous executed QC exercise, not a new fit.
  d <- read.csv('qc/input/doublet_cell_audit.csv',stringsAsFactors=FALSE)
  ii <- match(q$cell_id,d$cell_id)
  jj <- match(q$cell_id,old$cell_id)
  stopifnot(nrow(q)==9885, !anyDuplicated(q$cell_id), !anyNA(ii), !anyNA(jj),
    all(q$total_umi==old$total_umi[jj]), all(q$detected_genes==old$detected_genes[jj]),
    max(abs(q$mito_pct-old$mito_pct[jj]))<1e-9,
    identical(q$exclude_primary,!old$pass_qc[jj]))
  q$cell_index <- seq_len(nrow(q))
  q$doublet_score <- d$score[ii]
  q$predicted_doublet <- d$doublet[ii]
  q$doublet_assumed_2pct <- d$doublet_2pct[ii]
  q$doublet_assumed_8pct <- d$doublet_8pct[ii]
  q$doublet_settings_disagree <- d$settings_disagree[ii]
  q$doublet_origin <- 'Frozen prior scDblFinder 1.24.10 output; unknown-rate setting; not refit in the base-R workflow'
  q$inferred_cell_type <- old$inferred_cell_type[jj]
  q$comparison_group <- old$comparison_group[jj]
  q$label_origin <- old$label_origin[jj]
  q$original_cluster_id <- old$original_cluster_id[jj]
  q$original_cell_type <- old$original_cell_type[jj]
  q$exclude_plus_doublets <- q$exclude_primary | q$predicted_doublet
  q$review_only <- !q$exclude_primary & (q$review_high_complexity | q$review_stress | q$predicted_doublet)
  q$action <- ifelse(q$exclude_primary,'Exclude under primary QC',
                    ifelse(q$review_only,'Retain; review flag','Retain'))
  q$review_reason <- apply(q[,c('review_high_complexity','review_stress','predicted_doublet')],1,
    function(a) paste(c('High UMI AND high gene count','High exploratory stress score','Model-predicted doublet')[a],collapse='; '))
  q$review_reason[q$review_reason==''] <- 'No added review flag'
  selected <- read.csv('input/cell_metadata_1000.csv',stringsAsFactors=FALSE)
  q$in_heatmap_1000 <- q$cell_id %in% selected$cell_id
  stopifnot(sum(q$in_heatmap_1000)==1000, !any(q$exclude_primary & q$in_heatmap_1000))
  out <- 'qc/output/tables'
  write.csv(q,file.path(out,'cell_decisions.csv'),row.names=FALSE,na='')
  write.csv(q[q$exclude_primary,],file.path(out,'cells_excluded_primary.csv'),row.names=FALSE,na='')
  write.csv(q[q$review_only,],file.path(out,'retained_cells_for_review.csv'),row.names=FALSE,na='')
  write.csv(q[,c('cell_id','sample_id','exclude_primary','exclude_plus_doublets','exclusion_reason','review_reason')],
            file.path(out,'filter_decisions.csv'),row.names=FALSE,na='')
  writeLines(q$cell_id[!q$exclude_primary],file.path(out,'keep_primary_cell_ids.txt'))
  writeLines(q$cell_id[!q$exclude_plus_doublets],file.path(out,'keep_plus_doublets_cell_ids.txt'))
  write.csv(lim,file.path(out,'sample_thresholds.csv'),row.names=FALSE)
  measures <- c('low_umi','low_genes','high_mito','review_high_complexity','review_stress','predicted_doublet')
  counts <- data.frame(flag=measures,
    role=c(rep('Exclude under primary policy',3),rep('Review; no automatic primary exclusion',3)),
    cells=vapply(q[,measures],sum,numeric(1)),
    already_excluded=vapply(q[,measures],function(v)sum(v&q$exclude_primary),numeric(1)),
    otherwise_retained=vapply(q[,measures],function(v)sum(v&!q$exclude_primary),numeric(1)),row.names=NULL)
  write.csv(counts,file.path(out,'flag_counts.csv'),row.names=FALSE)
  retention <- do.call(rbind,lapply(mf$sample_id,function(s) {
    a <- q[q$sample_id==s,]
    data.frame(sample_id=s,input=nrow(a),excluded=sum(a$exclude_primary),
      retained=sum(!a$exclude_primary),review_among_retained=sum(a$review_only),
      retained_plus_doublets=sum(!a$exclude_plus_doublets))
  }))
  write.csv(retention,file.path(out,'sample_retention.csv'),row.names=FALSE)
  overlap <- crossprod(as.matrix(q[,measures]));
  write.csv(overlap,file.path(out,'flag_overlap.csv'))
  # Audit tables: show cells chosen by metric, not by the prettiness of plots.
  candidate_idx <- unique(c(order(-q$mito_pct)[1:3],order(q$total_umi)[1:3],
    order(-q$total_umi)[1:3],order(-q$doublet_score)[1:3],order(-q$stress_score)[1:3]))
  write.csv(q[candidate_idx,],file.path(out,'inspect_example_cells.csv'),row.names=FALSE,na='')
  writeLines(capture.output(sessionInfo()),'qc/output/sessionInfo.txt')
  source('qc/scripts/plots.R',local=TRUE); make_qc_plots(q,lim,counts,retention,overlap)
  message('Primary policy: ',sum(q$exclude_primary),' excluded; ',sum(!q$exclude_primary),' retained.')
  message('Optional doublet-exclusion branch: ',sum(!q$exclude_plus_doublets),' retained.')
  print(counts)
  invisible(list(cells=q,thresholds=lim,counts=counts,retention=retention))
}
