# Dataset A: inspect each cell, keep flag reasons, then filter.
# Core functions use base R only. Run from the project directory.
# These are policy flags, not confirmed dead cells, doublets, or contaminants.

read_cell_counts <- function(file, sample_id) {
  h <- read.csv(file, nrows=0, check.names=FALSE)
  x <- as.matrix(read.csv(file, row.names=1, check.names=FALSE,
       colClasses=c('character', rep('integer', ncol(h)-1L))))
  stopifnot(nrow(x)>0, ncol(x)>0, !anyNA(x), all(x>=0),
            !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  colnames(x) <- paste(sample_id, colnames(x), sep=':')
  x
}

cell_metrics <- function(x, sample_id) {
  mt <- grepl('^MT[.-]', rownames(x)) # MT.CO1 in these deposited files.
  stopifnot(any(mt))
  total <- colSums(x)
  if (any(total<=0)) stop('Zero-total libraries need explicit cell-calling review.')
  stress_genes <- c('FOS','JUN','JUNB','ATF3','DUSP1','HSPA1A','HSPA1B','IER2')
  if (!all(stress_genes %in% rownames(x))) stop('Inspect stress-panel coverage.')
  st <- x[stress_genes,,drop=FALSE]
  stress <- colMeans(log2(sweep(st,2,total/1e6,'/')+1))
  top <- apply(x,2,which.max)
  data.frame(cell_id=colnames(x), sample_id=sample_id,
    total_umi=total, detected_genes=colSums(x>0),
    mito_umi=colSums(x[mt,,drop=FALSE]),
    mito_pct=100*colSums(x[mt,,drop=FALSE])/total,
    top_gene=rownames(x)[top],
    top_gene_pct=100*x[cbind(top,seq_len(ncol(x)))]/total,
    stress_score=stress, stress_genes_detected=colSums(st>0),
    deposited_gene_rows=nrow(x), row.names=NULL, check.names=FALSE)
}

# Define thresholds within each sample, before combining samples.
# R's mad() includes the conventional consistency multiplier 1.4826.
flag_cells <- function(q, n_mad=3) {
  stopifnot(length(unique(q$sample_id))==1, nrow(q)>=10,
            length(n_mad)==1, is.finite(n_mad), n_mad>0)
  bound <- function(z, side) {
    s <- mad(z)
    if (s==0) return(if(side=='low') -Inf else Inf)
    median(z) + if(side=='low') -n_mad*s else n_mad*s
  }
  t <- c(min_umi=10^bound(log10(q$total_umi),'low'),
         min_genes=10^bound(log10(q$detected_genes),'low'),
         max_mito=bound(q$mito_pct,'high'),
         max_umi=10^bound(log10(q$total_umi),'high'),
         max_genes=10^bound(log10(q$detected_genes),'high'),
         max_stress=bound(q$stress_score,'high'))
  q$low_umi <- q$total_umi < t['min_umi']
  q$low_genes <- q$detected_genes < t['min_genes']
  q$high_mito <- q$mito_pct > t['max_mito']
  q$high_umi <- q$total_umi > t['max_umi']
  q$high_genes <- q$detected_genes > t['max_genes']
  q$review_high_complexity <- q$high_umi & q$high_genes
  q$review_stress <- q$stress_score > t['max_stress'] & q$stress_genes_detected>=3
  q$exclude_primary <- q$low_umi | q$low_genes | q$high_mito
  why <- c('Low UMI','Few detected genes','High mitochondrial percentage')
  q$exclusion_reason <- apply(q[,c('low_umi','low_genes','high_mito')],1,
         function(a) paste(why[a],collapse='; '))
  q$exclusion_reason[!q$exclude_primary] <- 'Passes primary QC'
  list(cells=q, thresholds=data.frame(sample_id=q$sample_id[1],t(t),row.names=NULL))
}

# This does not delete cells from the original matrix on disk.
filter_cell_matrix <- function(x, decisions, policy=c('primary','plus_predicted_doublets')) {
  policy <- match.arg(policy)
  i <- match(colnames(x), decisions$cell_id)
  if (anyNA(i) || anyDuplicated(decisions$cell_id)) stop('Cell ID mismatch.')
  exclude <- decisions$exclude_primary[i]
  if (policy=='plus_predicted_doublets') {
    if (!'predicted_doublet' %in% names(decisions)) stop('Doublet calls missing.')
    exclude <- exclude | decisions$predicted_doublet[i]
  }
  x[,!exclude,drop=FALSE]
}

# All genes in the original sample must contribute to this denominator.
log_cpm <- function(x) {
  lib <- colSums(x)
  stopifnot(all(lib>0))
  log2(sweep(x,2,lib/1e6,'/')+1)
}

run_qc_analysis <- function(recompute_metrics=TRUE) {
  source('qc/scripts/run_qc.R', local=TRUE)
  build_qc(recompute_metrics=recompute_metrics)
}
# Usage: source('qc_cells.R'); result <- run_qc_analysis()
