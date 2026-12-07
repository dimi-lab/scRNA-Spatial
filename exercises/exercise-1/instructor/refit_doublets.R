# OPTIONAL BIOCONDUCTOR REFIT. Not required for the base-R exercise.
# Uses all deposited cells per sample before further QC or decontamination.
# Writes NEW outputs under qc/refitted_doublets; never overwrites frozen inputs.
# This wrapper is supplied and syntax-checked, not executed in this QC update.
# The original executed script and session are in instructor/archive/03_doublets_original.R and
# qc/input/session_doublets.txt. Match that environment for closest replay.
refit_doublets <- function() {
  pkgs <- c('Matrix','SingleCellExperiment','scDblFinder','BiocParallel')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if(length(miss)) stop('Install these Bioconductor dependencies: ',paste(miss,collapse=', '))
  source('qc_cells.R',local=TRUE)
  mf <- read.csv('data/metadata/input_manifest.csv',stringsAsFactors=FALSE)
  settings <- list(unknown_prior=list(dbr=.05,dbr.sd=1),
      assumed_2pct=list(dbr=.02,dbr.sd=.01),assumed_8pct=list(dbr=.08,dbr.sd=.01))
  out <- 'qc/refitted_doublets';dir.create(out,recursive=TRUE,showWarnings=FALSE)
  results<-list();k<-0L
  for(i in seq_len(nrow(mf))) {
    x <- read_cell_counts(file.path('data/raw',mf$filename[i]),mf$sample_id[i])
    sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=Matrix::Matrix(x,sparse=TRUE)))
    rm(x);gc(FALSE)
    for(s in names(settings)) {
      set.seed(147082+i)
      z <- scDblFinder::scDblFinder(sce,dbr=settings[[s]]$dbr,dbr.sd=settings[[s]]$dbr.sd,
        clusters=FALSE,nfeatures=2000,dims=20,artificialDoublets=2000,
        BPPARAM=BiocParallel::SerialParam(RNGseed=147082+i),verbose=TRUE)
      k<-k+1L
      results[[k]] <- data.frame(cell_id=colnames(z),patient=mf$sample_id[i],setting=s,
        score=z$scDblFinder.score,call=as.character(z$scDblFinder.class))
      write.csv(results[[k]],file.path(out,paste0(mf$sample_id[i],'_',s,'.csv')),row.names=FALSE)
    }
    rm(sce,z);gc(FALSE)
  }
  write.csv(do.call(rbind,results),file.path(out,'doublet_scores_all_settings.csv'),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  invisible(results)
}
if(sys.nframe()==0L) refit_doublets()
