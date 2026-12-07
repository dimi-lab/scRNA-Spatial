# Doublet hypotheses on each original sample, BEFORE any decontamination.
# A sample file is the finest available capture proxy; capture multiplicity is unknown.
suppressPackageStartupMessages({library(SingleCellExperiment);library(scDblFinder);library(BiocParallel);library(Matrix)})
source('scripts/helpers.R')
start<-readRDS('data/processed/starting_sce_by_sample.rds')
settings<-list(unknown_prior=list(dbr=0.05,dbr.sd=1),assumed_2pct=list(dbr=.02,dbr.sd=.01),assumed_8pct=list(dbr=.08,dbr.sd=.01))
# dbr is explicitly set even for the broad prior: no hidden automatic 10x prior.
# The primary dbr.sd=1 makes the deviation penalty inactive over feasible rates.
allout<-list();sumout<-list();ci<-0L
for(j in seq_along(start)){
 id<-names(start)[j]
 for(k in names(settings)){
  fn<-paste0('tables/doublets_',id,'_',k,'.csv')
  if(file.exists(fn)){d<-read.csv(fn);logmsg('Reuse',fn)}else{
    logmsg('Doublets',id,k)
    p<-settings[[k]];set.seed(147082+j)
    z<-scDblFinder(start[[j]],dbr=p$dbr,dbr.sd=p$dbr.sd,clusters=FALSE,nfeatures=2000,dims=20,artificialDoublets=2000,
                   BPPARAM=SerialParam(RNGseed=147082+j),verbose=TRUE)
    d<-data.frame(cell_id=colnames(z),patient=id,setting=k,score=z$scDblFinder.score,call=as.character(z$scDblFinder.class))
    write.csv(d,fn,row.names=FALSE)
    rm(z);gc(FALSE)
  }
  ci<-ci+1L;allout[[ci]]<-d
  sumout[[ci]]<-data.frame(patient=id,setting=k,cells=nrow(d),called=sum(d$call=='doublet'),called_percent=100*mean(d$call=='doublet'),median_score=median(d$score))
 }
}
d<-do.call(rbind,allout)
write.csv(d,'tables/doublet_scores_all_settings.csv',row.names=FALSE)
write.csv(do.call(rbind,sumout),'tables/doublet_summary.csv',row.names=FALSE)
# Mismatch counts are not accuracy estimates: no observed doublet ground truth exists.
u<-subset(d,setting=='unknown_prior');l<-subset(d,setting=='assumed_2pct');h<-subset(d,setting=='assumed_8pct')
stopifnot(identical(u$cell_id,l$cell_id),identical(u$cell_id,h$cell_id))
write.csv(data.frame(cell_id=u$cell_id,patient=u$patient,score=u$score,doublet=u$call=='doublet',doublet_2pct=l$call=='doublet',doublet_8pct=h$call=='doublet',settings_disagree=(u$call!=l$call|u$call!=h$call)),
          'tables/doublet_cell_audit.csv',row.names=FALSE)
capture.output(sessionInfo(),file='provenance/session_doublets.txt')
logmsg('Doublet analyses complete')
