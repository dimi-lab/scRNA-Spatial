check_results <- function(result=readRDS('output/data/exercise2_results.rds')) {
  rows <- list()
  check <- function(name,ok) {
    rows[[length(rows)+1L]] <<- data.frame(check=name,pass=isTRUE(ok))
    if(!isTRUE(ok)) stop('Failed: ',name)
  }
  m <- result$metadata
  check('9506 primary-QC cells',nrow(m)==9506L)
  check('Unique cell IDs',!anyDuplicated(m$cell_id))
  check('No primary-QC exclusions reintroduced',!any(m$exclude_primary))
  check('1000 fixed feature genes',length(result$genes)==1000L)
  check('No recovered original assignments claimed',all(!m$original_assignment_recovered))
  check('Original cluster IDs remain empty',all(is.na(m$original_cluster_id)|m$original_cluster_id==''))
  check('Original cell types remain empty',all(is.na(m$original_cell_type)|m$original_cell_type==''))
  original <- read.csv(gzfile('data/metadata/cell_metadata.csv.gz'),stringsAsFactors=FALSE)
  check('All inherited metadata unchanged',identical(m,original))
  for(stage in c('before','after')) {
    for(method in c('PCA','TSNE','UMAP')) {
      z <- result$reduced[[stage]][[method]]
      check(paste(stage,method,'IDs'),identical(rownames(z),m$cell_id))
      check(paste(stage,method,'finite'),all(is.finite(z)))
      check(paste(stage,method,'dimensions'),identical(dim(z),c(9506L,if(method=='PCA')30L else 2L)))
    }
    check(paste(stage,'variance proportions'),all(result$pca[[stage]]$variance_fraction>=0) &&
      sum(result$pca[[stage]]$variance_fraction)<=1+1e-10)
  }
  e <- readRDS('output/data/embedding_gene_expression.rds')
  check('Expression cell order',identical(colnames(e$normalized),m$cell_id))
  check('Expression genes',identical(rownames(e$normalized),result$genes))
  check('Adjustment keeps dimnames',identical(dimnames(e$normalized),dimnames(e$adjusted)))
  check('Normalized values nonnegative',all(e$normalized>=0))
  by <- split(seq_len(nrow(m)),m$sample_id)
  means <- sapply(by,function(j)rowMeans(e$adjusted[,j,drop=FALSE]))
  check('Sample means aligned to tolerance',max(abs(means-means[,1]))<1e-10)
  check('Adjusted values include negatives',any(e$adjusted<0))
  check('Adjustment changes some observed-zero locations',any(e$adjusted[e$normalized==0]!=0))
  check('Patient centroid variance removed algebraically',result$metrics$centroid_variance_fraction[2]<1e-20)
  ids <- readLines('data/metadata/heatmap1000_cell_ids.txt')
  hm <- result$heatmaps$metadata
  check('Same 1000 heatmap cells',identical(hm$cell_id,ids))
  check('500 inherited tumor-like cells',sum(hm$comparison_group=='Tumor-like')==500L)
  check('500 inherited non-tumor-like cells',sum(hm$comparison_group=='Non-tumor-like')==500L)
  check('Missing CD79A not filled',!'CD79A' %in% result$heatmaps$gene_symbols)
  check('19 displayed panel genes',nrow(result$heatmaps$before)==19L)
  for(stage in c('before','after')) {
    check(paste(stage,'tree covers all fixed IDs'),
       identical(sort(result$heatmaps$trees[[stage]]$labels),sort(ids)))
  }
  if(length(result$sensitivity)) for(nm in names(result$sensitivity)) {
    check(paste(nm,'same 1000 IDs'),identical(rownames(result$sensitivity[[nm]]),ids))
    check(paste(nm,'finite'),all(is.finite(result$sensitivity[[nm]])))
  }
  man <- read.csv('data/metadata/input_manifest.csv')
  check('Input file checksums unchanged',identical(unname(tools::md5sum(man$file)),man$md5))
  for(i in seq_len(nrow(man))) {
    z <- readRDS(man$file[i]); idx<-match(colnames(z),m$cell_id)
    check(paste(man$sample_id[i],'source rows exact'),
      identical(z[result$genes,,drop=FALSE],e$normalized[,idx,drop=FALSE]))
    rm(z);invisible(gc(FALSE))
  }
  h <- readRDS('output/exercise3_input/exercise3_handoff.rds')
  check('Exercise3 handoff IDs',identical(h$metadata$cell_id,m$cell_id))
  check('Exercise3 after-UMAP unchanged',identical(h$coordinates$after$UMAP,result$reduced$after$UMAP))
  hmfile <- 'output/exercise3_input/normalized_matrix_manifest.csv'
  hm3 <- read.csv(hmfile)
  check('Exercise3 paths resolve',all(file.exists(file.path(dirname(hmfile),hm3$file))))
  checks <- do.call(rbind,rows)
  write.csv(checks,'output/tables/validation.csv',row.names=FALSE)
  message(sum(checks$pass),' / ',nrow(checks),' checks passed.')
  invisible(checks)
}
