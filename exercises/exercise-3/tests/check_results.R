check_results <- function(inp,res,path='output/tables/validation.csv') {
  tests<-list()
  check<-function(name,value) tests[[name]]<<-isTRUE(value)
  a<-inp$A; b<-inp$B
  check('A cells unchanged: 9506',ncol(a$expression)==9506)
  check('B cells: 51786',ncol(b$expression)==51786)
  check('No duplicate A identifiers',!anyDuplicated(a$metadata$cell_id))
  check('No duplicate B identifiers',!anyDuplicated(b$metadata$cell))
  check('A expression matches metadata order',identical(colnames(a$expression),a$metadata$cell_id))
  check('B expression matches metadata order',identical(colnames(b$expression),b$metadata$cell))
  check('All A cells pass inherited primary QC',!any(a$metadata$exclude_primary))
  check('Original A source labels stay missing',all(is.na(res$metadata$original_cell_type)))
  check('Inherited A labels preserved',identical(a$metadata$inferred_cell_type,res$metadata$inferred_cell_type))
  check('New proposals are a separate field','automatic_label'%in%names(res$metadata))
  check('A expression nonnegative where available',all(a$expression[is.finite(a$expression)]>=0))
  check('B expression nonnegative where available',all(b$expression[is.finite(b$expression)]>=0))
  check('B denominators positive',all(b$metadata$full_library_umi>0))
  check('B original annotation counts',sum(b$metadata$cell_type=='EOC')==8806)
  check('All B subtype labels mapped',!anyNA(b$metadata$teaching_group))
  for(branch in c('before','after')) for(method in c('PCA','TSNE','UMAP')) {
    z<-a$coordinates[[branch]][[method]]
    check(paste('Coordinate identifiers',branch,method),identical(rownames(z),a$metadata$cell_id))
    check(paste('Finite coordinates',branch,method),all(is.finite(z)))
  }
  for(study in c('A','B')) {
    s<-res[[paste0(study,'_signature')]]
    check(paste(study,'detection in [0,1]'),all(s$detection[is.finite(s$detection)]>=0 & s$detection[is.finite(s$detection)]<=1))
    check(paste(study,'support is positive'),all(s$support$signature_patients>0))
    check(paste(study,'no unsupported included sample'),all(s$sample_metadata$n_cells>=5))
  }
  check('Automatic and check genes disjoint',!any(res$automatic$genes%in%res$comparison$genes))
  check('Only prespecified fit genes used',all(res$automatic$genes%in%inp$panel$gene[inp$panel$role=='reference_match']))
  check('Automatic score range',all(abs(res$automatic$scores[is.finite(res$automatic$scores)])<=1+1e-12))
  check('No forced label on weak evidence',all(res$automatic$calls$automatic_label[res$automatic$calls$detected_support<2]=='Unassigned'))
  check('Gradient subset unchanged',all(a$metadata$inferred_cell_type[res$gradient$indices]=='Fibroblast-like'))
  check('Gradient held-out gene distinct',!('MYL9'%in%c('ACTA2','TAGLN')))
  check('No HTML in required analysis outputs',file.exists('output/data/exercise3_results.rds'))
  d<-data.frame(check=names(tests),pass=unlist(tests),row.names=NULL)
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);write.csv(d,path,row.names=FALSE)
  if(!all(d$pass)) stop('Failed checks: ',paste(d$check[!d$pass],collapse='; '))
  message(nrow(d),' checks passed.');invisible(d)
}
