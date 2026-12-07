# Checks for the v1.1 display-only extension. Base R; no packages.
check_heatmaps <- function(A,B,h,path='output/tables/heatmap_validation.csv') {
  checks <- list()
  add <- function(name,value) checks[[name]] <<- isTRUE(value)
  add('26 fixed marker genes',length(h$genes)==26L)
  add('Same 11 group positions',length(h$groups)==11L)
  add('Six shared resolved groups',length(h$common_groups)==6L)
  add('Unresolved excluded from relative reference',!('Unresolved'%in%h$common_groups))
  for(study in c('A','B')) {
    s <- if(study=='A') A else B
    present <- intersect(h$groups,colnames(s$mean))
    absent <- setdiff(h$groups,present)
    add(paste(study,'means preserved'),identical(h$mean[[study]][,present,drop=FALSE],s$mean[h$genes,present,drop=FALSE]))
    add(paste(study,'detection is percentage'),identical(h$detection[[study]][,present,drop=FALSE],100*s$detection[h$genes,present,drop=FALSE]))
    add(paste(study,'patient coverage preserved'),isTRUE(all.equal(h$patients[[study]][,present,drop=FALSE],s$measured_patients[h$genes,present,drop=FALSE])))
    add(paste(study,'absent groups are NA'),all(is.na(h$mean[[study]][,absent,drop=FALSE])))
    add(paste(study,'absent groups not zero-filled'),all(is.na(h$detection[[study]][,absent,drop=FALSE])))
    add(paste(study,'detection in 0 to 100'),all(h$detection[[study]][is.finite(h$detection[[study]])]>=0 & h$detection[[study]][is.finite(h$detection[[study]])]<=100))
  }
  joined <- cbind(h$mean$A[,h$common_groups],h$mean$B[,h$common_groups])
  z <- cbind(h$relative$A[,h$common_groups],h$relative$B[,h$common_groups])
  add('Shared center computed once',max(abs(rowMeans(joined)-h$joint_center))<1e-12)
  add('Shared standard deviation computed once',max(abs(apply(joined,1,sd)-h$joint_sd))<1e-12)
  add('Shared standardized row means are zero',max(abs(rowMeans(z)))<1e-12)
  add('Shared standardized row SDs are one',max(abs(apply(z,1,sd)-1))<1e-12)
  add('Exact z values not clipped',any(abs(z)>2))
  add('Gene order is one shared permutation',setequal(h$joint_gene_order,h$genes)&&!anyDuplicated(h$joint_gene_order))
  add('Shared mean color limit',h$mean_limit==max(c(A$mean[h$genes,],B$mean[h$genes,]),na.rm=TRUE))
  add('Measured CD79A zero retained',h$mean$A['CD79A','Endothelial']==0)
  add('CD79A partial patient coverage retained',h$patients$A['CD79A','Endothelial']<A$support$signature_patients[A$support$group=='Endothelial'])
  # A tiny invariant/missing-gene test is a software test, not biological data.
  aa<-A;bb<-B;aa$mean[h$genes[1],]<-1;bb$mean[h$genes[1],]<-1
  hs<-prepare_signature_heatmaps(aa,bb)
  add('Invariant row SD stays missing',is.na(hs$joint_sd[1]))
  add('Invariant relative values not imputed',all(is.na(hs$relative$A[1,])))
  missing<-align_signature(A,c('EPCAM','not_a_real_gene'),h$groups)
  add('Unavailable gene stays NA',all(is.na(missing[2,])))
  d<-data.frame(check=names(checks),pass=unlist(checks),row.names=NULL)
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);write.csv(d,path,row.names=FALSE)
  if(!all(d$pass))stop('Heatmap checks failed: ',paste(d$check[!d$pass],collapse='; '))
  message(nrow(d),' heatmap checks passed.');invisible(d)
}
