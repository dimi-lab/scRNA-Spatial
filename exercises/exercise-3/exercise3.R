# Exercise 3: cell-type signatures and fact-checking. Base R only.
# Original normalized expression is evidence; frozen adjusted coordinates are displays.

mean_available <- function(x) {
  z <- rowMeans(x, na.rm=TRUE); z[is.nan(z)] <- NA_real_; z
}

resolve_gene <- function(gene, available) {
  # Exact match first; only the documented R punctuation conversion is allowed.
  if (gene %in% available) return(gene)
  alternate <- make.names(gene)
  if (alternate %in% available) return(alternate)
  NA_character_
}

read_exercise3 <- function(root='.') {
  panel <- read.csv(file.path(root,'data/metadata/marker_panel.csv'), stringsAsFactors=FALSE)
  a <- read.csv(gzfile(file.path(root,'data/A/cell_metadata.csv.gz')),stringsAsFactors=FALSE)
  co <- readRDS(file.path(root,'data/A/coordinates.rds'))
  stopifnot(identical(a$cell_id,co$cell_id), !anyDuplicated(a$cell_id))
  x <- matrix(NA_real_,nrow(panel),nrow(a),dimnames=list(panel$gene,a$cell_id))
  mapping <- list()
  for (s in unique(a$sample_id)) {
    mat <- readRDS(file.path(root,'data/A/normalized',paste0(s,'_logcpm.rds')))
    ix <- which(a$sample_id==s); stopifnot(all(a$cell_id[ix] %in% colnames(mat)))
    ids <- vapply(panel$gene,resolve_gene,character(1),available=rownames(mat))
    ok <- !is.na(ids); x[ok,ix] <- mat[ids[ok],a$cell_id[ix],drop=FALSE]
    mapping[[s]] <- data.frame(study='A',sample=s,gene=panel$gene,
                              source_gene=ids,available=ok)
  }
  b <- read.delim(gzfile(file.path(root,'data/B/GSE165897_cellInfo_HGSOC.tsv.gz')),
                  stringsAsFactors=FALSE,check.names=FALSE)
  raw_b <- readRDS(file.path(root,'data/B/marker_counts.rds'))
  b <- b[match(colnames(raw_b$counts),b$cell),,drop=FALSE]
  stopifnot(identical(b$cell,colnames(raw_b$counts)),!anyDuplicated(b$cell))
  b$full_library_umi <- as.numeric(raw_b$full_library_umi)
  b$recomputed_detected_genes <- as.numeric(raw_b$full_detected_genes)
  b$metadata_umi_difference <- b$full_library_umi-b$nCount_RNA
  y <- log2(sweep(raw_b$counts,2,b$full_library_umi/1e6,'/')+1)
  b$teaching_group <- broad_types_B(b$cell_subtype)
  a$teaching_group <- broad_types_A(a$inferred_cell_type)
  stopifnot(!anyNA(b$teaching_group), !anyNA(a$teaching_group))
  mapping[['B']] <- data.frame(study='B',sample='All',gene=panel$gene,
    source_gene=ifelse(rowSums(is.finite(y))>0,rownames(y),NA_character_),
    available=rowSums(is.finite(y))>0)
  list(A=list(expression=x,metadata=a,coordinates=co),
       B=list(expression=y,metadata=b),panel=panel,
       gene_mapping=do.call(rbind,mapping))
}

broad_types_A <- function(x) {
  map <- c('Cancer epithelial-like'='Epithelial','T-cell-like'='T',
    'Plasma-B-cell-like'='Plasma','Macrophage/myeloid-like'='Myeloid',
    'Fibroblast-like'='Fibroblast','Endothelial-like'='Endothelial',
    'Unresolved'='Unresolved')
  unname(map[x])
}

broad_types_B <- function(x) {
  y <- rep(NA_character_,length(x))
  y[grepl('^EOC_C',x)] <- 'Epithelial'; y[grepl('^CAF-',x)] <- 'Fibroblast'
  map <- c('T-cells'='T','B-cells'='B','Plasma-cells'='Plasma',
    'Macrophages'='Myeloid','DC-1'='Myeloid','DC-2'='Myeloid','pDC'='Myeloid',
    'Endothelial'='Endothelial','NK'='NK_ILC','ILC'='NK_ILC',
    'Mast-cells'='Mast','Mesothelial'='Mesothelial')
  ok<-x%in%names(map); y[ok]<-map[x[ok]]; y
}

# Equal sample weight within a patient, then equal patient weight within a type.
# Strata with < min_cells cells are omitted from this descriptive signature.
make_signatures <- function(x, group, patient, sample=patient, min_cells=5L) {
  stopifnot(ncol(x)==length(group),length(group)==length(sample))
  key <- paste(patient,sample,group,sep='|'); keys<-unique(key)
  mu<-de<-info<-list()
  for(k in keys) {
    i<-which(key==k); if(length(i)<min_cells) next
    mu[[k]]<-mean_available(x[,i,drop=FALSE]); de[[k]]<-mean_available(x[,i,drop=FALSE]>0)
    info[[k]]<-data.frame(patient=patient[i[1]],sample=sample[i[1]],
                         group=group[i[1]],n_cells=length(i))
  }
  sm<-do.call(cbind,mu); sd<-do.call(cbind,de); si<-do.call(rbind,info)
  pm<-pd<-pi<-list(); pk<-paste(si$patient,si$group,sep='|')
  for(k in unique(pk)) {
    i<-which(pk==k); pm[[k]]<-mean_available(sm[,i,drop=FALSE]); pd[[k]]<-mean_available(sd[,i,drop=FALSE])
    pi[[k]]<-data.frame(patient=si$patient[i[1]],group=si$group[i[1]],
                       n_samples=length(i),n_cells=sum(si$n_cells[i]))
  }
  pm<-do.call(cbind,pm);pd<-do.call(cbind,pd);pi<-do.call(rbind,pi)
  types<-sort(unique(pi$group))
  avg<-sapply(types,function(g)mean_available(pm[,pi$group==g,drop=FALSE]))
  det<-sapply(types,function(g)mean_available(pd[,pi$group==g,drop=FALSE]))
  support<-do.call(rbind,lapply(types,function(g) {
    z<-pi[pi$group==g,,drop=FALSE]
    data.frame(group=g,total_cells=sum(group==g),signature_cells=sum(z$n_cells),
               signature_patients=nrow(z),signature_samples=sum(z$n_samples))
  }))
  measured_patients<-sapply(types,function(g) rowSums(is.finite(pm[,pi$group==g,drop=FALSE])))
  list(mean=avg,detection=det,measured_patients=measured_patients,support=support,sample_means=sm,sample_detection=sd,
       sample_metadata=si,patient_means=pm,patient_detection=pd,patient_metadata=pi)
}

# Transparent automatic starting hypothesis, NOT SingleR and NOT a probability.
# Only named reference_match genes are used. Low support allows abstention.
match_reference <- function(x, reference, panel, min_score=0.30,
                            min_margin=0.05, min_detected=2L) {
  genes<-panel$gene[panel$role=='reference_match']
  genes<-intersect(genes,intersect(rownames(x),rownames(reference)))
  genes<-genes[rowSums(!is.finite(x[genes,,drop=FALSE]))==0 &
                 rowSums(!is.finite(reference[genes,,drop=FALSE]))==0]
  stopifnot(length(genes)>=10L,ncol(reference)>=2L)
  eligible <- vapply(colnames(reference),function(type)
    sum(genes %in% panel$gene[panel$panel==type]) >= min_detected,logical(1))
  eligibility <- data.frame(reference_group=colnames(reference),
    available_panel_genes=vapply(colnames(reference),function(type)
      sum(genes %in% panel$gene[panel$panel==type]),integer(1)),eligible=eligible)
  reference <- reference[,eligible,drop=FALSE]
  stopifnot(ncol(reference)>=2L)
  scores<-suppressWarnings(cor(reference[genes,,drop=FALSE],x[genes,,drop=FALSE],
                               method='spearman'))
  ranked<-apply(scores,2,order,decreasing=TRUE,na.last=TRUE)
  cell<-seq_len(ncol(x));top<-ranked[1,];second<-ranked[2,]
  best<-rownames(scores)[top]; s1<-scores[cbind(top,cell)];s2<-scores[cbind(second,cell)]
  margin<-s1-s2; detection<-integer(ncol(x))
  for(type in unique(best)) {
    i<-which(best==type); g<-intersect(genes,panel$gene[panel$panel==type])
    if(length(g)) detection[i]<-colSums(x[g,i,drop=FALSE]>0)
  }
  label<-best; reason<-rep('Meets the predeclared teaching thresholds',ncol(x))
  weak<-!is.finite(s1)|s1<min_score|detection<min_detected
  label[weak]<-'Unassigned';reason[weak]<-'Low similarity or fewer than two detected panel genes'
  amb<-!weak & (!is.finite(margin)|margin<min_margin)
  label[amb]<-'Ambiguous';reason[amb]<-'Top two reference similarities are too close'
  list(calls=data.frame(cell_id=colnames(x),best_reference=best,
         reference_similarity=s1,runner_up=rownames(scores)[second],margin=margin,
         detected_support=detection,automatic_label=label,automatic_reason=reason),
       scores=scores,genes=genes,eligibility=eligibility,
       settings=c(min_score=min_score,min_margin=min_margin,min_detected=min_detected))
}

compare_signatures <- function(a,b,genes) {
  genes<-intersect(genes,intersect(rownames(a),rownames(b)))
  g<-genes[rowSums(!is.finite(a[genes,,drop=FALSE]))==0 &
             rowSums(!is.finite(b[genes,,drop=FALSE]))==0]
  list(correlation=cor(a[g,,drop=FALSE],b[g,,drop=FALSE],method='spearman'),genes=g)
}

safe_rho <- function(x,y) {
  ok<-is.finite(x)&is.finite(y)
  if(sum(ok)<5 || length(unique(x[ok]))<2 || length(unique(y[ok]))<2) return(NA_real_)
  cor(x[ok],y[ok],method='spearman')
}

check_gradient <- function(x,metadata) {
  # Prespecified within-lineage example; ordering is NOT time or a trajectory.
  i<-which(metadata$inferred_cell_type=='Fibroblast-like')
  score<-colMeans(x[c('ACTA2','TAGLN'),i,drop=FALSE])
  d<-data.frame(cell_id=metadata$cell_id[i],sample_id=metadata$sample_id[i],
     score=score,MYL9=as.numeric(x['MYL9',i]),ACTA2=as.numeric(x['ACTA2',i]),
     TAGLN=as.numeric(x['TAGLN',i]),total_umi=metadata$total_umi[i],
     predicted_doublet=metadata$predicted_doublet[i])
  tab<-do.call(rbind,lapply(unique(d$sample_id),function(s){
    z<-d[d$sample_id==s,]; data.frame(patient=s,n_cells=nrow(z),
      rho_check_gene_MYL9=safe_rho(z$score,z$MYL9),
      rho_library_depth=safe_rho(z$score,log10(z$total_umi)),
      MYL9_detected_fraction=mean(z$MYL9>0),
      interpretation=if(nrow(z)>=20)'Descriptive within-patient comparison' else 'Small group: interpret cautiously')
  }))
  list(cells=d,by_patient=tab,indices=i)
}

run_exercise3 <- function(root='.',out=file.path(root,'output')) {
  for(d in c('figures','tables','data')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
  message('Reading frozen Exercise 2 input and Dataset B marker counts')
  inp<-read_exercise3(root); a<-inp$A; b<-inp$B; p<-inp$panel
  sa<-make_signatures(a$expression,a$metadata$teaching_group,a$metadata$sample_id)
  sb<-make_signatures(b$expression,b$metadata$teaching_group,b$metadata$patient_id,b$metadata$sample)
  eligible<-sb$support$group[sb$support$signature_patients>=2]
  automatic<-match_reference(a$expression,sb$mean[,eligible,drop=FALSE],p)
  cmp<-compare_signatures(sa$mean[,colnames(sa$mean)!='Unresolved',drop=FALSE],
                          sb$mean,p$gene[p$role=='check_only'])
  grad<-check_gradient(a$expression,a$metadata)
  meta<-cbind(a$metadata,automatic$calls[,-1,drop=FALSE])
  meta$automatic_label_origin<-'New base-R profile match to Dataset B; not author annotation or malignancy validation'
  result<-list(A_signature=sa,B_signature=sb,automatic=automatic,comparison=cmp,
       gradient=grad,metadata=meta,panel=p,gene_mapping=inp$gene_mapping,
       B_metadata=b$metadata)
  write.csv(meta,gzfile(file.path(out,'tables/A_cell_metadata.csv.gz')),row.names=FALSE,na='')
  write.csv(b$metadata,gzfile(file.path(out,'tables/B_cell_metadata.csv.gz')),row.names=FALSE,na='')
  write.csv(inp$gene_mapping,file.path(out,'tables/gene_availability.csv'),row.names=FALSE,na='')
  for(n in c('A','B')) {
    s<-result[[paste0(n,'_signature')]]
    for(k in c('mean','detection','measured_patients','patient_means','patient_detection'))
      write.csv(s[[k]],file.path(out,'tables',paste0(n,'_',k,'.csv')),na='')
    for(k in c('support','sample_metadata','patient_metadata'))
      write.csv(s[[k]],file.path(out,'tables',paste0(n,'_',k,'.csv')),row.names=FALSE)
  }
  write.csv(cmp$correlation,file.path(out,'tables/cross_study_signature_correlation.csv'))
  writeLines(cmp$genes,file.path(out,'tables/comparison_check_genes.txt'))
  writeLines(automatic$genes,file.path(out,'tables/automatic_match_genes.txt'))
  write.csv(automatic$eligibility,file.path(out,'tables/reference_eligibility.csv'),row.names=FALSE)
  write.csv(grad$by_patient,file.path(out,'tables/gradient_by_patient.csv'),row.names=FALSE)
  write.csv(grad$cells,file.path(out,'tables/gradient_cells.csv'),row.names=FALSE)
  write.csv(as.data.frame(table(automatic$calls$automatic_label)),file.path(out,'tables/automatic_counts.csv'),row.names=FALSE)
  write.csv(table(inherited=a$metadata$teaching_group,automatic=automatic$calls$automatic_label),
            file.path(out,'tables/inherited_vs_automatic.csv'))
  saveRDS(result,file.path(out,'data/exercise3_results.rds'),compress='gzip')
  source(file.path(root,'R/plots.R'),local=TRUE); plot_exercise3(inp,result,out)
  source(file.path(root,'R/heatmaps.R'),local=TRUE)
  write_signature_heatmaps(sa,sb,out)
  capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
  message('Exercise 3 complete. See ',out)
  invisible(list(input=inp,result=result))
}
