# Side-by-side signatures: base R only. No expression or cell labels are changed.
# Rows are genes; columns are broad groups, NOT individual cells.

signature_heatmap_genes <- function() c(
  'EPCAM','KRT18','KRT19','PAX8','MUC16','PTPRC','CD3D','TRAC','NKG7',
  'MS4A1','CD79A','MZB1','JCHAIN','LYZ','LST1','CD74','HLA-DRA',
  'COL1A1','DCN','PECAM1','VWF','CALB2','UPK3B','ACTA2','TAGLN','MYL9')

align_signature <- function(signature, genes, groups, field='mean') {
  # A missing group/gene is NA. A measured zero stays zero.
  ans <- matrix(NA_real_,length(genes),length(groups),dimnames=list(genes,groups))
  g <- intersect(genes,rownames(signature[[field]]))
  k <- intersect(groups,colnames(signature[[field]]))
  ans[g,k] <- signature[[field]][g,k,drop=FALSE]
  ans
}

prepare_signature_heatmaps <- function(A, B, genes=signature_heatmap_genes()) {
  stopifnot(length(genes)>1L,!anyDuplicated(genes))
  requested <- c('Epithelial','T','NK_ILC','B','Plasma','Myeloid','Fibroblast',
                 'Endothelial','Mesothelial','Mast','Unresolved')
  observed <- union(colnames(A$mean),colnames(B$mean))
  groups <- c(intersect(requested,observed),setdiff(observed,requested))
  mean <- list(A=align_signature(A,genes,groups),B=align_signature(B,genes,groups))
  detection <- list(A=100*align_signature(A,genes,groups,'detection'),
                    B=100*align_signature(B,genes,groups,'detection'))
  patients <- list(A=align_signature(A,genes,groups,'measured_patients'),
                   B=align_signature(B,genes,groups,'measured_patients'))
  support <- list(A=A$support,B=B$support)
  # Standardize ONCE across shared, resolved types in BOTH studies.
  # Extra types present in just one study cannot shift the reference scale.
  common <- setdiff(intersect(groups,intersect(colnames(A$mean),colnames(B$mean))),
                    'Unresolved')
  if(length(common)<2L) stop('At least two shared resolved groups are required.')
  joined <- cbind(mean$A[,common,drop=FALSE],mean$B[,common,drop=FALSE])
  colnames(joined) <- c(paste0('A:',common),paste0('B:',common))
  center <- rowMeans(joined,na.rm=TRUE)
  spread <- apply(joined,1,sd,na.rm=TRUE)
  center[!is.finite(center)] <- NA_real_
  spread[!is.finite(spread)|spread<=0] <- NA_real_
  relative <- lapply(mean,function(z) sweep(sweep(z,1,center,'-'),1,spread,'/'))
  # Optional gene clustering uses the same joint reference, never separate trees.
  joint_z <- cbind(relative$A[,common,drop=FALSE],relative$B[,common,drop=FALSE])
  complete <- rowSums(!is.finite(joint_z))==0L
  tree <- if(sum(complete)>=2L) hclust(dist(joint_z[complete,,drop=FALSE]),
                                     method='ward.D2') else NULL
  gene_order <- if(is.null(tree)) genes else c(rownames(joint_z)[complete][tree$order],
                                             rownames(joint_z)[!complete])
  list(genes=genes,groups=groups,common_groups=common,mean=mean,detection=detection,
       relative=relative,patients=patients,support=support,
       joint_center=center,joint_sd=spread,joint_gene_order=gene_order,
       joint_gene_tree=tree,mean_limit=max(unlist(mean),na.rm=TRUE))
}

plot_signature_heatmaps <- function(h, view=c('mean','detection','relative'),
                                    cluster_genes=FALSE, file=NULL) {
  view <- match.arg(view)
  if(!is.null(file)) {
    dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
    png(file,width=2600,height=1720,res=180)
  }
  old <- par(no.readonly=TRUE)
  on.exit({layout(1);par(old);if(!is.null(file)) dev.off()},add=TRUE)
  genes <- if(cluster_genes) h$joint_gene_order else h$genes
  groups <- if(view=='relative') h$common_groups else h$groups
  value <- h[[view]]
  limits <- switch(view,mean=c(0,h$mean_limit),detection=c(0,100),relative=c(-2,2))
  pal <- if(view=='relative') colorRampPalette(c('#315aa6','#f8f8f4','#b3392e'))(121) else
    colorRampPalette(c('#ffffff','#c5dfe3','#66a2b1','#23677c','#123342'))(121)
  group_colors <- c(Epithelial='#b75453',T='#397bad',NK_ILC='#6a82b4',B='#8766a5',
    Plasma='#b3679a',Myeloid='#b08025',Fibroblast='#477e58',Endothelial='#2e8b91',
    Mesothelial='#7e8544',Mast='#876653',Unresolved='#a9aeb2')
  title <- switch(view,mean='Mean normalized expression',
    detection='Detection frequency',relative='Relative expression within each gene')
  unit <- switch(view,mean='Patient-balanced mean log2(CPM + 1)',
    detection='Patient-balanced cells with detected expression (%)',
    relative='Joint gene z-score across shared groups in A and B (color capped at +/-2)')
  layout(matrix(c(1,2,3,3),2,byrow=TRUE),heights=c(12,1.8))
  par(family='sans',cex=.95,oma=c(0,0,3,0),mgp=c(2.2,.6,0))
  for(study in c('A','B')) {
    z <- value[[study]][genes,groups,drop=FALSE]
    nr <- nrow(z); nc <- ncol(z)
    par(mar=c(5.8,5.8,4.6,1.1),xpd=FALSE)
    plot.new();plot.window(xlim=c(.5,nc+.5),ylim=c(.5,nr+.5),xaxs='i',yaxs='i')
    sup <- h$support[[study]]
    for(j in seq_len(nc)) for(i in seq_len(nr)) {
      v <- z[i,j];y<-nr+1-i
      if(is.finite(v)) {
        k <- 1L+floor(120*max(0,min(1,(v-limits[1])/diff(limits))))
        fill <- pal[k]
      } else fill <- '#e0e3e6'
      rect(j-.5,y-.5,j+.5,y+.5,col=fill,border='white',lwd=.55)
      if(!is.finite(v)) {
        # Hatching makes unavailability different from a measured zero.
        segments(j-.35,y-.35,j+.35,y+.35,col='#9aa4aa',lwd=.7)
        if(groups[j]%in%sup$group) segments(j-.35,y+.35,j+.35,y-.35,
                                           col='#9aa4aa',lwd=.7)
      } else {
        n <- h$patients[[study]][genes[i],groups[j]]
        total <- sup$signature_patients[match(groups[j],sup$group)]
        if(is.finite(n)&&is.finite(total)&&n<total)
          points(j+.27,y+.22,pch=21,cex=.45,bg='white',col='#263f4c',lwd=.6)
      }
    }
    axis(2,at=rev(seq_len(nr)),labels=genes,las=1,tick=FALSE,cex.axis=.83,line=-.3)
    par(xpd=NA)
    labels <- gsub('_',' / ',groups,fixed=TRUE)
    text(seq_len(nc),rep(.20,nc),labels=labels,srt=55,adj=1,cex=.82)
    present <- groups%in%sup$group
    bars <- group_colors[groups];bars[is.na(bars)]<-'#b5babf';bars[!present]<-'#e0e3e6'
    rect(seq_len(nc)-.49,nr+.64,seq_len(nc)+.49,nr+.94,col=bars,border=NA)
    n_pat <- sup$signature_patients[match(groups,sup$group)]
    n_txt <- ifelse(is.na(n_pat),'--',n_pat)
    text(seq_len(nc),rep(nr+1.33,nc),n_txt,cex=.72,col='#52636b')
    text(.35,nr+1.33,'Patients',adj=1,cex=.65,col='#52636b')
    mtext(paste0('Study ',study),side=3,line=2.6,font=2,cex=1.12)
    mtext(if(study=='A')'Inherited teaching labels (not original author assignments)' else
      'Deposited cell labels, mapped to broad groups',side=3,line=1.65,cex=.75,col='#52636b')
  }
  par(mar=c(1,2,.3,2),xpd=NA)
  plot.new();plot.window(xlim=c(0,1),ylim=c(0,1),xaxs='i',yaxs='i')
  xx <- seq(.12,.88,length.out=length(pal)+1)
  rect(xx[-length(xx)],.60,xx[-1],.79,col=pal,border=NA)
  ticks <- if(view=='relative')seq(-2,2,1) else seq(limits[1],limits[2],length.out=5)
  tx <- .12+.76*(ticks-limits[1])/diff(limits)
  segments(tx,.60,tx,.56,col='#50616b')
  text(tx,.44,if(view=='detection')paste0(round(ticks),'%') else format(round(ticks,1),trim=TRUE),cex=.84)
  text(.5,.98,unit,cex=.89)
  note <- if(view=='relative') 'Same joint scaling and column order; blue = relatively lower, red = relatively higher. This is not differential expression.' else
    'White = measured zero. Gray slash = no eligible labeled group; gray cross = no measurement. Hollow dot = incomplete patient coverage.'
  text(.5,.13,note,cex=.76,col='#52636b')
  mtext(paste0(title,' | studies shown side by side'),side=3,outer=TRUE,line=1.15,font=2,cex=1.2)
  invisible(h)
}

write_signature_heatmaps <- function(A,B,out='output') {
  h <- prepare_signature_heatmaps(A,B)
  for(d in c('figures','tables','data')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
  for(view in c('mean','detection','relative'))
    plot_signature_heatmaps(h,view,file=file.path(out,'figures',paste0('heatmaps_AB_',view,'.png')))
  # A fourth, optional map keeps one JOINT gene order in both panels.
  plot_signature_heatmaps(h,'relative',cluster_genes=TRUE,
                         file=file.path(out,'figures/heatmaps_AB_clustered.png'))
  for(study in c('A','B')) for(view in c('mean','detection','relative','patients'))
    write.csv(h[[view]][[study]],file.path(out,'tables',paste0('heatmap_',study,'_',view,'.csv')),na='NA')
  rows <- list()
  for(study in c('A','B')) for(type in h$groups) {
    s<-h$support[[study]];i<-match(type,s$group);n<-if(is.na(i))NA_real_ else s$signature_patients[i]
    rows[[paste(study,type)]]<-data.frame(study=study,group=type,gene=h$genes,
      mean_logCPM=h$mean[[study]][,type],detection_percent=h$detection[[study]][,type],
      relative_joint_z=h$relative[[study]][,type],
      measured_patients=h$patients[[study]][,type],eligible_group_patients=n,
      missing_status=if(is.na(i))'No eligible labeled group' else
        ifelse(!is.finite(h$mean[[study]][,type]),'No available gene measurement','Measured'),
      incomplete_coverage=if(is.na(i))NA else h$patients[[study]][,type]<n)
  }
  write.csv(do.call(rbind,rows),file.path(out,'tables/heatmap_values_long.csv'),row.names=FALSE,na='NA')
  write.csv(data.frame(gene=h$genes,joint_center=h$joint_center,joint_sd=h$joint_sd),
    file.path(out,'tables/heatmap_joint_scaling.csv'),row.names=FALSE,na='NA')
  writeLines(h$joint_gene_order,file.path(out,'tables/heatmap_joint_gene_order.txt'))
  saveRDS(h,file.path(out,'data/signature_heatmaps.rds'),compress='gzip')
  invisible(h)
}
