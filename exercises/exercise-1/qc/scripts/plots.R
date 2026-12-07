# Presentation functions: base graphics; QC is defined in qc_cells.R.
make_qc_plots <- function(q,lim,counts,retention,overlap) {
  dir <- 'qc/output/figures'
  gray <- '#AAB5BE'; orange <- '#D26A23'; red <- '#AE3045'; teal <- '#267C81'; purple <- '#8062A5'
  ids <- lim$sample_id; bounds <- c(0,cumsum(vapply(ids,function(s)sum(q$sample_id==s),integer(1))))
  mids <- (bounds[-1]+bounds[-length(bounds)])/2
  open_plot <- function(name,w=1600,h=1000) {
    png(file.path(dir,name),width=w,height=h,res=135,type=if(capabilities('cairo')) 'cairo' else getOption('bitmapType'),pointsize=11,bg='white')
    par(family='sans',fg='#243844',col.axis='#243844',col.lab='#243844',col.main='#162F3D',las=1,mgp=c(3.5,1,0))
  }
  by_sample <- function(field,cutfield,title,ylab,log=FALSE) {
    y <- q[[field]]; cut <- lim[[cutfield]]; xr <- c(1,nrow(q)); yr <- range(c(y,cut[is.finite(cut)&cut>0]))
    plot(q$cell_index,y,type='n',xlim=xr,ylim=yr,log=if(log)'y' else '',
      xlab='',ylab=ylab,main=title,xaxt='n',cex.main=1)
    for(i in seq_along(ids)) {
      if(i%%2==0) {
        yy <- if(log) 10^par('usr')[3:4] else par('usr')[3:4]
        rect(bounds[i]+.5,yy[1],bounds[i+1]+.5,yy[2],col='#EDF3F640',border=NA)
      }
    }
    points(q$cell_index,y,pch=16,cex=.34,col=adjustcolor(gray,.65))
    points(q$cell_index[q$exclude_primary],y[q$exclude_primary],pch=17,cex=.50,col=red)
    for(i in seq_along(ids)) segments(bounds[i]+.5,cut[i],bounds[i+1]+.5,cut[i],lty=2,lwd=1.5,col='#364D5B')
    abline(v=bounds[-c(1,length(bounds))]+.5,col='#DCE5E9',lty=3)
    axis(1,at=mids,labels=ids,cex.axis=.85)
  }
  open_plot('01_cell_metrics.png',1700,1300)
  par(mfrow=c(3,1),mar=c(2.7,7.0,2.6,1.5),mgp=c(4.4,1,0),oma=c(2.2,0,2.5,0))
  by_sample('total_umi','min_umi','Total UMIs: lower threshold','Total UMIs (log axis)',TRUE)
  by_sample('detected_genes','min_genes','Detected genes: lower threshold','Genes (log axis)',TRUE)
  by_sample('mito_pct','max_mito','Mitochondrial percentage: upper threshold','Mitochondrial %')
  mtext('Each point is one deposited cell; same cell order in all three panels',side=3,outer=TRUE,line=.6,cex=1.15,font=2)
  mtext('Gray: passes primary QC   |   Red triangle: excluded by primary QC   |   Dashed: sample-specific cutoff',side=1,outer=TRUE,line=.5,cex=.83)
  dev.off()

  open_plot('02_joint_qc.png',1700,1100)
  par(mfrow=c(2,3),mar=c(4.3,4.7,2.5,1.2),oma=c(1.6,0,2.7,0))
  for(i in seq_along(ids)) {
    a<-q[q$sample_id==ids[i],]; t<-lim[i,]
    plot(a$total_umi,a$detected_genes,log='xy',pch=16,cex=.48,col=adjustcolor(gray,.65),
      xlab='Total UMIs',ylab='Detected genes',main=paste0(ids[i],'  (',sum(a$exclude_primary),' excluded)'),
      xlim=range(c(a$total_umi,t$min_umi)),ylim=range(c(a$detected_genes,t$min_genes)))
    abline(v=t$min_umi,h=t$min_genes,lty=2,col='#435562')
    points(a$total_umi[a$exclude_primary],a$detected_genes[a$exclude_primary],pch=17,cex=.65,col=red)
    points(a$total_umi[a$review_high_complexity],a$detected_genes[a$review_high_complexity],pch=1,cex=.8,col=purple)
  }
  mtext('Joint QC: poor values in one metric are not the whole profile',side=3,outer=TRUE,line=.7,font=2,cex=1.1)
  mtext('Red triangles: primary exclusions. Purple circles: high-UMI AND high-gene review; not confirmed doublets.',side=1,outer=TRUE,line=.4,cex=.84)
  dev.off()

  open_plot('03_mito_counts.png',1700,1100)
  par(mfrow=c(2,3),mar=c(4.3,4.7,2.5,1.2),oma=c(1.4,0,2.4,0))
  for(i in seq_along(ids)) {
    a<-q[q$sample_id==ids[i],]; t<-lim[i,]
    plot(a$total_umi,a$mito_pct,log='x',pch=16,cex=.45,col=adjustcolor(gray,.62),
      xlab='Total UMIs',ylab='Mitochondrial %',main=ids[i])
    abline(h=t$max_mito,lty=2,lwd=1.5,col='#435562')
    points(a$total_umi[a$high_mito],a$mito_pct[a$high_mito],pch=17,cex=.65,col=red)
    text(min(a$total_umi),t$max_mito,labels=sprintf(' %.1f%%',t$max_mito),adj=c(0,-.4),cex=.8)
  }
  mtext('High mitochondrial fraction: flag the cell, do not diagnose its cause',side=3,outer=TRUE,line=.6,font=2,cex=1.1)
  mtext('Different samples have different cutoffs. A flag is not a direct viability measurement.',side=1,outer=TRUE,line=.3,cex=.87)
  dev.off()

  open_plot('04_before_after.png',1700,800)
  par(mfrow=c(1,2),mar=c(5,5.5,3.5,1.5),oma=c(1.2,0,0,0))
  xr<-range(q$total_umi);yr<-range(q$mito_pct)
  plot(q$total_umi,q$mito_pct,log='x',pch=16,cex=.4,col=adjustcolor(gray,.45),xlim=xr,ylim=yr,
    xlab='Total UMIs',ylab='Mitochondrial %',main=paste('Before:',nrow(q),'cells'))
  points(q$total_umi[q$exclude_primary],q$mito_pct[q$exclude_primary],pch=17,cex=.65,col=red)
  plot(q$total_umi,q$mito_pct,log='x',type='n',xlim=xr,ylim=yr,
    xlab='Total UMIs',ylab='Mitochondrial %',main=paste('After:',sum(!q$exclude_primary),'retained'))
  points(q$total_umi[q$exclude_primary],q$mito_pct[q$exclude_primary],pch=1,cex=.65,col='#D5BEC3')
  points(q$total_umi[!q$exclude_primary],q$mito_pct[!q$exclude_primary],pch=16,cex=.4,col=adjustcolor(teal,.45))
  mtext('Identical axes. Faint open circles on the right mark removed cells for orientation only; they are not retained.',side=1,outer=TRUE,line=.3,cex=.84)
  dev.off()

  open_plot('05_review_metrics.png',1700,1050)
  par(mfrow=c(2,2),mar=c(4.6,5.2,3,1.5),oma=c(1.2,0,1,0))
  plot(q$total_umi,q$doublet_score,log='x',pch=16,cex=.38,col=adjustcolor(gray,.5),
    xlab='Total UMIs',ylab='scDblFinder score',main='Predicted doublets are not simply high counts')
  points(q$total_umi[q$predicted_doublet],q$doublet_score[q$predicted_doublet],pch=16,cex=.42,col=adjustcolor(purple,.65))
  plot(q$mito_pct,q$stress_score,pch=16,cex=.38,col=adjustcolor(gray,.5),
    xlab='Mitochondrial %',ylab='Exploratory stress-panel score',main='Stress-associated expression: review, do not auto-delete')
  points(q$mito_pct[q$review_stress],q$stress_score[q$review_stress],pch=17,cex=.7,col=orange)
  points(q$mito_pct[q$high_mito],q$stress_score[q$high_mito],pch=1,cex=.6,col=red)
  plot(q$total_umi,q$top_gene_pct,log='x',pch=16,cex=.38,col=adjustcolor(gray,.5),
    xlab='Total UMIs',ylab='UMIs in the most abundant gene (%)',main='Concentrated expression is not automatically contamination')
  points(q$total_umi[q$exclude_primary],q$top_gene_pct[q$exclude_primary],pch=17,cex=.5,col=red)
  dtab<-rbind('Assumed 2%'=vapply(ids,function(s)sum(q$doublet_assumed_2pct[q$sample_id==s]),integer(1)),
             'Assumed 8%'=vapply(ids,function(s)sum(q$doublet_assumed_8pct[q$sample_id==s]),integer(1)),
             'Unknown rate'=vapply(ids,function(s)sum(q$predicted_doublet[q$sample_id==s]),integer(1)))
  barplot(dtab,beside=TRUE,col=c('#D9D2E8','#AA98C6',purple),border=NA,names.arg=ids,las=2,
     main='Doublet calls depend on rate assumptions',ylab='Predicted doublets',cex.names=.7,
     ylim=c(0,max(dtab)*1.32))
  legend('topright',rownames(dtab),fill=c('#D9D2E8','#AA98C6',purple),bty='n',cex=.72,ncol=2)
  mtext('scDblFinder panels reuse the prior executed results; core metrics and stress summaries are recomputed from counts.',side=1,outer=TRUE,line=.2,cex=.78)
  dev.off()

  open_plot('06_overlap.png',1500,850)
  par(mfrow=c(1,2),mar=c(6.7,11.8,3,1.2))
  labs<-c('Low UMI','Few genes','High mitochondrial %','High complexity (review)','Stress-high (review)','Doublet prediction (review)')
  z<-as.matrix(q[,counts$flag]); o<-order(q$sample_id,!q$exclude_primary,!q$predicted_doublet,!q$review_stress)
  image(seq_len(nrow(q)),seq_len(ncol(z)),z[o,ncol(z):1],axes=FALSE,col=c('#F4F6F8',teal),
    xlab='All deposited cells, grouped by sample and flags',ylab='',main='Multiple flags can identify the same cell',useRaster=TRUE)
  axis(2,at=seq_len(ncol(z)),labels=rev(labs),las=1,tick=FALSE,cex.axis=.77)
  axis(1);box(col='#DCE5E9')
  par(mar=c(6.7,11.8,3,1.2))
  bp<-barplot(rev(counts$cells),horiz=TRUE,names.arg=rev(labs),las=1,col=rev(c(rep(red,3),rep(teal,3))),
      border=NA,xlim=c(0,max(counts$cells)*1.3),main='Count each flag; do not add them',xlab='Cells flagged',cex.names=.77)
  text(rev(counts$cells),bp,labels=rev(counts$cells),pos=4,cex=.85)
  dev.off()

  open_plot('07_retention.png',1600,850)
  par(mfrow=c(1,2),mar=c(6,5,3.5,1))
  tab<-rbind('Retained'=retention$retained-retention$review_among_retained,
        'Retained; review'=retention$review_among_retained,'Excluded'=retention$excluded)
  barplot(tab,names.arg=retention$sample_id,col=c(teal,'#CEB77E',red),border=NA,las=2,
    ylab='Cells',main='Primary policy: retain, review, exclude',cex.names=.8,ylim=c(0,max(retention$input)*1.25))
  legend('topright',rownames(tab),fill=c(teal,'#CEB77E',red),bty='n',cex=.8)
  fixed10 <- q$total_umi<500 | q$detected_genes<200 | q$mito_pct>10
  fixed5 <- q$total_umi<500 | q$detected_genes<200 | q$mito_pct>5
  n<-c(sum(!q$exclude_primary),sum(!q$exclude_plus_doublets),sum(!fixed10),sum(!fixed5))
  bp<-barplot(n,names.arg=c('Primary\n3 MAD','Primary +\npred. doublets','Fixed\n10% mito','Fixed\n5% mito'),
    col=c(teal,purple,'#B8A98B','#A18D66'),border=NA,ylim=c(0,11000),ylab='Cells retained',
    main='Policy choice changes the retained dataset',cex.names=.83)
  text(bp,n+300,format(n,big.mark=','),cex=.9)
  abline(h=nrow(q),lty=3,col=gray)
  dev.off()
}
