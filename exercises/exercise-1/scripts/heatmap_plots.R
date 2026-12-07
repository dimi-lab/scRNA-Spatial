# Base-R figures only; no HTML renderer or external plotting library.
plot_heatmap <- function(x,metadata,hc,file,title,units,zlim,order_fixed=NULL) {
  if (grepl('\\.png$',file)) {
    png(file,width=1824,height=1068,res=120,pointsize=11,type=if(capabilities('cairo')) 'cairo' else getOption('bitmapType'),bg='white')
  } else svg(file,width=15.2,height=8.9,pointsize=11,bg='white')
  on.exit(dev.off())
  o <- if(is.null(order_fixed)) hc$order else order_fixed
  m <- metadata[o,,drop=FALSE]; n<-ncol(x); p<-nrow(x)
  group_col <- c('Tumor-like'='#A64F46','Non-tumor-like'='#287F7A')
  types <- sort(unique(metadata$inferred_cell_type))
  type_col <- setNames(hcl.colors(length(types),'Dark 3'),types)
  pats <- sort(unique(metadata$sample_id)); pat_col<-setNames(hcl.colors(length(pats),'Set 2'),pats)
  pal<-colorRampPalette(c('#F7F9FC','#CCDDEC','#75A7CA','#346FA2','#153756'))(120)
  depth_pal<-colorRampPalette(c('#F4F1E8','#8D866D','#272820'))(120)
  dr<-range(log10(metadata$full_library_umi)); depth<-log10(m$full_library_umi)
  depth_i<-pmax(1,pmin(120,1+floor(119*(depth-dr[1])/diff(dr))))
  layout(matrix(1:8,8,1),heights=c(1.35,.24,.24,.24,.24,4.15,.70,1.25))
  par(cex=1,mar=c(0,10,3.2,1.5),fg='#293A47',col.axis='#293A47',col.main='#172C3C')
  if(is.null(order_fixed)) {
    plot(as.dendrogram(hc),leaflab='none',axes=FALSE,xlim=c(.5,n+.5),xaxs='i',main=title,cex.main=1.18)
    mtext('Euclidean distance; Ward.D2. Annotation labels are not used to build the tree.',side=3,line=.15,cex=.72)
  } else {
    plot.new(); title(main=title,cex.main=1.18)
    text(.5,.38,'Same column order as BEFORE; no re-clustering in this view.',cex=.9)
  }
  strip<-function(cols,label) {
    par(mar=c(0,10,0,1.5));plot.new()
    plot.window(xlim=c(.5,n+.5),ylim=c(0,1),xaxs='i',yaxs='i')
    rect(seq_len(n)-.5,0,seq_len(n)+.5,1,col=cols,border=NA)
    mtext(label,side=2,line=.6,las=1,cex=.79)
  }
  strip(group_col[m$comparison_group],'Inferred group')
  strip(type_col[m$inferred_cell_type],'Inferred type')
  strip(pat_col[m$sample_id],'Patient')
  strip(depth_pal[depth_i],'Original UMI depth')
  par(mar=c(.5,10,.1,1.5))
  image(seq_len(n),seq_len(p),t(x[p:1,o,drop=FALSE]),col=pal,zlim=zlim,
        xlab='',ylab='',axes=FALSE,useRaster=TRUE,xaxs='i',yaxs='i')
  axis(2,at=seq_len(p),labels=rownames(x)[p:1],las=1,tick=FALSE,cex.axis=.9)
  box(col='#CBD5DD')
  par(mar=c(2.6,10,.3,6.2))
  image(seq(zlim[1],zlim[2],length.out=120),1,matrix(seq(zlim[1],zlim[2],length.out=120),ncol=1),
    col=pal,xlab='',ylab='',axes=FALSE,useRaster=TRUE)
  axis(1,cex.axis=.8); mtext(units,side=1,line=1.7,cex=.85)
  par(mar=c(0,1,0,1)); plot.new()
  legend('topleft',legend=paste(names(group_col),'(inferred)'),fill=group_col,bty='n',horiz=TRUE,cex=.82)
  legend('topright',legend=pats,fill=pat_col,bty='n',ncol=3,cex=.75)
  legend('bottomleft',legend=types,fill=type_col,bty='n',ncol=3,cex=.76)
  text(.98,.39,sprintf('Depth: log10(full-library UMIs)\n%.2f (light) to %.2f (dark)',dr[1],dr[2]),adj=c(1,.5),cex=.75)
}


make_heatmap_plots <- function(z,hc,m,panel,metrics,ref,out) {
  common <- c(0,max(z$before,z$after))
  specs<-list(
    list('before','01_before.svg','Before: no library-size normalization','log2(UMI + 1)',common,NULL),
    list('after','02_after.svg','After: library-size normalization','log2(counts at median depth + 1)',common,NULL),
    list('after','03_after_fixed_order.svg','After: retain the BEFORE column order','log2(counts at median depth + 1)',common,hc$before$order),
    list('raw','04_raw.svg','Literal unnormalized UMI counts','Observed UMI counts',c(0,max(z$raw)),NULL),
    list('logcpm','05_logcpm.svg','After: strict log-CPM representation','log2(CPM + 1)',c(0,max(z$logcpm)),NULL))
  for(s in specs) {
    plot_heatmap(z[[s[[1]]]],m,hc[[s[[1]]]],file.path(out,'figures',s[[2]]),s[[3]],s[[4]],s[[5]],s[[6]])
    plot_heatmap(z[[s[[1]]]],m,hc[[s[[1]]]],file.path(out,'figures',sub('svg$','png',s[[2]])),s[[3]],s[[4]],s[[5]],s[[6]])
  }
  invisible(NULL)
}
