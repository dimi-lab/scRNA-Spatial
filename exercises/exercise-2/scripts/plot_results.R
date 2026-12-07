# Plotting helpers use only base R graphics. One dataset, consistent palettes.
make_palettes <- function(meta) {
  patients <- unique(meta$sample_id)
  types <- c('Cancer epithelial-like','Fibroblast-like','Endothelial-like',
             'Macrophage/myeloid-like','Plasma-B-cell-like','T-cell-like','Unresolved')
  list(patient=setNames(c('#216A78','#D57A34','#71559F','#529552','#C65473','#A78E32'),patients),
       type=setNames(c('#BE5265','#548E48','#4B83B1','#D69A35','#8063AA','#168A83','#C5C8CC'),types),
       group=c('Tumor-like'='#BE5265','Non-tumor-like'='#287C83','Unknown'='#C5C8CC'))
}

open_plot <- function(path,width=1500,height=1000) {
  png(path,width=width,height=height,res=150,type='cairo')
  par(family='sans',las=1,fg='#233343',col.axis='#485565',col.lab='#233343',
      col.main='#233343',cex=1,mar=c(4.5,4.5,3.6,1.2))
}

plot_embedding <- function(coords, meta, color_by='sample_id', palette,
                           main='', axes=c('Dimension 1','Dimension 2')) {
  values <- meta[[color_by]]
  point_color <- palette[values]
  # Unresolved points go down first; labels do not change any coordinates.
  draw <- order(values != 'Unresolved' & values != 'Unknown')
  par(mar=c(4.5,4.5,3.6,12.5))
  plot(coords[,1:2],type='n',xlab=axes[1],ylab=axes[2],main=main,
       cex.main=1.05,bty='l')
  points(coords[draw,1],coords[draw,2],pch=16,cex=0.35,
         col=adjustcolor(point_color[draw],alpha.f=0.68))
  usr <- par('usr')
  legend(usr[2]+.035*diff(usr[1:2]),usr[4],xjust=0,yjust=1,
         legend=names(palette),col=palette,
         pch=16,bty='n',cex=0.73,xpd=NA,pt.cex=1.2)
  mtext(sprintf('Same %s cells; colors are annotations, not clustering inputs',
                format(nrow(meta),big.mark=',')),side=3,line=0.3,cex=0.67)
}

# Both heatmaps use the before-view's gene mean and SD, and the same color limits.
# Row-standardization is DISPLAY ONLY. Trees use 30-dimensional PCA distances.
plot_tree_heatmap <- function(hm, stage, palettes, file) {
  z0 <- hm$before
  mu <- rowMeans(z0); sd0 <- apply(z0,1,sd)
  sd0[sd0==0] <- 1
  z <- sweep(sweep(hm[[stage]],1,mu,'-'),1,sd0,'/')
  tr <- hm$trees[[stage]]; ord <- tr$order
  z <- z[,ord,drop=FALSE]
  z[] <- pmax(-3,pmin(3,z))
  md <- hm$metadata[ord,,drop=FALSE]
  open_plot(file,1700,1350)
  layout(matrix(1:7,ncol=1),heights=c(2.1,.36,.36,.36,6.5,.85,1.8))
  par(cex=1)
  par(mar=c(0.1,5.5,2.3,2.0))
  plot(as.dendrogram(tr),leaflab='none',axes=FALSE,
       main=if(stage=='before') 'Before: normalized expression' else 'After: sample-mean adjustment',
       xaxs='i',yaxs='i',cex.main=1.15)
  strip <- function(values,pal,title) {
    par(mar=c(0,5.5,0,2.0))
    plot.new();plot.window(xlim=c(.5,length(values)+.5),ylim=c(0,1),xaxs='i',yaxs='i')
    rect(seq_along(values)-.5,0,seq_along(values)+.5,1,col=pal[values],border=NA)
    mtext(title,2,line=.6,las=1,cex=.70)
  }
  strip(md$comparison_group,palettes$group,'Group')
  strip(md$inferred_cell_type,palettes$type,'Type')
  strip(md$sample_id,palettes$patient,'Patient')
  par(mar=c(2.3,5.5,0.1,2.0))
  image(seq_len(ncol(z)),seq_len(nrow(z)),t(z[nrow(z):1,,drop=FALSE]),
        col=colorRampPalette(c('#204F78','#F7F7F7','#AF3D50'))(101),zlim=c(-3,3),
        axes=FALSE,xlab='Same frozen 500 tumor-like + 500 non-tumor-like cells',ylab='',
        useRaster=TRUE)
  axis(2,at=seq_len(nrow(z)),labels=rev(hm$gene_symbols),las=1,cex.axis=.74,tick=FALSE)
  par(mar=c(1.4,5.5,0,2.0))
  image(seq(-3,3,length.out=101),1,matrix(seq(-3,3,length.out=101),ncol=1),
        col=colorRampPalette(c('#204F78','#F7F7F7','#AF3D50'))(101),
        axes=FALSE,xlab='',ylab='')
  axis(1,at=c(-3,0,3),labels=c('-3 or lower','Baseline row mean','+3 or higher'),cex.axis=.7)
  mtext('Baseline gene SD units; clipping for display only',side=3,line=-.5,cex=.65)
  par(mar=c(.1,5.5,1,2));plot.new()
  legend(.0,1,legend=names(palettes$type),col=palettes$type,pch=15,
         title='Inherited type',bty='n',cex=.65,xjust=0,yjust=1)
  legend(.49,1,legend=names(palettes$patient),col=palettes$patient,pch=15,
         title='Patient',bty='n',cex=.65,xjust=0,yjust=1)
  legend(.76,1,legend=names(palettes$group),col=palettes$group,pch=15,
         title='Inherited group',bty='n',cex=.65,xjust=0,yjust=1)
  dev.off()
}

plot_exercise2 <- function(result,out='output') {
  fig <- file.path(out,'figures'); dir.create(fig,recursive=TRUE,showWarnings=FALSE)
  pal <- make_palettes(result$metadata)
  # 1. Variance explained by PCA, with a common 0-based axis.
  open_plot(file.path(fig,'pca_variance.png'),1400,800)
  a <- result$pca$before$variance_fraction * 100
  b <- result$pca$after$variance_fraction * 100
  plot(seq_along(a),a,type='b',pch=16,cex=.75,col='#216A78',
       ylim=c(0,max(a,b)*1.1),xlab='Principal component',ylab='Variance explained (%)',
       main='PCA: what is retained in 30 dimensions?',bty='l')
  lines(seq_along(b),b,type='b',pch=17,col='#D57A34',cex=.75)
  legend('topright',legend=c(sprintf('Before: %.1f%% in PCs 1-30',sum(a)),
           sprintf('After: %.1f%% in PCs 1-30',sum(b))),col=c('#216A78','#D57A34'),
           lty=1,pch=c(16,17),bty='n',cex=.87)
  mtext('Each percentage uses the total variance of its own representation.',3,line=.2,cex=.7)
  dev.off()
  # 2. Six embeddings, each exported with two different annotations.
  for(stage in c('before','after')) for(method in c('PCA','TSNE','UMAP')) {
    xy <- result$reduced[[stage]][[method]]
    ax <- if(method=='PCA') c('PC 1','PC 2') else paste(method,c('1','2'))
    for(color in c('patient','type')) {
      open_plot(file.path(fig,paste0(tolower(method),'_',stage,'_',color,'.png')))
      plot_embedding(xy,result$metadata,
          color_by=if(color=='patient')'sample_id' else 'inferred_cell_type',
          palette=pal[[color]],
          main=paste(if(stage=='before') 'Before' else 'After',method,sep=' | '),axes=ax)
      dev.off()
    }
  }
  # 3. Metadata context - recovered cells, not tissue proportions.
  open_plot(file.path(fig,'patient_composition.png'),1500,900)
  par(mar=c(4.8,4.4,3.3,13))
  tab <- table(factor(result$metadata$inferred_cell_type,levels=names(pal$type)),
               factor(result$metadata$sample_id,levels=names(pal$patient)))
  barplot(prop.table(tab,2)*100,col=pal$type,border=NA,
        ylab='Retained cells (%)',xlab='Patient / sample',
        main='Cell-type teaching labels differ in frequency across patients',cex.names=.85)
  usr <- par('usr')
  legend(usr[2]+.035*diff(usr[1:2]),usr[4],xjust=0,yjust=1,
         legend=rownames(tab),fill=pal$type,border=NA,
         bty='n',cex=.73,xpd=NA)
  mtext('Unresolved cells remain unresolved. These are recovered-cell proportions.',3,line=.2,cex=.65)
  dev.off()
  # 4. Depth versus leading PC, without promoting it to a technical-only covariate.
  open_plot(file.path(fig,'pca_library_depth.png'),1500,800)
  par(mfrow=c(1,2),mar=c(4.4,4.3,3.0,1))
  for(stage in c('before','after')) {
    xy <- result$reduced[[stage]]$PCA
    plot(log10(result$metadata$total_umi),xy[,1],pch=16,cex=.35,
         col=adjustcolor(pal$patient[result$metadata$sample_id],.6),
         main=paste('PC 1 vs library depth:',stage),xlab='log10(original total UMIs)',ylab='PC 1')
    r <- cor(log10(result$metadata$total_umi),xy[,1])
    mtext(sprintf('Pearson r = %.3f; depth can reflect biology and measurement',r),3,line=.2,cex=.62)
  }
  dev.off()
  # 5. Historical 1,000-cell display subset; no new labels are created.
  for(stage in c('before','after')) plot_tree_heatmap(result$heatmaps,stage,pal,
                  file.path(fig,paste0('hierarchical_',stage,'.png')))
  # 6. One common PCA basis separates a data change from a refitted-axis change.
  # Only the first two refitted PCs appear in normal embedding plots.
  for(method in names(result$sensitivity)) {
    open_plot(file.path(fig,paste0('sensitivity_',tolower(method),'.png')))
    xy <- result$sensitivity[[method]]
    plot_embedding(xy,result$heatmaps$metadata,'sample_id',pal$patient,
       main=paste('Fixed 1,000-cell subset:',method),
       axes=if(grepl('TSNE',method))c('t-SNE 1','t-SNE 2') else c('UMAP 1','UMAP 2'))
    dev.off()
  }
  write.csv(data.frame(patient=colnames(tab),t(tab)),file.path(out,'tables/patient_type_counts.csv'),
            row.names=FALSE)
  write.csv(data.frame(representation=c('before','after'),
    PC1_UMI_r=vapply(c('before','after'),function(s)
      cor(result$pca[[s]]$scores[,1],log10(result$metadata$total_umi)),numeric(1))),
    file.path(out,'tables/depth_diagnostics.csv'),row.names=FALSE)
  invisible(fig)
}
