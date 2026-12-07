# Base-R plotting helpers; all expression colors use original log-CPM.
class_palette <- function() c(Epithelial='#b75453',T='#397bad',B='#8766a5',
  Plasma='#b3679a',Myeloid='#b08025',Fibroblast='#477e58',Endothelial='#2e8b91',
  NK_ILC='#6a82b4',Mast='#876653',Mesothelial='#7e8544',Unresolved='#a9aeb2',
  Unassigned='#b9bec1',Ambiguous='#da9c43')
pretty_class <- function(x) gsub('_',' / ',x,fixed=TRUE)
seq_palette <- function(n=100) colorRampPalette(c('#e4eff2','#78b2bd','#246e83','#123342'))(n)
fig_save <- function(file,expr,width=1600,height=1050) {
  png(file,width=width,height=height,res=160); on.exit(dev.off())
  par(family='sans',cex=.92,mgp=c(2.2,.65,0),las=1,bty='l')
  eval.parent(substitute(expr))
}
plot_category <- function(xy,labels,title,axes=c('t-SNE 1','t-SNE 2')) {
  pal<-class_palette(); missing<-setdiff(unique(labels),names(pal))
  if(length(missing)) pal<-c(pal,setNames(hcl.colors(length(missing),'Dark 3'),missing))
  par(mar=c(4.5,4.5,3.5,10.5),xpd=NA)
  plot(xy,pch=16,cex=.38,col=adjustcolor(pal[labels],alpha.f=.65),
       xlab=axes[1],ylab=axes[2],main=title)
  labs<-names(pal)[names(pal)%in%labels]
  legend('topright',inset=c(-.33,0),legend=paste0(pretty_class(labs),'  (',
    tabulate(match(labels,labs),nbins=length(labs)),')'),pch=16,col=pal[labs],bty='n',cex=.78)
}
plot_gene <- function(xy,values,title,axes=c('t-SNE 1','t-SNE 2'),limit=NULL,
                      color_label='Color: original log2(CPM + 1); top 2% clipped for display only') {
  if(is.null(limit)) limit<-if(any(values>0,na.rm=TRUE))
    unname(quantile(values[is.finite(values)&values>0],.98)) else 1
  if(!is.finite(limit)||limit<=0) limit<-1
  par(mar=c(4.5,4.5,4.0,3),xpd=FALSE)
  plot(xy,type='n',xlab=axes[1],ylab=axes[2],main=title)
  na<-!is.finite(values);z<-!na&values==0;pos<-which(!na&values>0)
  points(xy[na,,drop=FALSE],pch=3,col='#c5c5c5',cex=.35)
  points(xy[z,,drop=FALSE],pch=16,col='#d7dde0',cex=.35)
  pos<-pos[order(values[pos])]
  ix<-pmax(1,pmin(100,1+floor(99*values[pos]/limit)))
  points(xy[pos,,drop=FALSE],pch=16,cex=.44,col=seq_palette()[ix])
  legend('topright',legend=c('Not detected',paste0('High (>= ',round(limit,1),')'),
    if(any(na))'Unavailable in sample'),pch=c(16,16,if(any(na))3),
    col=c('#c0c7cc',tail(seq_palette(),1),if(any(na))'#999999'),cex=.7,bty='n')
  mtext(color_label,side=3,line=.3,cex=.72,col='#536471')
}
plot_dot <- function(signature,genes,title,limit) {
  g<-genes[genes%in%rownames(signature$mean)]; m<-signature$mean[g,,drop=FALSE]
  d<-signature$detection[g,,drop=FALSE]; types<-colnames(m)
  par(mar=c(9,10,4,3),xpd=FALSE)
  plot(NA,xlim=c(.5,length(g)+.5),ylim=c(.3,length(types)+1.1),
       xlab='',ylab='',axes=FALSE,main=title)
  abline(h=seq_along(types),col='#e7ecef',lwd=.6)
  abline(v=seq_along(g),col='#f0f3f5',lwd=.6)
  for(i in seq_along(g))for(j in seq_along(types)) {
    y<-length(types)+1-j
    if(!is.finite(m[i,j])) points(i,y,pch=4,col='#9b9b9b',cex=.8)
    else if(d[i,j]>0) points(i,y,pch=21,bg=seq_palette()[max(1,min(100,1+floor(99*m[i,j]/limit)))],
                          col='#445563',lwd=.25,cex=3*sqrt(d[i,j]))
  }
  axis(1,at=seq_along(g),labels=g,las=2,tick=FALSE,cex.axis=.68)
  axis(2,at=rev(seq_along(types)),labels=pretty_class(types),las=1,tick=FALSE,cex.axis=.83)
  legend('topleft',inset=c(0,0),legend=c('25%','50%','100%','Unavailable'),
    pch=c(21,21,21,4),pt.cex=c(3*sqrt(.25),3*sqrt(.5),3,1),pt.bg='#78b2bd',
    horiz=TRUE,bty='n',cex=.74)
  mtext(paste0('Dot area: detection fraction. Color: mean log-CPM (0 to ',round(limit,1),'). Equal patient weight.'),
    side=1,line=7.2,cex=.8)
}
plot_correlation <- function(cmp) {
  z<-cmp$correlation;nr<-nrow(z);nc<-ncol(z)
  par(mar=c(8,10,4,3)); pal<-hcl.colors(101,'Blue-Red 3',rev=TRUE)
  image(seq_len(nc),seq_len(nr),t(z[nr:1,,drop=FALSE]),col=pal,zlim=c(-1,1),
        xlab='',ylab='',axes=FALSE,main='Do signatures resemble the corresponding lineage in Study B?')
  axis(1,at=seq_len(nc),labels=pretty_class(colnames(z)),las=2,tick=FALSE,cex.axis=.85)
  axis(2,at=seq_len(nr),labels=paste0('A: ',pretty_class(rownames(z)[nr:1])),las=1,tick=FALSE,cex.axis=.9)
  for(i in seq_len(nr))for(j in seq_len(nc))text(j,nr+1-i,formatC(z[i,j],digits=2,format='f'),
                                              cex=.8,col=if(abs(z[i,j])>.65)'white' else '#162e3c')
  mtext(paste0('Spearman correlation across ',length(cmp$genes),' check-only genes; not classification accuracy.'),side=1,line=6,cex=.8)
}
plot_signature_tree <- function(sa,sb,genes) {
  z<-cbind(sa$mean[genes,colnames(sa$mean)!='Unresolved',drop=FALSE],sb$mean[genes,,drop=FALSE])
  colnames(z)<-c(paste0('A: ',colnames(sa$mean)[colnames(sa$mean)!='Unresolved']),paste0('B: ',colnames(sb$mean)))
  z<-t(scale(t(z)));z[!is.finite(z)]<-0
  hc<-hclust(dist(t(z)),method='ward.D2')
  par(mar=c(9,4,3,2));plot(hc,main='Hierarchical similarity of patient-balanced profiles',
    sub='',xlab='',ylab='Ward height (gene-standardized log-CPM)',hang=-1,cex=.75)
}
plot_gradients <- function(inp,res,dir) {
  g<-res$gradient; idx<-g$indices; co<-inp$A$coordinates$after
  # These are views of the same full-cohort coordinates, not new subset embeddings.
  fig_save(file.path(dir,'gradient_PCA.png'),
    plot_gene(co$PCA[idx,1:2],g$cells$score,'Contractile expression within fibroblast-like cells',c('Adjusted PC1','Adjusted PC2'),
      color_label='Color: mean ACTA2 / TAGLN log-CPM; top 2% clipped for display only'))
  fig_save(file.path(dir,'gradient_TSNE.png'),
    plot_gene(co$TSNE[idx,],g$cells$score,'Same cells and same score on t-SNE',c('Adjusted t-SNE 1','Adjusted t-SNE 2'),
      color_label='Color: mean ACTA2 / TAGLN log-CPM; top 2% clipped for display only'))
  fig_save(file.path(dir,'gradient_check.png'),{
    d<-g$cells; pat<-sort(unique(d$sample_id));pal<-setNames(hcl.colors(length(pat),'Dark 3'),pat)
    par(mar=c(4.5,4.5,4,9),xpd=NA)
    plot(d$score,d$MYL9,pch=16,cex=.55,col=adjustcolor(pal[d$sample_id],alpha.f=.6),
      xlab='Mean log-CPM of ACTA2 and TAGLN',ylab='MYL9 log-CPM (not used in the score)',
      main='Check a companion gene without building it into the score')
    legend('topright',inset=c(-.29,0),legend=pat,col=pal,pch=16,bty='n',cex=.8)
  })
  fig_save(file.path(dir,'gradient_patient.png'),{
    d<-g$cells;pat<-sort(unique(d$sample_id));pal<-setNames(hcl.colors(length(pat),'Dark 3'),pat)
    par(mar=c(6,4.5,3,2))
    boxplot(score~sample_id,data=d,outline=FALSE,col=adjustcolor(pal,alpha.f=.35),
      xlab='',ylab='ACTA2 / TAGLN mean log-CPM',main='Patient identity can explain an apparent gradient',las=2)
    set.seed(6603);stripchart(score~sample_id,data=d,vertical=TRUE,method='jitter',add=TRUE,
      pch=16,cex=.28,col=adjustcolor(pal,alpha.f=.6))
  })
}
plot_exercise3 <- function(inp,res,out) {
  dir<-file.path(out,'figures');dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  genes<-c('EPCAM','KRT18','KRT19','PAX8','MUC16','PTPRC','CD3D','TRAC','NKG7',
    'MS4A1','CD79A','MZB1','JCHAIN','LYZ','LST1','CD74','HLA-DRA','COL1A1','DCN',
    'PECAM1','VWF','CALB2','UPK3B','ACTA2','TAGLN','MYL9')
  lim<-max(c(res$A_signature$mean[genes,],res$B_signature$mean[genes,]),na.rm=TRUE)
  fig_save(file.path(dir,'signature_A.png'),plot_dot(res$A_signature,genes,
    'Study A: inherited teaching labels',lim),width=1900,height=1050)
  fig_save(file.path(dir,'signature_B.png'),plot_dot(res$B_signature,genes,
    'Study B: deposited labels, harmonized to broad groups',lim),width=1900,height=1200)
  fig_save(file.path(dir,'signature_comparison.png'),plot_correlation(res$comparison),width=1600,height=1050)
  fig_save(file.path(dir,'signature_tree.png'),plot_signature_tree(res$A_signature,res$B_signature,res$comparison$genes))
  fig_save(file.path(dir,'labels_inherited.png'),plot_category(inp$A$coordinates$after$TSNE,
    inp$A$metadata$teaching_group,'Study A: inherited labels; post-adjustment t-SNE'))
  fig_save(file.path(dir,'labels_automatic.png'),plot_category(inp$A$coordinates$after$TSNE,
    res$automatic$calls$automatic_label,'Study A: automatic reference-match proposals'))
  for(g in c('EPCAM','CD3D','LYZ','COL1A1','CD74','PECAM1'))
    fig_save(file.path(dir,paste0('gene_',g,'.png')),
             plot_gene(inp$A$coordinates$after$TSNE,inp$A$expression[g,],paste0(g,': check the measured expression')))
  fig_save(file.path(dir,'automatic_uncertainty.png'),{
    cl<-res$automatic$calls;ok<-is.finite(cl$reference_similarity)&is.finite(cl$margin)
    par(mar=c(4.5,4.5,3,2));pal<-class_palette()
    plot(cl$reference_similarity[ok],cl$margin[ok],pch=16,cex=.4,
      col=adjustcolor(pal[cl$automatic_label[ok]],alpha.f=.55),
      xlab='Best reference Spearman similarity',ylab='Best minus runner-up similarity',
      main='High similarity alone does not guarantee a unique match')
    abline(v=.30,h=.05,lty=2,col='#566675')
  })
  plot_gradients(inp,res,dir)
  invisible(NULL)
}
