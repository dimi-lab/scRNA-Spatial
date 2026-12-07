# Optional base-R HTML builder. Not required for the student workflow.
html_escape <- function(x) {
  x<-gsub('&','&amp;',as.character(x),fixed=TRUE)
  x<-gsub('<','&lt;',x,fixed=TRUE);x<-gsub('>','&gt;',x,fixed=TRUE);x
}
html_table <- function(x, digits=3) {
  x<-as.data.frame(x,check.names=FALSE)
  for(j in seq_len(ncol(x))) if(is.numeric(x[[j]])) x[[j]]<-format(round(x[[j]],digits),trim=TRUE)
  header<-paste0('<th>',html_escape(names(x)),'</th>',collapse='')
  rows<-vapply(seq_len(nrow(x)),function(i) paste0('<tr>',paste0('<td>',html_escape(unlist(x[i,,drop=FALSE])),'</td>',collapse=''),'</tr>'),character(1))
  paste0('<div class="table-wrap"><table><thead><tr>',header,'</tr></thead><tbody>',paste(rows,collapse=''),'</tbody></table></div>')
}
base64_raw <- function(r) {
  alphabet<-strsplit('ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/','',fixed=TRUE)[[1]]
  n<-length(r);pad<-(3-n%%3)%%3;r<-c(as.integer(r),rep(0L,pad));m<-matrix(r,nrow=3)
  code<-rbind(bitwShiftR(m[1,],2),bitwShiftL(bitwAnd(m[1,],3),4)+bitwShiftR(m[2,],4),
              bitwShiftL(bitwAnd(m[2,],15),2)+bitwShiftR(m[3,],6),bitwAnd(m[3,],63))
  z<-alphabet[as.vector(code)+1L];if(pad>0)z[(length(z)-pad+1):length(z)]<-'='
  paste0(z,collapse='')
}
figure_html <- function(file,caption) {
  r<-readBin(file,'raw',n=file.info(file)$size)
  paste0('<figure><img alt="',html_escape(caption),'" src="data:image/png;base64,',base64_raw(r),'">',
         '<figcaption>',html_escape(caption),'</figcaption></figure>')
}
json_encode <- function(x) {
  if(is.null(x))return('null')
  if(is.list(x)) {
    values<-vapply(x,json_encode,character(1))
    if(!is.null(names(x)))return(paste0('{',paste(paste0(encodeString(names(x),quote='"'),':',values),collapse=','),'}'))
    return(paste0('[',paste(values,collapse=','),']'))
  }
  if(is.character(x)) v<-ifelse(is.na(x),'null',encodeString(x,quote='"'))
  else if(is.logical(x))v<-ifelse(is.na(x),'null',ifelse(x,'true','false'))
  else v<-ifelse(is.finite(x),format(x,digits=7,trim=TRUE,scientific=FALSE),'null')
  if(length(x)==1)return(v)
  paste0('[',paste(v,collapse=','),']')
}
build_report <- function(root='.',out='exercise3.html') {
  source(file.path(root,'exercise3.R'),local=TRUE)
  x<-read_exercise3(root);r<-readRDS(file.path(root,'output/data/exercise3_results.rds'))
  f<-function(n,cap)figure_html(file.path(root,'output/figures',n),cap)
  supA<-cbind(study='A',r$A_signature$support);supB<-cbind(study='B',r$B_signature$support)
  mv<-r$A_signature$mean[c('EPCAM','CD3D','LYZ','COL1A1'),,drop=FALSE]
  auto<-as.data.frame(table(r$metadata$automatic_label),stringsAsFactors=FALSE);names(auto)<-c('Automatic proposal','Cells')
  bdiff<-r$B_metadata$metadata_umi_difference
  cmp<-r$comparison$correlation
  cols<-lapply(c('before','after'),function(branch){
    z<-x$A$coordinates[[branch]];setNames(lapply(z,function(v)list(x=round(v[,1],4),y=round(v[,2],4))),names(z))
  });names(cols)<-c('before','after')
  payload<-list(ids=r$metadata$cell_id,patient=r$metadata$sample_id,inherited=r$metadata$teaching_group,
    automatic=r$metadata$automatic_label,best=r$metadata$best_reference,
    similarity=round(r$metadata$reference_similarity,4),margin=round(r$metadata$margin,4),
    reason=r$metadata$automatic_reason,doublet=r$metadata$predicted_doublet,
    genes=x$panel$gene,roles=as.list(setNames(x$panel$role,x$panel$gene)),
    expression=setNames(lapply(seq_len(nrow(x$A$expression)),function(i)round(x$A$expression[i,],3)),rownames(x$A$expression)),coords=cols)
  cd74<-r$A_signature$detection['CD74',]
  gtab<-r$gradient$by_patient; gdisp<-gtab[,c('patient','n_cells','rho_check_gene_MYL9','rho_library_depth')]
  sources<-read.csv(file.path(root,'data/metadata/sources.csv'))
  src<-paste0('<p class="reference"><strong>',sources$source_id,': </strong><a href="',sources$url,'">',
      html_escape(sources$title),'</a>. ',html_escape(sources$use),'</p>',collapse='')
  replacements<-list(
    INPUT_TABLE=html_table(data.frame(Input=c('A: GSE147082','B: GSE165897'),Cells=c('9,506','51,786'),
      Expression=c('Six unchanged Exercise 1/2 normalized matrices','87-gene count extract; full-library denominators'),
      Labels=c('Inherited paper-informed reanalysis labels','Deposited cell_type + cell_subtype'))),
    B_DIFF=format(sum(bdiff!=0),big.mark=','),B_MAXDIFF=max(abs(bdiff)),
    MEAN_TABLE=html_table(data.frame(Gene=rownames(mv),mv,check.names=FALSE),2),
    SUPPORT_TABLE=html_table(rbind(supA,supB)),
    FIG_SIG_A=f('signature_A.png','Study A signatures use inherited labels; Unresolved is shown as a mixed review category, not an established cell type.'),
    FIG_SIG_B=f('signature_B.png','Study B signatures use deposited annotations with an explicit broad-group mapping. All source subtype names are preserved.'),
    FIG_HEATMAP_MEAN=f('heatmaps_AB_mean.png','Same 26 marker genes and group order in both studies; one shared expression color scale. Column numbers count eligible patients, not cells. Gray columns indicate unavailable labeled groups, not an absence of that biology.'),
    FIG_HEATMAP_DETECTION=f('heatmaps_AB_detection.png','Same genes, groups and ordering. Colors are patient-balanced detection percentages from 0 to 100. A white cell is measured zero; gray means unavailable. This view separates detection frequency from mean expression.'),
    FIG_HEATMAP_RELATIVE=f('heatmaps_AB_relative.png','Six shared resolved groups. Each gene is centered and scaled once across the 12 A/B group means. Blue and red indicate relatively lower and higher expression for that gene. Values beyond +/-2 saturate in color only; exact values are exported.'),
    FIG_HEATMAP_CLUSTERED=f('heatmaps_AB_clustered.png','Optional gene clustering: one Ward tree of the jointly standardized gene profiles supplies the same gene order to both panels. Group order is unchanged. This clusters marker profiles, not individual cells.'),
    FIG_COMPARISON=f('signature_comparison.png','Cross-study similarities use check-only genes, not the genes used by the automatic matcher. Values summarize selected markers, not independent annotation accuracy.'),
    FIG_TREE=f('signature_tree.png','Ward clustering of patient-balanced profiles using standardized check-only genes.'),
    COMPARISON_FINDING=sprintf('One useful challenge: A\'s fibroblast-like profile is closer to B\'s mesothelial profile (rho = %.2f) than to B\'s CAF-derived fibroblast profile (rho = %.2f) in this marker panel. Inspect COL1A1/DCN together with CALB2/UPK3B and the patient contributions; do not automatically relabel the entire group.',cmp['Fibroblast','Mesothelial'],cmp['Fibroblast','Fibroblast']),
    N_MATCH=length(r$automatic$genes),N_CHECK=length(r$comparison$genes),AUTO_TABLE=html_table(auto),
    FIG_LABEL_OLD=f('labels_inherited.png','Inherited labels from the accepted earlier exercises. Original author cell assignments were not recovered for A.'),
    FIG_LABEL_NEW=f('labels_automatic.png','New reference-match proposals. Unassigned and Ambiguous are intentional outcomes; epithelial similarity does not prove malignancy.'),
    FIG_UNCERTAINTY=f('automatic_uncertainty.png','Dashed thresholds are pedagogical settings, not estimated false-discovery boundaries. Marker detection adds another requirement.'),
    ELIGIBILITY_TABLE=html_table(r$automatic$eligibility),
    FIG_EPCAM=f('gene_EPCAM.png','EPCAM is an epithelial-context marker, not a tumor-specific assay.'),
    FIG_CD3D=f('gene_CD3D.png','Inspect CD3D with CD3E and TRAC rather than relying on a single detected molecule.'),
    FIG_LYZ=f('gene_LYZ.png','LYZ supports a myeloid interpretation in context; compare LST1 and TYROBP.'),
    FIG_COL1A1=f('gene_COL1A1.png','COL1A1 highlights an extracellular-matrix program. It does not by itself distinguish every stromal or mesothelial state.'),
    FIG_CD74=f('gene_CD74.png','CD74 spans several inherited groups in this dataset; one marker does not uniquely define a lineage.'),
    CD74_FINDING=sprintf('CD74 is detected in a patient-balanced %.0f%% of myeloid-like cells, %.0f%% of epithelial-like cells, and %.0f%% of T-cell-like cells under the inherited labels. These observed overlaps are prompts for checking the label, ambient expression, or cell state, not automatic reasons to discard cells.',100*cd74['Myeloid'],100*cd74['Epithelial'],100*cd74['T']),
    MISSING_FINDING='CD79A is available in five A sample matrices but absent from PT-2834. This exercise reads the full sample-specific matrices instead of dropping CD79A merely because it was not shared across all six patients. The absent sample is displayed as unavailable, not as zero.',
    FIG_PECAM1=f('gene_PECAM1.png','Endothelial fact-check: compare PECAM1, VWF and RAMP2; inspect each gene\'s availability before using non-detection.'),
    N_FIBRO=nrow(r$gradient$cells),
    FIG_GRAD_PCA=f('gradient_PCA.png','Only inherited fibroblast-like cells are displayed, using their frozen adjusted full-cohort PC1/PC2 coordinates.'),
    FIG_GRAD_TSNE=f('gradient_TSNE.png','Exactly the same cells and expression score, on the frozen adjusted full-cohort t-SNE coordinates.'),
    FIG_GRAD_CHECK=f('gradient_check.png','MYL9 is a companion check gene and is not used to define the two-gene score. Point colors indicate patients.'),
    GRAD_TABLE=html_table(gdisp,3),
    GRAD_FINDING=sprintf('Within the five represented patients, the score-to-MYL9 Spearman correlation ranges from %.2f to %.2f. Score-to-library-depth correlations range from %.2f to %.2f. These are descriptive associations in a selected expression-defined group, not proof of a developmental gradient.',min(gtab$rho_check_gene_MYL9),max(gtab$rho_check_gene_MYL9),min(gtab$rho_library_depth),max(gtab$rho_library_depth)),
    FIG_GRAD_PATIENT=f('gradient_patient.png','Score distributions differ across patients. These cells were not selected to enforce a monotone trajectory.'),
    HEATMAP_CSV=base64_raw(readBin(file.path(root,'output/tables/heatmap_values_long.csv'),'raw',n=file.info(file.path(root,'output/tables/heatmap_values_long.csv'))$size)),
    SOURCES=src,PAYLOAD=json_encode(payload))
  html<-paste(readLines(file.path(root,'instructor/report_template.txt'),warn=FALSE),collapse='\n')
  for(k in names(replacements)) html<-gsub(paste0('{{',k,'}}'),as.character(replacements[[k]]),html,fixed=TRUE)
  stopifnot(!grepl('{{',html,fixed=TRUE))
  writeLines(html,out,useBytes=TRUE);invisible(out)
}
if(sys.nframe()==0L)build_report()
