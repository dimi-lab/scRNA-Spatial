# Instructor preparation: NEW cluster-based teaching labels, not original authors' memberships.
# Base R only. Execute from the project root: source('instructor/prepare_metadata.R'); prepare_metadata()
# Source terminology: Olalekan et al. (2021), doi:10.1016/j.celrep.2021.109165.
# The marker panels and rules below are analyst-designed; they are not the paper's classifier.

marker_panels <- function() list(
  Epithelial = c('EPCAM','KRT7','KRT8','KRT18','KRT19'),
  T_cell = c('CD3D','CD3E','TRAC','CD2','LCK'),
  B_cell = c('MS4A1','CD79A','CD79B','CD19','CD37'),
  Plasma_cell = c('MZB1','JCHAIN','SDC1','DERL3','IGHG1'),
  Myeloid = c('LYZ','LST1','TYROBP','FCER1G','CD68','CSF1R'),
  Fibroblast = c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA'),
  Endothelial = c('PECAM1','VWF','CDH5','CLDN5','KDR','RAMP2'),
  Mural = c('RGS5','PDGFRB','CSPG4','ACTA2','MCAM','TAGLN')
)

# Fixed seed; proportional patient-by-inferred-type sampling within each group.
select_500_each <- function(m, seed = 6600L) {
  set.seed(seed)
  ans <- lapply(c('Tumor-like','Non-tumor-like'), function(group) {
    d <- m[m$pass_qc & m$comparison_group == group, , drop = FALSE]
    d <- d[order(d$sample_id, d$inferred_cell_type, d$cell_id), , drop = FALSE]
    if (nrow(d) < 500L) stop('Fewer than 500 eligible cells in ', group)
    strata <- split(seq_len(nrow(d)), paste(d$sample_id, d$inferred_cell_type, sep='|'))
    exact <- 500 * lengths(strata) / nrow(d)
    quota <- floor(exact)
    extra <- 500L - sum(quota)
    if (extra > 0L) {
      k <- order(-(exact-quota), names(quota))[seq_len(extra)]
      quota[k] <- quota[k] + 1L
    }
    index <- unlist(Map(function(i, n) if (n>0L) i[sample.int(length(i), n)] else integer(), strata, quota))
    d[index, , drop=FALSE]
  })
  out <- do.call(rbind, ans); rownames(out) <- NULL
  stopifnot(nrow(out)==1000L, !anyDuplicated(out$cell_id), all(table(out$comparison_group)==500L))
  out
}

# Exact principal components via the gene-by-gene covariance matrix.
# This avoids non-base-R truncated-SVD dependencies.
pca_scores <- function(log_expression, n_pc=30L) {
  centered <- log_expression - rowMeans(log_expression)
  e <- eigen(tcrossprod(centered), symmetric=TRUE)
  k <- min(n_pc, sum(e$values > max(e$values)*1e-10))
  scores <- crossprod(centered, e$vectors[,seq_len(k),drop=FALSE])
  rownames(scores) <- colnames(log_expression)
  colnames(scores) <- paste0('PC',seq_len(k))
  scores
}

prepare_metadata <- function() {
  dir.create('provenance',showWarnings=FALSE)
  dir.create('input',showWarnings=FALSE); dir.create('output/tables',recursive=TRUE,showWarnings=FALSE)
  manifest <- read.csv('data/metadata/input_manifest.csv',stringsAsFactors=FALSE)
  m <- read.csv('data/metadata/cell_qc.csv',stringsAsFactors=FALSE)
  stopifnot(nrow(m)==9885L, !anyDuplicated(m$cell_id), sum(m$pass_qc)==9506L)
  shared <- scan('data/metadata/shared_gene_ids.txt',what='',quiet=TRUE)
  pass <- which(m$pass_qc)
  x <- matrix(0L,length(shared),length(pass),dimnames=list(shared,m$cell_id[pass]))
  gene_sum <- gene_sq <- setNames(numeric(length(shared)),shared)
  for (i in seq_len(nrow(manifest))) {
    sid <- manifest$sample_id[i]; message('Reading original counts: ',sid)
    file <- file.path('data/raw',manifest$filename[i])
    stopifnot(unname(tools::md5sum(file))==manifest$md5[i])
    h <- names(read.csv(file,nrows=0,check.names=FALSE))
    a <- as.matrix(read.csv(file,row.names=1,check.names=FALSE,
             colClasses=c('character',rep('integer',length(h)-1L))))
    colnames(a) <- paste(sid,colnames(a),sep=':')
    ii <- match(colnames(a),m$cell_id)
    stopifnot(!anyNA(ii), all(colSums(a)==m$total_umi[ii]), all(a>=0), !anyNA(a))
    cells <- m$cell_id[m$sample_id==sid & m$pass_qc]
    dest <- match(cells,colnames(x))
    x[,dest] <- a[shared,cells,drop=FALSE]
    logcpm <- log2(sweep(a[shared,cells,drop=FALSE],2,m$total_umi[match(cells,m$cell_id)]/1e6,'/')+1)
    gene_sum <- gene_sum + rowSums(logcpm)
    gene_sq <- gene_sq + rowSums(logcpm^2)
    rm(a,logcpm); gc(FALSE)
  }
  lib <- setNames(m$total_umi[pass],m$cell_id[pass])
  var_logcpm <- (gene_sq-gene_sum^2/ncol(x))/(ncol(x)-1L)
  candidates <- names(var_logcpm)[!grepl('^(MT[.-]|RPL|RPS)',names(var_logcpm)) & var_logcpm>0]
  hvg <- candidates[order(-var_logcpm[candidates],candidates)][seq_len(1000L)]
  writeLines(hvg,'data/metadata/reanalysis_hvg1000.txt')
  message('NEW reanalysis: PCA of 1,000 variable log-CPM genes, then Ward.D2; k=20 fixed.')
  loghvg <- log2(sweep(x[hvg,,drop=FALSE],2,lib/1e6,'/')+1)
  pcs <- pca_scores(loghvg)
  rm(loghvg); gc(FALSE)
  hc <- hclust(dist(pcs),method='ward.D2')
  cluster <- sprintf('R%02d',cutree(hc,k=20L))
  names(cluster) <- colnames(x)
  saveRDS(list(pca=pcs,hierarchy=hc,cluster=cluster,hvg=hvg,
    note='New base-R reanalysis. These are not Olalekan original cluster IDs.'),
    'data/metadata/reanalysis_clustering.rds',compress='gzip')

  panels <- marker_panels()
  available <- lapply(panels,intersect, y=rownames(x))
  context <- intersect(c('WT1','CD24','PAX8','MUC16'),rownames(x))
  genes <- unique(c(unlist(available),context))
  marker_raw <- x[genes,,drop=FALSE]
  marker_log <- log2(sweep(marker_raw,2,lib/1e6,'/')+1)
  mu <- rowMeans(marker_log); sigma <- apply(marker_log,1,sd); sigma[sigma==0] <- 1
  z <- sweep(sweep(marker_log,1,mu,'-'),1,sigma,'/')
  cell_scores <- vapply(available,function(g) colMeans(z[g,,drop=FALSE]),numeric(ncol(x)))
  detected <- vapply(available,function(g) colSums(marker_raw[g,,drop=FALSE]>0),numeric(ncol(x)))
  groups <- sort(unique(cluster))
  cluster_scores <- t(vapply(groups,function(cl) colMeans(cell_scores[cluster==cl,,drop=FALSE]),
                            numeric(length(available))))
  colnames(cluster_scores) <- names(available)
  top <- apply(cluster_scores,1,function(v) names(available)[which.max(v)])
  maxscore <- apply(cluster_scores,1,max)
  margin <- apply(cluster_scores,1,function(v) diff(sort(v,decreasing=TRUE)[2:1]))
  marker_support <- vapply(seq_along(groups),function(i)
    sum(rowMeans(marker_raw[available[[top[i]]],cluster==groups[i],drop=FALSE]>0)>=0.20),integer(1))
  wt1_cd24 <- vapply(groups,function(cl)
    mean(colSums(marker_raw[intersect(c('WT1','CD24'),genes),cluster==cl,drop=FALSE]>0)>0),numeric(1))
  candidate <- top
  # Prespecified conservatism; these thresholds are not fitted to the heatmap results.
  candidate[maxscore<0.25 | margin<0.25 | marker_support<2L] <- 'Unresolved'
  candidate[candidate=='Epithelial' & wt1_cd24<0.20] <- 'Unresolved'
  cell_panel <- candidate[match(cluster,groups)]
  own <- integer(length(cell_panel))
  for (p in names(available)) own[cell_panel==p] <- detected[cell_panel==p,p]
  immune <- apply(detected[,c('T_cell','B_cell','Plasma_cell','Myeloid'),drop=FALSE],1,max)
  ambiguous <- (cell_panel=='Epithelial' & immune>=2L) |
               (cell_panel %in% c('T_cell','B_cell','Plasma_cell','Myeloid','Fibroblast','Endothelial') & detected[,'Epithelial']>=2L)
  usable <- !cell_panel %in% c('Unresolved','Mural') & own>=2L & !ambiguous
  # Stromal expression in the MMMT specimen is not assumed benign.
  usable[cell_panel=='Fibroblast' & m$sample_id[pass]=='PT-2834'] <- FALSE
  label_key <- c(Epithelial='Cancer epithelial-like',T_cell='T-cell-like',B_cell='B-cell-like',
    Plasma_cell='Plasma-B-cell-like',Myeloid='Macrophage/myeloid-like',
    Fibroblast='Fibroblast-like',Endothelial='Endothelial-like',
    Mural='Mural-like (not mapped)',Unresolved='Unresolved')
  type <- unname(label_key[cell_panel]); type[!usable] <- 'Unresolved'
  cg <- rep('Unknown',length(pass)); cg[usable & cell_panel=='Epithelial'] <- 'Tumor-like'
  cg[usable & !cell_panel %in% c('Epithelial','Mural','Unresolved')] <- 'Non-tumor-like'
  reason <- rep('Cluster interpretation supported by at least two detected lineage-panel genes',length(pass))
  reason[cell_panel=='Unresolved'] <- 'Cluster score, separation, marker coverage, or epithelial context insufficient'
  reason[cell_panel=='Mural'] <- 'Mural expression not equated with paper mesenchymal-stem-cell identity or benign status'
  reason[own<2L & !cell_panel %in% c('Unresolved','Mural')] <- 'Fewer than two supporting lineage-panel genes detected in this cell'
  reason[ambiguous] <- 'Competing epithelial and immune/stromal marker evidence'
  reason[cell_panel=='Fibroblast' & m$sample_id[pass]=='PT-2834'] <- 'MMMT specimen: mesenchymal malignancy cannot be excluded'
  m$original_cluster_id <- NA_character_
  m$original_cell_type <- NA_character_
  m$original_assignment_recovered <- FALSE
  m$reanalysis_cluster_id <- NA_character_; m$reanalysis_cluster_id[pass] <- cluster
  m$inferred_cluster_program <- NA_character_; m$inferred_cluster_program[pass] <- cell_panel
  m$inferred_cell_type <- 'Not assigned (QC-flagged)'; m$inferred_cell_type[pass] <- type
  m$comparison_group <- 'Unknown'; m$comparison_group[pass] <- cg
  m$label_origin <- 'New inference; original-paper interpretation informs broad classes; original memberships unavailable'
  m$label_method <- 'Base-R PCA1000HVG_Ward20 + analyst marker panels + per-cell support gates v1'
  m$paper_doi <- '10.1016/j.celrep.2021.109165'
  m$malignancy_validation <- 'Not performed; expression-based teaching proxy only'
  m$label_reason <- 'QC-flagged: not included in new clustering'; m$label_reason[pass] <- reason
  m$lineage_genes_detected <- NA_integer_; m$lineage_genes_detected[pass] <- own
  m$tumor_context_genes_detected <- NA_integer_
  m$tumor_context_genes_detected[pass] <- colSums(marker_raw[context,,drop=FALSE]>0)
  m$annotation_seed <- 6600L
  write.csv(m,'data/metadata/cell_metadata_updated.csv',row.names=FALSE,na='')
  evidence <- data.frame(reanalysis_cluster_id=groups,cells=as.integer(table(factor(cluster,levels=groups))),
    top_program=top,top_score=maxscore,margin=margin,markers_detected_in_20pct=marker_support,
    wt1_or_cd24_detection_fraction=wt1_cd24,accepted_cluster_program=candidate,
    original_cluster_id=NA_character_,original_membership_recovered=FALSE,
    check.names=FALSE)
  write.csv(evidence,'data/metadata/cluster_interpretations.csv',row.names=FALSE,na='')
  pg <- do.call(rbind,lapply(names(panels),function(p) data.frame(program=p,gene=panels[[p]],
    present_in_common_input=panels[[p]] %in% genes,panel_origin='Analyst-designed; not authors supplied classifier')))
  write.csv(pg,'data/metadata/inference_marker_panels.csv',row.names=FALSE)
  cluster_marker <- do.call(rbind,lapply(groups,function(cl) data.frame(reanalysis_cluster_id=cl,gene=genes,
    fraction_detected=rowMeans(marker_raw[,cluster==cl,drop=FALSE]>0),
    mean_logcpm=rowMeans(marker_log[,cluster==cl,drop=FALSE]))))
  write.csv(cluster_marker,'data/metadata/cluster_marker_evidence.csv',row.names=FALSE)
  message('Full-cohort NEW inferred groups:'); print(table(m$comparison_group,m$pass_qc))
  print(evidence)
  selected <- select_500_each(m)
  selected$selection_order <- seq_len(nrow(selected))
  selected$full_library_umi <- selected$total_umi
  write.csv(selected,'input/cell_metadata_1000.csv',row.names=FALSE,na='')
  counts <- x[,selected$cell_id,drop=FALSE]
  saveRDS(counts,'input/counts_1000_shared_genes.rds',compress='gzip')
  con <- gzfile('input/counts_1000_shared_genes.csv.gz','wt'); write.csv(counts,con); close(con)
  panel <- read.csv('data/metadata/teaching_gene_panel.csv',stringsAsFactors=FALSE)
  panel$available <- panel$gene %in% rownames(x)
  write.csv(panel,'input/teaching_gene_panel.csv',row.names=FALSE)
  write.csv(data.frame(reference_depth=median(m$total_umi[m$pass_qc]),
     origin='Median full-library UMI total across all 9506 Exercise-1 QC-passed cells'),
     'input/normalization_reference.csv',row.names=FALSE)
  write.csv(data.frame(cell_id=selected$cell_id,reanalysis_cluster_id=selected$reanalysis_cluster_id),
     'input/selected_cluster_memberships_NEW.csv',row.names=FALSE)
  writeLines(capture.output(sessionInfo()),'provenance/metadata_sessionInfo.txt')
  invisible(list(metadata=m,selected=selected,evidence=evidence))
}
if(sys.nframe()==0L) prepare_metadata()
