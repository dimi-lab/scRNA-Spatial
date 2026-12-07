# One-time instructor preparation, base R only. The student workflow needs no download.
# Streams each gene row once, accumulating the full-library denominator.
extract_B_panel <- function(file, genes, out) {
  con <- gzfile(file, 'rt'); on.exit(close(con))
  cells <- strsplit(readLines(con, n=1), '\t', fixed=TRUE)[[1]][-1]
  totals <- detected <- numeric(length(cells)); names(totals) <- names(detected) <- cells
  counts <- matrix(NA_integer_, length(genes), length(cells), dimnames=list(genes,cells))
  all_genes <- character(); n <- 0L
  repeat {
    line <- readLines(con,n=1L); if (!length(line)) break
    tab <- regexpr('\t',line,fixed=TRUE)[1]; g <- substr(line,1,tab-1)
    v <- scan(text=substring(line,tab+1),what=integer(),quiet=TRUE)
    stopifnot(length(v)==length(cells), all(v>=0L))
    totals <- totals+v; detected <- detected+(v>0L)
    if (g %in% genes) counts[g,] <- v
    n<-n+1L; all_genes[n]<-g
    if(n%%5000L==0L) message('Parsed ',n,' genes')
  }
  stopifnot(!anyDuplicated(cells), !anyDuplicated(all_genes), all(totals>0))
  obj<-list(counts=counts,full_library_umi=totals,full_detected_genes=detected,
            deposited_gene_ids=all_genes,n_full_genes=n,
            source_file=basename(file),source_md5=unname(tools::md5sum(file)))
  saveRDS(obj,out,compress='gzip'); invisible(obj)
}
if(sys.nframe()==0L){
  args<-commandArgs(TRUE)
  if(length(args)!=3) stop('Use: Rscript extract_B_panel.R counts.tsv.gz marker_panel.csv output.rds')
  panel<-read.csv(args[2]); extract_B_panel(args[1],panel$gene,args[3])
}
