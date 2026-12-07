# Optional instructor route: download and verify B's exact source, then extract.
# Run from Exercise_3_course. Student run_all.R does NOT call this script.
source('instructor/extract_B_panel.R')
manifest<-read.csv('provenance/source_downloads.csv',stringsAsFactors=FALSE)
b<-manifest[manifest$study=='B',,drop=FALSE]
dir.create('source_downloads',showWarnings=FALSE)
for(i in seq_len(nrow(b))){
  f<-file.path('source_downloads',b$file[i])
  if(!file.exists(f)) download.file(b$url[i],f,mode='wb',method='libcurl')
  if(unname(tools::md5sum(f))!=b$md5[i])stop('Source checksum mismatch: ',f)
}
panel<-read.csv('data/metadata/marker_panel.csv')
extract_B_panel('source_downloads/GSE165897_UMIcounts_HGSOC.tsv.gz',panel$gene,
                'data/B/marker_counts.rds')
file.copy('source_downloads/GSE165897_cellInfo_HGSOC.tsv.gz',
          'data/B/GSE165897_cellInfo_HGSOC.tsv.gz',overwrite=TRUE)
