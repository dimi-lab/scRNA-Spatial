# Optional: restore the exact A handoff from the accepted Exercise 2 course ZIP.
# Example: rebuild_A_handoff('../exercise2_course.zip')
rebuild_A_handoff <- function(exercise2_zip,root='.') {
  if(!file.exists(exercise2_zip))stop('Exercise 2 ZIP not found')
  tmp<-tempfile('ex2_');dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE))
  files<-unzip(exercise2_zip,list=TRUE)$Name
  keep<-files[grepl('/data/normalized/.*[.]rds$',files) |
              grepl('/data/metadata/cell_metadata[.]csv[.]gz$',files) |
              grepl('/expected_results/exercise2_results[.]rds$',files)]
  unzip(exercise2_zip,files=keep,exdir=tmp)
  src<-file.path(tmp,'Exercise_2_course')
  dest<-file.path(root,'data/A');dir.create(file.path(dest,'normalized'),recursive=TRUE,showWarnings=FALSE)
  f<-list.files(file.path(src,'data/normalized'),full.names=TRUE)
  stopifnot(length(f)==6L)
  file.copy(f,file.path(dest,'normalized'),overwrite=TRUE)
  file.copy(file.path(src,'data/metadata/cell_metadata.csv.gz'),file.path(dest,'cell_metadata.csv.gz'),overwrite=TRUE)
  r<-readRDS(file.path(src,'expected_results/exercise2_results.rds'))
  co<-list(cell_id=r$metadata$cell_id,before=r$reduced$before,after=r$reduced$after,
           settings=r$settings,source='Frozen executed Exercise 2 outputs')
  saveRDS(co,file.path(dest,'coordinates.rds'),compress='gzip')
  invisible(dest)
}
