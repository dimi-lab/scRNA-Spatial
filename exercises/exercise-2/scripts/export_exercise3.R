# Exercise 3 must fact-check gene expression in the ORIGINAL log-CPM matrices.
# Adjusted coordinates organize cells; they do not replace measured expression.
export_exercise3 <- function(result,input,out='output') {
  dest <- file.path(out,'exercise3_input')
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  meta <- result$metadata
  meta$exercise2_primary_qc_pass <- TRUE
  meta$exercise2_new_cell_type_assignment <- FALSE
  write.csv(meta,gzfile(file.path(dest,'cell_metadata.csv.gz')),row.names=FALSE,na='')
  reduced <- list(cell_id=meta$cell_id,before=result$reduced$before,
                  after=result$reduced$after,settings=result$settings)
  saveRDS(reduced,file.path(dest,'coordinates.rds'),compress='gzip')
  writeLines(result$genes,file.path(dest,'embedding_genes.txt'))
  manifest <- input$manifest
  manifest$file <- paste0('../../',manifest$file)
  write.csv(manifest,file.path(dest,'normalized_matrix_manifest.csv'),row.names=FALSE)
  # A path-free compact object for immediate plotting and metadata exercises.
  saveRDS(list(metadata=meta,coordinates=reduced,
      expression_source='Six unmodified log2(CPM + 1) matrices listed in normalized_matrix_manifest.csv',
      labels='Inherited paper-informed teaching inferences; original memberships unavailable'),
      file.path(dest,'exercise3_handoff.rds'),compress='gzip')
  writeLines(c('# Handoff to Exercise 3','',
    'There are 9,506 cells, in identical order across metadata and all coordinate matrices.',
    'No new cell types were assigned in Exercise 2. Inherited teaching labels are not ground truth.',
    'Read gene expression from the six unchanged normalized matrices. Their paths in the manifest',
    'are relative to this directory. Do not use adjusted embedding-gene expression for marker testing.',
    'Keep this directory inside the Exercise_2_course folder or copy the whole folder.',
    'The original count data remain in Exercise 1; they are not reconstructed from log-expression.'),
    file.path(dest,'README.md'))
}
