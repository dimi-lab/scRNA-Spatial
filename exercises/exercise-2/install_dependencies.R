# Internet is needed only to install missing packages, not to read course data.
if (!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager')
# This exercise was executed with R 4.5.3 / Bioconductor 3.22.
# Keep that release on R 4.5 for the closest version match; record newer versions.
if (getRversion() >= '4.5.0' && getRversion() < '4.6.0') {
  BiocManager::install(c('scater','BiocNeighbors'),version='3.22',ask=FALSE,update=FALSE)
} else {
  BiocManager::install(c('scater','BiocNeighbors'),ask=FALSE,update=FALSE)
}
# scater installs its Rtsne and uwot dependencies; they are not reimplemented here.
