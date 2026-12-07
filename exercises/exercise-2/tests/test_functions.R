dir.create('output/tables', recursive=TRUE, showWarnings=FALSE)
source('exercise2.R')
checks <- list()
ck <- function(name,value) {
 checks[[length(checks)+1L]] <<- data.frame(check=name,pass=isTRUE(value))
 stopifnot(isTRUE(value))
}
set.seed(6602)
x <- matrix(rnorm(2400),40,60,dimnames=list(paste0('g',1:40),paste0('c',1:60)))
b <- rep(c('A','B','C'),c(10,20,30)); original<-x
z <- adjust_sample_means(x,b)$expression
ck('Correction preserves source matrix',identical(x,original))
ck('Correction preserves gene/cell dimnames',identical(dimnames(z),dimnames(x)))
means <- sapply(split(1:60,b),function(j)rowMeans(z[,j,drop=FALSE]))
ck('Corrected sample means match',max(abs(means-means[,1]))<1e-12)
ck('Within-sample differences preserved',max(abs((z[,2]-z[,1])-(x[,2]-x[,1])))<1e-12)
ck('One-sample adjustment is identity',max(abs(adjust_sample_means(x,rep('A',60))$expression-x))<1e-12)
ck('No clipping of negative adjusted values',any(z<0))
# limma is a validation comparator only, not a required student dependency.
if(requireNamespace('limma',quietly=TRUE)) {
 l <- limma::removeBatchEffect(x,batch=b)
 ck('Matches intercept-only limma adjustment',max(abs(l-z))<1e-12)
}
p <- fit_pca(x,n_pcs=10)
ck('PCA orientation',identical(dim(p$scores),c(60L,10L)))
ck('PCA preserves cell IDs',identical(rownames(p$scores),colnames(x)))
ck('PCA preserves feature IDs',identical(rownames(p$loadings),rownames(x)))
ck('PCA scores centered',max(abs(colMeans(p$scores)))<1e-12)
ck('PCA variance fraction is bounded',sum(p$variance_fraction)<=1)
for(f in list.files('.',pattern='[.]R$',recursive=TRUE,full.names=TRUE)) {
 parse(f)
}
ck('All supplied R files parse',TRUE)
write.csv(do.call(rbind,checks),'output/tables/unit_checks.csv',row.names=FALSE)
cat(length(checks),'base-R unit checks passed.\n')
