# Rscript compare_velocity_models.R historical_model_dir refitted_model_dir metrics.tsv
suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==3)
metrics <- lapply(c("Control","1A4_Antibody"), function(g) {
  filename <- paste0("velocity_rvel_group_", g, ".rds")
  ref <- readRDS(file.path(a[1], filename)); fit <- readRDS(file.path(a[2], filename))
  rg <- intersect(rownames(ref$deltaE), rownames(fit$deltaE))
  cg <- colnames(ref$deltaE)
  stopifnot(setequal(cg, colnames(fit$deltaE)), length(rg)>0, !anyDuplicated(cg))
  x <- as.matrix(ref$deltaE[rg,cg,drop=FALSE]); y <- as.matrix(fit$deltaE[rg,cg,drop=FALSE])
  data.frame(group=g, cells=length(cg), reference_fit_rows=nrow(ref$ko), fitted_rows=nrow(fit$ko),
             archived_velocity_genes=nrow(ref$deltaE), refitted_velocity_genes=nrow(fit$deltaE),
             common_velocity_genes=length(rg), correlation_shared_deltaE=cor(as.vector(x),as.vector(y)),
             max_abs_diff_shared_deltaE=max(abs(x-y)), identical_model=identical(ref,fit))
})
write.table(do.call(rbind,metrics),a[3],sep="\t",quote=FALSE,row.names=FALSE)
