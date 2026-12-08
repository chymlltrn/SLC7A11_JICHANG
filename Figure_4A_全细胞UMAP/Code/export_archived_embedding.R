#!/usr/bin/env Rscript
# Export the archived whole-cell UMAP and annotations for Figure 4A.
# 导出归档全细胞 UMAP 坐标和注释。
suppressPackageStartupMessages({library(Seurat)})
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript export_archived_embedding.R annotated.rds fresh_output_dir")
out <- args[2]
if (dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
sample_levels <- c("C1","C2","C3","T1","T2","T3")
export_embedding <- function(x, class_field, sample_field, panel) {
  e <- Embeddings(x, "umap")
  m <- x[[]]
  stopifnot(identical(rownames(e),rownames(m)), ncol(e)==2L, all(is.finite(e)),
            !anyNA(m[[class_field]]), setequal(unique(as.character(m[[sample_field]])),sample_levels))
  z <- data.frame(cell_id=rownames(m), sample=as.character(m[[sample_field]]), celltype=as.character(m[[class_field]]),
                  cluster=as.character(m$seurat_clusters), UMAP1=e[,1], UMAP2=e[,2])
  write.csv(z,file.path(out,paste0(panel,".csv")),row.names=FALSE)
  z
}
x <- readRDS(args[1])
z <- export_embedding(x, "ALLTYPE", "orig.ident", "Figure_4A")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
