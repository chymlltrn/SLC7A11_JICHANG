#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
args <- commandArgs(TRUE)
object_types <- c("all-cells", "macrophages", "t-cells")
if (length(args) == 4L) {
  inputs <- setNames(args[1:3], object_types)
} else if (length(args) == 3L && args[1L] %in% object_types) {
  inputs <- setNames(args[2L], args[1L])
} else {
  stop(paste("Usage: Rscript figures_from_annotated_objects.R",
             "{all-cells|macrophages|t-cells} object.rds fresh_output_dir",
             "or: figures_from_annotated_objects.R all.rds macro.rds T.rds fresh_output_dir", sep="\n"))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "marker_sets.R"))
source(file.path(dirname(normalizePath(script)), "s5b_plot.R"))
out <- args[length(args)]
if (dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
sample_levels <- c("C1","C2","C3","T1","T2","T3")
export_embedding <- function(x, class_field, sample_field, panel) {
  e <- Embeddings(x, "umap")
  m <- x[[]]
  missing_fields <- setdiff(c(class_field, sample_field, "seurat_clusters"), names(m))
  if (length(missing_fields)) {
    stop(sprintf("%s requires metadata columns: %s", panel, paste(missing_fields, collapse=", ")))
  }
  stopifnot(identical(rownames(e),rownames(m)), ncol(e)==2L, all(is.finite(e)),
            !anyNA(m[[class_field]]), setequal(unique(as.character(m[[sample_field]])),sample_levels))
  z <- data.frame(cell_id=rownames(m), sample=as.character(m[[sample_field]]), celltype=as.character(m[[class_field]]),
                  cluster=as.character(m$seurat_clusters), UMAP1=e[,1], UMAP2=e[,2])
  write.csv(z,file.path(out,paste0(panel,".csv")),row.names=FALSE)
  fig <- ggplot(z,aes(UMAP1,UMAP2,colour=celltype))+geom_point(size=.26,alpha=.8)+coord_equal()+theme_classic()+
    guides(colour=guide_legend(override.aes=list(size=2)))+labs(colour="Cell type")
  ggsave(file.path(out,paste0(panel,".png")),fig,width=10,height=7,dpi=140)
  z
}
composition <- function(z, panel){
  t <- as.data.frame(table(sample=factor(z$sample, levels=sample_levels),celltype=z$celltype))
  names(t)[3L] <- "count"
  t$denominator <- ave(t$count,t$sample,FUN=sum)
  t$proportion <- 100*t$count/t$denominator
  stopifnot(all(abs(tapply(t$proportion,t$sample,sum)-100)<1e-7))
  write.csv(t,file.path(out,paste0(panel,"_all_six.csv")),row.names=FALSE)
  if (panel == "Supplementary_Figure_5B") {
    fig <- s5b_plot(t$sample, t$celltype, t$count, t$denominator)
    save_s5b(fig, file.path(out, paste0(panel, "_individual_C1_T2.png")))
    return(invisible(NULL))
  }
  shown <- subset(t,sample %in% c("C1","T2"))
  fig <- ggplot(shown,aes(sample,proportion,fill=celltype))+geom_col()+
    theme_classic()+labs(y="Within-sample proportion (%)",x="Individual sample", fill="Cell type")
  ggsave(file.path(out,paste0(panel,"_individual_C1_T2.png")),fig,width=9,height=6,dpi=140)
}
if ("all-cells" %in% names(inputs)) {
  all_cells <- readRDS(inputs[["all-cells"]])
  all_df <- export_embedding(all_cells,"ALLTYPE","orig.ident","Figure_4A")
  composition(all_df,"Supplementary_Figure_5B")
  DefaultAssay(all_cells) <- "RNA"
  p <- DotPlot(all_cells,features=markers,group.by="seurat_clusters",cols=c("lightgrey","red"),dot.scale=8)+RotatedAxis()
  write.csv(p$data,file.path(out,"Supplementary_Figure_5A.csv"),row.names=FALSE)
  ggsave(file.path(out,"Supplementary_Figure_5A.png"),p,width=14,height=8,dpi=140)
  rm(all_cells,all_df,p); invisible(gc())
}
if ("macrophages" %in% names(inputs)) {
  macro <- readRDS(inputs[["macrophages"]])
  invisible(export_embedding(macro,"celltype","old.ident","Figure_4J"))
  rm(macro); invisible(gc())
}
if ("t-cells" %in% names(inputs)) {
  t_cells <- readRDS(inputs[["t-cells"]])
  t_df <- export_embedding(t_cells,"celltype","old.ident","Figure_5A")
  composition(t_df,"Figure_5B")
}
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
