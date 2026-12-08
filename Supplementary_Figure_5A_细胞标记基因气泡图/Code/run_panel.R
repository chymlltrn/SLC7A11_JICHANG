# Inputs: a directory of six count matrices, an annotated Seurat RDS and an empty output directory.
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
args <- commandArgs(TRUE)
if(length(args)!=3L) stop("Usage: Rscript run_panel.R SIX_LIBRARY_DIR ANNOTATED_RDS EMPTY_OUTPUT_DIR")
code_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
library_root <- normalizePath(args[1], mustWork=TRUE); reference_path <- normalizePath(args[2], mustWork=TRUE); out <- args[3]
if(dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"environment.txt"))
samples <- c("C1","C2","C3","T1","T2","T3")
locations <- setNames(file.path(library_root,samples), samples)
for (d in locations) stopifnot(all(file.exists(file.path(d,c("matrix.mtx.gz","features.tsv.gz","barcodes.tsv.gz")))))
set.seed(42)
counts <- Read10X(data.dir=locations)
barcode_counts <- table(sub("_.*","",colnames(counts)))
stopifnot(setequal(names(barcode_counts),samples), !anyDuplicated(colnames(counts)))
options(Seurat.object.assay.version="v3")
x <- CreateSeuratObject(counts, min.features=200, min.cells=3)
rm(counts); invisible(gc())
stopifnot(inherits(x[["RNA"]],"Assay"))
x[["percent.mt"]] <- PercentageFeatureSet(x,pattern="^mt-")
x <- subset(x,subset=nFeature_RNA>200 & nFeature_RNA<8000 & percent.mt<15)
write.csv(data.frame(sample=samples,input_barcodes=as.integer(barcode_counts[samples]),post_qc=as.integer(table(x$orig.ident)[samples])),file.path(out,"qc.csv"),row.names=FALSE)
message("Post-QC cells: ",ncol(x))
ref <- readRDS(reference_path)
xcounts <- LayerData(x,assay="RNA",layer="counts"); rcounts <- LayerData(ref,assay="RNA",layer="counts")
stopifnot(setequal(colnames(xcounts),colnames(rcounts)),setequal(rownames(xcounts),rownames(rcounts)))
# Compare sparse counts in batches to avoid densification and control peak memory.
for(ix in split(seq_len(ncol(xcounts)),ceiling(seq_len(ncol(xcounts))/1000))){
 cols <- colnames(xcounts)[ix]
 stopifnot(Matrix::nnzero(xcounts[,ix,drop=FALSE]-rcounts[rownames(xcounts),cols,drop=FALSE])==0)
}
reference_clusters <- setNames(as.character(ref$seurat_clusters),Cells(ref))
rm(ref,xcounts,rcounts);invisible(gc())
x <- NormalizeData(x)
x$archived_cluster <- factor(unname(reference_clusters[Cells(x)]),levels=sort(unique(as.integer(reference_clusters))))
stopifnot(!anyNA(x$archived_cluster),identical(levels(x$archived_cluster),as.character(0:27)))
source(file.path(code_dir,"marker_genes.R"))
d <- DotPlot(x,features=markers,group.by="archived_cluster",cols=c("lightgrey","red"),dot.scale=8)$data
write.csv(d,file.path(out,"marker_statistics.csv"),row.names=FALSE)
d$features.plot<-factor(d$features.plot,levels=unique(d$features.plot))
d$id<-factor(d$id,levels=as.character(0:27))
p<-ggplot(d,aes(features.plot,id))+geom_point(aes(size=pct.exp,color=avg.exp.scaled))+
  scale_radius(range=c(0,8))+scale_color_gradient(low='lightgrey',high='red')+
  guides(size=guide_legend(title='Percent Expressed',order=1),color=guide_colorbar(title='Average Expression',order=2))+
  cowplot::theme_cowplot()

p_bubble <- p +
  RotatedAxis() +                  # 基因名垂直显示（避免重叠）
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),  # 标题居中加粗
    axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5),     # 簇编号水平居中
    axis.text.y = element_text(size = 6),                              # 基因名大小
    legend.title = element_text(size = 12),                            # 图例标题
    legend.text = element_text(size = 10)                              # 图例文字
  ) +
  ggtitle("marker dotplot") +  # 图标题
  labs(
    x = "Marker",
    y = "Seurat Clusters"
  )
ggsave(file.path(out,"S5A.png"),plot=p_bubble,width=14,height=10,dpi=210,bg="white")
ggsave(file.path(out,"S5A.pdf"),plot=p_bubble,width=14,height=10,bg="white")
