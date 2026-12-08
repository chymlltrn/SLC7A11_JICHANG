suppressPackageStartupMessages(library(ggplot2))
file_arg <- grep("^--file=", commandArgs(), value=TRUE)
code_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
panel_dir <- dirname(code_dir)
data_root <- Sys.getenv("SLC7A11_SOURCE_DATA_ROOT", unset="")
source_dir <- if(nzchar(data_root)) file.path(data_root, basename(panel_dir), "Source_data") else file.path(panel_dir, "Source_data")
if(!dir.exists(source_dir)) stop("Set SLC7A11_SOURCE_DATA_ROOT to the directory containing the panel inputs.")
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else file.path(panel_dir,"plots")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src <- source_dir
d <- read.csv(file.path(src,"T_cells_UMAP_plot_source.csv"),check.names=FALSE)
stopifnot(!anyDuplicated(d$cell_id),all(is.finite(d$saved_umap_1)),all(is.finite(d$saved_umap_2)))
d$label <- d[["celltype"]]
centers <- aggregate(d[,c("saved_umap_1","saved_umap_2")],list(label=d$label),median)
p <- ggplot(d,aes(saved_umap_1,saved_umap_2,color=label)) +
  geom_point(size=.25,alpha=.75,shape=16) +
  geom_text(data=centers,aes(label=label),color="black",size=3,check_overlap=TRUE) +
  coord_equal() + theme_classic(base_size=11) +
  labs(x="UMAP1",y="UMAP2",color="Cell subtype",title="T-cell subtypes") +
  guides(color=guide_legend(override.aes=list(size=3,alpha=1)))
w <- 10; h <- 7

ggsave(file.path(out,"plot.pdf"),p,width=w,height=h,limitsize=FALSE)
ggsave(file.path(out,"plot.png"),p,width=w,height=h,dpi=150,limitsize=FALSE)
cat("Wrote plots to",normalizePath(out),"\n")
