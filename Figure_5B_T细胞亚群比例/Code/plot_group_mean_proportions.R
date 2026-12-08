suppressPackageStartupMessages(library(ggplot2))
file_arg <- grep("^--file=", commandArgs(), value=TRUE)
code_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
panel_dir <- dirname(code_dir)
data_root <- Sys.getenv("SLC7A11_SOURCE_DATA_ROOT", unset="")
source_dir <- if(nzchar(data_root)) file.path(data_root, basename(panel_dir), "Source_data") else file.path(panel_dir, "Source_data")
if(!dir.exists(source_dir)) stop("Set SLC7A11_SOURCE_DATA_ROOT to the directory containing the panel inputs.")
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else file.path(panel_dir,"Reference","候选_3vs3均值_与稿图不一致")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src <- source_dir
d <- read.csv(file.path(src,"候选_与稿图不一致","T_cells_group_mean_of_sample_proportions.csv"))
d$group <- factor(d$group,levels=c("Control","1A4_Antibody"))
p <- ggplot(d,aes(group,mean_sample_proportion_percent,fill=celltype)) + geom_col(width=.65) +
  theme_classic(base_size=11) +
  labs(x="Group",y="Mean of 3 within-sample proportions (%)",fill="Cell subtype",
       title="T-cell subtype proportions by treatment (six libraries)")
w <- 8; h <- 6

ggsave(file.path(out,"plot.pdf"),p,width=w,height=h,limitsize=FALSE)
ggsave(file.path(out,"plot.png"),p,width=w,height=h,dpi=150,limitsize=FALSE)
cat("Wrote plots to",normalizePath(out),"\n")
