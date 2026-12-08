# The bars show cell-type proportions for samples C1 and T2.
suppressPackageStartupMessages(library(ggplot2))
s <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
panel_dir <- dirname(dirname(normalizePath(s)))
data_root <- Sys.getenv("SLC7A11_SOURCE_DATA_ROOT", unset="")
source_dir <- if(nzchar(data_root)) file.path(data_root, basename(panel_dir), "Source_data") else file.path(panel_dir, "Source_data")
if(!dir.exists(source_dir)) stop("Set SLC7A11_SOURCE_DATA_ROOT to the directory containing the panel inputs.")
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else file.path(panel_dir,'plots')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- read.csv(file.path(source_dir,'Figure5B_manuscript_C1_T2_source_data.csv'))
stopifnot(all(tapply(d$count,d$sample,sum)==tapply(d$denominator,d$sample,unique)))
d$sample <- factor(d$sample,levels=c('C1','T2'))
pal <- c(CD8_Tex='#ec2637',CD8_Tem='#52dacb',CD4_Tn='#31cb72',CD8_Proliferation='#2b4baf',
         CD4_Treg='#ef7b8b',CD8_Tcm='#7796c8',CD4_Th='#84efb8','mt-high_T'='#65573c',GammaDelta_T='#aaa797')
d$celltype <- factor(d$celltype,levels=names(pal))
p <- ggplot(d,aes(sample,proportion,fill=celltype)) + geom_col(width=.65) +
  scale_fill_manual(values=pal) + scale_y_continuous(limits=c(0,100),expand=c(0,0)) +
  theme_classic(base_size=11) + labs(x='C1 / T2 individual samples',y='T cell proportion (%)',
   fill='T-cell subtype',title='T-cell subtype proportions in C1 and T2')
ggsave(file.path(out,'C1_T2_composition.pdf'),p,width=9,height=6)
ggsave(file.path(out,'C1_T2_composition.png'),p,width=9,height=6,dpi=150)
cat('Wrote C1 and T2 cell proportions\n')
