# Plot CellChat pathway information flow and interaction strength for Figure 4D, 4G, 4H, and 4I.
# Usage: Rscript Recovery_replot_from_aggregate_networks.R aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds output_dir [D|G|H|I|all]
# Input: aggregated CellChat networks and cell-type counts.
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("Provide aggregate RDS path and output directory.")
s <- readRDS(a[1])
out <- a[2]
panel <- if (length(a) >= 3L) a[3] else "all"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(identical(s$contains_single_cell_expression, FALSE))
if (panel != "G") {
  suppressPackageStartupMessages(library(CellChat))
  suppressPackageStartupMessages(library(ggplot2))
  m <- new("CellChat")
  m@netP <- setNames(lapply(s$groups, function(z) z$netP), s$group_label_mapping$figure_group)
  m@options <- list(mode = "merged")
}
redraw_rank<-function(tag,paths=NULL,src=NULL,tgt=NULL,colors,title) {
 z<-rankNet(m,mode='comparison',slot.name='netP',measure='weight',comparison=c(1,2),stacked=TRUE,signaling=paths,sources.use=src,targets.use=tgt,return.data=TRUE,do.stat=FALSE,color.use=colors,title=title,font.size=10)
 write.csv(z$signaling.contribution,file.path(out,paste0(tag,'_rankNet_return.csv')),row.names=FALSE)
 ggsave(file.path(out,paste0(tag,'_RECONSTRUCTED.png')),z$gg.obj,width=7,height=8,dpi=180)
}
if(panel %in% c('D','all')) {
 # Compare information flow for 20 pathways across the two groups.
 d<-c('TENASCIN','CD34','SELE','LAMININ','SEMA3','SEMA6','EPHA','FGF','FN1','SPP1','COLLAGEN','THBS','CSF','GALECTIN','MIF','CD45','APP','CADM','MHC-I','CCL')
 redraw_rank('F4D_target20',d,colors=c('#2d81db','#e42b36'),title='Top 20 pathways: reconstruction')
}
if(panel %in% c('H','all')) redraw_rank('F4H',src='Tumor cell',tgt='Macrophage',colors=c('#fb5483','#4afbae'),title='Tumor - Macrophage: reconstruction')
if(panel %in% c('I','all')) {
 # Compare macrophage-to-tumor information flow for these 14 pathways.
 i<-c('MIF','MHC-I','GALECTIN','VISTA','CSF','CD45','VISFATIN','VCAM','CADM','IL2','ICAM','SN','CD34','APP')
 redraw_rank('F4I_target14',i,src='Macrophage',tgt='Tumor cell',colors=c('#fb5483','#4afbae'),title='Macrophage - Tumor: reconstruction')
}
if(panel %in% c('G','all')) {
 # Draw a circle plot per group using cell counts for node size and network weights for edges.
 script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
 source(file.path(dirname(normalizePath(script)), "figure4g_from_weights.R"))
 draw_figure4g(s, out)
 # Retain the original output filename for existing callers.
 alias <- file.copy(file.path(out, "Figure4G_weighted_circles.png"),
                    file.path(out, "F4G_RECONSTRUCTED.png"), overwrite = TRUE)
 if (!alias) stop("Could not write F4G_RECONSTRUCTED.png")

}
writeLines(capture.output(sessionInfo()),file.path(out,'replot_sessionInfo.txt'))
