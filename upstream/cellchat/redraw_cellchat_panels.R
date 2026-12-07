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
 # The control group's 20 largest total flows give exactly the labels in Figure 4D.
 # This selection rule was reconstructed, and the original selection script is unavailable.
 control <- s$groups[["Control"]]$netP$prob
 flow <- sort(apply(control, 3, sum), decreasing=TRUE)
 d <- names(head(flow, 20))
 write.csv(data.frame(pathway=names(flow), control_flow=as.numeric(flow)),
           file.path(out,"F4D_control_pathway_ranking.csv"),row.names=FALSE)
 redraw_rank('F4D_target20',d,colors=c('#2d81db','#e42b36'),title='Control top 20 pathways by information flow')
}
if(panel %in% c('H','all')) redraw_rank('F4H',src='Tumor cell',tgt='Macrophage',colors=c('#fb5483','#4afbae'),title='Tumor - Macrophage: reconstruction')
if(panel %in% c('I','all')) {
 # Report all directional signals, then the 14 manuscript labels.
 # The archival default yielded 17. The original three exclusions are undocumented.
 redraw_rank('F4I_all',src='Macrophage',tgt='Tumor cell',colors=c('#fb5483','#4afbae'),title='Macrophage to tumor, all pathways')
 i<-c('MIF','MHC-I','GALECTIN','VISTA','CSF','CD45','VISFATIN','VCAM','CADM','IL2','ICAM','SN','CD34','APP')
 redraw_rank('F4I_target14',i,src='Macrophage',tgt='Tumor cell',colors=c('#fb5483','#4afbae'),title='Macrophage - Tumor: reconstruction')
}
if(panel %in% c('G','all')) {
 # Draw a circle plot per group using cell counts for node size and network weights for edges.
 groups <- names(s$groups)
 nodes <- do.call(rbind, lapply(groups, function(g) {
   z <- s$groups[[g]]
   data.frame(condition=g, cell_type=z$nodes$cell_type, n_cells=z$nodes$n_cells)
 }))
 edges <- do.call(rbind, lapply(groups, function(g) {
   w <- s$groups[[g]]$net$weight
   pair <- expand.grid(source=rownames(w), target=colnames(w), stringsAsFactors=FALSE)
   data.frame(condition=g, pair, count=as.vector(s$groups[[g]]$net$count), weight=as.vector(w))
 }))
 write.csv(nodes, file.path(out,"F4G_nodes.csv"), row.names=FALSE)
 write.csv(edges, file.path(out,"F4G_edges.csv"), row.names=FALSE)
 script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
 source(file.path(dirname(normalizePath(script)), "..", "..", "Figure_4G_CellChat通讯强度圈图", "Code", "figure4g_from_weights.R"))
 draw_figure4g(s, out)
 # Retain the original output filename for existing callers.
 alias <- file.copy(file.path(out, "Figure4G_weighted_circles.png"),
                    file.path(out, "F4G_RECONSTRUCTED.png"), overwrite = TRUE)
 if (!alias) stop("Could not write F4G_RECONSTRUCTED.png")

}
writeLines(capture.output(sessionInfo()),file.path(out,'replot_sessionInfo.txt'))
