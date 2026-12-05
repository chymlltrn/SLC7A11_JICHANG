#!/usr/bin/env Rscript
# Redraw the CD4 KEGG panel from either verified analysis. Both inputs share a schema.
# 从两种独立计数入口导出的作图表均可重绘 CD4 KEGG 图。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript redraw_kegg.R path/to/H_KEGG_plotted.tsv output_stem")
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(script_file))))
source(file.path(root, "Figure_5G_GO富集", "Code", "reproduce_figure5_GH.R"))
tab <- read.delim(args[[1]], colClasses = c(term_id = "character"), check.names = FALSE)
stopifnot(nrow(tab) == 20L, !anyDuplicated(tab$term_id),
          all(grepl("^[0-9]{5}$", tab$term_id)), all(is.finite(tab$score)))
dir.create(dirname(args[[2]]), recursive = TRUE, showWarnings = FALSE)
export_panel(args[[2]], tab, plot_kegg, height = 4.35)
