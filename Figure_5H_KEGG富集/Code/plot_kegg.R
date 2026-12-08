#!/usr/bin/env Rscript
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(script_file))))
source(file.path(root, "Figure_5G_GO富集", "Code", "analyze_figure5_GH.R"))

plot_kegg_table <- function(input, stem) {
  tab <- read.delim(input, colClasses = c(term_id = "character"), check.names = FALSE)
  stopifnot(nrow(tab) == 20L, all(c("term_id", "term", "score") %in% names(tab)),
            !anyNA(tab$term), !anyDuplicated(tab$term_id),
            all(grepl("^[0-9]{5}$", tab$term_id)), all(is.finite(tab$score)))
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  export_panel(stem, tab, plot_kegg, height = 4.35)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript plot_kegg.R H_KEGG_plotted.tsv OUTPUT_STEM")
  plot_kegg_table(args[[1]], args[[2]])
}
