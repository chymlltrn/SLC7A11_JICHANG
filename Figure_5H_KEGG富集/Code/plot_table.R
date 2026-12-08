#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript plot_table.R H_KEGG_plotted.tsv OUTPUT_DIRECTORY")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "plot_kegg.R"))
plot_kegg_table(args[[1]], file.path(args[[2]], "Figure5H_KEGG"))
