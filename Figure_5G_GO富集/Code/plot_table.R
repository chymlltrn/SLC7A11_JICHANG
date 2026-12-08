#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript plot_table.R G_GO_plotted.tsv OUTPUT_DIRECTORY")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "analyze_figure5_GH.R"))
rows <- read.delim(args[[1]], quote = "", check.names = FALSE)
stopifnot(all(c("term_id", "term", "cell_type", "q_value", "overlap", "term_size", "rich_factor") %in% names(rows)),
          nrow(rows) == 20L, !anyNA(rows$term), !anyNA(rows$term_id),
          setequal(rows$cell_type, c("CD4", "CD8")), all(table(rows$cell_type) == 10L),
          !anyDuplicated(rows[c("cell_type", "term_id")]), all(is.finite(rows$q_value)),
          all(is.finite(rows$rich_factor)), isTRUE(all.equal(rows$rich_factor, rows$overlap / rows$term_size)))
dir.create(args[[2]], recursive = TRUE, showWarnings = FALSE)
export_panel(file.path(args[[2]], "Figure5G_GO"), rows, plot_go)
