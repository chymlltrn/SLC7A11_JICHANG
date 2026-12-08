#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))

plot_celltype_odds <- function(results, out) {
  stopifnot(all(c("cell_type", "log2_or", "stars") %in% names(results)),
            nrow(results) == 13L, !anyNA(results$cell_type), !anyDuplicated(results$cell_type),
            all(is.finite(results$log2_or)))
  results$stars[is.na(results$stars)] <- ""
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  p <- ggplot(results, aes("Treatment", reorder(cell_type, log2_or), fill = log2_or)) +
    geom_tile(color = "white", linewidth = .8) + geom_text(aes(label = stars), fontface = "bold") +
    scale_fill_gradientn(colours = c("#3899BC", "#87D6D5", "#F3F7F9", "#BF84D8", "#881DA5"),
                         limits = c(-2, 2), breaks = c(-1, 0, 1), name = "Log2 odds ratio") +
    scale_x_discrete(expand = c(0,0)) +
    scale_y_discrete(position = "right", expand = c(0,0)) + coord_fixed(ratio = .33) +
    theme_classic(base_size = 10) +
    labs(x = NULL, y = NULL, title = "Cell type enrichment", subtitle = "SLC7A11-Ab vs IgG2b") +
    theme(axis.text.x = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(face = "bold"), legend.title.position = "top",
          legend.key.height = grid::unit(1, "cm"),
          axis.text.y = element_text(colour = "black", margin = margin(l = 3)))
  ggsave(file.path(out, "celltype_odds.pdf"), p, width = 3.6, height = 5.1)
  ggsave(file.path(out, "celltype_odds.png"), p, width = 3.6, height = 5.1, dpi = 160)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript plot_table.R INPUT.tsv OUTPUT_DIRECTORY")
  rows <- read.delim(args[[1]], quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  plot_celltype_odds(rows, args[[2]])
}
