#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))

plot_macrophage_kegg <- function(view, out) {
  stopifnot(all(c("ID", "name", "passed_cutoffs", "ratio", "pvalue") %in% names(view)),
            nrow(view) == 14L, !anyNA(view$ID), !anyDuplicated(view$ID))
  view$passed_cutoffs <- as.logical(view$passed_cutoffs)
  stopifnot(!anyNA(view$passed_cutoffs))
  if ("raster_order" %in% names(view)) {
    stopifnot(setequal(view$raster_order, seq_len(nrow(view))))
    view <- view[order(view$raster_order), , drop = FALSE]
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  plot_data <- view[view$passed_cutoffs, , drop = FALSE]
  stopifnot(!anyNA(plot_data$name), all(is.finite(plot_data$ratio)),
            all(is.finite(plot_data$pvalue)), all(plot_data$pvalue > 0))
  if (!nrow(plot_data)) {
    fig <- ggplot() + annotate("text", x = 0, y = 0, label = "No displayed pathway passed the specified cutoffs") +
      theme_void()
  } else {
    plot_data$label <- factor(plot_data$name, levels = rev(plot_data$name))
    fig <- ggplot(plot_data, aes(x = ratio, y = label, fill = -log10(pvalue))) +
      geom_col(width = .7) + scale_fill_gradient(low = "#477be8", high = "#b71c42") +
      scale_y_discrete(labels = function(z) vapply(z, function(s) paste(strwrap(s, 38), collapse = "\n"), character(1))) +
      labs(x = "Gene ratio", y = NULL, fill = expression(-log[10](italic(P)))) + theme_bw(base_size = 10)
  }
  fig <- fig + labs(title = "Mouse macrophage KEGG overrepresentation",
                    subtitle = sprintf("SLC7A11-Ab vs IgG2b | %d of %d selected pathways pass", nrow(plot_data), nrow(view)))
  ggsave(file.path(out, "figure4F_kegg.pdf"), fig, width = 10, height = 6.5)
  ggsave(file.path(out, "figure4F_kegg.png"), fig, width = 10, height = 6.5, dpi = 150)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript plot_table.R INPUT.tsv OUTPUT_DIRECTORY")
  rows <- read.delim(args[[1]], quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  plot_macrophage_kegg(rows, args[[2]])
}
