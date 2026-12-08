# Supplementary Figure 5B. Input counts include all 13 annotated cell classes.
# 补图 5B 以各样本全部 13 类细胞为分母，按指定顺序展示其中 12 类。
s5b_plot <- function(sample, celltype, count, denominator) {
  samples <- c("C1", "T2")
  display <- c("Tumor cell", "B cell", "DC", "Endothelial", "Fibroblast", "T cell",
               "Macrophage", "Mast cell", "Monocyte", "Neutrophil", "NK", "Tuft cell")
  d <- data.frame(sample = as.character(sample), celltype = as.character(celltype),
                  count = count, denominator = denominator)
  d <- d[d$sample %in% samples, , drop = FALSE]
  stopifnot(!anyNA(d), is.numeric(d$count), is.numeric(d$denominator),
            all(is.finite(d$count)), all(d$count >= 0), all(d$count == floor(d$count)),
            all(d$denominator > 0), setequal(d$sample, samples),
            setequal(d$celltype, c(display, "Epithelial")),
            all(table(d$sample, d$celltype) == 1L),
            all(ave(d$count, d$sample, FUN = sum) == d$denominator))
  d$percent <- 100 * d$count / d$denominator
  d <- d[d$celltype %in% display, , drop = FALSE]
  d$sample <- factor(d$sample, levels = samples)
  d$celltype <- factor(d$celltype, levels = display)

  ggplot(d, aes(sample, percent, fill = sample)) +
    geom_col(width = .6) +
    geom_text(aes(label = sprintf("%.1f%%", percent)), vjust = -.4, size = 2.8) +
    facet_wrap(vars(celltype), ncol = 6, scales = "free_y", axes = "all",
               axis.labels = "all", labeller = as_labeller(function(x) paste("Cell Type:", x))) +
    scale_fill_manual(values = c(C1 = "#4C8BB8", T2 = "#E06B5B"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(.02, .18))) +
    labs(x = "Sample", y = "Proportion (%)") +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text = element_text(colour = "black"), axis.line = element_line(linewidth = .3),
          panel.spacing.x = grid::unit(.9, "lines"), panel.spacing.y = grid::unit(.8, "lines"))
}

save_s5b <- function(p, path) {
  ggsave(path, p, width = 15, height = 5.1, dpi = 180, bg = "white")
}
