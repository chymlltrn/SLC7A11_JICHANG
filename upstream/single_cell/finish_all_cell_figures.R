#!/usr/bin/env Rscript
# Restore the historical cluster annotations after count-matrix reprocessing.
# 在原始矩阵重算后，根据归档分簇与原始注释规则复现各细胞比例。
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript finish_all_cell_figures.R new_embedding.csv figure4A_cell_table.csv fresh_output_dir")
}
out <- args[3]
if (dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
new <- read.csv(args[1], stringsAsFactors = FALSE)
ref <- read.csv(args[2], stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(new$cell), !anyDuplicated(ref$cell_id), setequal(new$cell, ref$cell_id))
ref <- ref[match(new$cell, ref$cell_id), , drop = FALSE]
stopifnot(identical(new$sample, ref$sample))

# Cluster mapping transcribed from the recovered 1030code.R. It applies only
# to the 28 archived clusters. 该规则仅适用于历史的 28 个簇。
mapping <- list("Tumor cell" = c(0, 2, 4, 6, 11), "Fibroblast" = c(1, 7, 14, 8, 10),
                "Epithelial" = c(3, 12, 9), "Endothelial" = 27, "Macrophage" = c(5, 16, 18, 23),
                "T cell" = c(15, 19, 21), "NK" = 17, "Neutrophil" = 20, "DC" = 24,
                "B cell" = 25, "Mast cell" = 26, "Tuft cell" = 22, "Monocyte" = 13)
keys <- unlist(mapping, use.names = FALSE)
stopifnot(!anyDuplicated(keys), setequal(keys, 0:27))
labels <- setNames(rep(names(mapping), lengths(mapping)), keys)
major <- unname(labels[as.character(ref$cluster)])
stopifnot(!anyNA(major), identical(major, ref$celltype))
new$celltype <- factor(major, levels = names(mapping))

draw_umap <- function(d, file) {
  p <- ggplot(d, aes(UMAP1, UMAP2, colour = celltype)) +
    geom_point(size = 0.2) + coord_equal() + theme_classic() +
    guides(colour = guide_legend(override.aes = list(size = 2))) + labs(colour = "Cell type")
  ggsave(file.path(out, file), p, width = 9, height = 7, dpi = 150, bg = "white")
}
draw_umap(new, "4A_new_embedding_archived_annotation.png")
old <- data.frame(UMAP1 = ref$UMAP1, UMAP2 = ref$UMAP2, celltype = new$celltype)
draw_umap(old, "4A_archived_embedding_archived_annotation.png")
samples <- factor(new$sample, levels = c("C1", "C2", "C3", "T1", "T2", "T3"))
comp <- as.data.frame(table(sample = samples, celltype = new$celltype), responseName = "count")
comp$denominator <- ave(comp$count, comp$sample, FUN = sum)
comp$proportion_percent <- 100 * comp$count / comp$denominator
shown <- subset(comp, sample %in% c("C1", "T2"))
write.csv(comp, file.path(out, "S5B_all_six.csv"), row.names = FALSE)
p <- ggplot(shown, aes(sample, proportion_percent, fill = celltype)) +
  geom_col() + coord_flip() + theme_classic() + labs(y = "Within-sample proportion (%)", x = NULL, fill = "Cell type")
ggsave(file.path(out, "S5B_C1_T2.png"), p, width = 8, height = 5, dpi = 150, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
