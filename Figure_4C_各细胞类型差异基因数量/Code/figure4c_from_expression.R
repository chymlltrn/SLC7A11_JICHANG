#!/usr/bin/env Rscript
# Figure 4C. Reconstructed within-cell-type differential expression.
# 图 4C。在每类细胞内，比较治疗组与对照组的表达。
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:4) {
  stop("Usage: Rscript figure4c_from_expression.R annotated_all_cell.rds|six_library_parent fresh_output_dir [all_six|C1_T2] [cell_annotation.csv]")
}
out <- args[2]
if (dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
scope <- if (length(args) >= 3L) match.arg(args[3], c("all_six", "C1_T2")) else "all_six"
all_samples <- c("C1", "C2", "C3", "T1", "T2", "T3")
if (dir.exists(args[1])) {
  # Raw-count route. Import only cell IDs and their archived biological assignments.
  # 从原始计数出发，仅从历史注释表读取条形码、样本和细胞大类。
  if (length(args) != 4L) stop("For a 10X root, also supply a cell_annotation.csv with cell_id, sample and celltype.")
  annotation <- read.csv(args[4], stringsAsFactors = FALSE)
  stopifnot(all(c("cell_id", "sample", "celltype") %in% names(annotation)), !anyDuplicated(annotation$cell_id))
  locations <- setNames(file.path(args[1], all_samples), all_samples)
  options(Seurat.object.assay.version = "v3")
  counts <- Read10X(data.dir = locations)
  obj <- CreateSeuratObject(counts, min.features = 200, min.cells = 3)
  rm(counts)
  invisible(gc())
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 15)
  stopifnot(setequal(annotation$cell_id, Cells(obj)))
  annotation <- annotation[match(Cells(obj), annotation$cell_id), , drop = FALSE]
  stopifnot(identical(as.character(obj$orig.ident), annotation$sample), !anyNA(annotation$celltype))
  obj$ALLTYPE <- annotation$celltype
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
} else {
  if (length(args) == 4L) stop("A cell annotation CSV is accepted only with a 10X directory input.")
  obj <- readRDS(args[1])
}
DefaultAssay(obj) <- "RNA"
md <- obj[[]]
stopifnot(setequal(unique(as.character(md$orig.ident)), all_samples), !anyNA(md$ALLTYPE))
if (scope == "C1_T2") obj <- subset(obj, cells = rownames(md)[md$orig.ident %in% c("C1", "T2")])
md <- obj[[]]
classes <- c("Tumor cell", "Fibroblast", "Epithelial", "Endothelial", "Macrophage",
             "T cell", "NK", "Neutrophil", "DC", "B cell", "Mast cell", "Tuft cell", "Monocyte")
stopifnot(setequal(as.character(unique(md$ALLTYPE)), classes))
Idents(obj) <- md$ALLTYPE
rows <- lapply(classes, function(cl) {
  s <- subset(obj, idents = cl)
  Idents(s) <- ifelse(s$orig.ident %in% c("C1", "C2", "C3"), "Control", "Antibody")
  stopifnot(length(unique(Idents(s))) == 2L)
  de <- FindMarkers(s, assay = "RNA", slot = "data", ident.1 = "Antibody", ident.2 = "Control",
                    test.use = "wilcox", min.pct = 0.25, logfc.threshold = 0.25, only.pos = FALSE)
  stopifnot(all(is.finite(de$p_val)), !anyDuplicated(rownames(de)))
  de$gene <- rownames(de)
  de$cell_type <- cl
  # The two adjustments differ in the number of hypotheses.
  # 分别按本细胞类型正式检验的基因数、对象全部 RNA 基因数校正。
  de$p_adj_tested_genes <- p.adjust(de$p_val, method = "bonferroni")
  keep <- de$p_adj_tested_genes < 0.05
  assay_keep <- de$p_val_adj < 0.05
  write.csv(de, file.path(out, paste0(gsub(" ", "_", cl), "_genes.csv")), row.names = FALSE)
  data.frame(Cell_Type = cl, Up_DEGs = sum(keep & de$avg_log2FC > 0),
             Down_DEGs = sum(keep & de$avg_log2FC < 0), tested_genes = nrow(de),
             assay_genes = nrow(s[["RNA"]]), cells_control = sum(Idents(s) == "Control"),
             cells_antibody = sum(Idents(s) == "Antibody"),
             Up_assay_Bonferroni = sum(assay_keep & de$avg_log2FC > 0),
             Down_assay_Bonferroni = sum(assay_keep & de$avg_log2FC < 0))
})
stats <- do.call(rbind, rows)
write.csv(stats, file.path(out, "DEG_statistics_recalculated.csv"), row.names = FALSE)
long <- reshape(stats[c("Cell_Type", "Up_DEGs", "Down_DEGs")],
                varying = c("Up_DEGs", "Down_DEGs"), v.names = "Gene_count",
                timevar = "direction", times = c("Up", "Down"), direction = "long")
long$direction <- factor(long$direction, c("Up", "Down"))
long$Cell_Type <- factor(long$Cell_Type, levels = rev(classes))
fig <- ggplot(long, aes(direction, Cell_Type, fill = Gene_count)) +
  geom_tile() + geom_text(aes(label = Gene_count), size = 3, fontface = "bold") +
  scale_fill_gradientn(colours = c("#FFFFFF", "#FF57A1", "#FF0011"),
                       breaks = c(0, 500, 1000), name = NULL) +
  scale_x_discrete(position = "top", labels = c(Up = "Up DEGs", Down = "Down DEGs"),
                   expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(theme = theme(legend.key.height = grid::unit(6, "cm"),
                                             legend.key.width = grid::unit(0.24, "cm")),
                                frame.colour = "black", ticks.colour = "black")) +
  theme_classic(base_size = 11) +
  theme(axis.title = element_blank(), axis.line = element_blank(),
        axis.text = element_text(colour = "black", face = "bold"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65))
ggsave(file.path(out, "Figure4C_reanalysis.png"), fig, width = 4.3, height = 4.2, dpi = 250, bg = "white")
ggsave(file.path(out, "Figure4C_reanalysis.pdf"), fig, width = 4.3, height = 4.2, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
