#!/usr/bin/env Rscript
# Recluster both lineages from RNA counts using recorded sample membership
# and the analysis settings stored in the historical Seurat command logs.
# 根据历史对象的细胞清单、原始计数和分析参数，重新聚类两个谱系。
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript reprocess_lineages.R all_cell.rds macro_final.rds T_final.rds fresh_output_dir")
}
out <- args[4]
if (dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(Seurat.object.assay.version = "v3")
all_cells <- readRDS(args[1])
full_counts <- LayerData(all_cells, assay = "RNA", layer = "counts")
full_class <- setNames(as.character(all_cells$ALLTYPE), Cells(all_cells))
rm(all_cells)
invisible(gc())

build_lineage <- function(ref_file, label, panel) {
  ref <- readRDS(ref_file)
  ids <- Cells(ref)
  stopifnot(all(ids %in% colnames(full_counts)), all(full_class[ids] == label))
  ref_counts <- LayerData(ref, assay = "RNA", layer = "counts")
  counts <- full_counts[rownames(ref_counts), ids, drop = FALSE]
  stopifnot(Matrix::nnzero(counts - ref_counts) == 0)
  x <- CreateSeuratObject(counts, min.features = 0, min.cells = 0)
  stopifnot(identical(Cells(x), ids))
  # Only the retained cell list and numerical settings are taken from ref at this stage.
  # 此处采用历史对象保留的细胞及参数，重新计算表达归一化、主成分、邻居图和嵌入。
  nd <- ref@commands[["FindNeighbors.RNA.pca"]]@params
  ur <- ref@commands[["RunUMAP.RNA.pca"]]@params
  cr <- ref@commands[["FindClusters"]]@params
  pc <- ref@commands[["RunPCA.RNA"]]@params
  vf <- ref@commands[["FindVariableFeatures.RNA"]]@params
  nm <- ref@commands[["NormalizeData.RNA"]]@params
  x <- NormalizeData(x, normalization.method = nm$normalization.method, scale.factor = nm$scale.factor)
  x <- FindVariableFeatures(x, selection.method = vf$selection.method, nfeatures = vf$nfeatures)
  x <- ScaleData(x)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = pc$npcs, seed.use = pc$seed.use)
  x <- RunUMAP(x, reduction = "pca", dims = ur$dims, seed.use = ur$seed.use,
               n.neighbors = ur$n.neighbors, min.dist = ur$min.dist, metric = ur$metric)
  x <- FindNeighbors(x, reduction = "pca", dims = nd$dims, k.param = nd$k.param,
                     prune.SNN = nd$prune.SNN, n.trees = nd$n.trees)
  x <- FindClusters(x, resolution = cr$resolution, algorithm = cr$algorithm, random.seed = cr$random.seed)
  overlap <- table(fresh = x$seurat_clusters, archived = ref$seurat_clusters)
  choose2 <- function(n) sum(n * (n - 1) / 2)
  expected <- choose2(rowSums(overlap)) * choose2(colSums(overlap)) / choose2(sum(overlap))
  ari <- (choose2(overlap) - expected) / ((choose2(rowSums(overlap)) + choose2(colSums(overlap))) / 2 - expected)
  e <- Embeddings(x, "umap")
  re <- Embeddings(ref, "umap")[ids, , drop = FALSE]
  d <- data.frame(cell = ids, sample = ref$old.ident, UMAP1 = e[, 1], UMAP2 = e[, 2],
                  fresh_cluster = x$seurat_clusters, archived_subtype = ref$celltype)
  write.csv(d, file.path(out, paste0(panel, "_fresh_embedding.csv")), row.names = FALSE)
  write.csv(as.data.frame.matrix(overlap), file.path(out, paste0(panel, "_clusters.csv")))
  p <- ggplot(d, aes(UMAP1, UMAP2, colour = archived_subtype)) +
    geom_point(size = 0.4) + coord_equal() + theme_classic() +
    labs(title = paste(panel, "new UMAP from archived cohort counts"), colour = "Archived subtype")
  ggsave(file.path(out, paste0(panel, "_fresh_umap.png")), p, width = 9, height = 7, dpi = 150, bg = "white")
  # A fresh cluster receives a historical biological name only when the
  # partition agrees exactly, allowing a permutation of numeric cluster IDs.
  # 簇编号可重排，仅在细胞分区严格相同时转用已核验的历史亚型名。
  exact_partition <- all(rowSums(overlap > 0) == 1L) && all(colSums(overlap > 0) == 1L)
  if (exact_partition) {
    historical_labels <- split(as.character(ref$celltype), ref$seurat_clusters)
    stopifnot(all(vapply(historical_labels, function(v) length(unique(v)) == 1L, logical(1))))
    archived_id <- colnames(overlap)[max.col(as.matrix(overlap))]
    by_fresh_cluster <- setNames(vapply(historical_labels[archived_id], function(v) v[1], character(1)),
                                 rownames(overlap))
    derived <- unname(by_fresh_cluster[as.character(x$seurat_clusters)])
    stopifnot(identical(derived, as.character(ref$celltype)))
    if (panel == "Figure5A") {
      comp <- as.data.frame(table(sample = as.character(ref$old.ident), celltype = derived), responseName = "count")
      comp$denominator <- ave(comp$count, comp$sample, FUN = sum)
      comp$proportion_percent <- 100 * comp$count / comp$denominator
      write.csv(comp, file.path(out, "Figure5B_from_new_clusters.csv"), row.names = FALSE)
      shown <- subset(comp, sample %in% c("C1", "T2"))
      cp <- ggplot(shown, aes(sample, proportion_percent, fill = celltype)) +
        geom_col() + theme_classic() + labs(x = NULL, y = "Within-sample T-cell proportion (%)", fill = "Subtype")
      ggsave(file.path(out, "Figure5B_from_new_clusters.png"), cp, width = 7, height = 5, dpi = 150, bg = "white")
    }
  }
  data.frame(panel = panel, complete_class_cells = sum(full_class == label), final_cohort_cells = ncol(x),
             dimensions = max(nd$dims), resolution = cr$resolution, fresh_clusters = nrow(overlap),
             archived_clusters = ncol(overlap), adjusted_Rand_index = ari,
             variable_features_in_common = length(intersect(VariableFeatures(x), VariableFeatures(ref))),
             max_absolute_coordinate_difference = max(abs(unname(e) - unname(re))))
}
results <- rbind(build_lineage(args[2], "Macrophage", "Figure4J"),
                 build_lineage(args[3], "T cell", "Figure5A"))
write.csv(results, file.path(out, "lineage_validation.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
