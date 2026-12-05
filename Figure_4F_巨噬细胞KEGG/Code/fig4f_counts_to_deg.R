#!/usr/bin/env Rscript
# Reanalysis of macrophages in the archived final annotation. The cell identities
# are a required input; this script starts from counts and does not infer those labels.
# 用已归档的巨噬细胞身份和原始计数重算差异基因。
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) stop("Expected: <six-sample 10x root> <annotation.csv> <output> [v4|v5]")
implementation <- if (length(args) == 4L) match.arg(args[4], c("v4", "v5")) else "v4"
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(limma)
})
out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cells <- read.csv(args[2], check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("cell_id", "orig.ident", "ALLTYPE") %in% names(cells)),
          !anyDuplicated(cells$cell_id))
cells <- cells[!is.na(cells$ALLTYPE) & cells$ALLTYPE == "Macrophage", , drop = FALSE]
samples <- c("C1", "C2", "C3", "T1", "T2", "T3")
stopifnot(setequal(samples, unique(cells$orig.ident)))
counts <- list()
detected <- NULL
for (sample in samples) {
  path <- file.path(args[1], sample)
  mat <- Read10X(path)
  if (is.list(mat)) mat <- mat[["Gene Expression"]]
  if (is.null(detected)) {
    detected <- setNames(numeric(nrow(mat)), rownames(mat))
  }
  stopifnot(identical(names(detected), rownames(mat)))
  detected <- detected + Matrix::rowSums(mat > 0)
  colnames(mat) <- paste0(sample, "_", colnames(mat))
  keep <- cells$cell_id[cells$orig.ident == sample]
  missing <- setdiff(keep, colnames(mat))
  if (length(missing)) stop(sample, ": unmatched cell IDs: ", length(missing))
  counts[[sample]] <- mat[, keep, drop = FALSE]
}
# The archived whole-cell script used min.cells=3 before QC. Preserve that
# feature universe when testing the selected cells and adjusting Wilcoxon p values.
counts <- do.call(cbind, unname(counts))
counts <- counts[detected >= 3, cells$cell_id, drop = FALSE]
object <- CreateSeuratObject(counts, min.cells = 0, min.features = 0)
stopifnot(identical(colnames(object), cells$cell_id))
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
condition <- ifelse(cells$orig.ident %in% c("T1", "T2", "T3"), "SLC7A11-Ab", "IgG2b")
Idents(object) <- factor(condition, levels = c("IgG2b", "SLC7A11-Ab"))
# The Methods specify Seurat 4.0. Use its per-group mean + 1 convention
# explicitly and Seurat 5's compatibility implementation of its Wilcoxon test.
v4_mean <- function(x) log2(Matrix::rowMeans(expm1(x)) + 1)
if (implementation == "v4") {
  wilcoxon <- "wilcox_limma"
  mean_expression <- v4_mean
} else {
  wilcoxon <- "wilcox"
  mean_expression <- NULL
}
de <- FindMarkers(object, ident.1 = "SLC7A11-Ab", ident.2 = "IgG2b",
                  assay = "RNA", slot = "data", test.use = wilcoxon,
                  mean.fxn = mean_expression, fc.name = "avg_log2FC",
                  min.pct = .3, logfc.threshold = .5, only.pos = FALSE, verbose = FALSE)
de$symbol <- rownames(de)
stopifnot(all.equal(de$p_val_adj, pmin(1, de$p_val * nrow(object)), tolerance = 1e-12))
write.csv(de, file.path(out, "macrophage_wilcoxon.csv"), row.names = FALSE)
sample_counts <- as.data.frame(table(sample = cells$orig.ident, condition = condition))
write.csv(subset(sample_counts, Freq > 0), file.path(out, "sample_counts.csv"), row.names = FALSE)
writeLines(c(paste("FC and Wilcoxon implementation:", implementation),
             sprintf("Cells: %d; features: %d", ncol(object), nrow(object)),
             sprintf("Tested: %d; Bonferroni < 0.05: %d", nrow(de), sum(de$p_val_adj < .05))),
           file.path(out, "de_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "de_session.txt"))
