# Rscript prepare_cellchat_expression.R annotated_Seurat.rds output_dir [historical_CellChat.rds]
# Create one input per condition from the annotated count matrix. The optional historical
# model enables validation only. No historical probabilities or overexpression calls are copied.
suppressPackageStartupMessages({library(CellChat); library(Seurat)})
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) %in% 2:3, as.character(packageVersion("CellChat")) == "1.6.1")
s <- readRDS(a[1])
meta <- s[[]]
labels <- c("Tumor cell", "Fibroblast", "Epithelial", "Endothelial", "Macrophage", "T cell",
            "NK", "Neutrophil", "DC", "B cell", "Mast cell", "Tuft cell", "Monocyte")
meta$labels <- factor(meta$ALLTYPE, levels = labels)
meta$samples <- factor(meta$old.ident)
condition <- c(C1="Control", C2="Control", C3="Control", T1="1A4_Antibody", T2="1A4_Antibody", T3="1A4_Antibody")
meta$condition <- unname(condition[as.character(meta$samples)])
stopifnot(!anyNA(meta$labels), !anyNA(meta$condition))
rna <- LayerData(s, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(rna), rownames(meta)))
rm(s); invisible(gc())
if (length(a) == 3) historical <- readRDS(a[3])
dir.create(a[2], recursive = TRUE, showWarnings = FALSE)
for (g in unique(meta$condition)) {
  ids <- rownames(meta)[meta$condition == g]
  expr <- NormalizeData(rna[, ids, drop = FALSE], normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  obj <- createCellChat(expr, meta = droplevels(meta[ids, , drop = FALSE]), group.by = "labels")
  obj@DB <- CellChatDB.mouse
  obj@options$parameter <- list(type.mean="triMean", trim=.1, raw.use=FALSE, population.size=TRUE, nboot=100L, seed.use=1L, Kh=.5, n=1)
  if (length(a) == 3) {
    ref <- historical[[g]]
    stopifnot(identical(dimnames(expr), dimnames(ref@data)), identical(as.character(obj@idents), as.character(ref@idents)),
              identical(levels(obj@idents), levels(ref@idents)), identical(obj@DB, ref@DB))
    diff <- expr - ref@data
    err <- if (length(diff@x)) max(abs(diff@x)) else 0
    message(g, " count-normalized input maximum absolute difference vs historical expression: ", err)
    stopifnot(err < 1e-9)
    rm(diff)
  }
  saveRDS(setNames(list(obj),g), file.path(a[2], paste0(g, "_expression.rds")), compress=FALSE)
}
