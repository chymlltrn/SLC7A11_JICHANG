#!/usr/bin/env Rscript
# Compare two count-based analyses and their plotted terms. 同口径比较两套差异及富集表。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript compare_figure5_analyses.R GEO_output recount_output new_comparison")
out <- args[3]
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) stop("Output must be new or empty")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_result <- function(root, name) {
  # Numeric-looking KEGG IDs such as 04060 are five-character identifiers.
  classes <- if (startsWith(name, "DESeq2_")) c(feature_id = "character") else c(term_id = "character")
  read.delim(file.path(root, paste0(name, ".tsv")), quote = "", comment.char = "",
             check.names = FALSE, colClasses = classes)
}
write_result <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
de_metrics <- list()
for (cell in c("CD4", "CD8")) {
  name <- paste0("DESeq2_", cell)
  a <- read_result(args[1], name)
  b <- read_result(args[2], name)
  stopifnot(!anyDuplicated(a$feature_id), !anyDuplicated(b$feature_id))
  joint <- merge(a, b, by = "feature_id", suffixes = c("_GEO", "_recount"))
  de_a <- a$feature_id[a$is_deg]
  de_b <- b$feature_id[b$is_deg]
  shared <- joint[joint$is_deg_GEO & joint$is_deg_recount, ]
  lfc_ok <- is.finite(joint$log2FoldChange_GEO) & is.finite(joint$log2FoldChange_recount)
  de_metrics[[cell]] <- data.frame(cell_type = cell, tested_GEO = nrow(a), tested_recount = nrow(b),
      shared_tested = nrow(joint), finite_adjusted_P_GEO = sum(is.finite(a$padj)),
      finite_adjusted_P_recount = sum(is.finite(b$padj)), DEG_GEO = length(de_a), DEG_recount = length(de_b),
      shared_DEG = nrow(shared), shared_DEG_same_direction = sum(sign(shared$log2FoldChange_GEO) == sign(shared$log2FoldChange_recount)),
      DEG_union = length(union(de_a, de_b)), finite_LFC_pairs = sum(lfc_ok),
      spearman_LFC_shared_genes = cor(joint$log2FoldChange_GEO[lfc_ok], joint$log2FoldChange_recount[lfc_ok], method = "spearman"),
      median_absolute_LFC_delta = median(abs(joint$log2FoldChange_GEO[lfc_ok] - joint$log2FoldChange_recount[lfc_ok])))
}
write_result(do.call(rbind, de_metrics), "DE_comparison")
ora_metrics <- list()
for (name in c("GO_CD4", "GO_CD8", "KEGG_CD4")) {
  a <- read_result(args[1], name)
  b <- read_result(args[2], name)
  a$rank <- seq_len(nrow(a))
  b$rank <- seq_len(nrow(b))
  top <- if (name == "KEGG_CD4") 20L else 10L
  stopifnot(!anyDuplicated(a$term_id), !anyDuplicated(b$term_id), nrow(a) >= top, nrow(b) >= top)
  both <- intersect(a$term_id, b$term_id)
  shown <- intersect(head(a$term_id, top), head(b$term_id, top))
  ora_metrics[[name]] <- data.frame(analysis = name, background_GEO = a$background_size[1L],
      background_recount = b$background_size[1L], annotated_DEG_GEO = a$selected_size[1L],
      annotated_DEG_recount = b$selected_size[1L], terms_with_hits_GEO = nrow(a),
      terms_with_hits_recount = nrow(b), terms_with_hits_both = length(both),
      below_BH_0.05_GEO = sum(a$q_value < 0.05), below_BH_0.05_recount = sum(b$q_value < 0.05),
      shown_per_analysis = top, shown_in_both = length(shown))
  keys <- c("term_id", "term", "rank", "overlap", "term_size", "p_value", "q_value")
  full <- merge(a[keys], b[keys], by = c("term_id", "term"), all = TRUE, suffixes = c("_GEO", "_recount"))
  write_result(full, paste0(name, "_term_comparison"))
}
write_result(do.call(rbind, ora_metrics), "enrichment_comparison")
