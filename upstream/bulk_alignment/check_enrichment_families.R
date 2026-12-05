#!/usr/bin/env Rscript
# Sensitivity to the family of GO / KEGG hypotheses used for BH correction.
# Compare two families while holding the assay-specific background and DEGs fixed.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript check_enrichment_families.R reproduce_figure5_GH.R GSE316624_transcripts_fpkm.txt.gz analysis_results new_summary.tsv")
}
source(args[1], local = TRUE)
annotation_path <- args[2]
results <- args[3]
output <- args[4]
if (file.exists(output)) stop("Output exists: ", output)

connection <- gzfile(annotation_path, open = "rt")
header <- strsplit(readLines(connection, n = 1L), "\t", fixed = TRUE)[[1L]]
close(connection)
fields <- c("gene_id", "GO", "KEGG")
stopifnot(all(fields %in% header))
annotation <- read.delim(annotation_path, check.names = FALSE, quote = "", comment.char = "",
                         colClasses = ifelse(header %in% fields, "character", "NULL"), fileEncoding = "UTF-8")
read_results <- function(stem, classes = NA) {
  read.delim(file.path(results, paste0(stem, ".tsv")), quote = "", comment.char = "",
             check.names = FALSE, colClasses = classes)
}
check_close <- function(observed, expected, field) {
  if (!all(is.finite(observed)) || !all(is.finite(expected)) ||
      !all(abs(observed - expected) <= 1e-8 * pmax(abs(expected), .Machine$double.xmin))) {
    stop("Recomputed ", field, " disagrees with the input analysis. Check counts, annotation and universe.")
  }
}
check_family <- function(database, lineage) {
  label <- paste(database, lineage, sep = "_")
  de <- read_results(paste0("DESeq2_", lineage))
  reported <- read_results(label, c(term_id = "character"))
  stopifnot(is.logical(de$is_deg), !anyNA(de$is_deg), !anyNA(de$feature_id), !anyDuplicated(de$feature_id),
            !anyDuplicated(reported$term_id))
  sets <- read_annotations(annotation, database, annotation$gene_id)
  bg <- intersect(de$feature_id, sets$feature_ids)
  selected <- intersect(de$feature_id[de$is_deg], bg)
  in_background <- sets$feature_ids %in% bg
  total <- nrow(sets$labels)
  term_size <- tabulate(sets$term_index[in_background], nbins = total)
  hits <- tabulate(sets$term_index[sets$feature_ids %in% selected], nbins = total)
  eligible <- term_size > 0L
  matched <- match(reported$term_id, sets$labels$term_id)
  stopifnot(length(bg) > 0L, length(selected) > 0L, !anyNA(matched), setequal(matched, which(hits > 0L)),
            all(reported$background_size == length(bg)), all(reported$selected_size == length(selected)),
            all(reported$term_size == term_size[matched]), all(reported$overlap == hits[matched]))
  # P[X >= 0] is 1 for a zero-hit term; only sets with a nonempty tested background are eligible.
  p <- phyper(hits[eligible] - 1L, term_size[eligible], length(bg) - term_size[eligible],
              length(selected), lower.tail = FALSE)
  idx <- match(matched, which(eligible))
  check_close(reported$p_value, p[idx], paste(label, "hypergeometric P"))
  q_hits <- p.adjust(p[idx], method = "BH")
  q_all <- p.adjust(p, method = "BH")
  check_close(reported$q_value, q_hits, paste(label, "BH on hit terms"))
  stopifnot(all(p[hits[eligible] == 0L] == 1), all(q_all[idx] + .Machine$double.eps >= q_hits))
  data.frame(analysis = label, background_genes = length(bg), selected_genes = length(selected),
             terms_with_hits = nrow(reported), all_eligible_terms = sum(eligible),
             zero_hit_terms = sum(eligible & hits == 0L), significant_BH_hit_terms = sum(q_hits < 0.05),
             significant_BH_all_eligible = sum(q_all < 0.05),
             min_BH_hit_terms = min(q_hits), min_BH_all_eligible = min(q_all))
}
summary <- rbind(check_family("GO", "CD4"), check_family("GO", "CD8"), check_family("KEGG", "CD4"))
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.table(summary, output, sep = "\t", row.names = FALSE, quote = FALSE)
