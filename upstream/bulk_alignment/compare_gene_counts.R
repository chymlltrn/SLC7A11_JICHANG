#!/usr/bin/env Rscript
# Compare an independent gene count with GEO transcript counts summed by gene.
# 将独立重算的基因计数与 GEO 按基因合并后的转录本计数逐项比较。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: compare_gene_counts.R featureCounts.tsv GEO_transcripts_fpkm.txt.gz sample output_dir")
out <- args[4]
if (dir.exists(out) && length(list.files(out))) stop("Use an empty output directory")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fc <- read.delim(args[1], comment.char = "#", quote = "", check.names = FALSE)
stopifnot(ncol(fc) == 7L, identical(names(fc)[1:2], c("Geneid", "Chr")))
geo_counts <- paste0("count.", args[3])
con <- gzfile(args[2]); hdr <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]; close(con)
stopifnot(all(c("gene_id", geo_counts) %in% hdr))
col_classes <- rep("NULL", length(hdr))
col_classes[match("gene_id", hdr)] <- "character"
col_classes[match(geo_counts, hdr)] <- "numeric"
geo <- read.delim(gzfile(args[2]), header = TRUE, sep = "\t", quote = "", comment.char = "",
                  check.names = FALSE, colClasses = col_classes, row.names = NULL)
# Strip Ensembl version numbers and retain the PAR_Y suffix, if present.
stable <- function(z) sub("\\.[0-9]+(_PAR_Y)?$", "\\1", z)
collapse <- function(gene, values) {
  ok <- !is.na(gene) & nzchar(gene)
  stopifnot(all(is.finite(values[ok])), all(values[ok] >= 0))
  x <- rowsum(matrix(values[ok], ncol = 1L), stable(gene[ok]), reorder = FALSE)
  setNames(x[, 1L], rownames(x))
}
g <- collapse(geo$gene_id, geo[[geo_counts]])
f <- collapse(fc$Geneid, fc[[7L]])
ids <- union(names(g), names(f))
both <- ids %in% names(g) & ids %in% names(f)
tab <- data.frame(gene_id = ids, in_GEO = ids %in% names(g), in_featureCounts = ids %in% names(f),
                  GEO_transcript_sum = as.numeric(g[ids]), independent_fragments = as.numeric(f[ids]))
tab$difference <- tab$independent_fragments - tab$GEO_transcript_sum
write.table(tab, gzfile(file.path(out, "genes.tsv.gz")), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
j <- tab[both, ]
active <- subset(j, GEO_transcript_sum > 0 | independent_fragments > 0)
metrics <- data.frame(sample = args[3], GEO_genes = length(g), independently_annotated_genes = length(f),
                      overlap_genes = nrow(j), genes_expressed_in_either = nrow(active),
                      identical_counts = sum(j$difference == 0), identical_counts_expressed = sum(active$difference == 0),
                      GEO_sum = sum(g), independent_sum = sum(f),
                      pearson_log1p_expressed = cor(log1p(active$GEO_transcript_sum), log1p(active$independent_fragments)),
                      spearman_expressed = cor(active$GEO_transcript_sum, active$independent_fragments, method = "spearman"),
                      median_absolute_error_expressed = median(abs(active$difference)))
write.table(metrics, file.path(out, "gene_comparison.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
