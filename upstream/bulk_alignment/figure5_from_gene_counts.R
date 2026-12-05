#!/usr/bin/env Rscript
# Recompute Figures 5G/H from 12 independent featureCounts files with the public analysis functions.
# 对十二个文库的独立 featureCounts 输出使用与 GEO 计数重分析相同的函数重算 5G/H。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: Rscript figure5_from_gene_counts.R reproduce_figure5_GH.R GEO_data GEO_ENA_runs.tsv counts_root new_output")
}
source(args[1], local = TRUE)
data_dir <- args[2]
manifest <- read.delim(args[3], colClasses = "character", check.names = FALSE)
root <- args[4]
out <- args[5]
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory must be new or empty")
}
samples <- read_samples(data_dir)
# The downloader joins by experiment and verifies BioSample and title.
# 以联合清单的 GEO 编号回查样本名，同时检查 SRR 唯一性。
stopifnot(all(c("geo_accession", "sample_title", "run_accession") %in% names(manifest)),
          nrow(manifest) == nrow(samples), !anyDuplicated(manifest$geo_accession),
          setequal(manifest$geo_accession, samples$geo_accession),
          all(grepl("^SRR[0-9]+$", manifest$run_accession)), !anyDuplicated(manifest$run_accession))
manifest <- manifest[match(samples$geo_accession, manifest$geo_accession), ]
stopifnot(identical(chartr("-", "_", manifest$sample_title), samples$sample))

read_library <- function(run) {
  path <- file.path(root, run, "gene_counts.tsv")
  header <- names(read.delim(path, comment.char = "#", quote = "", check.names = FALSE, nrows = 0L))
  if (length(header) != 7L || !identical(header[1:6], c("Geneid", "Chr", "Start", "End", "Strand", "Length"))) {
    stop("Expected six featureCounts annotation columns and one library: ", run)
  }
  counts <- read.delim(path, comment.char = "#", quote = "", check.names = FALSE,
                       colClasses = c("character", rep("NULL", 5), "integer"))
  # Keep pseudoautosomal X/Y IDs distinct when removing Ensembl versions.
  ids <- sub("\\.[0-9]+(_PAR_Y)?$", "\\1", counts[[1L]])
  if (ncol(counts) != 2L || names(counts)[1L] != "Geneid" ||
      anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      anyNA(counts[[2L]]) || any(counts[[2L]] < 0L) || !any(counts[[2L]] > 0L)) {
    stop("Invalid single-library featureCounts gene counts or ambiguous gene IDs: ", run)
  }
  setNames(counts[[2L]], ids)
}
libraries <- lapply(manifest$run_accession, read_library)
ids <- names(libraries[[1L]])
for (i in seq_along(libraries)) {
  if (!setequal(names(libraries[[i]]), ids)) stop("Gene catalog differs for ", manifest$run_accession[i])
}
genes <- vapply(libraries, function(x) unname(x[ids]), integer(length(ids)))
dimnames(genes) <- list(ids, samples$sample)

# Use only the GO/KEGG and identifier fields from the same dated GEO annotation.
# 此处仅读取原公开表的注释，差异检验的整数计数全部来自以上十二份文件。
annotation_file <- file.path(data_dir, "GSE316624_transcripts_fpkm.txt.gz")
con <- gzfile(annotation_file, open = "rt")
header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
close(con)
fields <- c("gene_id", "gene_name", "GO", "KEGG")
stopifnot(all(fields %in% header))
col_classes <- ifelse(header %in% fields, "character", "NULL")
metadata <- read.delim(annotation_file, quote = "", comment.char = "", check.names = FALSE,
                       colClasses = col_classes, fileEncoding = "UTF-8")
stopifnot(!anyNA(metadata$gene_id), all(nzchar(metadata$gene_id)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv(data.frame(geo_accession = samples$geo_accession, sample = samples$sample,
                     run_accession = manifest$run_accession, counted_fragments = colSums(genes),
                     positive_genes = colSums(genes > 0L)), file.path(out, "counted_libraries.tsv"))
catalogs <- list(GEO_table = unique(metadata$gene_id), GO = unique(metadata$gene_id[nzchar(metadata$GO) & !is.na(metadata$GO)]),
                 KEGG = unique(metadata$gene_id[nzchar(metadata$KEGG) & !is.na(metadata$KEGG)]))
catalog_size <- vapply(catalogs, length, integer(1L))
shared_size <- vapply(catalogs, function(x) sum(ids %in% x), integer(1L))
write_tsv(data.frame(catalog = names(catalogs), counted_catalog = length(ids), annotation_catalog = catalog_size,
                     intersection = shared_size, only_counted = length(ids) - shared_size,
                     only_annotation = catalog_size - shared_size), file.path(out, "catalog_overlap.tsv"))
run_gene_panels(genes, samples, metadata, out)
