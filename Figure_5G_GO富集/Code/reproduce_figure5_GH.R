read_samples <- function(data_dir) {
  path <- file.path(data_dir, "GSE316624_series_matrix.txt.gz")
  con <- gzfile(path, encoding = "UTF-8")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  values <- function(key, prefix = "") {
    selected <- vapply(fields, function(x) length(x) > 1L && x[[1L]] == key,
                       logical(1L))
    rows <- lapply(fields[selected], function(x) sub('^"(.*)"$', '\\1', x[-1L]))
    rows <- Filter(function(x) all(startsWith(x, prefix)), rows)
    stopifnot(length(rows) == 1L)
    substring(rows[[1L]], nchar(prefix) + 1L)
  }
  samples <- data.frame(
    geo_accession = values("!Sample_geo_accession"),
    geo_title = values("!Sample_title"),
    cell_type = sub("^Primary Human (CD[48])\\+T$", "\\1",
                    values("!Sample_characteristics_ch1", "cell type: ")),
    treatment = values("!Sample_characteristics_ch1", "treatment: ")
  )
  # GSM9457114 is written T3-1 in GEO and T3_1 in the expression table.
  samples$sample <- chartr("-", "_", samples$geo_title)
  stopifnot(!anyDuplicated(samples$sample), nrow(samples) == 12L,
            all(table(samples$cell_type, samples$treatment) == 3L),
            setequal(samples$cell_type, c("CD4", "CD8")),
            setequal(samples$treatment, c("Control", "SLC7A11_Ab")))
  samples
}

read_expression <- function(data_dir, samples) {
  path <- file.path(data_dir, "GSE316624_transcripts_fpkm.txt.gz")
  count_columns <- paste0("count.", samples$sample)
  metadata_columns <- c("t_name", "gene_id", "gene_name", "GO", "KEGG")
  con <- gzfile(path, open = "rt", encoding = "UTF-8")
  columns <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
  close(con)
  stopifnot(all(c(metadata_columns, count_columns) %in% columns),
            setequal(grep("^count\\.", columns, value = TRUE), count_columns))
  classes <- rep("NULL", length(columns))
  classes[match(metadata_columns, columns)] <- "character"
  classes[match(count_columns, columns)] <- "integer"
  expression <- read.delim(path, skip = 1L, header = FALSE, col.names = columns,
                           quote = "", colClasses = classes,
                           comment.char = "", check.names = FALSE, fileEncoding = "UTF-8")
  counts <- as.matrix(expression[count_columns])
  colnames(counts) <- samples$sample
  rownames(counts) <- expression$t_name
  stopifnot(!anyNA(counts), all(counts >= 0L), !anyDuplicated(rownames(counts)),
            !anyNA(expression$gene_id), all(nzchar(expression$gene_id)))
  list(metadata = expression[metadata_columns], counts = counts)
}

read_annotations <- function(metadata, database, feature_ids) {
  # Several transcripts share the same annotated gene. Collapse each ID/term
  # pair once before counting overlaps in the hypergeometric test.
  annotated <- !is.na(metadata[[database]]) & nzchar(metadata[[database]])
  records <- unique(data.frame(feature_id = feature_ids[annotated],
                               annotation = metadata[[database]][annotated]))
  entries <- strsplit(records$annotation, ";", fixed = TRUE)
  terms <- unlist(entries, use.names = FALSE)
  features <- rep(records$feature_id, lengths(entries))
  ids <- if (database == "GO") "GO:[0-9]{7}" else "[0-9]{5}"
  pattern <- paste0("^(\\s*)(", ids, ")\\((.+)\\)\\s*$")
  matches <- grepl(pattern, terms)
  if (!all(matches)) {
    stop("Invalid ", database, " annotation: ", terms[which(!matches)[1L]])
  }
  pairs <- unique(data.frame(term_id = sub(pattern, "\\2", terms),
                             term = sub(pattern, "\\3", terms),
                             feature_id = features))
  labels <- unique(pairs[c("term_id", "term")])
  if (anyDuplicated(labels$term_id)) {
    stop("Conflicting ", database, " labels for an annotation ID.")
  }
  list(labels = labels, feature_ids = pairs$feature_id,
       term_index = match(pairs$term_id, labels$term_id))
}

fit_differential <- function(counts, samples, cell_type) {
  design_data <- samples[samples$cell_type == cell_type, , drop = FALSE]
  design_data$treatment <- factor(design_data$treatment,
                                  levels = c("Control", "SLC7A11_Ab"))
  rownames(design_data) <- design_data$sample
  counts <- counts[, design_data$sample, drop = FALSE]
  counts <- counts[rowSums(counts) > 0L, , drop = FALSE]
  dataset <- DESeq2::DESeqDataSetFromMatrix(counts, design_data, ~ treatment)
  dataset <- DESeq2::DESeq(dataset, fitType = "local", quiet = TRUE)
  result <- DESeq2::results(dataset, contrast = c("treatment", "SLC7A11_Ab", "Control"),
                           alpha = 0.05)
  data.frame(feature_id = rownames(result), as.data.frame(result), row.names = NULL)
}

overrepresentation <- function(annotation, significant, background) {
  background <- intersect(background, annotation$feature_ids)
  significant <- intersect(significant, background)
  eligible <- annotation$feature_ids %in% background
  selected_rows <- eligible & annotation$feature_ids %in% significant
  term_count <- nrow(annotation$labels)
  set_size <- tabulate(annotation$term_index[eligible], nbins = term_count)
  hit_size <- tabulate(annotation$term_index[selected_rows], nbins = term_count)
  keep <- hit_size > 0L
  set_size <- set_size[keep]
  hit_size <- hit_size[keep]
  population <- length(background)
  selected <- length(significant)
  ids <- annotation$labels$term_id[keep]
  hits <- split(annotation$feature_ids[selected_rows],
                annotation$labels$term_id[annotation$term_index[selected_rows]])
  p <- phyper(hit_size - 1L, set_size, population - set_size, selected, lower.tail = FALSE)
  result <- data.frame(
    term_id = ids,
    term = annotation$labels$term[keep],
    overlap = hit_size, term_size = set_size,
    selected_size = rep(selected, length(ids)), background_size = rep(population, length(ids)),
    rich_factor = hit_size / set_size,
    p_value = p, q_value = p.adjust(p, method = "BH"),
    hit_ids = vapply(hits[ids], paste, collapse = ";", FUN.VALUE = character(1L)),
    row.names = NULL
  )
  result[order(result$q_value, result$p_value, result$term_id), , drop = FALSE]
}

figure_text <- function(label, x, y, size, bold = FALSE, ...) {
  grid::grid.text(label, x = x, y = y,
                  gp = grid::gpar(fontsize = size, fontface = if (bold) 2L else 1L), ...)
}

plot_go <- function(rows) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = "sans")))
  on.exit(grid::popViewport())
  left <- 0.692
  right <- 0.882
  bottom <- 0.077
  top <- 0.915
  terms <- unique(rows$term)
  y <- seq(top - 0.026, bottom + 0.026, length.out = length(terms))
  x <- left + (right - left) * c(0.2727, 0.7273)
  label <- gsub("-", "\u2212", terms, fixed = TRUE)
  legend_x <- 0.892

  figure_text("G", 0.020, 0.959, 23, just = "left")
  figure_text("Statistics of GO Enrichment", mean(c(left, right)) + 0.020, 0.958, 9, TRUE)
  figure_text("GO_Term", 0.080, mean(c(top, bottom)), 8.5, TRUE, rot = 90)
  figure_text(label, left - 0.007, y, 9.5, TRUE, just = "right")
  figure_text(c("CD4", "CD8"), x, bottom - 0.033, 8, rot = 90)

  grid::grid.rect(mean(c(left, right)), mean(c(top, bottom)), right - left, top - bottom,
                  gp = grid::gpar(col = NA, fill = "#FCFCFC"))
  grid::grid.segments(left, y, right, y, gp = grid::gpar(col = "#EBEBEB", lwd = 0.44))
  grid::grid.segments(x, bottom, x, top, gp = grid::gpar(col = "#EBEBEB", lwd = 0.44))
  grid::grid.rect(mean(c(left, right)), mean(c(top, bottom)), right - left, top - bottom,
                  gp = grid::gpar(col = "#686868", fill = NA, lwd = 0.55))
  grid::grid.segments(left - 0.003, y, left, y, gp = grid::gpar(col = "#686868", lwd = 0.55))
  grid::grid.segments(x, bottom - 0.005, x, bottom, gp = grid::gpar(col = "#686868", lwd = 0.55))

  # Map bubble area to the calculated Rich.Factor.
  radius <- function(factor) grid::unit(8 * sqrt(factor), "pt")
  palette <- grDevices::colorRamp(c("#E71B1B", "#BC117E", "#14499D"))
  q_range <- range(rows$q_value)
  width <- diff(q_range)
  fraction <- function(value) {
    if (width == 0) return(rep(0.5, length(value)))
    pmin(1, pmax(0, (value - q_range[1L]) / width))
  }
  q_colors <- function(value) {
    rgb <- palette(fraction(value))
    grDevices::rgb(rgb[, 1L], rgb[, 2L], rgb[, 3L], maxColorValue = 255)
  }
  grid::grid.circle(x[match(rows$cell_type, c("CD4", "CD8"))], y[match(rows$term, terms)],
                    r = radius(rows$rich_factor),
                    gp = grid::gpar(fill = q_colors(rows$q_value), col = NA))

  figure_text("Rich.Factor", legend_x, 0.621, 7, just = "left")
  size_ticks <- pretty(range(c(0, rows$rich_factor)), n = 4)
  size_ticks <- size_ticks[size_ticks > 0 & size_ticks <= 1]
  size_y <- seq(0.591, by = -0.040, length.out = length(size_ticks))
  grid::grid.circle(legend_x + 0.014, size_y, r = radius(size_ticks),
                    gp = grid::gpar(fill = "black", col = NA))
  figure_text(format(size_ticks, trim = TRUE), legend_x + 0.033, size_y, 7, just = "left")

  bar_top <- min(size_y) - 0.076
  bar_bottom <- bar_top - 0.118
  bar_y <- seq(bar_bottom, bar_top, length.out = 120L)
  grid::grid.rect(legend_x + 0.005, bar_y, width = 0.012, height = diff(bar_y)[1L] * 1.04,
                  gp = grid::gpar(fill = q_colors(seq(q_range[1L], q_range[2L], length.out = 120L)),
                                  col = NA))
  figure_text("qvalue", legend_x, bar_top + 0.017, 7, just = "left")
  q_ticks <- pretty(q_range, n = 4)
  q_ticks <- q_ticks[q_ticks >= q_range[1L] & q_ticks <= q_range[2L]]
  if (!length(q_ticks)) q_ticks <- q_range[1L]
  q_y <- bar_bottom + fraction(q_ticks) * (bar_top - bar_bottom)
  figure_text(formatC(q_ticks, format = "f", digits = 3), legend_x + 0.018, q_y, 6.3, just = "left")
}

plot_kegg <- function(rows) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = "sans")))
  on.exit(grid::popViewport())
  left <- 0.472
  right <- 0.985
  bottom <- 0.095
  top <- 0.853
  display_y <- seq(top - 0.025, bottom + 0.025, length.out = nrow(rows))
  labels <- gsub("-", "\u2212", rows$term, fixed = TRUE)
  max_score <- max(1, rows$score)
  x_min <- -0.05 * max_score
  x_max <- 1.05 * max_score
  to_x <- function(score) left + (score - x_min) / (x_max - x_min) * (right - left)
  ticks <- pretty(c(0, max_score), n = 5)
  ticks <- ticks[ticks >= 0 & ticks <= x_max]
  colors <- grDevices::colorRampPalette(c("#C83D47", "#20569A"))(nrow(rows))

  figure_text("H", 0.065, 0.923, 23, just = "left")
  figure_text("Top 20 of KEGG Enrichment", mean(c(left, right)), 0.925, 9.5, TRUE)
  figure_text("Pathway Name", 0.123, mean(c(top, bottom)), 7.7, TRUE, rot = 90)
  figure_text(labels, left - 0.008, display_y, 6.8, just = "right")
  figure_text("\u2212log10(Q.value)", mean(c(left, right)), 0.037, 9, TRUE)
  figure_text(ticks, to_x(ticks), bottom - 0.029, 8)
  bar_height <- (top - bottom) / nrow(rows) * 0.70
  grid::grid.rect(to_x(0), display_y, width = to_x(rows$score) - to_x(0), height = bar_height,
                  just = c("left", "centre"), gp = grid::gpar(col = NA, fill = colors))
  grid::grid.rect(mean(c(left, right)), mean(c(top, bottom)), right - left, top - bottom,
                  gp = grid::gpar(col = "black", fill = NA, lwd = 0.85))
  grid::grid.segments(to_x(ticks), bottom, to_x(ticks), bottom - 0.008,
                      gp = grid::gpar(col = "#333333", lwd = 0.6))
  grid::grid.segments(left, display_y, left - 0.004, display_y,
                      gp = grid::gpar(col = "#333333", lwd = 0.6))
}

export_panel <- function(stem, rows, plot, width = 7.35, height = 5.3) {
  # Quartz is part of the native macOS R build. A compiled-in Cairo flag
  # can be TRUE even when its runtime libraries cannot be loaded.
  quartz <- identical(Sys.info()[["sysname"]], "Darwin") && capabilities("aqua")
  for (format in c("pdf", "png")) {
    destination <- paste0(stem, ".", format)
    path <- tempfile(tmpdir = dirname(destination), fileext = paste0(".", format))
    on.exit(unlink(path), add = TRUE)
    previous <- grDevices::dev.cur()
    if (format == "pdf" && quartz) {
      grDevices::quartz(type = "pdf", file = path, width = width, height = height, bg = "white")
    } else if (format == "pdf") {
      grDevices::cairo_pdf(path, width = width, height = height, bg = "white")
    } else {
      grDevices::png(path, width = width, height = height, units = "in", res = 300,
                     type = if (quartz) "quartz" else "cairo", bg = "white")
    }
    if (grDevices::dev.cur() == previous) stop("Cannot open ", format, " graphics device")
    tryCatch(plot(rows), finally = grDevices::dev.off())
    if (!file.exists(path) || file.size(path) == 0 || !file.rename(path, destination)) {
      stop("Unable to write ", destination)
    }
  }
}

write_tsv <- function(rows, path) {
  write.table(rows, path, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA", fileEncoding = "UTF-8")
}

run_figure5 <- function(code_dir, out_dir = file.path(code_dir, "output", "from_counts")) {
  code_dir <- normalizePath(code_dir, winslash = "/", mustWork = TRUE)
  data_dir <- file.path(dirname(code_dir), "data")
  samples <- read_samples(data_dir)
  expression <- read_expression(data_dir, samples)
  genes <- rowsum(expression$counts, expression$metadata$gene_id, reorder = FALSE)
  message(nrow(expression$counts), " transcripts, ", nrow(genes), " genes, ", nrow(samples), " samples")
  run_gene_panels(genes, samples, expression$metadata, out_dir)
}

run_gene_panels <- function(genes, samples, metadata, out_dir) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("The analysis needs Bioconductor's DESeq2 package. See README.md.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir)) stop("Unable to create output directory: ", out_dir)
  write_tsv(samples, file.path(out_dir, "samples.tsv"))
  go_annotation <- read_annotations(metadata, "GO", metadata$gene_id)
  kegg_annotation <- read_annotations(metadata, "KEGG", metadata$gene_id)
  symbols <- metadata$gene_name[match(rownames(genes), metadata$gene_id)]
  names(symbols) <- rownames(genes)

  go <- list()
  for (cell in c("CD4", "CD8")) {
    message("DESeq2 ", cell, ": SLC7A11_Ab vs Control")
    de <- fit_differential(genes, samples, cell)
    de$gene_name <- unname(symbols[de$feature_id])
    de$is_deg <- !is.na(de$padj) & de$padj < 0.05 & abs(de$log2FoldChange) > 1
    de <- de[order(de$padj, de$pvalue, de$feature_id, na.last = TRUE), , drop = FALSE]
    write_tsv(de, file.path(out_dir, paste0("DESeq2_", cell, ".tsv")))
    selected <- de$feature_id[de$is_deg]
    message(length(selected), " DEGs")
    go[[cell]] <- overrepresentation(go_annotation, selected, de$feature_id)
    go[[cell]]$cell_type <- cell
    if (cell == "CD4") kegg <- overrepresentation(kegg_annotation, selected, de$feature_id)
  }
  write_tsv(go$CD4, file.path(out_dir, "GO_CD4.tsv"))
  write_tsv(go$CD8, file.path(out_dir, "GO_CD8.tsv"))
  write_tsv(kegg, file.path(out_dir, "KEGG_CD4.tsv"))

  go_shown <- rbind(head(go$CD4, 10L), head(go$CD8, 10L))
  go_shown <- go_shown[order(tolower(go_shown$term), decreasing = TRUE), , drop = FALSE]
  kegg_shown <- head(kegg, 20L)
  kegg_shown$score <- -log10(kegg_shown$q_value)
  stopifnot(nrow(go_shown) == 20L, nrow(kegg_shown) == 20L,
            all(is.finite(kegg_shown$score)))
  write_tsv(go_shown, file.path(out_dir, "G_GO_plotted.tsv"))
  write_tsv(kegg_shown, file.path(out_dir, "H_KEGG_plotted.tsv"))
  export_panel(file.path(out_dir, "Figure5G_GO_from_counts"), go_shown, plot_go)
  export_panel(file.path(out_dir, "Figure5H_KEGG_from_counts"), kegg_shown, plot_kegg,
               height = 4.35)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  invisible(out_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  flag <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(args) > 1L || length(flag) != 1L) {
    stop("Usage: Rscript reproduce_figure5_GH.R [output_dir]")
  }
  code_dir <- dirname(sub("^--file=", "", flag))
  if (length(args)) run_figure5(code_dir, out_dir = args[[1L]]) else run_figure5(code_dir)
}
