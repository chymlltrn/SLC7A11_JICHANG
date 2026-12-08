# Reconstruct the two condition-specific CellChat networks from normalized expression.
# Usage: Rscript infer_cellchat.R input.rds Control|1A4_Antibody outdir [expression|probabilities]
# Input is a prepared count-derived object or the named list of archived CellChat objects.
# expression starts with normalized RNA, cell labels, and the saved mouse database.
suppressPackageStartupMessages(library(CellChat))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) %in% 3:4, a[2] %in% c("Control", "1A4_Antibody"))
stage <- if (length(a) == 4) match.arg(a[4], c("expression", "probabilities")) else "expression"
out <- a[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source_group <- readRDS(a[1])[[a[2]]]
has_reference <- length(source_group@net$prob) > 0
meta <- source_group@meta
meta$labels <- factor(source_group@idents, levels = levels(source_group@idents))
meta$samples <- factor(meta$old.ident)
stopifnot(identical(rownames(meta), colnames(source_group@data)), !anyNA(meta$labels),
          nlevels(meta$labels) == 13, nlevels(meta$samples) == 3)
z <- createCellChat(source_group@data, meta = meta, group.by = "labels")
z@DB <- source_group@DB
if (stage == "expression") {
  stopifnot(as.character(packageVersion("CellChat")) == "1.6.1")
  z <- subsetData(z)
  z <- identifyOverExpressedGenes(z)
  z <- identifyOverExpressedInteractions(z)
  z <- projectData(z, PPI.mouse)
  if (has_reference) {
    cat("LR pairs", nrow(z@LR$LRsig), "archived", nrow(source_group@LR$LRsig), "\n")
    cat("Projected data vs archive", isTRUE(all.equal(z@data.project, attr(source_group, "data.project"), tolerance = 1e-10)), "\n")
  }
  p <- source_group@options$parameter
  stopifnot(identical(p$type.mean, "triMean"), !p$raw.use, p$population.size, p$nboot == 100)
  z <- computeCommunProb(z, type = p$type.mean, trim = p$trim, raw.use = p$raw.use,
                         population.size = p$population.size, nboot = p$nboot,
                         seed.use = p$seed.use, Kh = p$Kh, n = p$n)
} else {
  stopifnot(has_reference)
  z@LR <- source_group@LR
  z@net <- source_group@net[c("prob", "pval")]
}
z <- filterCommunication(z, min.cells = 10)
z <- computeCommunProbPathway(z)
z <- aggregateNet(z)
nodes <- data.frame(cell_type = levels(z@idents), n_cells = as.integer(table(z@idents)))
output <- list(net = z@net[c("count", "weight")], netP = z@netP[c("prob", "pathways")], nodes = nodes)
saveRDS(output, file.path(out, "network.rds"))
compare <- function(new, archive) {
  same_names <- identical(dimnames(new), dimnames(archive))
  err <- if (same_names && identical(dim(new), dim(archive))) max(abs(new - archive)) else NA_real_
  c(dimnames_match = same_names, max_abs_diff = err)
}
if (has_reference) {
  tests <- rbind(prob = compare(z@net$prob, source_group@net$prob), pval = compare(z@net$pval, source_group@net$pval),
               pathway = compare(z@netP$prob, source_group@netP$prob), count = compare(z@net$count, source_group@net$count),
               weight = compare(z@net$weight, source_group@net$weight))
  write.csv(tests, file.path(out, "archive_comparison.csv"))
  print(tests)
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
