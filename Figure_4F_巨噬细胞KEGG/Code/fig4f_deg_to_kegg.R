#!/usr/bin/env Rscript
# Mouse KEGG overrepresentation analysis and comparison with the displayed terms.
# 小鼠KEGG过度富集分析，先计算所有通路，再核对图中展示的通路。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Expected: <macrophage_wilcoxon.csv> <reference directory> <output>")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ggplot2)
})
out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
refs <- args[2]
read_tab <- function(file) {
  read.delim(file.path(refs, file), header = FALSE, sep = "\t", quote = "", comment.char = "",
             colClasses = "character", stringsAsFactors = FALSE)
}
de <- read.csv(args[1], stringsAsFactors = FALSE)
symbols <- de$symbol[de$p_val_adj < .05]
mapping <- read_tab("mouse_symbol_entrez.tsv")
names(mapping) <- c("symbol", "entrez")
mapping <- unique(subset(mapping, nzchar(symbol) & grepl("^[0-9]+$", entrez)))
sig_map <- subset(mapping, symbol %in% symbols)
write.csv(sig_map, file.path(out, "symbol_entrez.csv"), row.names = FALSE)
writeLines(setdiff(symbols, sig_map$symbol), file.path(out, "unmapped_symbols.txt"))
genes <- unique(sig_map$entrez)
sets <- read_tab("kegg_membership.tsv")
names(sets) <- c("pathway", "gene")
sets$pathway <- sub("^path:", "", sets$pathway)
sets$gene <- sub("^mmu:", "", sets$gene)
terms <- read_tab("kegg_pathways.tsv")
terms$V2 <- sub(" - Mus musculus \\(house mouse\\)$", "", terms$V2)
stopifnot(all(grepl("^mmu[0-9]{5}$", sets$pathway)), all(grepl("^[0-9]+$", sets$gene)))
# Supply organism-specific KEGG inputs explicitly, retaining the annotation snapshot
# and the clusterProfiler default reference universe (all annotated mouse genes).
ora <- enricher(genes, pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .2,
                minGSSize = 10, maxGSSize = 500, TERM2GENE = sets, TERM2NAME = terms)
if (is.null(ora)) stop("No KEGG terms tested")
all <- ora@result
passing <- as.data.frame(ora)
# Rank every tested pathway before matching the manuscript's displayed subset.
all$pvalue_rank_all <- rank(all$pvalue, ties.method = "min")
all$BH_rank_all <- rank(all$p.adjust, ties.method = "min")
passing <- all[all$ID %in% passing$ID, , drop = FALSE]
write.csv(all, file.path(out, "all_tested_pathways.csv"), row.names = FALSE)
write.csv(passing, file.path(out, "all_passing_pathways.csv"), row.names = FALSE)
# Figure-transcribed categories determine only the audit/figure view, never ORA or FDR.
displayed <- c("mmu04612","mmu05320","mmu04514","mmu04672","mmu04668","mmu04621","mmu04061",
               "mmu04620","mmu04144","mmu04217","mmu04062","mmu04216","mmu04064","mmu04060")
names_by_id <- setNames(terms$V2, terms$V1)
view <- data.frame(ID = displayed, name = unname(names_by_id[displayed]))
view <- merge(view, all, by = "ID", all.x = TRUE, sort = FALSE)
view <- view[match(displayed, view$ID), , drop = FALSE]
view$passed_cutoffs <- view$ID %in% passing$ID
ratio <- function(x) {
  if (is.na(x)) return(NA_real_)
  v <- as.numeric(strsplit(x, "/", fixed = TRUE)[[1]])
  v[1] / v[2]
}
view$ratio <- vapply(as.character(view$GeneRatio), ratio, numeric(1))
write.csv(view, file.path(out, "figure4F_pathway_audit.csv"), row.names = FALSE)
plot_data <- view[view$passed_cutoffs, , drop = FALSE]
if (!nrow(plot_data)) {
  fig <- ggplot() + annotate("text", x = 0, y = 0, label = "No displayed pathway passed the specified cutoffs") +
    theme_void()
} else {
  plot_data$label <- factor(plot_data$name, levels = rev(plot_data$name))
  fig <- ggplot(plot_data, aes(x = ratio, y = label, fill = -log10(pvalue))) +
    geom_col(width = .7) + scale_fill_gradient(low = "#477be8", high = "#b71c42") +
    scale_y_discrete(labels = function(z) vapply(z, function(s) paste(strwrap(s, 38), collapse = "\n"), character(1))) +
    labs(x = "Gene ratio", y = NULL, fill = expression(-log[10](italic(P)))) + theme_bw(base_size = 10)
}
fig <- fig + labs(title = "Mouse macrophage KEGG overrepresentation",
                  subtitle = sprintf("SLC7A11-Ab vs IgG2b | %d of %d manuscript pathways pass", nrow(plot_data), nrow(view)))
ggsave(file.path(out, "figure4F_reanalysis.pdf"), fig, width = 10, height = 6.5)
ggsave(file.path(out, "figure4F_reanalysis.png"), fig, width = 10, height = 6.5, dpi = 150)
writeLines(c(sprintf("DE symbols: %d; matched symbols: %d; distinct Entrez IDs: %d",
                     length(symbols), length(unique(sig_map$symbol)), length(genes)),
             sprintf("KEGG tested: %d; pass: %d; manuscript terms passing: %d/%d",
                     nrow(all), nrow(passing), nrow(plot_data), nrow(view))),
           file.path(out, "enrichment_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "kegg_session.txt"))
