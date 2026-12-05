#!/usr/bin/env Rscript
# Reference-marker reanalysis / 参考文献标记基因的独立重新分析
# Supply the final macrophage object or the parent whole-cell annotated object.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript reanalyze_polarization.R MACROPHAGES.rds OUTPUT_DIRECTORY [signature.tsv]")
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
object <- readRDS(args[1])
metadata <- object[[]]
samples <- c("C1", "C2", "C3", "T1", "T2", "T3")
stopifnot(inherits(object, "Seurat"), "RNA" %in% Assays(object),
          all(c("orig.ident","ALLTYPE") %in% names(metadata)), !anyNA(metadata$ALLTYPE),
          setequal(samples, as.character(metadata$orig.ident)))
macro_ids <- rownames(metadata)[metadata$ALLTYPE == "Macrophage"]
stopifnot(length(macro_ids) > 0)
if (length(macro_ids) < nrow(metadata)) object <- subset(object, cells = macro_ids)
metadata <- object[[]]
stopifnot(all(metadata$ALLTYPE == "Macrophage"), setequal(samples, as.character(metadata$orig.ident)))
# Zhang et al. 2023 doi:10.3389/fimmu.2023.1213467, mouse mRNA panels 1C and 3B/C.
signature <- list(M1 = c("Il6", "Il12b", "Nos2", "Tnf"), M2 = c("Arg1", "Mrc1", "Il10"))
if (length(args) == 3) {
  genes <- read.delim(args[3], stringsAsFactors = FALSE)
  stopifnot(all(c("module", "gene") %in% names(genes)), setequal(genes$module, names(signature)),
            !anyNA(genes), !anyDuplicated(genes[c("module","gene")]), all(nzchar(genes$gene)))
  signature <- split(genes$gene, factor(genes$module, levels = c("M1","M2")))
}
genes <- unlist(signature, use.names = FALSE)
stopifnot(all(genes %in% rownames(object[["RNA"]])))
# Recompute library-size normalization from the integer RNA count layer.
DefaultAssay(object) <- "RNA"
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
object <- AddModuleScore(object, assay = "RNA", slot = "data", features = unname(signature),
                         name = "editorial_module", nbin = 24, ctrl = 100, seed = 1)
scores <- data.frame(cell_id = colnames(object), sample = metadata$orig.ident,
                     group = factor(ifelse(metadata$orig.ident %in% c("C1","C2","C3"), "IgG2b", "SLC7A11-Ab"),
                                    levels = c("IgG2b", "SLC7A11-Ab")),
                     M1 = object$editorial_module1, M2 = object$editorial_module2)
stopifnot(all(is.finite(scores$M1)), all(is.finite(scores$M2)))
# Keep signed scores intact. The original ratio transformation is undocumented.
# The literal quotient is supplied for diagnostic purposes only, with explicit zero-denominator handling.
scores$diagnostic_quotient <- ifelse(scores$M2 == 0, NA_real_, scores$M1 / scores$M2)
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(scores, file.path(out, "per_cell_scores.csv"), row.names = FALSE)
write.csv(data.frame(module = rep(names(signature), lengths(signature)), gene = genes),
          file.path(out, "genes_used.csv"), row.names = FALSE)
metrics <- c("M1","M2","diagnostic_quotient")
sample_medians <- aggregate(scores[metrics], scores[c("sample","group")], median, na.rm = TRUE)
write.csv(sample_medians, file.path(out, "sample_medians.csv"), row.names = FALSE)
tests <- lapply(metrics, function(metric) {
  values <- scores[[metric]]
  ok <- is.finite(values)
  # Cell-level Wilcoxon is descriptive because cells share a biological sample.
  x <- values[ok & scores$group == "IgG2b"]; y <- values[ok & scores$group == "SLC7A11-Ab"]
  data.frame(metric = metric, control_n = length(x), antibody_n = length(y),
             invalid_denominator_or_nonfinite = sum(!ok), median_ctrl = median(x), median_ab = median(y),
             cell_wilcoxon_p = wilcox.test(x, y, alternative = "two.sided", exact = FALSE)$p.value,
             sample_median_wilcoxon_p = wilcox.test(sample_medians[[metric]] ~ sample_medians$group,
                                                    exact = TRUE, alternative = "two.sided")$p.value)
})
write.csv(do.call(rbind, tests), file.path(out, "comparison.csv"), row.names = FALSE)
long <- do.call(rbind, lapply(metrics, function(m) data.frame(group = scores$group, metric = m, value = scores[[m]])))
long$metric <- factor(long$metric, levels = metrics)
p <- ggplot(long[long$metric %in% c("M1","M2"), ], aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = .18, seed = 1), size = .25, alpha = .4) +
  facet_wrap(~metric, scales = "free_y") + theme_classic() +
  scale_colour_manual(values = c("#2874BB", "#C63747")) +
  labs(x = NULL, y = "Seurat module score", title = "Macrophage reference-marker reanalysis") +
  theme(legend.position = "none")
ggsave(file.path(out, "reference_marker_scores.pdf"), p, width = 8, height = 4)
ggsave(file.path(out, "reference_marker_scores.png"), p, width = 8, height = 4, dpi = 160)
q <- ggplot(long[long$metric == "diagnostic_quotient" & is.finite(long$value), ], aes(group, value)) +
  geom_boxplot() + theme_classic() + labs(title = "Sensitivity analysis: literal signed-score quotient",
                                         y = "M1 / M2 (full range)", x = NULL)
ggsave(file.path(out, "diagnostic_quotient.pdf"), q, width = 6, height = 4)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
