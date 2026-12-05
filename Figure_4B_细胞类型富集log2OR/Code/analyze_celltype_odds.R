#!/usr/bin/env Rscript
# Reconstructed Figure 4B analysis / 从细胞注释重新计算类型富集
# Input: annotated Seurat RDS OR exported cell-level CSV with cell_id, orig.ident, ALLTYPE.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript analyze_celltype_odds.R ANNOTATIONS.rds|CELLS.csv OUTPUT_DIRECTORY")
suppressPackageStartupMessages({library(lme4); library(ggplot2)})
if (grepl("[.]rds$", args[1], ignore.case = TRUE)) {
  suppressPackageStartupMessages(library(SeuratObject))
  object <- readRDS(args[1])
  stopifnot(inherits(object, "Seurat"))
  cells <- object[[]]
  cells$cell_id <- rownames(cells)
} else {
  cells <- read.csv(args[1], check.names = FALSE)
}
stopifnot(all(c("cell_id", "orig.ident", "ALLTYPE") %in% names(cells)),
          !anyDuplicated(cells$cell_id), !anyNA(cells[c("orig.ident", "ALLTYPE", "cell_id")]))
labels <- sort(unique(as.character(cells$ALLTYPE)))
samples <- c("C1", "C2", "C3", "T1", "T2", "T3")
stopifnot(setequal(samples, as.character(cells$orig.ident)), length(labels) == 13,
          all(nzchar(labels)), all(nzchar(cells$cell_id)))
counts <- as.data.frame(table(sample = factor(cells$orig.ident, levels = samples),
                              cell_type = factor(cells$ALLTYPE, levels = labels)))
names(counts)[3] <- "cells"
counts$total <- ave(counts$cells, counts$sample, FUN = sum)
counts$treatment <- factor(ifelse(counts$sample %in% c("T1","T2","T3"), "Antibody", "Control"),
                           levels = c("Control", "Antibody"))
counts$proportion <- counts$cells / counts$total
stopifnot(sum(counts$cells) == nrow(cells))
fit_type <- function(d) {
  fit <- glmer(cbind(cells, total - cells) ~ treatment + (1 | sample),
               data = d, family = binomial, control = glmerControl(optimizer = "bobyqa"))
  coef <- coef(summary(fit))["treatmentAntibody", ]
  data.frame(cell_type = as.character(d$cell_type[1]), log2_or = unname(coef[1] / log(2)),
             or = unname(exp(coef[1])), p = unname(coef[4]), n_samples = nrow(d),
             wald_lower_or = unname(exp(coef[1] - qnorm(0.975) * coef[2])),
             wald_upper_or = unname(exp(coef[1] + qnorm(0.975) * coef[2])),
             singular = isSingular(fit),
             convergence_message = paste(fit@optinfo$conv$lme4$messages, collapse = " | "))
}
results <- do.call(rbind, lapply(split(counts, counts$cell_type), fit_type))
results$fdr <- p.adjust(results$p, "BH")
results$stars <- as.character(cut(results$fdr, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                  labels = c("***", "**", "*", "")))
results <- results[order(results$log2_or, decreasing = TRUE), ]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(counts, file.path(out, "sample_celltype_counts.csv"), row.names = FALSE)
write.csv(results, file.path(out, "celltype_odds.csv"), row.names = FALSE)
p <- ggplot(results, aes("Treatment", reorder(cell_type, log2_or), fill = log2_or)) +
  geom_tile(color = "white", linewidth = .8) + geom_text(aes(label = stars), fontface = "bold") +
  scale_fill_gradientn(colours = c("#3899BC", "#87D6D5", "#F3F7F9", "#BF84D8", "#881DA5"),
                       limits = c(-2, 2), breaks = c(-1, 0, 1), name = "Log2 odds ratio") +
  scale_x_discrete(expand = c(0,0)) +
  scale_y_discrete(position = "right", expand = c(0,0)) + coord_fixed(ratio = .33) +
  theme_classic(base_size = 10) +
  labs(x = NULL, y = NULL, title = "Cell type enrichment", subtitle = "SLC7A11-Ab vs IgG2b") +
  theme(axis.text.x = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(face = "bold"), legend.title.position = "top",
        legend.key.height = grid::unit(1, "cm"),
        axis.text.y = element_text(colour = "black", margin = margin(l = 3)))
ggsave(file.path(out, "celltype_odds.pdf"), p, width = 3.6, height = 5.1)
ggsave(file.path(out, "celltype_odds.png"), p, width = 3.6, height = 5.1, dpi = 160)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
