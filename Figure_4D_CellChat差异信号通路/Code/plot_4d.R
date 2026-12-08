# Rank mouse CellChat pathways by total control flow and compare the two groups.
# 按对照组的总信息流选取前 20 条通路，比较两组的相对贡献。
suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript plot_4d.R aggregate_network.rds output_dir")
networks <- readRDS(args[1L])
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(identical(networks$contains_single_cell_expression, FALSE))

control <- networks$groups[["Control"]]$netP$prob
flow <- sort(apply(control, 3, sum), decreasing = TRUE)
ranking <- data.frame(pathway = names(flow), control_flow = as.numeric(flow))
write.csv(ranking, file.path(out, "F4D_control_pathway_ranking.csv"), row.names = FALSE)

model <- new("CellChat")
model@netP <- setNames(
  lapply(networks$groups, function(group) group$netP),
  networks$group_label_mapping$figure_group
)
model@options <- list(mode = "merged")
ranked <- rankNet(
  model, mode = "comparison", slot.name = "netP", measure = "weight",
  comparison = c(1, 2), stacked = TRUE, signaling = names(head(flow, 20)),
  sources.use = NULL, targets.use = NULL, return.data = TRUE, do.stat = FALSE,
  color.use = c("#2d81db", "#e42b36"), title = "Control top 20 pathways by information flow",
  font.size = 10
)
write.csv(ranked$signaling.contribution, file.path(out, "F4D_target20_rankNet_return.csv"),
          row.names = FALSE)
ggsave(file.path(out, "F4D_target20_RECONSTRUCTED.png"), ranked$gg.obj,
       width = 7, height = 8, dpi = 180)
writeLines(capture.output(sessionInfo()), file.path(out, "replot_sessionInfo.txt"))
