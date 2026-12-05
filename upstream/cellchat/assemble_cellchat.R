# Rscript assemble_cellchat.R control/network.rds antibody/network.rds output.rds
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
groups <- setNames(lapply(args[1:2], readRDS), c("Control", "1A4_Antibody"))
labels <- data.frame(saved_group = names(groups), figure_group = c("IgG2b", "SLC7A11-Ab"))
stopifnot(all(vapply(groups, function(g) nrow(g$net$weight) == 13L && nrow(g$nodes) == 13L, logical(1))))
saveRDS(list(groups = groups, group_label_mapping = labels, contains_single_cell_expression = FALSE), args[3])
