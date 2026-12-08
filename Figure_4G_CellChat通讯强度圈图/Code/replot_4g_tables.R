#!/usr/bin/env Rscript
# Redraw the weighted graph using portable node/edge tables and the audited figure4g plotting program.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3)
nodes <- read.csv(a[1], stringsAsFactors=FALSE)
edges <- read.csv(a[2], stringsAsFactors=FALSE)
groups <- lapply(split(nodes, nodes$condition),function(n) {
  e <- edges[edges$condition==n$condition[1], ]
  ids <- n$cell_type
  stopifnot(!anyDuplicated(ids), !anyDuplicated(e[c("source","target")]),
            nrow(e)==length(ids)^2, all(e$source %in% ids), all(e$target %in% ids))
  w <- matrix(0,length(ids),length(ids),dimnames=list(ids,ids))
  w[cbind(match(e$source,ids),match(e$target,ids))] <- e$weight
  list(nodes=n[c("cell_type","n_cells")],net=list(weight=w))
})
tmp <- tempfile(fileext=".rds")
labels <- data.frame(saved_group=c("Control","1A4_Antibody"),figure_group=c("IgG2b","SLC7A11-Ab"))
saveRDS(list(contains_single_cell_expression=FALSE, groups=groups, group_label_mapping=labels),tmp)
self <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE))
src <- file.path(dirname(normalizePath(self)),"figure4g_from_weights.R")
stopifnot(file.exists(src))
code <- system2("Rscript",c(shQuote(src),shQuote(tmp),shQuote(a[3])))
unlink(tmp)
stopifnot(code == 0)
