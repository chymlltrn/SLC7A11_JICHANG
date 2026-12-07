# Figure 4G. Reconstruct the two directed, weighted CellChat networks.
# 图4G。用两组真实的CellChat通讯权重和细胞计数绘制有向网络。
# Usage / 用法: Rscript figure4g_from_weights.R aggregate.rds output_directory
# Input: the count-derived aggregate.rds OR the private plot-level aggregate RDS.
# 输入可用上游计数重算的汇总文件，或归档的图级汇总文件。依赖 R 自带的绘图包。

draw_figure4g <- function(aggregate, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  # Colors read from the manuscript node centers. Geometry and scales are a new reconstruction.
  # 颜色参考稿图节点中心；几何形状和缩放规则为本次重建。
  palette <- c("Tumor cell" = "#E10B0E", "Fibroblast" = "#3889DC", "Epithelial" = "#4EE51D",
               "Endothelial" = "#7D38FE", "Macrophage" = "#EF7A13", "T cell" = "#F161FF",
               "NK" = "#AC91FC", "Neutrophil" = "#8D3C09", "DC" = "#5CCFF2",
               "B cell" = "#040AAE", "Mast cell" = "#3ACC5B", "Tuft cell" = "#9EFF6D",
               "Monocyte" = "#D2B812")
  cell_types <- names(palette)
  conditions <- c("Control", "1A4_Antibody")
  stopifnot(identical(aggregate$contains_single_cell_expression, FALSE),
            setequal(names(aggregate$groups), conditions))
  networks <- lapply(aggregate$groups[conditions], function(group) {
    weight <- as.matrix(group$net$weight)
    counts <- group$nodes
    stopifnot(!anyDuplicated(rownames(weight)), !anyDuplicated(colnames(weight)),
              !anyDuplicated(counts$cell_type), setequal(rownames(weight), cell_types),
              setequal(colnames(weight), cell_types), setequal(counts$cell_type, cell_types),
              all(is.finite(weight)), all(weight >= 0), all(is.finite(counts$n_cells)),
              all(counts$n_cells >= 0))
    list(weight = weight[cell_types, cell_types, drop = FALSE],
         counts = counts$n_cells[match(cell_types, counts$cell_type)])
  })
  max_weight <- max(vapply(networks, function(net) max(net$weight), numeric(1)))
  max_cells <- max(vapply(networks, function(net) max(net$counts), numeric(1)))
  stopifnot(max_weight > 0, max_cells > 0)
  angle <- 2 * pi * (seq_along(cell_types) - 1) / length(cell_types)
  position <- cbind(cos(angle), sin(angle))
  unit <- function(x) x / sqrt(sum(x^2))
  perpendicular <- function(x) c(-x[2], x[1])

  # Width is a linear function of the unmodified weight, with the same scale for both groups.
  # 两组用相同的线性边宽刻度；线宽下限保证弱边可见。自环和方向箭头均保留。
  draw_edge <- function(i, j, weight, radius) {
    fraction <- weight / max_weight
    edge_color <- unname(palette[i])
    width <- 0.9 + 26 * fraction
    a <- position[i, ]
    b <- position[j, ]
    t <- seq(0, 1, length.out = 56)
    if (i == j) {
      radial <- a
      side <- perpendicular(radial)
      start <- a + side * radius[i] * 0.75
      end <- a - side * radius[i] * 0.75
      step <- 0.21 + 0.10 * fraction
      c1 <- start + step * radial + side * step * 0.45
      c2 <- end + step * radial - side * step * 0.45
      xy <- outer((1-t)^3, start) + outer(3*(1-t)^2*t, c1) +
            outer(3*(1-t)*t^2, c2) + outer(t^3, end)
    } else {
      direction <- unit(b - a)
      start <- a + direction * radius[i]
      end <- b - direction * radius[j]
      mid <- (a + b)/2 + 0.065 * perpendicular(b - a)
      xy <- outer((1-t)^2, start) + outer(2*(1-t)*t, mid) + outer(t^2, end)
    }
    lines(xy, lwd = width, col = adjustcolor(edge_color, alpha.f = 0.88))
    tangent <- unit(xy[nrow(xy), ] - xy[nrow(xy)-1, ])
    length_head <- 0.095 + 0.14 * fraction
    width_head <- 0.029 + 0.075 * fraction
    base <- end - length_head * tangent
    side <- width_head * perpendicular(tangent)
    polygon(rbind(end, base + side, base - side), col = adjustcolor(edge_color, alpha.f = 0.88),
            border = NA)
  }

  draw_net <- function(net, title) {
    plot.new()
    plot.window(xlim = c(-1.55, 1.55), ylim = c(-1.37, 1.61), asp = 1, xaxs = "i", yaxs = "i")
    # Node area increases linearly with cell number above a fixed minimum area.
    # 节点面积在最小可见面积上随细胞数线性增加。
    radius <- sqrt(0.050^2 + (0.083^2 - 0.050^2) * net$counts/max_cells)
    links <- which(net$weight > 0, arr.ind = TRUE)
    for (k in order(net$weight[links])) {
      i <- links[k, 1]
      j <- links[k, 2]
      draw_edge(i, j, net$weight[i, j], radius)
    }
    symbols(position, circles = radius, inches = FALSE, add = TRUE, bg = unname(palette), fg = NA)
    label_pos <- 1.23 * position
    text(label_pos, labels = cell_types, cex = 0.83, family = "sans")
    text(0, 1.49, title, cex = 1.00, family = "sans")
  }
  draw_pair <- function() {
    par(mfrow = c(1, 2), mar = rep(0.2, 4), xpd = TRUE)
    for (g in conditions) {
      label <- aggregate$group_label_mapping$figure_group[match(g, aggregate$group_label_mapping$saved_group)]
      if (length(label) != 1 || is.na(label)) stop("Missing condition label")
      draw_net(networks[[g]], paste("Interaction strength -", label))
    }
  }
  png(file.path(out, "Figure4G_weighted_circles.png"), width = 2160, height = 960,
      res = 180, bg = "white")
  draw_pair()
  invisible(dev.off())
  grDevices::pdf(file.path(out, "Figure4G_weighted_circles.pdf"), width = 12, height = 16/3)
  draw_pair()
  invisible(dev.off())
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript figure4g_from_weights.R aggregate.rds output_directory")
  draw_figure4g(readRDS(args[1]), args[2])
}
