# Plot both fitted conditions. Called by run_velocity.R.
## ========================= 仅绘图：两个 group 的 velocity 可视化（顺序配色版） =========================
## 依赖：seu, emb_umap, outdir, group_col, idents_col 已在上文定义
suppressPackageStartupMessages({
  library(glue); library(scales)
})

## ---------- 0) 固定的颜色面板（按顺序循环分配；不与名称匹配） ----------
celltype_l4_levels <- c("Tumor", "Macrophage","Monocyte",
                        "TA Cell", "T cell","B cell",
                        "Neutrophil", "Epithelial","NK", "Fibroblast","Endothelial", "Mast",
                        "DC")
celltype_l4_colors <- c("#E64B35FF", "#4DBBD5FF","#2F70AF", "#F1BAA1", "#F39B7FFF",
                        "#3C5488FF", "#00A087FF", "#8491B4FF", "#91D1C2FF", "#AA1803",
                        "#7E6148FF", "#B09C85FF", "black")

## ---------- 1) 辅助函数（标签/凸包按给定 col_map 着色；不做名称匹配） ----------
if (!exists("label_clusters_on_embedding")) {
  label_clusters_on_embedding <- function(emb, clusters, cex = 0.95,
                                          col_map = NULL, default_col = "#2B2B2B") {
    stopifnot(nrow(emb) == length(clusters))
    cl   <- factor(clusters)
    levs <- levels(cl)
    centers <- sapply(levs, function(lev){
      idx <- which(cl == lev)
      c(median(emb[idx,1]), median(emb[idx,2]))
    })
    centers <- t(centers); rownames(centers) <- levs

    col_vec <- if (!is.null(col_map)) {
      unname(col_map[levs])
    } else {
      rep(default_col, length(levs))
    }
    text(centers[,1], centers[,2], labels = rownames(centers),
         cex = cex, col = col_vec, font = 2)
  }
}

if (!exists("draw_cluster_hulls")) {
  draw_cluster_hulls <- function(emb, clusters, col_map,
                                 alpha_fill = 0.06, alpha_border = 0.8, lwd = 0.9,
                                 default_col = "#2B2B2B") {
    cl <- factor(clusters)
    for (lev in levels(cl)) {
      pts <- emb[cl == lev, , drop = FALSE]
      if (nrow(pts) < 3) next
      h <- try(chull(pts), silent = TRUE)
      if (inherits(h, "try-error") || length(h) < 3) next
      col_this <- if (!is.null(col_map) && !is.na(col_map[lev])) col_map[lev] else default_col
      polygon(pts[h,1], pts[h,2],
              col    = scales::alpha(col_this, alpha_fill),
              border = scales::alpha(col_this, alpha_border),
              lwd    = lwd)
    }
  }
}

## ---------- 2) 选择“亚群注释”来源 ----------
stopifnot(group_col %in% colnames(seu@meta.data))
if (exists("idents_col") && is.character(idents_col) && idents_col %in% colnames(seu@meta.data)) {
  cluster_labels <- as.character(seu@meta.data[[idents_col]])   # 你的 Macrophage 亚群注释列
} else {
  cluster_labels <- as.character(Idents(seu))                    # 或者用 active.ident
}
names(cluster_labels) <- Cells(seu)

## ---------- 3) 基于“亚群的 factor 顺序”构建顺序配色映射 ----------
## 说明：不和名称匹配，直接按 levels 顺序把 celltype_l4_colors 轮流分给各亚群
levs_all <- levels(factor(cluster_labels))  # 保留原有 factor 顺序（建议你在上游就把 Idents 的 levels 排好）
pal_for_clusters <- setNames(
  rep(celltype_l4_colors, length.out = length(levs_all)),
  levs_all
)

## 是否让“文字标签颜色”使用 panel（TRUE）或统一色（FALSE）
label_use_palette <- TRUE
label_default_col <- "#2B2B2B"
## 文字描边（无依赖版）：先画一圈黑边，再画彩色正字
text_stroke <- function(x, y, labels,
                        col,                  # 正文字颜色
                        cex = 0.95, font = 2,
                        stroke_col = "black", # 描边颜色
                        stroke = 0.9,         # 描边粗细（相对，调这一个就行）
                        ...) {
  # 根据字符尺寸自适应偏移，确保不同设备上粗细一致
  dx <- strwidth("W",  cex = cex) * stroke / 25
  dy <- strheight("W", cex = cex) * stroke / 25
  offs <- rbind(
    c(-1, 0), c(1, 0), c(0, -1), c(0, 1),
    c(-1,-1), c(-1, 1), c(1,-1), c(1, 1)
  )
  # 允许越界描边（比如刚好在边上）
  old_xpd <- par("xpd"); on.exit(par(xpd = old_xpd), add = TRUE); par(xpd = NA)
  apply(offs, 1, function(o)
    text(x + o[1]*dx, y + o[2]*dy, labels, cex = cex, font = font,
         col = stroke_col, ...))
  # 正字覆盖
  text(x, y, labels, cex = cex, font = font, col = col, ...)
}

## 每个细胞的点颜色（弱化显示，但仍与亚群对应）
cols_per_cell <- setNames(unname(pal_for_clusters[cluster_labels]), Cells(seu))

## ---------- 4) 可调视觉参数 ----------
cell_alpha  <- 0.3   # 点透明度（0~1）
cell_cex    <- 0.25    # 点大小
arrow_scale <- 3.0    # 箭头长度缩放
arrow_lwd   <- 1    # 箭头线宽
grid_n      <- 30     # 箭头网格密度
min_mass    <- 0.35   # 网格最小细胞质量阈值

## —— 工具：透明度包装（避免依赖 scales）——
alpha_col <- function(col, alpha = 1) grDevices::adjustcolor(col, alpha.f = alpha)

## —— 工具：对过浅的颜色自动加深（提高清晰度）——
safe_darken_col <- function(cols, factor = 0.8, min_lum = 0.65) {
  cols <- as.character(cols)
  vapply(cols, function(cl) {
    rgbv <- grDevices::col2rgb(cl) / 255
    lum  <- 0.299 * rgbv[1] + 0.587 * rgbv[2] + 0.114 * rgbv[3]
    if (lum > min_lum) {
      grDevices::adjustcolor(cl, red.f = factor, green.f = factor, blue.f = factor, alpha.f = 1)
    } else {
      grDevices::adjustcolor(cl, alpha.f = 1)
    }
  }, FUN.VALUE = character(1))
}

## —— 工具：简单“排斥”算法，避免标签重叠（基于文本包围盒）——
repel_labels <- function(x, y, labels, cex = 0.95, max_iter = 200, step = 0.02, margin = 0.01) {
  stopifnot(length(x) == length(y), length(labels) == length(x))
  xy <- cbind(x, y)
  wx <- strwidth(labels,  cex = cex)
  wy <- strheight(labels, cex = cex)

  usr <- par("usr"); dx <- usr[2] - usr[1]; dy <- usr[4] - usr[3]
  for (it in seq_len(max_iter)) {
    moved <- FALSE
    for (i in seq_len(nrow(xy) - 1)) {
      for (j in (i + 1):nrow(xy)) {
        if (abs(xy[i,1] - xy[j,1]) < (wx[i] + wx[j]) / 2 &&
            abs(xy[i,2] - xy[j,2]) < (wy[i] + wy[j]) / 2) {
          v <- xy[i, ] - xy[j, ]
          if (!any(v != 0)) v <- c(runif(1, -1, 1), runif(1, -1, 1))
          v <- v / sqrt(sum(v^2))
          xy[i, ] <- xy[i, ] + step * v
          xy[j, ] <- xy[j, ] - step * v
          moved <- TRUE
        }
      }
    }
    if (!moved) break
    ## 保持在绘图区内，留一点边距
    xy[,1] <- pmin(pmax(xy[,1], usr[1] + margin * dx), usr[2] - margin * dx)
    xy[,2] <- pmin(pmax(xy[,2], usr[3] + margin * dy), usr[4] - margin * dy)
  }
  xy
}

## ---------- 5) 遍历 group 绘图（修复轴范围/裁切/空level/箭头位置） ----------
grp_vals <- as.character(seu@meta.data[[group_col]])
levs_g   <- sort(unique(grp_vals))

for (g in levs_g) {
  cells_g <- rownames(seu@meta.data)[grp_vals == g]
  if (length(cells_g) < 50) {
    warning(glue("分组 {g} 细胞数过少（{length(cells_g)}），跳过绘图。"))
    next
  }
  emb_g <- emb_umap[cells_g, , drop = FALSE]

  ## 统一坐标范围：extendrange + 适度留白（避免裁切）
  xr  <- range(emb_g[,1]); yr <- range(emb_g[,2])
  pad <- 0.1
  xlim <- extendrange(xr, f = pad)
  ylim <- extendrange(yr, f = pad)

  ## 设备尺寸根据纵横比自适应
  asp <- diff(ylim) / diff(xlim)
  W <- 7
  H <- max(6, W * asp)

  ## 读入/选择 rvel
  safe_g  <- gsub("[^A-Za-z0-9._-]", "_", g)
  rvel_fp <- file.path(outdir, glue("velocity_rvel_group_{safe_g}.rds"))
  if (!file.exists(rvel_fp)) {
    if (!exists("rvel")) {
      warning(glue("对象 rvel 不存在，且未找到 {basename(rvel_fp)}，跳过 {g}。"))
      next
    }
    rvel_use <- rvel
  } else {
    rvel_use <- readRDS(rvel_fp)
  }

  ## 该组内实际出现的亚群 + 颜色映射（去掉空 level 防止 NA 质心）
  cl_g0      <- factor(cluster_labels[cells_g], levels = levs_all)
  cl_g       <- droplevels(cl_g0)
  levs_here  <- levels(cl_g)
  pal_g_map  <- pal_for_clusters[levs_here]

  ## 出图：先开空画布（固定坐标系），再叠 velocity/点/凸包/标签
  pdf(file.path(outdir, glue("velocity_umap_group_{safe_g}_PLOT_only.pdf")),
      width = W, height = H, pointsize = 12)

  ## 固定坐标，不要额外扩展；留出适中的边距
  par(xaxt = "n", yaxt = "n", bty = "n",
      xaxs = "i", yaxs = "i",
      mar  = c(4.5, 4.5, 2.0, 2.0))

  ## 空面板，锁定坐标范围
  plot(NA, NA, type = "n", xlim = xlim, ylim = ylim, xlab = "", ylab = "", axes = FALSE)

  ## 背景 velocity（与面板使用完全一致的 xlim/ylim）
  velocyto.R::show.velocity.on.embedding.cor(n.cores = cores,
    emb = emb_g,
    vel = rvel_use,
    n = 200,
    scale = "sqrt",
    cell.colors = alpha_col(pal_for_clusters[as.character(cl_g)], alpha = 0.0), # 我们自己叠点
    cex = cell_cex,
    arrow.scale = arrow_scale,
    show.grid.flow = TRUE,
    min.grid.cell.mass = min_mass,
    grid.n = grid_n,
    arrow.lwd = arrow_lwd,
    do.par = FALSE,
    xlim = xlim, ylim = ylim,
    main = glue("Velocity on UMAP — {g}（Macrophage 亚群，顺序配色）")
  )

  ## 叠点（圈+填充同色系）
  cols_core   <- pal_for_clusters[as.character(cl_g)]
  cols_border <- alpha_col(safe_darken_col(cols_core, factor = 0.8, min_lum = 0.70), alpha = 0.65)
  cols_fill   <- alpha_col(cols_core, alpha = max(0.22, cell_alpha * 1.5))

  points(emb_g[,1], emb_g[,2],
         pch = 21, cex = cell_cex,
         col = cols_border, bg = cols_fill, lwd = 0.2)

  ## 凸包（只遍历真实出现的 level）
  for (lev in levs_here) {
    idx <- which(cl_g == lev)
    if (length(idx) >= 3) {
      pts <- emb_g[idx, , drop = FALSE]
      ch  <- grDevices::chull(pts)
      polygon(pts[ch, , drop = FALSE],
              border = alpha_col(pal_g_map[lev], 0.95),
              lwd = 1.0, lty = 2,
              col = alpha_col(pal_g_map[lev], 0.05))
    }
  }

  ## 标签（质心 -> 排斥 -> 描边）
  centers <- t(sapply(levs_here, function(lev) colMeans(emb_g[cl_g == lev, , drop = FALSE])))
  rownames(centers) <- levs_here

  label_cols <- alpha_col(safe_darken_col(unname(pal_g_map), factor = 0.55, min_lum = 0.8), alpha = 1)
  names(label_cols) <- levs_here

  usr <- par("usr"); dx <- usr[2] - usr[1]; dy <- usr[4] - usr[3]
  lab_pos <- repel_labels(centers[,1], centers[,2],
                          labels = rownames(centers),
                          cex = 0.95, max_iter = 300,
                          step = 0.02 * min(dx, dy), margin = 0.02)

  text_stroke(x = lab_pos[,1], y = lab_pos[,2],
              labels = rownames(centers),
              cex = 0.95, font = 2,
              col = label_cols[rownames(centers)],
              stroke_col = "black", stroke = 1.0)

  ## 轴向小箭头：移到绘图区“内侧”3%，避免被 PDF 裁掉
  x0 <- xlim[1] + 0.03 * dx
  y0 <- ylim[1] + 0.03 * dy
  arrows(x0, y0, x0 + 0.09 * dx, y0,        length = 0.08, lwd = 1.1)
  arrows(x0, y0, x0, y0 + 0.09 * dy,        length = 0.08, lwd = 1.1)
  text(x0 + 0.10 * dx, y0,        "UMAP1", adj = c(0, 0.5), cex = 0.8, col = "#666666")
  text(x0,        y0 + 0.10 * dy, "UMAP2", adj = c(0.5, 0), cex = 0.8, col = "#666666")

  dev.off()
}
