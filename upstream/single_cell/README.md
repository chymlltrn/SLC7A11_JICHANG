# 单细胞上游分析 / Single-cell preprocessing

直接作图见[子图入口 / Figure plotting scripts](../../README.md)。以下脚本读取研究中已保存的细胞注释。 / The upstream scripts below use the study’s existing cell labels.

### 导出作图表 / Export plotting tables

在仓库根目录设置 `PROJECT` 为包含 `originaldata/` 和 `1A4_scRNA/` 的目录。 / From the repository root, set `PROJECT` to the directory containing the saved Seurat objects.

```sh
PROJECT=/path/to/1A4_anti
ALL="$PROJECT/originaldata/annotated_scRNAsub_harmony.rds"
MAC="$PROJECT/1A4_scRNA/Macrophages_final_annotated.rds"
TCELL="$PROJECT/1A4_scRNA/T_cells_final_annotated.rds"
OUT=/path/to/new-results
```

以下两条命令可单独运行。第一条仅用 T 细胞对象导出 Figure 5A、5B，第二条仅用巨噬细胞对象导出 Figure 4J。 / Run either command independently. The T-cell object supplies Figures 5A and 5B, and the macrophage object supplies Figure 4J.

```sh
Rscript upstream/single_cell/figures_from_annotated_objects.R t-cells "$TCELL" "$OUT/t_cells"
Rscript upstream/single_cell/figures_from_annotated_objects.R macrophages "$MAC" "$OUT/macrophages"
```

也可一次导出三个对象的作图表。 / To export tables for all three objects together, run

```sh
Rscript upstream/single_cell/figures_from_annotated_objects.R "$ALL" "$MAC" "$TCELL" "$OUT/panels"
```

### 从计数矩阵计算聚类 / Cluster from counts

全细胞聚类使用六个 10x 文库（C1–C3、T1–T3）及全细胞参考对象。 / The all-cell workflow reads six 10x libraries and the all-cell reference object.

```sh
Rscript upstream/single_cell/reprocess_10x.R /path/to/six-10x-libraries "$ALL" "$OUT/all_cells"
Rscript upstream/single_cell/finish_all_cell_figures.R "$OUT/all_cells/new_embedding.csv" "$OUT/panels/Figure_4A.csv" "$OUT/annotated_cells"
```

巨噬细胞和 T 细胞的亚群聚类使用全细胞计数及两个谱系对象中的细胞。 / Lineage clustering uses counts from the all-cell object for cells retained in the macrophage and T-cell objects.

```sh
Rscript upstream/single_cell/reprocess_lineages.R "$ALL" "$MAC" "$TCELL" "$OUT/lineages"
```
