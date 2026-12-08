# Figure 5A · T-cell subtypes / T 细胞亚型

从本目录运行。将三个 RDS 路径替换为全细胞、巨噬细胞和 T 细胞的注释 Seurat 对象。使用空的 `results/` 目录。
Run from this directory with the paths to the annotated all-cell, macrophage and T-cell Seurat objects and an empty `results/` directory.

依赖 / Requirements: R (Seurat, ggplot2), Python 3 (pandas, NumPy, Matplotlib).

从 T 细胞对象提取细胞编号、亚型及 UMAP 坐标，按亚型着色。 / Extract cell IDs, subtypes and UMAP coordinates from the T-cell object and colour cells by subtype.

```bash
Rscript ../../upstream/single_cell/figures_from_annotated_objects.R ALL.rds MACROPHAGES.rds T_CELLS.rds results
python3 plot_archived_embedding.py --input results/Figure_5A.csv --output results/Figure5A_T_cell_subtypes.png
```
