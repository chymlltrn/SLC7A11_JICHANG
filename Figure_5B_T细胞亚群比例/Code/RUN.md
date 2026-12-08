# Figure 5B · T-cell subtype proportions / T 细胞亚型比例

从本目录运行。将三个 RDS 路径替换为全细胞、巨噬细胞和 T 细胞的注释 Seurat 对象。使用空的 `results/` 目录。
Run from this directory with the paths to the annotated all-cell, macrophage and T-cell Seurat objects and an empty `results/` directory.

依赖 / Requirements: R (Seurat, ggplot2), Python 3 (pandas, NumPy, Matplotlib).

`proportion` 是各亚型占该文库全部 T 细胞的百分比。将列名改为作图脚本所需的 `proportion_percent`，绘制 C1 和 T2。
The `proportion` column holds each subtype’s percentage of all T cells in its library. Rename it to `proportion_percent` before plotting C1 and T2.

```bash
Rscript ../../upstream/single_cell/figures_from_annotated_objects.R ALL.rds MACROPHAGES.rds T_CELLS.rds results
python3 -c 'import pandas as pd; pd.read_csv("results/Figure_5B_all_six.csv").rename(columns={"proportion": "proportion_percent"}, errors="raise").to_csv("results/Figure_5B_plot.csv", index=False)'
python3 plot_individual_libraries.py --input results/Figure_5B_plot.csv --output results/Figure5B_C1_T2.png
```
