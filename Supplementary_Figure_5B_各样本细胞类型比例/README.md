# Supplementary Figure 5B — 各样本细胞类型比例 / Per-sample cell-type proportions

[R 脚本](Code/Replot_from_source.R)用 `ggplot2` 绘制 C1 和 T2 的细胞类型比例，并按细胞类型分面。各比例以对应样本的全部细胞为分母。

The [R script](Code/Replot_from_source.R) uses `ggplot2` to plot C1 and T2 cell-type proportions in separate facets for each cell type. Percentages use all cells in the corresponding sample as the denominator.

## 运行 / Run

在仓库根目录运行。需要 R 和 `ggplot2`，将 `--data-root` 指向数据根目录。输出为 PDF 和 PNG。

Run from the repository root with R and `ggplot2` installed. Point `--data-root` at the source data root. The command writes PDF and PNG files.

```bash
python3 scripts/reproduce_figures.py --panel Supplementary_Figure_5B --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

## From the annotated data / 从注释对象生成结果

已从归档 Seurat 对象运行并对照该图输入。The shared workflow recalculates the panel tables and draws the results using the archived objects. [执行命令与逐项比对 / Commands and comparison](../upstream/single_cell/README.md)
