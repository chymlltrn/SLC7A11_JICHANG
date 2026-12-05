# Figure 5A — T 细胞亚群 UMAP / T-cell-subtype UMAP

[R 脚本](Code/Replot_from_source.R)读取细胞的 UMAP 坐标和亚群标签，用 `ggplot2` 绘制散点图。颜色表示亚群，标签位于各亚群的坐标中位数。

The [R script](Code/Replot_from_source.R) plots cell coordinates with `ggplot2`, colors points by T-cell subtype, and places labels at each subtype’s median coordinates.

## 运行 / Run

在仓库根目录运行。需要 R 和 `ggplot2`，将 `--data-root` 指向数据根目录。输出为 PDF 和 PNG。

Run from the repository root with R and `ggplot2` installed. Point `--data-root` at the source data root. The command writes PDF and PNG files.

```bash
python3 scripts/reproduce_figures.py --panel Figure_5A --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

## From the annotated data / 从注释对象生成结果

已从归档 Seurat 对象运行并对照该图输入。The shared workflow recalculates the panel tables and draws the results using the archived objects. [执行命令与逐项比对 / Commands and comparison](../upstream/single_cell/README.md)
