# Supplementary Figure 5A — 细胞标记基因气泡图 / Cell-marker dot plot

[R 脚本](Code/Replot_from_source.R)用 `ggplot2` 绘制各 Seurat 聚类的标记基因气泡图。气泡大小表示表达该基因的细胞比例，颜色表示标准化平均表达量。

The [R script](Code/Replot_from_source.R) uses `ggplot2` to plot marker genes by Seurat cluster. Dot size encodes the percentage of cells expressing the gene, and color encodes scaled average expression.

## 运行 / Run

在仓库根目录运行。需要 R 和 `ggplot2`，将 `--data-root` 指向数据根目录。输出为 PDF 和 PNG。

Run from the repository root with R and `ggplot2` installed. Point `--data-root` at the source data root. The command writes PDF and PNG files.

```bash
python3 scripts/reproduce_figures.py --panel Supplementary_Figure_5A --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

## From the annotated data / 从注释对象生成结果

已从归档 Seurat 对象运行并对照该图输入。The shared workflow recalculates the panel tables and draws the results using the archived objects. [执行命令与逐项比对 / Commands and comparison](../upstream/single_cell/README.md)
