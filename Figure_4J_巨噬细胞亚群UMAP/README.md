# Figure 4J · 巨噬细胞亚群 UMAP / Macrophage-subtype UMAP

## 中文

使用 ggplot2 绘制巨噬细胞的 UMAP 坐标，按亚群着色，并在各亚群坐标的中位数处标注名称。

## English

Uses ggplot2 to plot macrophage UMAP coordinates, color points by subtype, and label each subtype at its median coordinates.

## 运行 / Run

绘图脚本 / Plotting script · [`Replot_from_source.R`](Code/Replot_from_source.R)

依赖 / Requirements · Python 3、R 和 ggplot2 / Python 3, R, and ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/Macrophages_UMAP_plot_source.csv`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/Macrophages_UMAP_plot_source.csv`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4J --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PDF、PNG 输出至 `validation_outputs/Figure_4J/`。 Output includes PDF and PNG in `validation_outputs/Figure_4J/`.

## From the annotated data / 从注释对象生成结果

已从归档 Seurat 对象运行并对照该图输入。The shared workflow recalculates the panel tables and draws the results using the archived objects. [执行命令与逐项比对 / Commands and comparison](../upstream/single_cell/README.md)
