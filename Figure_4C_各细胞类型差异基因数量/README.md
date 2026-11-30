# Figure 4C · 各细胞类型差异基因数量 / Differentially expressed gene counts by cell type

## 中文

读取各细胞类型的上调和下调差异基因数。使用 ggplot2 绘制带数值标注的热图。

## English

Reads upregulated and downregulated gene counts by cell type and uses ggplot2 to draw a heatmap with count labels.

## 运行 / Run

绘图脚本 / Plotting script · [`Replot_from_source.R`](Code/Replot_from_source.R)

依赖 / Requirements · Python 3、R 和 ggplot2 / Python 3, R, and ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/DEG_statistics.csv`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/DEG_statistics.csv`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4C --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PDF、PNG 输出至 `validation_outputs/Figure_4C/`。 Output includes PDF and PNG in `validation_outputs/Figure_4C/`.
