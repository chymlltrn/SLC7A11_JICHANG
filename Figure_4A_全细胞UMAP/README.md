# Figure 4A · 全细胞 UMAP / Whole-cell UMAP

## 中文

使用 ggplot2 绘制细胞的 UMAP 坐标，按细胞类型着色，并在各类型坐标的中位数处标注名称。

## English

Uses ggplot2 to plot cell UMAP coordinates, color points by cell type, and label each type at its median coordinates.

## 运行 / Run

绘图脚本 / Plotting script · [`Replot_from_source.R`](Code/Replot_from_source.R)

依赖 / Requirements · Python 3、R 和 ggplot2 / Python 3, R, and ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/Figure4A_saved_umap_metadata.csv`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/Figure4A_saved_umap_metadata.csv`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4A --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PDF、PNG 输出至 `validation_outputs/Figure_4A/`。 Output includes PDF and PNG in `validation_outputs/Figure_4A/`.
