# Figure 4I · 巨噬细胞至肿瘤细胞信号 / Macrophage-to-tumor signaling

## 中文

从汇总通讯网络中选取巨噬细胞到肿瘤细胞的信号。使用 CellChat 的 `rankNet()` 比较两组的 14 条指定通路，并以堆叠条形图展示通路权重。

## English

Selects macrophages as senders and tumor cells as receivers in the aggregate networks. Uses CellChat's `rankNet()` to compare weights for 14 selected pathways between groups and display them as stacked bars.

## 运行 / Run

绘图脚本 / Plotting script · [`Recovery_replot_from_aggregate_networks.R`](Code/Recovery_replot_from_aggregate_networks.R)

依赖 / Requirements · Python 3、R 和 CellChat 2.1.2, ggplot2 / Python 3, R, and CellChat 2.1.2, ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4I --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PNG 和通路贡献 CSV 输出至 `validation_outputs/Figure_4I/`。 Output includes PNG and a pathway-contribution CSV in `validation_outputs/Figure_4I/`.
