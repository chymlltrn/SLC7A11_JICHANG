# Figure 4D · CellChat 信号通路比较 / CellChat pathway comparison

## 中文

读取汇总通讯网络，用 CellChat 的 `rankNet()` 比较对照组和 1A4 抗体组的 20 条信号通路，并以堆叠条形图展示通路权重。

## English

Reads aggregate communication networks and uses CellChat's `rankNet()` to compare pathway weights across 20 selected pathways in the control and 1A4 antibody groups. Displays the weights as stacked bars.

## 运行 / Run

绘图脚本 / Plotting script · [`Recovery_replot_from_aggregate_networks.R`](Code/Recovery_replot_from_aggregate_networks.R)

依赖 / Requirements · Python 3、R 和 CellChat 2.1.2, ggplot2 / Python 3, R, and CellChat 2.1.2, ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4D --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PNG 和通路贡献 CSV 输出至 `validation_outputs/Figure_4D/`。 Output includes PNG and a pathway-contribution CSV in `validation_outputs/Figure_4D/`.

## 从表达矩阵推断通讯 / Inference from expression

需要归档的全细胞 Seurat 对象及其 13 类细胞标签。两组的配体受体检验、通路概率和加权网络与历史结果逐项核对，详见共用入口。The shared inference starts from the six-library annotated object and compares both condition-specific networks with the archived results. [运行与核验 / Methods and commands](../upstream/cellchat/README.md)
