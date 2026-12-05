# Figure 4G · CellChat 通讯强度圈图 / CellChat interaction-strength circles

## 中文

读取各组的汇总通讯网络。用 CellChat 的 `netVisual_circle()` 绘制圈图，节点大小对应细胞数量，连线宽度表示通讯强度。

## English

Reads the aggregate network for each group and uses CellChat's `netVisual_circle()` to draw circle plots. Node size represents cell count and edge width represents interaction strength.

## 运行 / Run

绘图脚本 / Plotting script · [`Recovery_replot_from_aggregate_networks.R`](Code/Recovery_replot_from_aggregate_networks.R)

依赖 / Requirements · Python 3、R 和 CellChat 2.1.2, ggplot2 / Python 3, R, and CellChat 2.1.2, ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4G --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PNG 输出至 `validation_outputs/Figure_4G/`。 Output includes PNG in `validation_outputs/Figure_4G/`.

## 从表达矩阵推断通讯 / Inference from expression

需要归档的全细胞 Seurat 对象及其 13 类细胞标签。两组的配体受体检验、通路概率和加权网络与历史结果逐项核对，详见共用入口。The shared inference starts from the six-library annotated object and compares both condition-specific networks with the archived results. [运行与核验 / Methods and commands](../upstream/cellchat/README.md)
