# Figure 4G · CellChat 通讯强度圈图 / CellChat interaction-strength circles

## 中文

从每组 13 × 13 的 CellChat 强度矩阵以及对应的细胞数绘制两个有向圈图。节点面积随细胞数增加，两组使用相同的边宽刻度；自环和箭头均保留。节点颜色根据稿图估读，曲线、箭头及尺寸缩放使用新实现。两种聚合 RDS（归档图源及从表达计数重算）在同一环境下生成相同的 PNG。

## English

The renderer uses each condition’s 13 × 13 CellChat weight matrix and group-specific cell counts. Node area increases with cell count. Both networks share one edge-width scale and retain directed edges and self-loops. Node colors were sampled from the manuscript. Curve geometry, arrowheads and scale settings were reconstructed. The archived and count-derived aggregate RDS inputs generated identical PNGs in the same environment.

## 运行 / Run

绘图脚本 / Plotting script · [`Recovery_replot_from_aggregate_networks.R`](Code/Recovery_replot_from_aggregate_networks.R)

依赖 / Requirements · Python 3、R 和自带的绘图包 / Python 3 and base R graphics

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4G --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

[圈图绘制函数 / Circle renderer](Code/figure4g_from_weights.R) 输出 / writes `Figure4G_weighted_circles.png` and `Figure4G_weighted_circles.pdf` under `validation_outputs/Figure_4G/`. `F4G_RECONSTRUCTED.png` retains the previous PNG filename / 保留兼容文件名。

## 从表达矩阵推断通讯 / Inference from expression

需要归档的全细胞 Seurat 对象及其 13 类细胞标签。两组的配体受体检验、通路概率和加权网络与历史结果逐项核对，详见共用入口。The shared inference starts from the six-library annotated object and compares both condition-specific networks with the archived results. [运行与核验 / Methods and commands](../upstream/cellchat/README.md)
