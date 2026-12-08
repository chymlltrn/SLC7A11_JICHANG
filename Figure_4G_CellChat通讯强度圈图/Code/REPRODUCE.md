# Figure 4G 运行说明 / Reproduction guide

从本子图的 Code 目录运行以下命令。所有输入由调用者提供。
Run these commands from this panel’s Code directory using your own authorized copies of the inputs.

六库 RNA 计数、历史 13 类注释和小鼠 CellChat 数据库用于条件内的通讯推断。依照 [CellChat 上游说明](../../upstream/cellchat/README.md) 得到 aggregate.rds。推断使用 CellChat 1.6.1，通路汇总和绘图表导出使用 CellChat 2.1.2。
Follow the [CellChat workflow](../../upstream/cellchat/README.md) from six-library RNA counts and the archived 13-cell-type assignments to generate aggregate.rds. Use CellChat 1.6.1 for inference and 2.1.2 for preparing panel tables.

可直接从网络画图，或读取汇总的节点和有向边 CSV。R 入口按细胞数和通讯权重绘制两个条件的图。
Use the aggregate RDS or the node and directed-edge CSVs. Cell counts and interaction weights determine the graphs for the two conditions.

```sh
Rscript figure4g_from_weights.R /path/to/aggregate.rds results
# CSV alternative / 从节点和边表重绘
Rscript replot_4g_tables.R /path/to/F4G_nodes.csv /path/to/F4G_edges.csv results
```

每组 13 个细胞类型和 169 个有向权重可核对至历史网络。节点大小、弧线和箭头使用重新实现的绘图参数。
All 169 weights for each of the two 13-cell-type networks agree with the historical result to floating-point precision. Node sizes, curves, and arrows use replacement rendering parameters.
