# Figure 4H 运行说明 / Reproduction guide

从本子图的 Code 目录运行以下命令。所有输入由调用者提供。
Run these commands from this panel’s Code directory using your own authorized copies of the inputs.

六库 RNA 计数、历史 13 类注释和小鼠 CellChat 数据库用于条件内的通讯推断。依照 [CellChat 上游说明](../../upstream/cellchat/README.md) 得到 aggregate.rds。推断使用 CellChat 1.6.1，通路汇总和绘图表导出使用 CellChat 2.1.2。
Follow the [CellChat workflow](../../upstream/cellchat/README.md) from six-library RNA counts and the archived 13-cell-type assignments to generate aggregate.rds. Use CellChat 1.6.1 for inference and 2.1.2 for preparing panel tables.

每一行通路按两个条件的通讯贡献之和归一化，Python 使用 pandas、NumPy 和 Matplotlib。
The Python script uses pandas, NumPy and Matplotlib and divides each condition’s contribution by the summed flow in that pathway.

```sh
Rscript ../../upstream/cellchat/redraw_cellchat_panels.R /path/to/aggregate.rds results H
python3 plot_relative_information_flow.py --input results/F4H_rankNet_return.csv --output results/Figure_4H.png
```

20 条肿瘤细胞到巨噬细胞通路均进入作图。全部条目均在服务器重算并对照了稿图。
All 20 tumor-to-macrophage pathways were recomputed and checked against the manuscript.
