# Figure 4I 运行说明 / Reproduction guide

从本子图的 Code 目录运行以下命令。所有输入由调用者提供。
Run these commands from this panel’s Code directory using your own authorized copies of the inputs.

六库 RNA 计数、历史 13 类注释和小鼠 CellChat 数据库用于条件内的通讯推断。依照 [CellChat 上游说明](../../upstream/cellchat/README.md) 得到 aggregate.rds。推断使用 CellChat 1.6.1，通路汇总和绘图表导出使用 CellChat 2.1.2。
Follow the [CellChat workflow](../../upstream/cellchat/README.md) from six-library RNA counts and the archived 13-cell-type assignments to generate aggregate.rds. Use CellChat 1.6.1 for inference and 2.1.2 for preparing panel tables.

每一行通路按两个条件的通讯贡献之和归一化，Python 使用 pandas、NumPy 和 Matplotlib。
The Python script uses pandas, NumPy and Matplotlib and divides each condition’s contribution by the summed flow in that pathway.

```sh
Rscript ../../upstream/cellchat/redraw_cellchat_panels.R /path/to/aggregate.rds results I
python3 plot_relative_information_flow.py --input results/F4I_target14_rankNet_return.csv --output results/Figure_4I.png
```

巨噬细胞到肿瘤细胞的完整计算得到 17 条通路。作图按稿图保留 14 条。原始排除 CD86、LAMININ、SEMA3 的规则尚未找回。上游同时输出全 17 条的结果。
The complete macrophage-to-tumor analysis yields 17 pathways. Drawing uses the 14 labels displayed in the manuscript. The rationale for excluding CD86, LAMININ, and SEMA3 remains undocumented. The upstream script also exports all 17 pathways.
