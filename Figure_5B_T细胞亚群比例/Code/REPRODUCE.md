# Figure 5B 运行说明 / Reproduction guide

从本子图的 Code 目录运行以下命令。所有输入由调用者提供。
Run these commands from this panel’s Code directory using your own authorized copies of the inputs.

[单细胞上游流程 / Single-cell workflow](../../upstream/single_cell/README.md)

单细胞上游脚本在历史细胞清单上重聚类，并将已核实对应的亚型标注映射到新分群，再逐文库计算比例。Python 入口使用 pandas、NumPy 和 Matplotlib。
Recluster the retained cells, apply the verified subtype mapping to the new clusters, and calculate subtype counts and proportions for each library. The plotting entry requires pandas, NumPy and Matplotlib.

```sh
ALL=/path/to/annotated_scRNAsub_harmony.rds
MAC=/path/to/Macrophages_final_annotated.rds
TCELL=/path/to/T_cells_final_annotated.rds
Rscript ../../upstream/single_cell/reprocess_lineages.R "$ALL" "$MAC" "$TCELL" results_fresh
python3 plot_individual_libraries.py --input results_fresh/Figure5B_from_new_clusters.csv --output results_fresh/Figure_5B_C1_T2.png
```

该入口展示个体文库 C1 和 T2 的亚型比例，与稿图柱高相符。两组各三库均值与稿图柱高存在差异，生成图按个体文库标注。
The C1 and T2 library proportions match the displayed bars. Means across the three libraries in each condition differ from the published bar heights. The reconstruction labels the two individual libraries.
