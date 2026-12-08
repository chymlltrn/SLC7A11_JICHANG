# Figure 4J 运行说明 / Reproduction guide

从本子图的 Code 目录运行以下命令。所有输入由调用者提供。
Run these commands from this panel’s Code directory using your own authorized copies of the inputs.

[单细胞上游流程 / Single-cell workflow](../../upstream/single_cell/README.md)

从谱系对象导出历史 UMAP 坐标与亚型，按细胞着色并绘制各亚型的中位数位置标签。也可直接传入历史绘图表 `Macrophages_UMAP_plot_source.csv`。Python 依赖 pandas、NumPy 和 Matplotlib。
Export the saved coordinates and labels from the annotated lineage object. The plot uses the median coordinates of each subtype for labeling. The plotting script also accepts the archived `Macrophages_UMAP_plot_source.csv`. It requires pandas, NumPy and Matplotlib.

```sh
ALL=/path/to/annotated_scRNAsub_harmony.rds
MAC=/path/to/Macrophages_final_annotated.rds
TCELL=/path/to/T_cells_final_annotated.rds
Rscript ../../upstream/single_cell/figures_from_annotated_objects.R "$ALL" "$MAC" "$TCELL" results_saved
python3 plot_archived_embedding.py --input results_saved/Figure_4J.csv --output results_saved/Figure_4J_saved.png

# Independent count-based clustering and UMAP / 从计数独立重聚类与重算 UMAP
Rscript ../../upstream/single_cell/reprocess_lineages.R "$ALL" "$MAC" "$TCELL" results_fresh
```

独立重算保留历史细胞清单，恢复了历史分群。新估 UMAP 的位置与归档坐标有差异。
Independent estimation uses the historic retained-cell list and recovers the clustering partition. Fresh UMAP coordinates differ from the archived embedding.
