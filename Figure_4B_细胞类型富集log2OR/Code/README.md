# Figure 4B — Cell-type enrichment / 细胞类型富集

The script generates the heatmap from the six mouse scRNA-seq libraries. It accepts the final annotated Seurat object or a per-cell CSV exported from the same object. The CSV requires one row per cell and the columns `cell_id`, `orig.ident` and `ALLTYPE`. Sample identifiers are C1–C3 for IgG2b and T1–T3 for SLC7A11-Ab. The archived plot-source CSV for Figure 4A also satisfies this input schema.

本脚本从六个小鼠单细胞文库的细胞注释绘制热图。输入可选最终注释 Seurat 对象，或该对象导出的逐细胞 CSV。CSV 每行对应一个细胞，必需列为 `cell_id`、`orig.ident`、`ALLTYPE`。C1–C3 为 IgG2b 对照，T1–T3 为 SLC7A11 抗体处理。归档的 Figure 4A 逐细胞绘图表也包含这些字段。

```sh
cd Figure_4B_细胞类型富集log2OR/Code
ARCHIVE=/path/to/study_archive
PLOT_ARCHIVE=/path/to/SLC7A11_JICHANG_SourceData
Rscript analyze_celltype_odds.R "$ARCHIVE/originaldata/annotated_scRNAsub_harmony.rds" /path/to/results_4B
# Alternative input / 使用绘图归档的逐细胞 CSV
Rscript analyze_celltype_odds.R "$PLOT_ARCHIVE/Figure_4A_全细胞UMAP/Source_data/Figure4A_saved_umap_metadata.csv" /path/to/results_4B_csv
```

For each cell type, the denominator is the total number of annotated cells **in that sample**. A binomial mixed-effects model fits cell counts versus all other cells, with treatment as a fixed effect and sample as a random intercept. Heatmap values are log2 odds ratios for antibody versus control. The script applies Benjamini–Hochberg adjustment to the 13 two-sided Wald tests. Star thresholds are 0.05, 0.01 and 0.001 on adjusted P values. The model uses three labeled samples per condition. A one-to-one mapping of library ID to animal ID was not independently established. Model-based Wald intervals and P values warrant caution with so few samples.

逐样本统计各类型细胞数，分母为同一样本的全部注释细胞。对每种类型拟合二项混合效应模型，结局为该类型与其余细胞的计数，固定效应为处理，随机截距为样本。色阶为抗体相对于对照的 log2 优势比。13 项双侧 Wald 检验共同采用 BH 校正，按校正 P 值 0.05、0.01 和 0.001 标注星号。每组有三个样本标识，独立小鼠编号与每个文库是否逐一对应尚待确认。模型给出的 Wald 区间和 P 值受样本量限制。

The model uses the specification from an earlier analysis of 11 cell types and fits it to the final 13-type annotations. The server RDS and the independently run archived cell-level CSV give the same sample counts and heatmap statistics to numerical precision. All 13 row positions and star labels agree with the manuscript. Each estimated log2 odds ratio is within 0.03 of the value estimated from its printed colour scale. The exact plotting script for the final manuscript is unavailable.

以归档的早期 11 类分析脚本为模型依据，在最终 13 类注释上重新拟合。分别使用服务器 RDS 和归档的逐细胞 CSV 运行后，两次的计数一致，热图统计量在数值精度内相符。稿图中 13 行顺序与所有星号均一致，各行的 log2 优势比与稿图色标估值相差均小于 0.03。最终排版所用脚本未找回。

Outputs / 输出：`sample_celltype_counts.csv`, `celltype_odds.csv`, `celltype_odds.pdf`, `celltype_odds.png`, `sessionInfo.txt`. Tested / 已运行环境：R 4.5.1, lme4 1.1-37, ggplot2 4.0.3 and SeuratObject 5.3.0 (RDS input).
