# Figure 4E · Macrophage polarization / 巨噬细胞极化

The manuscript describes Seurat module scoring and a Wilcoxon test. The final macrophage expression object was recovered. The original M1/M2 gene lists, score definition for the ratio, per-cell score table and script remain unverified. An independently run marker-set analysis did not reproduce the plotted group differences. An exact reconstruction of this panel cannot currently be provided.

稿件说明使用 Seurat 模块评分及 Wilcoxon 检验。已找到最终巨噬细胞表达对象，尚未确认原图使用的 M1/M2 基因集、比值算法、逐细胞评分表和脚本。独立标记集重算未能复现图示组间差异，目前无法提供该图的精确复现流程。

分别在归档终版 6,127 个和母集 8,368 个巨噬细胞上，从 RNA 计数运行参考标记评分、样本级核查和绘图。在两个范围内，抗体组的 M2 分数中位数均降低，原图显示升高。

A reference-marker sensitivity analysis was run from RNA counts in both the 6,127 final and 8,368 parent macrophages. The antibody-group median M2 score decreased in both, opposite to the submitted figure. [独立敏感性分析代码与命令 / Sensitivity analysis code and commands](Code/sensitivity_analysis/README.md)

按样本中位数比较，每组 3 个独立文库，两个细胞范围的 M2 检验均为 P = 0.4。仅获授权的审稿人可获取这两次敏感性分析的逐细胞作图分值、样本摘要及重绘入口。

In both populations, the sample-level test of median M2 score gave P = 0.4 (three libraries per group). Authorized reviewers can access the plotting scores, sample summaries and redraw script for both sensitivity runs. [Reviewer archive](https://github.com/chymlltrn/SLC7A11_JICHANG_SourceData)
