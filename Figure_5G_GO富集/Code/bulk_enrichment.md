# Figures 5G–H · Bulk RNA-seq

分别对 CD4 和 CD8 T 细胞分析，每种细胞包含三个对照和三个处理文库。GEO 路线按基因汇总 12 列 `count.*` 转录本整数计数。featureCounts 路线直接读取基因计数。 / CD4 and CD8 T cells are analyzed separately, with three control and three antibody-treated libraries per cell type. The GEO route sums transcript counts by gene. The featureCounts route uses gene counts directly. [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624)

| 参数 / Parameter | 设置 / Setting |
|---|---|
| DESeq2 | 按细胞类型移除全零基因，比较抗体组与对照组 / Remove all-zero genes per cell type and contrast antibody with control. `fitType="local"` |
| 差异基因 / Differentially expressed genes | `padj < 0.05` 且 / and `abs(log2FoldChange) > 1` |
| 富集检验 / Enrichment | 单侧超几何检验；背景为该细胞类型中有相应注释的表达基因 / One-sided hypergeometric test against expressed genes with the relevant annotation |
| 校正及排序 / Correction and ranking | 对至少命中一个差异基因的条目作 BH 校正，按校正 P、原始 P 和条目 ID 排序 / BH adjustment among terms with at least one hit, ordered by adjusted P, raw P and term ID |

[5G 运行命令 / Figure 5G commands](count_analysis.md) · [5H 运行命令 / Figure 5H commands](../../Figure_5H_KEGG富集/Code/count_analysis.md)
