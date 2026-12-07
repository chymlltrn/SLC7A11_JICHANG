# Code availability / 代码可用性

Custom analysis and plotting code for the sequencing panels is publicly available in [SLC7A11_JICHANG](https://github.com/chymlltrn/SLC7A11_JICHANG). The repository identifies the input needed for each workflow, including public GEO counts, separately held six-sample matrices, annotated objects and plot-level files. It distinguishes historical scripts, reconstructed analyses and independent reanalyses. Figure 4E lacks the gene sets and ratio definition needed to reproduce the reported scores. For Figure 4F the detected pathways agree under one documented implementation, with numerical differences. The public count-based reanalysis for Figures 5G and 5H yields partial agreement with the manuscript. The original bulk FASTQ-to-count commands and final enrichment tables have not been recovered. Available archived plot-level source data can be requested from the corresponding author during review. [Data records and access conditions](DATA_AVAILABILITY.md)

测序相关自定义分析与绘图代码已公开，每个入口列出所需的 GEO 计数、作者持有的六样本矩阵、注释对象或作图数据，并说明历史脚本、重建流程和独立重分析各自能复现到哪一步。图 4E 缺少确认原图所需的基因集和比值定义。图 4F 在一种有版本依据的实现下重现全部展示通路，部分数值仍有差异。图 5G/H 的公开计数重分析与原图部分吻合。尚未找回历史 bulk FASTQ 到计数表的实际命令及最终富集表。审稿期间，可向通讯作者申请访问已归档的图级 Source data。[数据来源与访问条件](DATA_AVAILABILITY.md)

## Panel verification / 逐图核对

| 子图 / Panel | 起点与核验结果 / Input and measured agreement |
|---|---|
| [4A](Figure_4A_全细胞UMAP/README.md) | 71,027 cells. All saved labels and UMAP coordinates match the plot inputs. Independent six-library reclustering yielded 29 versus 28 archived clusters (adjusted Rand index 0.7632). / 归档坐标逐细胞一致。重新聚类为 29 簇，原分析为 28 簇。 |
| [4B](Figure_4B_细胞类型富集log2OR/README.md) | Six-sample binomial mixed models on 13 cell types. All 13 ranks and significance annotations match. Recalculated log₂ odds ratios differ from color-key estimates by less than 0.03. / 13 个排序、星号全部吻合，与图例估读的差异小于 0.03。 |
| [4C](Figure_4C_各细胞类型差异基因数量/README.md) | Six-sample Wilcoxon tests and within-type Bonferroni adjustment reproduce 26/26 numbers. Original gene lists unavailable. / 逐类校正后，26 个计数全部相符，原始逐基因名单待核。 |
| [4D](Figure_4D_CellChat差异信号通路/README.md) | CellChat relative information flow. All 20 pathway labels agree. The visible bars correspond to a communication comparison, although the preprint caption describes KEGG. / 20 条通路标签相符，图面及存档均为通讯信息流；预印本图注写作 KEGG。 |
| [4E](Figure_4E_巨噬细胞M1_M2评分/README.md) | Historical M1/M2 gene lists, scores and ratio formula unavailable. A sensitivity run in both the parent and final macrophage populations gave an M2 change opposite to the plotted direction. / 原始基因集、分数及比值公式待核，两个细胞范围的独立重算均得到相反的 M2 方向。 |
| [4F](Figure_4F_巨噬细胞KEGG/README.md) | Six count matrices and 6,127 archived macrophage IDs. Version-5 defaults recover 14/14 displayed pathways and their color rank; version-4-compatible statistics recover 12/14. The reconstructed gene-ratio denominator is 179, versus approximately 175 inferred from the image. Manuscript terms are selected for display after global testing. / 全库检验后核对稿图所示通路，v5 为 14/14，v4 兼容算法为 12/14，分母及绝对值未完全吻合。 |
| [4G](Figure_4G_CellChat通讯强度圈图/README.md) | Archived and count-derived weights generate identical network PNGs in the same environment. Node colors were sampled from the manuscript; curve geometry and width scales were reconstructed. / 归档和计数重算网络在同环境下生成相同 PNG。节点颜色取自稿图，曲线和宽度缩放为重建。 |
| [4H](Figure_4H_Tumor到Macrophage信号/README.md), [4I](Figure_4I_Macrophage到Tumor信号/README.md) | All 20 and 14 displayed directional pathways compared with the image. The 4I workflow also exports the full 17-pathway result; the historical rule selecting 14 was unavailable. / 两个方向分别核对 20 和 14 条通路；4I 同时导出全部 17 条，历史筛选规则待核。 |
| [4J](Figure_4J_巨噬细胞亚群UMAP/README.md), [5A](Figure_5A_T细胞亚群UMAP/README.md) | 6,127 macrophages and 2,946 T cells. Re-estimated subclusters match archived membership for both lineages (adjusted Rand index 1). Saved UMAP coordinates match the plot sources; refitting yields different coordinates. / 两谱系重新聚类与历史分簇均一致，精确复绘坐标使用归档嵌入。 |
| [4K](Figure_4K_巨噬细胞RNA_velocity/README.md), [5I](Figure_5I_T细胞RNA_velocity/README.md) | Six spliced/unspliced loom inputs and the archived lineage objects. Historical matching assigned 48/6,127 macrophages and 43/2,946 T cells to another library’s barcode. The historical and sample-strict fits are documented separately. / 原脚本对部分跨样本重复条形码回退匹配；历史回放和按样本严格匹配的结果分别说明。 |
| [5B](Figure_5B_T细胞亚群比例/README.md) | Two individual samples, C1 (183 T cells) and T2 (826); all 18 counts match. / 两根柱分别为单个样本，18 个计数相符。 |
| [5G](Figure_5G_GO富集/README.md), [5H](Figure_5H_KEGG富集/README.md) | Twelve human bulk RNA-seq libraries from GSE316624. Two complete runs reproduced the same tables and plots. DESeq2 identified 476 CD4 and 155 CD8 DEGs. GO matches 5/10 terms per cell type; KEGG matches 17/20 pathways, including the first three in order. Ranks and q-values differ. / 两次独立运行统计表与图片相同。GO 两类各重合 5/10 项；KEGG 重合 17/20 项，前三顺序相同。 |
| [S5A](Supplementary_Figure_5A_细胞标记基因气泡图/README.md), [S5B](Supplementary_Figure_5B_各样本细胞类型比例/README.md) | With archived clusters, newly normalized counts reproduce all three marker summaries in 1,092 rows. All 26 composition counts agree for C1 (13,805 cells) and T2 (11,941). S5B displays 24 percentages for 12 cell classes. / 沿用归档聚类，1,092 行的三列统计量一致；两个样本的 26 个组成计数相符。S5B 展示 12 类细胞的 24 个百分比。 |

The six-sample 10x input contains 72,231 barcodes. QC retained 71,027 cells and 32,136 RNA features, with all retained counts matching the archived all-cell object. The recovered code scores cell cycle and calls ScaleData without regression covariates. The preprint mentions regression. The guide gives the actual parameters used in the rerun. / 六套输入质控后保留 71,027 个细胞、32,136 个基因，计数与对象一致。历史脚本进行了细胞周期打分，后续 ScaleData 未指定回归变量，与预印本的回归表述有差异。[Single-cell processing guide / 单细胞上游命令](upstream/single_cell/README.md)

## RNA velocity sensitivity / 条码更正对速度图的影响

| Panel / 子图 | Condition / 分组 | Historical arrows / 历史箭头 | Strict arrows / 严格匹配箭头 | Comparable positions / 可比位置 | Change >90° / 方向变化超过90° |
|---|---|---:|---:|---:|---:|
| 4K | IgG2b | 489 | 489 | 488 | 6 |
| 4K | SLC7A11-Ab | 495 | 492 | 490 | 23 |
| 5I | IgG2b | 401 | 399 | 397 | 71 |
| 5I | SLC7A11-Ab | 621 | 616 | 616 | 103 |

All four historical panels reproduced the archived arrow endpoints. The corrected counts above use sample-qualified barcodes and the matched positions defined in the velocity guide. / 历史拟合在四张分组图中均重现原箭头端点，上表列出采用样本限定条码后的差异。[Comparison methods / 比对方法](upstream/velocity/README.md)

## Bulk read-to-figure verification / bulk 原始读段至稿图核验

| 起点 / Starting input | CD4 DEG | CD8 DEG | 5G CD4 GO | 5G CD8 GO | 5H CD4 KEGG |
|---|---:|---:|---:|---:|---:|
| GEO 存档整数计数 / Deposited integer counts | 476 | 155 | 5/10 | 5/10 | 17/20 |
| 独立 FASTQ 片段计数 / Independently counted fragments | 297 | 51 | 3/10 | 2/10 | 14/20 |

Across 12 libraries, we checked both mates against ENA and ran FastQC on all 24 files. Of 220,555,956 input pairs, 220,524,626 passed fastp. HISAT2 reported overall alignment rates of 96.34–96.68%, and featureCounts assigned 181,399,493 fragments to genes. Per-library Spearman correlations with the deposited transcript counts summed by gene were 0.915–0.919 across shared genes expressed in either table. The original count tables and the newly counted fragments have different absolute scales.

Using the same differential-expression and enrichment rules on the newly counted fragments yielded 297 CD4 and 51 CD8 DEGs. Of these, 234 and 39, respectively, also met the DEG thresholds with the deposited counts. Against the submitted figure, the read-level analysis recovered 3/10 CD4 GO terms, 2/10 CD8 GO terms and 14/20 CD4 KEGG pathways. Both routes include the full statistical tables and generate PDF and PNG panels.

12 个文库共 24 份 FASTQ 逐端通过 ENA 校验并运行 FastQC。原始 220,555,956 对读段，fastp 后保留 220,524,626 对。HISAT2 报告的总体比对率为 96.34–96.68%，featureCounts 共将 181,399,493 个片段分配到基因。在两张表共有且至少一侧有表达的基因中，逐库 Spearman 相关系数为 0.915–0.919。两种计数的绝对值尺度不同。

独立片段计数沿用相同的差异、富集及绘图规则，CD4、CD8 分别得到 297 和 51 个差异基因，其中 234 和 39 个也通过了存档计数分析的差异阈值。对照稿图，5G 的 CD4、CD8 分别重合 3/10 和 2/10 项，5H 的 CD4 KEGG 重合 14/20 项。两个入口均输出完整统计表及 PDF、PNG。 [FastQC](upstream/bulk_fastqc/README.md) · [FASTQ to gene counts](upstream/bulk_alignment/README.md) · [Gene counts to panels](upstream/bulk_alignment/README_gene_counts.md) · [BH sensitivity](upstream/bulk_alignment/README_enrichment_families.md)
