# Figure 5H · KEGG

用 GEO 的 12 个 bulk RNA-seq 文库，从整数计数运行 DESeq2、富集分析并输出 PDF 和 PNG。与原图比对，有 17/20 条通路重合，包括排名前三的通路。该流程是独立重分析；历史作者的原始富集脚本及统计表尚未确认。 [依赖、命令和统计方法](../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

This independent reanalysis reads the deposited counts for 12 bulk RNA-seq libraries, runs DESeq2 and enrichment, and writes PDF and PNG figures. The comparison recovered 17/20 pathways including the first three displayed in the manuscript. The historical enrichment script and numerical results table have not been identified. [Dependencies, commands and statistical methods](../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

## Independent FASTQ reconstruction / FASTQ 独立重算

| 起点 / Starting input | CD4 DEG | CD8 DEG | 5G CD4 GO | 5G CD8 GO | 5H CD4 KEGG |
|---|---:|---:|---:|---:|---:|
| GEO 存档整数计数 / Deposited integer counts | 476 | 155 | 5/10 | 5/10 | 17/20 |
| 独立 FASTQ 片段计数 / Independently counted fragments | 297 | 51 | 3/10 | 2/10 | 14/20 |

独立片段计数沿用相同的差异、富集及绘图规则，CD4、CD8 分别得到 297 和 51 个差异基因，其中 234 和 39 个也通过了存档计数分析的差异阈值。对照稿图，5G 的 CD4、CD8 分别重合 3/10 和 2/10 项，5H 的 CD4 KEGG 重合 14/20 项。两个入口均输出完整统计表及 PDF、PNG。

Using the same differential-expression and enrichment rules on the newly counted fragments yielded 297 CD4 and 51 CD8 DEGs. Of these, 234 and 39, respectively, also met the DEG thresholds with the deposited counts. Against the submitted figure, the read-level analysis recovered 3/10 CD4 GO terms, 2/10 CD8 GO terms and 14/20 CD4 KEGG pathways. Both routes include the full statistical tables and generate PDF and PNG panels. [FASTQ → counts](../upstream/bulk_alignment/README.md) · [Counts → figures](../upstream/bulk_alignment/README_gene_counts.md)
