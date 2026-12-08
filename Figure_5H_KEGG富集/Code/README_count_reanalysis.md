# Figure 5H · KEGG enrichment from CD4 T-cell counts / CD4 T 细胞计数的 KEGG 富集

This entry runs the shared count-to-DESeq2-to-enrichment workflow, then exports Figure 5H and its analysis tables. These scripts reconstruct the analysis from study counts. The historical final enrichment table and author plotting code have not been recovered.

此入口运行从计数、DESeq2 差异检验到富集和绘图的共用流程，再导出 Figure 5H 及对应分析表。使用研究计数独立重建；历史最终富集表和当时的作图脚本尚未找回。

CD4 is a reconstruction choice informed by the manuscript text. The panel itself does not identify a cell type. The GEO and independently quantified inputs recovered 17 and 14 of the manuscript’s top twenty pathways. Six and four pathways had the same displayed rank, respectively.

根据正文选择 CD4，原图未标细胞亚群。GEO 存档计数和独立基因计数分别匹配原稿前二十通路中的 17、14 项，其中 6、4 项的显示名次一致。

## Run from the repository root / 在仓库根目录运行

The verified server used Python 3, R 4.5.1, DESeq2 1.48.1 and Cairo. Provide a new output directory for each run. The example uses public inputs under `work/`. The gene-count route also expects twelve `<SRR>/gene_counts.tsv` files from the published [alignment and counting workflow](../../upstream/bulk_alignment/README.md).

服务器验证使用 Python 3、R 4.5.1、DESeq2 1.48.1 和 Cairo。每次指定一个新的输出目录。示例将公开输入放在 `work/` 下，独立计数路线需要通过仓库已有的[比对和计数流程](../../upstream/bulk_alignment/README.md)生成 12 份 `<SRR>/gene_counts.tsv`。[GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624)

```bash
python3 "Figure_5G_GO富集/Code/fetch_GSE316624.py" --data-dir work/geo --run-manifest work/GEO_ENA_runs.tsv

python3 "Figure_5H_KEGG富集/Code/reanalyse_5H.py" geo \
    --geo-data work/geo --output work/5H_GEO

python3 "Figure_5H_KEGG富集/Code/reanalyse_5H.py" featurecounts \
    --geo-data work/geo --run-manifest work/GEO_ENA_runs.tsv \
    --counts-root work/counts --output work/5H_featureCounts
```

`Figure5H_KEGG_from_counts.pdf` and `Figure5H_KEGG_from_counts.png` are generated directly by the shared R engine. `H_KEGG_plotted.tsv` holds the values actually plotted. Each output directory also includes sample metadata, full differential expression and enrichment tables for the panel, and the R session information.

`Figure5H_KEGG_from_counts.pdf` 和 `Figure5H_KEGG_from_counts.png` 由共用 R 引擎直接生成。`H_KEGG_plotted.tsv` 保存实际入图数据。输出目录还包括样本表、该子图的完整差异与富集结果及 R 会话信息。

The GEO route aggregates integer transcript count columns by gene. The independent route uses new gene counts plus the same GEO annotation and sample metadata. The shared implementation preserves the original repository’s differential threshold, tested universe, one-sided hypergeometric tests, BH family and ranking order. [Statistical procedure and inputs](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

GEO 路线将整数转录本计数按基因汇总。独立计数路线使用重新定量的基因计数，并沿用 GEO 中的注释和样本分组。共同流程沿用仓库既有的差异阈值、富集背景、单侧超几何检验、BH 校正范围与排序方式。[统计流程与输入说明](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)
