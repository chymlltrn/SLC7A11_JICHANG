# Figure 5H · KEGG enrichment / KEGG 富集

Figure 5H shares its input, differential expression and enrichment workflow with Figure 5G. A verified reanalysis from public GEO integer counts recovered 17 of the 20 displayed pathway names, including the first three in order. Several adjusted P values and pathway ranks differ from the manuscript. The original enrichment table has not been recovered. [Run instructions and verification](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

图 5H 与图 5G 共用输入、差异表达及富集流程。从公开 GEO 整数计数运行后，前 20 条通路与稿图重合 17 条，前三条顺序一致。部分通路的校正 P 值与排列不同。原始富集表尚未找回。[运行说明与核验](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

For a reviewer with an exported 20-row 5H plot table, run the following from the repository root. Supply the output stem without a suffix. The script generates PDF and PNG. Both the GEO-count and independent FASTQ tables are accepted. / 使用已导出的 20 行 5H 作图表，在仓库根目录执行下列命令。输出文件名前缀不带扩展名，生成 PDF 和 PNG。两个计数入口的作图表均适用。[Read-to-figure workflow / 从读段到图](../../upstream/bulk_alignment/README_gene_counts.md)

```sh
Rscript --vanilla "Figure_5H_KEGG富集/Code/redraw_kegg.R" /path/to/H_KEGG_plotted.tsv /path/to/figures/Figure5H
```
