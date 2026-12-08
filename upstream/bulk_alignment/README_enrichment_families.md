# GO/KEGG 多重检验 / GO and KEGG multiple testing

从仓库根目录运行，输入为 Figures 5G/H 的完整分析输出和 GEO 注释表。 / From the repository root, supply the complete Figures 5G/H analysis output and the GEO annotation table.

```sh
PANEL=Figure_5G_GO富集
Rscript --vanilla upstream/bulk_alignment/check_enrichment_families.R "$PANEL/Code/analyze_figure5_GH.R" "$PANEL/data/GSE316624_transcripts_fpkm.txt.gz" /path/to/analysis-results /path/to/new-summary.tsv
```
