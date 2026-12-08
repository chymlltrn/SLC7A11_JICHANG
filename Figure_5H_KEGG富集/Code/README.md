# Figure 5H

从 CD4 T 细胞的通路统计结果绘制 KEGG 条形图。 / Plot KEGG enrichment for CD4 T cells.

[绘图脚本 / Plotting script](plot_table.R)

输入文件 / Input files · `H_KEGG_plotted.tsv`

从代码库根目录运行。 / Run from the code repository root.

```sh
python3 scripts/plot_figures.py --panel Figure_5H --data-root /path/to/plot-inputs --out results
```

[从基因计数计算 KEGG 富集 / Calculate KEGG enrichment from gene counts](count_analysis.md)
