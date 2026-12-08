# Figure 4F

从通路统计表绘制巨噬细胞 KEGG 富集结果，v4 和 v5 分别出图。 / Plot macrophage KEGG enrichment separately for the v4 and v5 analyses.

[绘图脚本 / Plotting script](plot_table.R)

输入文件 / Input files · `pathway_comparison_v4.tsv`, `pathway_comparison_v5.tsv`

从代码库根目录运行。 / Run from the code repository root.

```sh
python3 scripts/plot_figures.py --panel Figure_4F --data-root /path/to/plot-inputs --out results
```

[从表达数据计算 KEGG 富集 / Calculate KEGG enrichment from expression data](../RUN.md)
