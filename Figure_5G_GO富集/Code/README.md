# Figure 5G

从 CD4、CD8 T 细胞的富集结果绘制 GO 气泡图。 / Plot GO enrichment for CD4 and CD8 T cells.

[绘图脚本 / Plotting script](plot_table.R)

输入文件 / Input files · `G_GO_plotted.tsv`

从代码库根目录运行。 / Run from the code repository root.

```sh
python3 scripts/plot_figures.py --panel Figure_5G --data-root /path/to/plot-inputs --out results
```

[从基因计数计算 GO 富集 / Calculate GO enrichment from gene counts](count_analysis.md)
