# Figure 5H · 从基因计数计算 KEGG 富集 / KEGG enrichment from gene counts

展示 CD4 T 细胞的前二十条 KEGG 通路。 / The panel shows the top twenty KEGG pathways in CD4 T cells.

从本目录运行，使用 Python 3 和安装 DESeq2 的 R。每次指定新输出目录。 / Run from this directory with Python 3, R and DESeq2. Use a new output directory for each run.

```bash
python3 "../../Figure_5G_GO富集/Code/fetch_GSE316624.py" --data-dir work/geo --run-manifest work/GEO_ENA_runs.tsv
python3 analyze_5h.py geo --geo-data work/geo --output work/5H_geo
```

若使用 featureCounts 生成的基因计数，`work/counts` 下应包含每个文库的 `<SRR>/gene_counts.tsv`。 / For featureCounts input, provide one count file per library.

```bash
python3 analyze_5h.py featurecounts --geo-data work/geo --run-manifest work/GEO_ENA_runs.tsv --counts-root work/counts --output work/5H_counts
```

输出 / Outputs · `Figure5H_KEGG_from_counts.pdf`, `Figure5H_KEGG_from_counts.png`, `H_KEGG_plotted.tsv`

[差异检验与富集参数 / Differential expression and enrichment parameters](../../Figure_5G_GO富集/Code/bulk_enrichment.md)
