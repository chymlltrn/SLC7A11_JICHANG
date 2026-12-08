# Figure 5G · 从基因计数计算 GO 富集 / GO enrichment from gene counts

CD4、CD8 T 细胞各展示十个 GO 条目。 / The panel shows ten GO terms each for CD4 and CD8 T cells.

从本目录运行，使用 Python 3 和安装 DESeq2 的 R。每次指定新输出目录。 / Run from this directory with Python 3, R and DESeq2. Use a new output directory for each run.

```bash
python3 "fetch_GSE316624.py" --data-dir work/geo --run-manifest work/GEO_ENA_runs.tsv
python3 analyze_5g.py geo --geo-data work/geo --output work/5G_geo
```

若使用 featureCounts 生成的基因计数，`work/counts` 下应包含每个文库的 `<SRR>/gene_counts.tsv`。 / For featureCounts input, provide one count file per library.

```bash
python3 analyze_5g.py featurecounts --geo-data work/geo --run-manifest work/GEO_ENA_runs.tsv --counts-root work/counts --output work/5G_counts
```

输出 / Outputs · `Figure5G_GO_from_counts.pdf`, `Figure5G_GO_from_counts.png`, `G_GO_plotted.tsv`

[差异检验与富集参数 / Differential expression and enrichment parameters](bulk_enrichment.md)
