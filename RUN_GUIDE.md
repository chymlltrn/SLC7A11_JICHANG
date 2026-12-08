# 运行指南 / Run guide

从代码库根目录运行。将 `--data-root` 指向含各子图输入文件夹的目录。

Run from the code repository root. Set `--data-root` to the directory containing the panel input folders.

```sh
python3 scripts/plot_figures.py --panel Figure_5A --data-root /path/to/plot-inputs --out results
python3 scripts/plot_figures.py --set all --data-root /path/to/plot-inputs --out results
```

各图的输入和脚本见[子图索引](README.md)。 / See the [figure index](README.md) for each panel’s inputs and plotting script.

## 上游分析 / Upstream analyses

| 流程 / Workflow | 入口 / Guide |
|---|---|
| 单细胞聚类与注释 / Single-cell clustering and annotation | [Seurat](upstream/single_cell/README.md) |
| 细胞通讯 / Cell communication | [CellChat](upstream/cellchat/README.md) |
| RNA 速度 / RNA velocity | [velocyto](upstream/velocity/README.md) |
| Bulk 读段质控 / Bulk read quality | [FastQC](upstream/bulk_fastqc/README.md) |
| 比对与计数 / Alignment and counting | [HISAT2 and featureCounts](upstream/bulk_alignment/README.md) |
| 差异表达与富集 / Differential expression and enrichment | [Figures 5G–H](upstream/bulk_alignment/README_gene_counts.md) |
