# 运行指南 / Run guide

从仓库根目录运行。 / Run from the repository root.

| 流程 / Workflow | 入口 / Guide |
|---|---|
| 单细胞聚类与注释 / Single-cell clustering and annotation | [Seurat](upstream/single_cell/README.md) |
| 细胞通讯 / Cell communication | [CellChat](upstream/cellchat/README.md) |
| RNA 速度 / RNA velocity | [velocyto](upstream/velocity/README.md) |
| Bulk 读段质控 / Bulk read quality | [FastQC](upstream/bulk_fastqc/README.md) |
| 比对与计数 / Alignment and counting | [HISAT2 and featureCounts](upstream/bulk_alignment/README.md) |
| 差异表达与富集 / Differential expression and enrichment | [Figures 5G–H](upstream/bulk_alignment/README_gene_counts.md) |

作图表按 `<子图目录>/Source_data/` 存放。 / Place plotting inputs under `<panel-directory>/Source_data/`.

```sh
python3 scripts/plot_figures.py --set all --dry-run
python3 scripts/plot_figures.py --panel Figure_4H --data-root /path/to/plot-inputs --out results
```

Figure 4B、4E、4F、5G、5H 请使用各自的作图脚本。 / For Figures 4B, 4E, 4F, 5G and 5H, use the individual scripts in the [figure index / 子图索引](README.md).
