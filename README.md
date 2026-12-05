# SLC7A11_JICHANG

本仓库提供小鼠肿瘤单细胞及人外周血 CD4⁺/CD8⁺ T 细胞 bulk RNA-seq 分析代码。下列 18 个子图按稿件顺序排列。每页列出输入、入口、与稿图对照的结果及尚缺的材料。已公开的 GEO 数据和仍需授权的作图数据分别列于数据可用性说明。[数据可用性](DATA_AVAILABILITY.md) · [代码可用性及逐图复核](CODE_AVAILABILITY.md)

This repository contains analysis code for mouse tumor single-cell RNA-seq and human peripheral CD4⁺/CD8⁺ T-cell bulk RNA-seq. Each of the 18 panel pages lists its inputs, commands and manuscript comparison. Public sequencing records and the controlled plot-level source archive have different access conditions. [Data availability](DATA_AVAILABILITY.md) · [Code availability and panel verification](CODE_AVAILABILITY.md)

| 起点 / Starting material | 运行入口 / Workflow |
|---|---|
| 12 份人 T 细胞双端 FASTQ / Paired FASTQ from 12 human T-cell libraries | [FastQC](upstream/bulk_fastqc/README.md) · [fastp, HISAT2, featureCounts](upstream/bulk_alignment/README.md) · [DESeq2, GO and KEGG to Figures 5G/H](upstream/bulk_alignment/README_gene_counts.md) |
| 公开 bulk 整数计数，12 个文库 / Public bulk integer counts, 12 libraries | [5G/H independent DESeq2, GO and KEGG reanalysis](Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md) |
| 六套 10x 矩阵，归档注释及谱系对象 / Six 10x matrices, archived annotations and lineage objects | [QC, normalization, Harmony, clustering, markers and panel tables](upstream/single_cell/README.md) |
| 六样本 RNA 计数和原始 13 类注释 / Counts and 13 archived labels | [CellChat inference and four panels](upstream/cellchat/README.md) |
| 六套 loom 和谱系对象 / Six loom files and lineage objects | [RNA velocity, historical and sample-qualified fits](upstream/velocity/README.md) |
| 既有绘图输入 / Archived plot inputs | [Plot launcher for 13 panels and 15 commands](REPRODUCIBILITY.md) |

## 子图 / Panels

| 子图 / Panel | 内容 / Visualization |
|---|---|
| [Figure 4A](Figure_4A_全细胞UMAP/README.md) | 全细胞 UMAP / Whole-cell UMAP |
| [Figure 4B](Figure_4B_细胞类型富集log2OR/README.md) | 细胞类型富集 log₂ OR / Cell-type enrichment log₂ odds ratios |
| [Figure 4C](Figure_4C_各细胞类型差异基因数量/README.md) | 各细胞类型差异基因数量 / Differential gene counts by cell type |
| [Figure 4D](Figure_4D_CellChat差异信号通路/README.md) | CellChat 通路信息流 / CellChat pathway information flow |
| [Figure 4E](Figure_4E_巨噬细胞M1_M2评分/README.md) | 巨噬细胞 M1/M2 评分 / Macrophage M1/M2 scores |
| [Figure 4F](Figure_4F_巨噬细胞KEGG/README.md) | 巨噬细胞 KEGG 富集 / Macrophage KEGG enrichment |
| [Figure 4G](Figure_4G_CellChat通讯强度圈图/README.md) | CellChat 通讯强度圈图 / CellChat interaction strength circles |
| [Figure 4H](Figure_4H_Tumor到Macrophage信号/README.md) | 肿瘤细胞到巨噬细胞的信号 / Tumor-to-macrophage signaling |
| [Figure 4I](Figure_4I_Macrophage到Tumor信号/README.md) | 巨噬细胞到肿瘤细胞的信号 / Macrophage-to-tumor signaling |
| [Figure 4J](Figure_4J_巨噬细胞亚群UMAP/README.md) | 巨噬细胞亚群 UMAP / Macrophage subtype UMAP |
| [Figure 4K](Figure_4K_巨噬细胞RNA_velocity/README.md) | 巨噬细胞 RNA velocity / Macrophage RNA velocity |
| [Figure 5A](Figure_5A_T细胞亚群UMAP/README.md) | T 细胞亚群 UMAP / T-cell subtype UMAP |
| [Figure 5B](Figure_5B_T细胞亚群比例/README.md) | T 细胞亚群比例 / T-cell subtype proportions |
| [Figure 5G](Figure_5G_GO富集/README.md) | GO 富集气泡图 / GO enrichment dot plot |
| [Figure 5H](Figure_5H_KEGG富集/README.md) | KEGG 富集条形图 / KEGG enrichment bar plot |
| [Figure 5I](Figure_5I_T细胞RNA_velocity/README.md) | T 细胞 RNA velocity / T-cell RNA velocity |
| [Supplementary Figure 5A](Supplementary_Figure_5A_细胞标记基因气泡图/README.md) | 细胞标记基因气泡图 / Cell marker dot plot |
| [Supplementary Figure 5B](Supplementary_Figure_5B_各样本细胞类型比例/README.md) | 各样本细胞类型比例 / Cell-type proportions by sample |

[数据位置 / Input data](DATA_AVAILABILITY.md) · [运行说明 / Run guide](REPRODUCIBILITY.md)
