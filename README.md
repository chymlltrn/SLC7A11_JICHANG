# SLC7A11_JICHANG

[中文](#中文) · [English](#english) · [子图 / Panels](#子图--panels)

## 中文

本仓库提供 SLC7A11 研究的图件代码。各子图页面列出对应的面板、输入、绘图方法和运行入口。单细胞图件使用 UMAP 坐标、细胞组成、差异基因统计、CellChat 聚合网络或 RNA velocity 矢量作为输入。图 5G、5H 从 GSE316624 的 RNA-seq 计数运行 DESeq2 差异分析，再绘制 GO 和 KEGG 富集结果。

在仓库根目录运行以下命令。将 `/path/to/source-data` 替换为本地绘图输入目录。

```bash
python3 scripts/reproduce_figures.py --panel Figure_4H --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set all --data-root "/path/to/source-data"
```

图 5G 和 5H 共用一个 R 脚本。将两个 GSE316624 输入文件放入 `Figure_5G_GO富集/data/`，然后运行以下命令。

```bash
Rscript --vanilla "Figure_5G_GO富集/Code/reproduce_figure5_GH.R"
```

输入位置、依赖和输出目录详见[运行说明](REPRODUCIBILITY.md)。

## English

This repository contains the figure code for the SLC7A11 study. Each panel page describes its inputs, visualization method, and entry point. The single-cell panels use UMAP coordinates, cell composition, differential gene counts, aggregated CellChat networks, or RNA velocity vectors. Figures 5G and 5H use DESeq2 on GSE316624 RNA-seq counts, followed by GO and KEGG enrichment and plotting.

Run the Python commands above from the repository root. Replace `/path/to/source-data` with the local input directory. For Figures 5G and 5H, place the two GSE316624 files in `Figure_5G_GO富集/data/` and run the shared R script shown above. See the [run guide](REPRODUCIBILITY.md) for input paths, dependencies, and outputs.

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
