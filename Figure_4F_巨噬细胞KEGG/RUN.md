# Figure 4F · 巨噬细胞 KEGG 富集 / Macrophage KEGG enrichment

## 中文

从六个小鼠样本的 10x 计数和归档细胞注释重新分析，比较 SLC7A11-Ab（T1–T3）和 IgG2b（C1–C3）。主输入采用 Figure 4J 最终注释的 6,127 个巨噬细胞（治疗组 3,439，对照组 2,688）。该对象记录的版本为 5.0.2。原始 4F 脚本、细胞清单、完整通路筛选词和历史注释库快照尚未找到，无法独立确认当时的细胞筛选及软件配置。预印本有两处相关表述，单细胞通用流程写 Seurat 4.0 或以上，巨噬细胞差异分析写 Seurat 4.0。[文章方法](https://doi.org/10.21203/rs.3.rs-8946667/v1)

两种预先定义的软件版本规则使用相同的细胞和阈值。v4 兼容分支使用 Seurat 4.0.6 的组均值加 1 规则和 limma Wilcoxon。v5 分支使用已安装 Seurat 5.5.1 的默认表达倍数和 Wilcoxon。两者均使用 RNA 的 LogNormalize（10,000）、min.pct 0.3、logfc.threshold 0.5、全基因 Bonferroni 校正 P < 0.05。合并上下调基因后，通过 Ensembl 小鼠 GRCm39 BioMart 转换 Entrez ID。使用冻结的 KEGG 小鼠成员关系，对全库符合条件、且与输入有交集的通路进行超几何检验（10–500 个成员，BH 和原始 P ≤ 0.05，q ≤ 0.2）。每组有三个样本文库。细胞级检验未对同一样本内的细胞相关性建模。

| 同一份 Figure 4J 注释 | 显著差异基因 | KEGG 分母 | 检验 / 显著通路 | 图中 14 条达到阈值 |
|---|---:|---:|---:|---:|
| v4 兼容 | 135 | 96 | 164 / 41 | 12 |
| v5 默认 | 281 | 179 | 260 / 51 | 14 |

v4 分支中，Necroptosis 与 NF-kappa B signaling pathway 未过阈值。v5 分支的 14 个通路命中基因数与图中柱长按共同分母约 175 换算的整数逐项相符，颜色深浅对应的原始 P 值排序也逐项一致。实测分母为 179，14 条的 GeneRatio 与图上像素读数的平均绝对差约 0.0014，最大约 0.0025。原始 P 值、历史分母及当年筛选词均无法从栅格图精确读出。全库先检验，再用原图的 14 个通路编号提取展示结果；v5 的全库原始 P 值名次为第 2 至 50 名。代码保留全部检验结果和名次。原图使用水平柱状图，填色表示 −log10(原始 P)。

## English

This reanalysis starts from six mouse 10x matrices and archived cell annotations. It compares SLC7A11-Ab (T1–T3, 3,439 cells) with IgG2b (C1–C3, 2,688 cells). The 6,127 macrophages come from the archived Figure 4J final annotation, whose Seurat object records version 5.0.2. The original 4F script, 4F cell list, full keyword filter, and historical annotation snapshot were not recovered. The original cohort and software configuration therefore remain unconfirmed. The general scRNA-seq Methods specify Seurat 4.0 or later and the macrophage differential analysis specifies Seurat 4.0. [Methods](https://doi.org/10.21203/rs.3.rs-8946667/v1)

Two software conventions are evaluated with the same cells and thresholds. The version-4-compatible branch uses the Seurat 4.0.6 log fold-change convention and limma Wilcoxon backend. The version-5 branch uses Seurat 5.5.1 defaults. Both use RNA LogNormalize (scale factor 10,000), min.pct 0.3, logfc.threshold 0.5 and Bonferroni-adjusted P < 0.05 across all retained features. Significant genes from both directions are mapped to unique Entrez IDs with the Ensembl mouse GRCm39 BioMart. The hypergeometric test uses frozen mouse KEGG memberships, the annotated KEGG background, pathway sizes 10–500, raw and BH-adjusted P ≤ 0.05 and q ≤ 0.2. Cell-level tests follow the manuscript and treat cells within each library as individual observations. [Seurat 4.0.6 source](https://github.com/satijalab/seurat/blob/v4.0.6/R/differential_expression.R)

The v4-compatible branch yielded 135 significant genes, 96 KEGG-annotated IDs and 41 significant pathways out of 164 tested. Twelve displayed pathways passed. Necroptosis and NF-kappa B signaling did not pass. The v5 branch yielded 281 significant genes, 179 KEGG-annotated IDs and 51 significant pathways out of 260 tested. All 14 displayed pathways passed. Their hit counts match all 14 integers implied by the manuscript bar lengths under a common denominator of approximately 175. With the observed denominator of 179, the mean absolute GeneRatio difference from the raster is 0.0014 and the maximum is 0.0025. The ordering of raw P values agrees with all 14 bar colors. The raster cannot establish the original denominator or exact P values. All eligible pathways were tested before selecting the 14 IDs transcribed from the manuscript for display. Their raw-P ranks among all tested pathways span 2–50 in the v5 branch. The output is a horizontal bar chart colored by −log10(raw P), as in the supplied figure.

## 运行 / Run

需要六个 10x 目录 `C1,C2,C3,T1,T2,T3`，每个包含 `matrix.mtx.gz`、`features.tsv.gz`、`barcodes.tsv.gz`。归档 CSV 需含 `cell_id,orig.ident,ALLTYPE` 三列，`ALLTYPE=Macrophage`，细胞编号采用 `C1_<barcode>` 等前缀。复核运行使用 `Macrophages_UMAP_plot_source.csv`。六套原始计数和注释 CSV 由作者保存；本次核查时 GEO GSE316623 展示两个样本条目。复核原快照需使用与下列校验和一致的参考文件。在线重新获取的注释可能更新。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316623)

Supply the six 10x directories `C1,C2,C3,T1,T2,T3`, each containing `matrix.mtx.gz`, `features.tsv.gz`, and `barcodes.tsv.gz`. The archived CSV needs `cell_id,orig.ident,ALLTYPE`, `ALLTYPE=Macrophage` and sample-prefixed barcodes such as `C1_<barcode>`. The audit used `Macrophages_UMAP_plot_source.csv`. The six count matrices and annotation CSV are author-held. GSE316623 listed two sample records at the time of verification. Online reference files may change. The checksums record the snapshot used in this reanalysis. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316623)

从代码仓库根目录开始运行下列命令。Start in the root of the public code repository. Verified with R 4.5.1, Seurat 5.5.1, Matrix 1.7-6, limma 3.66.0, presto 1.0.0, clusterProfiler 4.18.4, ggplot2 4.0.3, Python 3 and curl.

```bash
cd Figure_4F_巨噬细胞KEGG
PLOT_ARCHIVE=/path/to/SLC7A11_JICHANG_SourceData
OUT=../validation_outputs/4F
CELLS="$PLOT_ARCHIVE/Figure_4J_巨噬细胞亚群UMAP/Source_data/Macrophages_UMAP_plot_source.csv"
python3 Code/fetch_fig4f_references.py "$OUT/refs"
python3 Code/check_reference_hashes.py "$OUT/refs"
bash Code/run_fig4f.sh /path/to/six_10x "$CELLS" "$OUT/refs" "$OUT/output_v4" v4
bash Code/run_fig4f.sh /path/to/six_10x "$CELLS" "$OUT/refs" "$OUT/output_v5" v5
```

`macrophage_wilcoxon.csv` 包含受检基因；`all_tested_pathways.csv` 和 `all_passing_pathways.csv` 包含全库检验、通路基因、原始 P、BH、q 和名次；`figure4F_pathway_audit.csv` 保留图中全部 14 条及其显著状态；`figure4F_reanalysis.pdf/.png` 仅展示通过阈值的通路。输出目录同时保存映射表、未映射基因、样本计数和会话信息。

Each run writes the tested genes, all tested and passing pathways with gene memberships, raw P, BH, q and ranks, and a 14-row manuscript-pathway audit with explicit pass flags. The PDF and PNG plot the passing displayed pathways. Mapping tables, unmapped genes, per-sample cell counts and package versions accompany the results.
