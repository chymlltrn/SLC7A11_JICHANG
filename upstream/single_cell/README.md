# Single-cell analysis / 单细胞分析

## Inputs and commands / 输入与运行

Run R 4.5.1 with Seurat 5.5.1, SeuratObject 5.3.0, ggplot2 4.0.3, and Matrix. The whole-cell reclustering additionally uses harmony 2.0.5. The differential-expression run used presto 1.0.0. The scripts record R package versions in their output directories. Keep `marker_sets.R` next to the other scripts. Use a fresh output directory for each command.

复核使用上述 R 和软件包版本。将 `marker_sets.R` 与其他脚本放在同一目录，每条命令使用一个新的输出目录。下例中 `DATA` 为本地研究归档的根目录，`OUT` 为新结果的父目录。所需归档对象与六文库输入并未作为本公开代码的一部分发布。

```sh
cd upstream/single_cell
DATA=/path/to/study_archive
OUT=/path/to/new_results
ALL="$DATA/originaldata/annotated_scRNAsub_harmony.rds"
MAC="$DATA/1A4_scRNA/Macrophages_final_annotated.rds"
T="$DATA/1A4_scRNA/T_cells_final_annotated.rds"
Rscript reprocess_10x.R "$DATA/originaldata" "$ALL" "$OUT/all_cells"
Rscript figures_from_annotated_objects.R "$ALL" "$MAC" "$T" "$OUT/panels"
Rscript finish_all_cell_figures.R "$OUT/all_cells/new_embedding.csv" "$OUT/panels/Figure_4A.csv" "$OUT/annotated_cells"
Rscript "../../Figure_4C_各细胞类型差异基因数量/Code/figure4c_from_expression.R" "$ALL" "$OUT/figure4c" all_six
Rscript "../../Figure_4C_各细胞类型差异基因数量/Code/figure4c_from_expression.R" "$DATA/originaldata" "$OUT/figure4c_from_10x" all_six "$OUT/panels/Figure_4A.csv"
Rscript "../../Figure_4C_各细胞类型差异基因数量/Code/figure4c_from_expression.R" "$ALL" "$OUT/figure4c_C1_T2" C1_T2
Rscript reprocess_lineages.R "$ALL" "$MAC" "$T" "$OUT/lineages"
```

`originaldata` must contain a directory for each of C1, C2, C3, T1, T2 and T3. Each directory holds `matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz`. The GEO series GSE316623 lists C1 and T2. The six-library analyses also require C2, C3, T1 and T3. Neither the full six-library count collection nor the archived Seurat objects are included in this code directory.

六个文库分别使用独立的 10X 三件套。GSE316623 列出 C1 和 T2；完整六文库复算还需要 C2、C3、T1、T3。含历史嵌入和注释的 Seurat 对象在研究归档中。

## Starting from the count matrices / 从计数矩阵开始

`reprocess_10x.R` reruns the recovered all-cell workflow. It creates a Seurat RNA assay, retains genes detected in at least three cells, applies the archived QC thresholds (`nFeature_RNA > 200`, `nFeature_RNA < 8000`, `percent.mt < 15`), and verifies the retained counts against the archived object. It log-normalizes, scores cell cycle, selects variable genes, scales, runs PCA and integrates by sample with Harmony (lambda 2). UMAP and clustering use Harmony dimensions 1–25 and clustering resolution 1. The recovered script scaled expression without specifying regression covariates. The preprint describes cell-cycle regression. This implementation follows the recovered script.

脚本从六套矩阵计算质控、标准化、细胞周期得分、可变基因、PCA、Harmony、UMAP 与聚类。细胞周期处理按找回的原脚本执行。预印本描述了回归，原代码实际进行了打分，随后调用 `ScaleData` 时没有指定回归变量。初始 72,231 个条形码中保留 71,027 个细胞，32,136 个基因在每个保留细胞内的计数均与历史对象一致。

The script exports independently estimated clusters and embeddings. It also computes S5A marker statistics from newly normalized expression and the archived cluster assignments. The archived labels provide a distinct reference for evaluating newly estimated clusters. Exact plot-data replay for the historical embeddings uses the archived coordinates in `figures_from_annotated_objects.R`.

脚本分别输出新计算的聚类、坐标，以及沿用历史聚类并以新归一化表达重算的 S5A 标记基因结果。复绘文章保存的 UMAP 坐标时使用归档对象。

## Figure inputs and agreement / 逐图输入与核验

| Panel / 图 | Input, calculation and verification / 输入、计算与核验 |
|---|---|
| 4A | Archived all-cell UMAP and major annotation. All 71,027 cell IDs, coordinates, sample IDs and labels agree with the panel source. 使用全细胞对象的保存坐标和 13 类注释，逐细胞核对一致。 |
| 4C | Normalized RNA in the annotated all-cell object, six libraries. Gene-level tests, counting and heatmap are rerun. All 26 published counts agree. 从六文库归一化表达重新检验，各类上调、下调的 26 个计数全部一致。 |
| 4J | Archived final macrophage UMAP. All 6,127 IDs, coordinates, sample IDs and eight subtype labels agree. 从巨噬细胞终版对象导出，逐细胞一致。 |
| 5A | Archived final T-cell UMAP. All 2,946 IDs, coordinates, sample IDs and nine subtype labels agree. 从 T 细胞终版对象导出，逐细胞一致。 |
| 5B | Counts and percentages are calculated within individual samples using final T-cell subtype assignments. C1 has 183 T cells and T2 has 826. All 18 manuscript entries agree. 按 C1、T2 各自的 T 细胞总数计算比例，18 项均吻合。 |
| S5A | Seurat DotPlot computes mean expression, fraction expressing and scaled mean for 39 genes across 28 archived clusters. All 1,092 combinations agree. 39 个基因 × 28 簇，三项图层统计量均一致。 |
| S5B | Counts and percentages are calculated within individual samples using the all-cell annotation. C1 has 13,805 and T2 has 11,941 cells. All 26 counts agree. The panel displays 24 percentages (12 classes), with Epithelial included in both denominators. 两个单样本的 26 个计数一致。稿图展示 12 类细胞及其 24 个百分比，Epithelial 计入各自分母。 |

The composition files also include the other four libraries as supplementary output. The figure plots use the individual samples C1 and T2. Group-pooled summaries would have different denominators. Replay checks compare numerical source values. Plot styling is reconstructed.

比例表另外导出了其余四个文库的结果。稿图的分母分别来自 C1、T2 各自的细胞，不能用合并三个文库后的分母替换。核验对照的是绘图数值。字体、配色和版式为重新绘制。

### Figure 4C multiple testing / 图 4C 多重检验

Within each major cell type, `FindMarkers` compares cells from T1/T2/T3 with cells from C1/C2/C3 using the Wilcoxon rank-sum test, `min.pct = 0.25` and `logfc.threshold = 0.25`. Adjust the raw p-values with Bonferroni across all genes retained for testing in **that cell type** (335–2,771 genes), retain adjusted p < 0.05, and count the signs of `avg_log2FC`. This reconstruction matches 26/26 aggregate counts. Seurat's default adjustment across the 32,136 genes in the RNA assay matches 5/26 counts. Limiting the cells to C1 and T2 matches 1/26 with either adjustment. The published method specifies Bonferroni. Its denominator was identified by comparing the alternative implementations against the archived table. The historical full gene lists and original differential-expression script were unavailable for an independent comparison of gene identities.

各大类中比较治疗组与对照组，进行细胞水平 Wilcoxon 检验。以该细胞类型通过表达比例和效应量预筛选、实际进入检验的基因数作为 Bonferroni 校正分母，按校正后 p < 0.05 及 fold change 正负计数，得到了原表全部 26 项。Seurat 默认对整个 RNA assay 的 32,136 个基因校正，只吻合 5 项。仅选 C1 与 T2 时，两种校正均只吻合 1 项。校正分母由复核时对照归档表识别；历史逐基因清单和当年的差异分析脚本仍待找回，因此逐基因身份未能与历史结果独立核对。

### Lineage-specific upstream analysis / 谱系上游分析

`reprocess_lineages.R` retrieves the historical retained-cell IDs from the two final objects and independently rebuilds the RNA assay from all-cell counts. It verifies every retained count, then recomputes normalization, variable genes, scaling, PCA, UMAP, SNN and Louvain clustering using parameters recorded in the final objects. Macrophages use 20 PCs and resolution 0.4. T cells use 25 PCs and resolution 0.6. The fresh UMAPs use the archived biological subtype names for the same cells. It exports cluster overlap and embedding differences against the final saved objects.

脚本从全细胞对象的 RNA 计数，按两个终版对象保留的细胞清单重新建立谱系对象并逐项核对计数。巨噬细胞从 8,368 个大类注释细胞中保留 6,127 个，T 细胞从 3,832 个中保留 2,946 个。历史细胞清单和生物学亚型注释作为输入。对最终细胞清单的历史筛选决策不能由本脚本单独还原。UMAP 和聚类使用归档对象记录的谱系特异参数独立重算。

## Independent rerun results / 独立复算结果

The six raw matrices contain 72,231 barcodes. After QC, all RNA counts for 32,136 genes in 71,027 retained cells match the archive. With the archived cell partition, newly normalized counts reproduce all three S5A statistics for every one of the 1,092 gene–cluster combinations. With clustering estimated anew, the current runtime yields 29 clusters compared with 28 archived clusters (adjusted Rand index 0.763185). The independently computed all-cell embedding and partition are provided as reanalysis outputs. The archived-object entry point preserves the manuscript coordinates.

从六套矩阵按相同 QC 得到历史细胞清单并逐项验证 RNA 计数。采用历史分簇时，S5A 的三个统计量精确一致。当前软件重新聚类得到 29 簇，归档为 28 簇，调整兰德指数为 0.763185。

Both lineage reruns recover exactly the archived cluster membership up to cluster numbering (adjusted Rand index 1 for each) and the same 2,000 variable genes. The macrophage run yields eight clusters; the T-cell run yields ten computational clusters with nine biological labels, including two clusters annotated CD8_Tex. The newly estimated UMAP coordinates differ from the archived coordinates. The per-panel redraw scripts use the saved coordinates for the manuscript embedding.

两个谱系的重算与原簇成员归属完全一致，可变基因均为相同的 2,000 个。T 细胞的十个计算簇对应九种生物学亚型，其中两个簇原注释均为 CD8_Tex。精确复绘稿图的 UMAP 使用各图目录内的保存坐标重绘入口。

The alternative 4C count-matrix command reads and quality-filters the six 10X libraries, imports only cell IDs, sample IDs and historical major cell types from the annotation table, and renormalizes counts before testing. The annotation table is produced by the archived-object replay. Neither the UMAP columns in that table nor the historical DEG counts are used in this route.

4C 也可从六份 10X 计数矩阵直接质控，再按历史细胞大类标签重新做标准化、差异检验和绘图。传入的注释表仅用于条形码、样本和细胞类型，UMAP 坐标、原 DEG 计数均不参与此次计算。

The `finish_all_cell_figures.R` step reapplies the recovered cluster-to-class mapping to the archived 28-cluster IDs, joins classes to the freshly processed cells by barcode, and calculates S5B composition. It also plots the new and saved UMAPs using these recovered classes. All 78 cell-type-by-sample counts match. The lineage script propagates historical names to fresh clusters only when cluster membership agrees exactly up to a permutation; when that check passes, it calculates 5B from the fresh T-cell clustering.

`finish_all_cell_figures.R` 复用原始 28 簇到 13 类细胞的注释规则，按条形码连接新计算的细胞，分别画出新旧嵌入并重算 S5B，各文库合计 78 项计数全部一致。谱系复算脚本仅在新旧计算簇成员完全相同后将原亚型名称映射到新簇，再用新的 T 细胞分簇重算 5B。

The count-matrix and normalized-object routes produced the same 19,827 tested gene-by-cell-type rows (including gene IDs, effect sizes, expression fractions and p-values) and all 26 Figure 4C counts. Independently reclustered T cells reproduced all 54 subtype-by-sample counts for 5B, including the 18 entries shown for C1 and T2.

原始计数矩阵入口与归一化对象入口均生成相同的 19,827 行基因－细胞类型检验结果，包括基因标识、效应量、表达比例、p 值，26 个图中计数全部一致。独立重聚类的 T 细胞结果也复现了 5B 全六文库的 54 项计数，其中 C1 与 T2 对应稿图 18 项。

The original single-cell read-processing commands and custom reference were unavailable. Inputs for these analyses start at the six count matrices or six loom files. / 单细胞读段原始处理命令及定制参考未找回，复跑从六份计数矩阵或六份 loom 开始。[Raw runs and input records / 原始读段与输入记录](../../DATA_AVAILABILITY.md)
