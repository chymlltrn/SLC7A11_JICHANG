# Figures 5G/H from independently counted fragments / 从独立片段计数重算图 5G/H

Start in the public repository root after producing one featureCounts gene-level file at `<counts_root>/<SRR>/gene_counts.tsv` for each of the 12 libraries. The two GEO files provide sample metadata and the deposited GO/KEGG assignments. Each library’s differential-expression input comes from its independently counted fragments. Use a new output directory for each run. Requires R and Bioconductor DESeq2. The public GEO-count run and the FASTQ gene-count run use the same statistical and plotting functions.

从公开仓库根目录运行。十二个文库各提供一份 `<counts_root>/<SRR>/gene_counts.tsv`，格式为 featureCounts 的六个注释列及一个整数计数列。两个 GEO 文件提供分组和原始归档的 GO/KEGG 注释。独立计算获得的片段数作为差异分析输入。每次指定新的结果目录。依赖 R 和 Bioconductor DESeq2，统计与出图函数与 GEO 整数计数分析共用。

```sh
ROOT="$PWD"
PANEL="$ROOT/Figure_5G_GO富集"
WORK=/path/to/new_bulk_work
COUNTS=/path/to/independent_counts
mkdir -p "$WORK"

python3 "$PANEL/Code/fetch_GSE316624.py" --data-dir "$PANEL/data" --run-manifest "$WORK/GEO_ENA_runs.tsv"
Rscript --vanilla "$PANEL/Code/reproduce_figure5_GH.R" "$WORK/GEO"
Rscript --vanilla "$ROOT/upstream/bulk_alignment/figure5_from_gene_counts.R" \
  "$PANEL/Code/reproduce_figure5_GH.R" "$PANEL/data" "$WORK/GEO_ENA_runs.tsv" "$COUNTS" "$WORK/recount"
Rscript --vanilla "$ROOT/upstream/bulk_alignment/compare_figure5_analyses.R" \
  "$WORK/GEO" "$WORK/recount" "$WORK/comparison"
```

The sample crosswalk uses the GEO accession and verifies the sample title and unique ENA run. Count files must have the same gene catalog. Ensembl gene versions are stripped, with the `_PAR_Y` suffix retained. Within CD4 and CD8 separately, DESeq2 tests all counted genes with a nonzero total across that cell type’s six libraries. The design uses treatment alone. DESeq2 fits local dispersion trends, contrasts antibody against control, and selects genes with adjusted P < 0.05 and absolute log₂ fold change > 1. Counted genes absent from the deposited annotation still enter DE testing. Each enrichment background is the intersection of that cell type’s tested genes and the corresponding GO or KEGG annotation. The shared code applies BH correction to terms with at least one selected gene. It displays the 10 highest-ranked GO terms per cell type and the 20 highest-ranked KEGG pathways for CD4, irrespective of significance.

通过 GEO 编号连接样本表，核对样本名称和每个样本唯一的 ENA 编号。各文库应使用相同基因全集。去除 Ensembl 基因版本，保留 `_PAR_Y` 后缀。CD4、CD8 分别对六个文库中总计数大于零的全部基因进行 DESeq2 检验，以处理为设计变量，采用局部离散度拟合，比较抗体与对照。差异基因需同时满足校正 P < 0.05 和 |log₂ 倍数变化| > 1。独立定量中超出 GEO 注释的基因也参加差异分析。每项富集的背景为该类细胞参与检验、且具有对应 GO 或 KEGG 注释的基因。共享代码对至少命中一个差异基因的条目做 BH 校正，依次展示每类细胞 GO 前十、CD4 KEGG 前二十；展示范围内的条目可能高于显著性阈值。

`counted_libraries.tsv` and `catalog_overlap.tsv` record input sizes and gene universes. The result directory contains all DE and enrichment tables, plotted terms and both figures in PDF and PNG. The comparison directory reports shared tested genes, DE effect sizes, annotated backgrounds, term overlap and rank differences.

结果目录中的 `counted_libraries.tsv` 和 `catalog_overlap.tsv` 给出计数输入规模和基因全集对照，同时输出全部差异及富集表、用于绘图的条目、PDF 和 PNG。比较目录汇总共同受检基因、差异效应、富集背景以及通路名次和重叠。

## Results of the 12-library rerun / 十二个文库的实跑结果

| Measure / 指标 | Deposited transcript counts summed by gene / 归档计数 | Independently aligned and counted fragments / FASTQ 独立片段计数 |
|---|---:|---:|
| Counted gene IDs / 基因全集 | 37,215 | 63,241 |
| Tested genes in CD4 / CD4 实际受检 | 34,432 | 29,038 |
| Tested genes in CD8 / CD8 实际受检 | 33,780 | 28,507 |
| CD4 DEGs / 差异基因 | 476 | 297 |
| CD8 DEGs / 差异基因 | 155 | 51 |
| Figure 5G manuscript GO terms in top 10, CD4 / CD4 稿图 GO 前十条目重叠 | 5/10 | 3/10 |
| Figure 5G manuscript GO terms in top 10, CD8 / CD8 稿图 GO 前十条目重叠 | 5/10 | 2/10 |
| Figure 5H manuscript KEGG pathways in top 20, CD4 / CD4 稿图 KEGG 前二十重叠 | 17/20 | 14/20 |

The two input gene catalogs share 37,194 IDs. All 234 shared CD4 and 39 shared CD8 DEGs retain their direction. GO enrichment backgrounds from the fragment counts contain 16,491 genes for CD4 and 16,405 for CD8, compared with 17,805 and 17,693 for GEO. The CD4 KEGG backgrounds contain 7,061 and 7,334 genes, respectively. Between the two calculations, 5/10 CD4 GO, 4/10 CD8 GO and 15/20 CD4 KEGG displayed terms overlap. In Figure 5H both calculations reproduce the first three manuscript pathways in order. Their −log₁₀(q) values from the fragment counts are 11.730, 6.778 and 4.947. The corresponding GEO-count scores are 8.058, 5.535 and 3.981; the manuscript bars measure approximately 8.2, 5.2 and 3.5. The deposited transcripts and reconstructed exon-level fragment counting yield distinct gene totals and results. The original processing commands and GO/KEGG result tables were unavailable for a historical replay.

两套基因全集共有 37,194 个基因。两次分析共有的 CD4 差异基因 234 个、CD8 差异基因 39 个，方向全部一致。独立片段计数的 GO 背景为 CD4 16,491、CD8 16,405；归档计数相应为 17,805、17,693。CD4 的 KEGG 背景分别为 7,061 和 7,334。两套计数输入所得实际图表之间，CD4 GO 重合 5/10、CD8 GO 重合 4/10、CD4 KEGG 重合 15/20。5H 稿图的前三条通路在两次重算中均保持原顺序。独立片段计数的前三条 −log₁₀(q) 为 11.730、6.778、4.947；归档整数计数为 8.058、5.535、3.981；从稿图柱长约读为 8.2、5.2、3.5。归档转录本计数与重建的外显子级片段计数生成的基因总数和统计结果存在差异。历史处理命令及原始 GO/KEGG 富集结果表仍缺失。

[Using all eligible GO and KEGG terms for BH correction / 对全部候选条目校正的敏感性核验](README_enrichment_families.md)
