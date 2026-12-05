# GO/KEGG multiple-testing sensitivity | GO/KEGG 多重检验敏感性

This optional check keeps the cell type, DESeq2 gene set, GO/KEGG annotations, tested-gene background and one-sided hypergeometric p-values fixed. The figure reconstruction applies Benjamini–Hochberg (BH) correction among terms with at least one selected gene. This check also calculates BH across every annotated term with at least one gene in the same tested background. When a term has zero hits, its upper-tail probability is P(X ≥ 0) = 1. Adding these terms to the correction changes the number of hypotheses. Terms with no genes in the background are excluded from both analyses. The check verifies all reported hit IDs at the term level, set sizes, overlap counts, raw p-values and the original hit-only BH values before writing the comparison.

本项选跑分析固定细胞类型、DESeq2 差异基因、GO/KEGG 注释、受检基因背景和单侧超几何检验。逐图重建在至少命中一个差异基因的条目中进行 BH 校正；补充计算把同一背景中至少包含一个基因的所有条目纳入。零命中条目的右尾检验 P(X ≥ 0) = 1，纳入这些条目会改变校正的假设总数。背景中没有成员的条目排除。脚本核对每个命中条目的 ID、背景与选中基因数、条目大小、命中数、原始 P 值以及原有 BH 值，再输出比较表。

## Run from the repository root | 在仓库根目录运行

Use the same downloaded GEO annotation for both count analyses. Set `RESULTS` to one completed results folder containing `DESeq2_CD4.tsv`, `DESeq2_CD8.tsv`, `GO_CD4.tsv`, `GO_CD8.tsv` and `KEGG_CD4.tsv`. These can be produced by the GEO-count workflow or the independent FASTQ-to-gene-count workflow. Choose a new TSV path for each run. The script uses base R and the repository's annotation reader.

两类计数分析使用同一份 GEO 注释。将 `RESULTS` 设为上述五个 TSV 所在的单次分析目录，可选择 GEO 计数重建或从 FASTQ 独立重算得到的结果。每次指定新的 TSV 输出路径。依赖为基础 R 和仓库自带的注释读取函数。

```sh
PANEL=Figure_5G_GO富集
RESULTS=/path/to/completed_results
Rscript --vanilla upstream/bulk_alignment/check_enrichment_families.R \
  "$PANEL/Code/reproduce_figure5_GH.R" "$PANEL/data/GSE316624_transcripts_fpkm.txt.gz" \
  "$RESULTS" /path/to/new_enrichment_family_summary.tsv
```

## Deposited GEO counts | GEO 归档计数核对结果

| Analysis / 项目 | Terms with hits / 命中条目 | All eligible terms / 非空条目 | BH < 0.05 among hit terms / 命中集 | BH < 0.05 across all eligible / 全集 |
|---|---:|---:|---:|---:|
| GO CD4 | 2,483 | 18,293 | 57 | 30 |
| GO CD8 | 785 | 18,248 | 0 | 0 |
| KEGG CD4 | 204 | 347 | 8 | 7 |

The smallest adjusted p-value for GO CD8 changes from 0.0843 to 1. The primary plotted output continues to use the declared hit-term family. The comparison table for the FASTQ recount must be generated from that recount's own differential and enrichment tables because its tested genes and hits can differ.

CD8 GO 的最小校正 P 值由 0.0843 变为 1。主图仍沿用原重建声明的命中条目校正范围。独立 FASTQ 计数可能改变受检基因与命中情况，应使用该次计算自己的差异及富集表生成对应的比较结果。

## Independent FASTQ counts / 独立 FASTQ 计数

| Analysis / 分析 | Terms with hits / 命中词条 | All eligible / 全部非空词条 | Significant, hit-only BH / 命中词条校正显著数 | Significant, all-term BH / 全部非空词条校正显著数 |
|---|---:|---:|---:|---:|
| GO_CD4 | 2134 | 18174 | 68 | 28 |
| GO_CD8 | 458 | 18138 | 3 | 0 |
| KEGG_CD4 | 188 | 347 | 12 | 7 |

For the CD8 GO analysis, the smallest adjusted P value changed from 0.00159 to 0.0631 under correction across all eligible terms. / 独立计数的 CD8 GO 在上述两种校正下，最小调整 P 值分别为 0.00159 和 0.0631。
