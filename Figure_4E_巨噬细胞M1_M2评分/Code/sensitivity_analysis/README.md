# Figure 4E — Independent marker sensitivity analysis / 独立标记基因敏感性分析

**Independent sensitivity analysis.** This analysis did not reproduce the three manuscript comparisons. The publicly available preprint methods name Seurat AddModuleScore and the Wilcoxon rank-sum test. They cite Zhang et al. for the marker sets. The original feature vectors, score table, population selection and definition of the ratio were not authenticated. The cited mouse qPCR assays support a traceable sensitivity analysis. [Zhang et al., 2023](https://doi.org/10.3389/fimmu.2023.1213467)

**独立敏感性分析。** 本分析复算的三项比较与原稿有差异。稿件给出了 Seurat AddModuleScore 及 Wilcoxon 秩和检验，并注明基因集参考 Zhang 等的研究。未能证实作者原用的完整基因集、计分表、细胞筛选规则及比值定义。这里采用该文小鼠 qPCR 实验明确列出的转录本作独立核查。[Zhang 等，2023](https://doi.org/10.3389/fimmu.2023.1213467)

```sh
cd Figure_4E_巨噬细胞M1_M2评分/Code/sensitivity_analysis
ARCHIVE=/path/to/study_archive
OUT=/path/to/new_results
Rscript reanalyze_polarization.R "$ARCHIVE/1A4_scRNA/Macrophages_final_annotated.rds" "$OUT/4E_final_sensitivity"
# Second documented cell scope / 第二种有归档依据的细胞范围
Rscript reanalyze_polarization.R "$ARCHIVE/originaldata/annotated_scRNAsub_harmony.rds" "$OUT/4E_parent_sensitivity"
# Optional author-authenticated signature. TSV headers are module and gene.
# 如有作者核实的签名可提供两列 TSV，列名为 module 和 gene。
# Rscript reanalyze_polarization.R "$ARCHIVE/1A4_scRNA/Macrophages_final_annotated.rds" "$OUT/4E_author_signature" /path/to/signature.tsv
```

Supply the final annotated mouse macrophage object or the whole-cell annotated object. For a whole-cell object, every cell with `ALLTYPE == "Macrophage"` is selected before normalization. The script starts from RNA counts, runs library-size normalization (10,000 and log1p) and calculates both module scores in the macrophage subset. The markers are `Il6, Il12b, Nos2, Tnf` for M1 and `Arg1, Mrc1, Il10` for M2. Seurat bins the genes into 24 expression bins and samples 100 expression-matched controls per marker, seed 1. The optional TSV accepts mouse symbols with M1/M2 module labels. Every gene must be present. Providing authenticated features alone would leave the original denominator handling and cell selection to verify.

本脚本接受巨噬细胞终版注释对象，或从全细胞对象中提取所有 `ALLTYPE == "Macrophage"` 的细胞。读取相应的 RNA 计数，按每细胞总量归一化至 10,000 后做 log1p，在巨噬细胞子集内使用 M1 的 `Il6、Il12b、Nos2、Tnf` 及 M2 的 `Arg1、Mrc1、Il10` 计算模块分数。Seurat 将基因按平均表达分成 24 箱，每个标记抽取 100 个对照基因，种子为 1。可选 TSV 使用 M1/M2 模块名和小鼠基因符号，并逐项核查基因存在。即使原始签名获得确认，仍需验证作者的比值处理和细胞筛选。

Two-sided rank-sum tests are computed at cell level and separately for the six sample medians. The cell-level comparison treats cells sharing the same sample as observations and is descriptive. Exact sample-level tests have three samples per group. The arithmetic quotient of the two signed scores is saved separately as a diagnostic. A zero denominator yields a missing value. Near-zero denominators can produce extreme values. No imputation, denominator offset or plot-driven truncation was used.

分别按细胞和各样本中位数进行双侧秩和检验。同一样本的细胞相关，逐细胞层面的检验只作描述。样本层面的精确检验每组各 3 个。脚本另行输出带符号模块分数的直接商，只作诊断。分母为零时记为缺失，近零的分母可产生极端值。未对分母平移或插补，保留结果全范围。

Outputs include per-cell scores, genes used, sample medians, tests, score figures, a separate quotient diagnostic plot and the R session. 输出包括逐细胞分数、基因清单、样本中位数、统计表、分数图、另存的比值诊断图及 R 环境记录。Tested / 已运行环境：R 4.5.1, Seurat 5.5.1, SeuratObject 5.3.0, ggplot2 4.0.3.

Across both documented macrophage populations, the median M2 score decreased after antibody treatment with these markers. The figure shows an increase. This code reproduces the sensitivity analysis reported in the panel guide. The module-score ratio in the historical panel cannot be validated.

在两种有归档依据的巨噬细胞范围内，这组标记得到的 M2 中位数均在抗体处理后降低，稿图所示方向为升高。此脚本可重跑上述敏感性检验，原图所用的模块分数比值仍待核实。
