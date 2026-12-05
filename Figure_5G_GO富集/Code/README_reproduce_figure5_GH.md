# Figure 5G–H · Bulk RNA-seq reanalysis / Bulk RNA-seq 重分析

The analysis starts from the deposited transcript-level integer counts for 12 human peripheral T-cell samples. Each cell type (CD4⁺, CD8⁺) has three controls and three antibody-treated libraries. The gene-level differential expression and enrichment results below come from a new run of the repository analysis. The final historical enrichment tables and original plotting scripts for the two manuscript panels have not been recovered. [GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624)

分析从 12 个人外周血 T 细胞样本的已存档转录本整数计数开始。CD4⁺ 和 CD8⁺ 各含 3 个对照及 3 个抗体处理文库。下述差异表达和富集结果来自对仓库分析的重新运行。尚未找回两张稿图使用的最终富集表及原始制图脚本。[GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624)

## Run / 运行

From the repository root, use Python 3.8+ and R with the Bioconductor package DESeq2. The graphics devices are Quartz for native macOS R and Cairo on other systems. The fetch command verifies SHA-256 for both files and optionally writes a sample-to-run table with paired FASTQ links and ENA-provided checksums. It reuses matching files. The optional ENA table can be omitted by removing the final flag and path.

在仓库根目录使用 Python 3.8+ 和安装了 Bioconductor 包 DESeq2 的 R 运行。macOS 原生 R 使用 Quartz，其他系统使用 Cairo。下载程序核对两个输入文件的 SHA-256，复用校验一致的文件。可选的 ENA 对照表记录样本、测序运行编号、双端 FASTQ 地址及 ENA 校验值。去掉最后的参数和路径即可省略该表。

```bash
python3 "Figure_5G_GO富集/Code/fetch_GSE316624.py" --run-manifest "validation_outputs/bulk/GEO_ENA_runs.tsv"
Rscript --vanilla "Figure_5G_GO富集/Code/reproduce_figure5_GH.R" "validation_outputs/bulk"
```

The output directory contains the sample assignments, all gene-level DESeq2 results, GO and KEGG tables, plotted rows, PDF and PNG panels, and the R session information. GEO labels one sample `T3-1` and the count table labels it `T3_1`. The sample reader checks the mapping and design balance. The original GEO filename includes `fpkm`. The analysis reads its twelve `count.*` columns.

输出目录中包含样本分组、基因层面 DESeq2 全量结果、GO 和 KEGG 富集表、绘图行、PDF/PNG 图和 R 环境信息。GEO 中的 `T3-1` 与表达表列名 `T3_1` 对应。程序核对样本映射及分组数。GEO 文件名含 `fpkm`，分析读取其中 12 个 `count.*` 列。

## Analysis and manuscript agreement / 分析及与稿图的一致性

The script sums transcript counts by deposited gene ID, removes all-zero genes per cell type and runs DESeq2 separately in CD4 and CD8 using an unpaired treatment-only design, local dispersion fit and antibody-versus-control contrast. It selects genes with adjusted P < 0.05 and |log₂ fold change| > 1. For each cell type and annotation source, the enrichment background consists of expressed genes bearing that annotation. The one-sided hypergeometric test uses the unique gene–term pairs in the deposited annotation. The repository script applies Benjamini–Hochberg adjustment within terms having at least one selected gene. It plots ten GO terms per lineage and twenty CD4 KEGG pathways, ranked by adjusted P, raw P and term ID. The manuscript discusses CD4 cells for KEGG. The Figure 5H legend does not specify a lineage.

脚本按存档的基因 ID 汇总转录本整数计数，按细胞类型去掉全零基因，分别以 CD4 和 CD8 的处理组对照组进行 DESeq2 检验。设计仅含处理项，未加入配对变量，离散度使用 local 拟合。差异基因阈值为校正 P < 0.05 且 |log₂ 倍数变化| > 1。各细胞类型的富集背景为有表达且带相应数据库注释的基因。代码将存档注释中的基因和术语去重，并执行单侧超几何检验。在至少与一个差异基因重叠的术语中实施 Benjamini–Hochberg 校正。依次按校正 P、原始 P 和术语 ID 排序，每组显示 10 个 GO 术语，CD4 显示 20 条 KEGG 通路。论文正文围绕 CD4 解释 KEGG 结果，图 5H 图注未注明细胞类型。

| Check / 核对项目 | Verified result / 实测结果 |
| --- | --- |
| Gene counts / 基因计数 | 156,420 transcripts → 37,215 gene IDs / 156,420 个转录本汇总为 37,215 个基因 ID |
| DESeq2, R 4.6.0, DESeq2 1.52.0 | 476 CD4 and 155 CD8 differentially expressed genes / CD4 有 476 个，CD8 有 155 个差异基因 |
| Figure 5G | 5/10 CD4 and 5/10 CD8 term–lineage pairs in the original panel occur in the regenerated plot / 稿图的 CD4 和 CD8 各有 5/10 个“术语－细胞群”组合进入重算图 |
| Figure 5H | 17/20 pathway names overlap, with the same first three. Their recalculated −log₁₀(q) values are 8.058, 5.535 and 3.981. The manuscript bars measure approximately 8.2, 5.2 and 3.5 / 前 20 条通路中有 17 条重合，前三条顺序一致。其重算值分别为 8.058、5.535 和 3.981，稿图柱长读数约为 8.2、5.2 和 3.5 |

The regenerated plots are independent reconstructions. The original ranking, q-values and precise set of displayed terms differ. The missing original DE and enrichment inputs, term-selection record and analysis configuration prevent an exact reproduction claim.

当前图为独立重建。原稿部分术语、排列与 q 值和重算结果存在差异。缺失原稿差异及富集输入表、术语选择记录与分析配置，暂不能确认两图精确复现。

## Raw-read provenance / 原始测序数据来源

All 12 GEO samples link to 12 matching paired-end sequencing runs in BioProject PRJNA1403489, with two ENA FASTQ links per run. The sample-to-run audit joins GEO to ENA by experiment accession and independently checks the BioSample and sample title. The archive lists GRCh38.p14/GENCODE release 45, FastQC 0.12.1, fastp 0.22.0, HISAT2 2.2.1 and featureCounts 2.0.6. The preprint instead describes Trimmomatic for trimming and StringTie for expression quantification. The historical trimming and counting commands, alignment/count logs and transcript-count construction were not recovered, so this workflow begins from the deposited integer count table. [GEO processing record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9457109) · [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJNA1403489) · [Preprint methods](https://assets-eu.researchsquare.com/files/rs-8946667/v1/8baac5d7-ea93-432f-ba27-adbad81e3f0e.pdf)

12 个 GEO 样本对应 BioProject PRJNA1403489 的 12 个双端测序运行，ENA 为每个运行提供两份 FASTQ 的地址。对照程序通过实验登录号关联 GEO 与 ENA，并核对 BioSample 及样本名。GEO 记录参考基因组为 GRCh38.p14/GENCODE release 45，软件为 FastQC 0.12.1、fastp 0.22.0、HISAT2 2.2.1 和 featureCounts 2.0.6。预印本方法写为使用 Trimmomatic 修剪、StringTie 定量。尚未找回当时的修剪及计数命令、比对和计数日志，以及转录本计数表生成记录，此入口从 GEO 存档的整数计数开始。[GEO 方法记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9457109) · [ENA 项目](https://www.ebi.ac.uk/ena/browser/view/PRJNA1403489) · [预印本方法](https://assets-eu.researchsquare.com/files/rs-8946667/v1/8baac5d7-ea93-432f-ba27-adbad81e3f0e.pdf)

Comparison with the release 45 primary-assembly GTF matched 155,630 of 156,420 deposited transcript–gene pairs after removing accession version numbers. Another 103 transcript IDs mapped to different genes, and 687 deposited transcript IDs were absent. This comparison tests identifier compatibility. It cannot determine the annotation or quantification command actually used. Obtain the GTF from GENCODE and use the optional audit below. The audited compressed GTF SHA-256 was `ce683e6c7f2ddbc049560fdad41520704e06247cf0f88d9a8b9c363e26540669`. [GENCODE release 45 primary-assembly GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/gencode.v45.primary_assembly.annotation.gtf.gz)

对 GENCODE release 45 primary-assembly GTF 去除登录号版本后进行交叉核验，156,420 对存档转录本–基因 ID 中有 155,630 对一致。另有 103 个转录本对应其他基因，687 个转录本在此 GTF 中未找到。此检查可判断标识符兼容性，无法据此推断历史比对或定量命令。下载 GTF 后可运行下方核验命令。[GENCODE release 45 primary-assembly GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/gencode.v45.primary_assembly.annotation.gtf.gz)

```bash
python3 "Figure_5G_GO富集/Code/audit_reference.py" /path/to/gencode.v45.primary_assembly.annotation.gtf.gz
```

## Independent FASTQ entry point / FASTQ 独立入口

此页的历史方法边界适用于从 GEO 存档计数追溯当年命令。另提供以真实原始读段为起点的独立计算，记录重新计数对差异基因和入图条目的影响。

The independent FASTQ workflow starts with the paired sequencing reads and reports how read counting changes the DEGs and displayed enrichment terms. [Read processing and counting](../../upstream/bulk_alignment/README.md) · [Statistical comparison and plots](../../upstream/bulk_alignment/README_gene_counts.md)
