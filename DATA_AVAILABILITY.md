# Data availability / 数据可用性

## English

Bulk RNA-seq data from human peripheral CD4⁺ and CD8⁺ T cells are available under GEO accession **GSE316624**. The record lists 12 libraries (three per cell type and condition) and provides the expression table used for the count-based reanalysis. GEO accession **GSE316623** lists two mouse tumor single-cell libraries, control C1 and antibody-treated T2. The archived single-cell analyses include six samples (C1, C2, C3, T1, T2 and T3). Anyone repeating a six-sample analysis therefore needs four additional sample inputs beyond those listed in GSE316623. [Bulk RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) · [Single-cell RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316623)

The available plot-level source files are held in a private archive. During peer review, access to these files can be requested from the corresponding author. The public GitHub repository provides code and documentation. The panel inventory identifies workflows that also require archived annotations, fitted objects or input files beyond the GEO deposit. [Private archive for authorized users](https://github.com/chymlltrn/SLC7A11_JICHANG_SourceData) · [Code and panel inventory](README.md)

## 中文

人外周血 CD4⁺ 和 CD8⁺ T 细胞的 bulk RNA-seq 数据见 GEO **GSE316624**。该条目列出 12 个文库，每种细胞的对照组和抗体组各 3 个，并提供本次计数重分析所用的表达表。小鼠肿瘤单细胞数据的 GEO 条目 **GSE316623** 列出对照 C1 和抗体处理 T2 两个文库。归档单细胞分析涉及 C1、C2、C3、T1、T2、T3 六个样本。复跑六样本分析还需要该条目以外的四份样本输入。[bulk RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) · [单细胞 RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316623)

现存的图级 Source data 保存在私有资料库，审稿期间可向通讯作者申请访问。公开 GitHub 仓库提供代码和说明。各子图页面说明哪些流程还需要归档注释、分析对象或 GEO 以外的输入。[获得授权后访问源数据](https://github.com/chymlltrn/SLC7A11_JICHANG_SourceData) · [代码及子图清单](README.md)

## Verify the two deposited single-cell matrices / 核验两份公开单细胞矩阵

For C1 all 13,910 barcodes and 31,632 deposited genes matched the archived 10x matrix. For T2 the corresponding counts were 12,153 barcodes and 31,294 genes. Across the two samples all 820,317,102 shared entries agreed. The 10x files have 55,357 feature rows per library. The deposited tables omit zero-only features and preserve the complete UMI totals. The archived Matrix Market headers identify Cell Ranger 9.0.1; GEO describes 7.2.0. The matrix comparison does not establish the historical FASTQ processing command.

C1 和 T2 的公开表包含相应服务器矩阵的全部细胞条形码。两样本共核对 820,317,102 个对应的基因×细胞计数，差异为零。每份服务器矩阵有 55,357 行，公开表省略了部分全零行，UMI 总数一致。服务器矩阵文件头记录 Cell Ranger 9.0.1，GEO 样本说明写 7.2.0，此处仅能核实入库表达计数。

Run once per library with Python 3, NumPy and SciPy. Keep the GEO download and the corresponding 10x directory outside this code repository. / 使用 Python 3、NumPy 和 SciPy，在仓库根目录为每个样本单独运行。

```sh
python3 scripts/compare_geo_10x.py /path/to/GSM9457107_C1.expression.txt.gz /path/to/originaldata/C1
python3 scripts/compare_geo_10x.py /path/to/GSM9457108_T2.expression.txt.gz /path/to/originaldata/T2
```

The controlled GitHub archive contains panel inputs including the Figure 4A and 4J cell-level plotting tables. The full six-library count matrices, annotated Seurat objects and six velocity loom files are additional laboratory inputs. Reviewers who need to repeat those upstream runs should request them separately from the corresponding author. / 私有 GitHub 作图资料库含 4A、4J 等作图表。六套单细胞计数、完整 Seurat 对象和六份 velocity loom 属于另存的上游材料；审稿时复跑上游需向通讯作者单独申请。

## Single-cell read processing / 单细胞读段处理

Raw reads for C1 and T2 are listed under SRR36851688 and SRR36851687. Their GEO records describe a mouse reference augmented with a CT26 luciferase sequence. The archived matrices carry a different Cell Ranger version in the header. All six splicing-count loom files record velocyto.py 0.17.17 and Default counting logic. The six matrices and their corresponding loom files contain the same 55,357 gene IDs per library and the same 72,231 sample-qualified barcodes in total. The custom reference files, original alignments and commands for generating the matrices and loom files were not recovered. The verified single-cell computation starts from the archived matrices or loom files. [C1 raw run](https://www.ncbi.nlm.nih.gov/sra/SRR36851688) · [T2 raw run](https://www.ncbi.nlm.nih.gov/sra/SRR36851687) · [GEO processing description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9457107)

C1、T2 的原始读段分别登记为 SRR36851688、SRR36851687。GEO 说明使用加入 CT26 荧光素酶序列的小鼠参考基因组，服务器矩阵文件头记录了不同版本的 Cell Ranger。六份 loom 都记录 velocyto.py 0.17.17 和 Default 计数规则。六对矩阵与 loom 的基因和细胞条形码均对应，每库 55,357 个基因，共 72,231 个带样本标识的条形码。原定制参考、比对文件及生成计数矩阵和 loom 的实际命令未能找回。已核验的单细胞流程从归档计数矩阵或 loom 开始。

## Bulk raw reads / bulk 原始读段

The 12 human libraries in GSE316624 are available as paired-end reads under BioProject PRJNA1403489. The public code retrieves their sample identifiers, run accessions and file checksums. The separate reviewer archive holds the plot-level results of the deposited-count and independent FASTQ analyses under their respective input descriptions. [ENA run records](https://www.ebi.ac.uk/ena/browser/view/PRJNA1403489) · [Raw-read workflow](upstream/bulk_alignment/README.md)

GSE316624 的 12 个人 T 细胞文库在 PRJNA1403489 中提供双端读段。公开代码获取样本、run 编号及文件校验值。审稿资料库分别保存由 GEO 存档计数和 FASTQ 独立计数得到的图级结果，并注明每份文件的来源。[ENA 测序记录](https://www.ebi.ac.uk/ena/browser/view/PRJNA1403489) · [原始读段分析入口](upstream/bulk_alignment/README.md)
