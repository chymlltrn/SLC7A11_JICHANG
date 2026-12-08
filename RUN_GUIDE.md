# Analysis and plotting guide / 分析与作图指南

Each panel’s `Code/` folder contains its scripts. The table below lists inputs for analysis and plotting. The panel comparison gives the numerical differences from the manuscript. [Panel verification](CODE_AVAILABILITY.md) · [Input access](DATA_AVAILABILITY.md)

每个子图的代码位于对应的 `Code/` 目录。下表列出分析和作图所需的输入，各图与稿图的数值差异见逐图核验表。[逐图核验表](CODE_AVAILABILITY.md) · [输入材料及权限](DATA_AVAILABILITY.md)

## Upstream analysis entry points / 上游入口

| Workflow / 流程 | Required inputs and guide / 所需输入及指南 |
|---|---|
| Single-cell expression and lineage analysis / 单细胞表达与谱系分析 | Six 10x matrices, archived annotations and retained lineage cell IDs. GSE316623 supplies C1 and T2. The four additional matrices and archived objects are laboratory inputs. / 六套 10x 矩阵、历史注释及终版谱系细胞名单。GSE316623 提供 C1、T2，其余四库和归档对象由课题组保存。[Single-cell guide / 单细胞指南](upstream/single_cell/README.md) |
| CellChat (4D/G/H/I) | Six-library expression and archived cell identities. Re-estimate condition-specific networks from counts or re-aggregate archived communication probabilities. / 从六库表达与归档注释重推分组网络，也可从归档通讯概率重新汇总。[CellChat guide / 通讯分析](upstream/cellchat/README.md) |
| Macrophage scores (4E) / 巨噬细胞评分 | Six-library RNA counts, final macrophage IDs and versioned gene sets. In the primary MSigDB analysis, score the whole object and restrict to the retained cells before testing. The code also tests GSE5099 orthologues and alternative cell backgrounds. / 主方案从六库计数和归档细胞名单计算全细胞背景的 MSigDB 评分，随后提取终版巨噬细胞检验。另可检验 GSE5099 同源基因集与不同评分背景。[4E README](Figure_4E_巨噬细胞M1_M2评分/README.md) · [4E Code](Figure_4E_巨噬细胞M1_M2评分/Code/) |
| Velocity (4K, 5I) | Six loom files and archived lineage embeddings. Run historical and strictly within-library barcode matching separately. / 需六库 loom 和归档谱系嵌入，分别运行历史条码规则和同库严格匹配。[Velocity guide / 速度分析](upstream/velocity/README.md) |
| Human bulk RNA-seq (5G/H) / 人 bulk RNA-seq | All 12 libraries are registered under GSE316624. Start with deposited transcript counts or generate fragment counts from paired FASTQ. Both routes use DESeq2 followed by GO/KEGG analysis. / 12 库均登记于 GSE316624。可从入库转录本整数计数出发，也可从双端 FASTQ 生成片段计数，再进行 DESeq2 及 GO/KEGG 分析。[GEO route / GEO 计数](Figure_5G_GO富集/Code/bulk_enrichment.md) · [FASTQ QC](upstream/bulk_fastqc/README.md) · [Alignment and counts / 比对与计数](upstream/bulk_alignment/README.md) · [Fragment counts to figures / 从片段计数到图](upstream/bulk_alignment/README_gene_counts.md) |

The six-library run retained 71,027 of 72,231 cell barcodes, with 32,136 genes. Counts matched the archived all-cell object. The archived script calculated cell-cycle scores and scaled expression without regression covariates. The preprint describes regression. Independent clustering gave 27 clusters (28 archived, adjusted Rand index 0.719). An earlier run reported 29 clusters and 0.763. Use the archived embedding for the submitted UMAP positions and the archived cluster assignments for S5A statistics on the original 28 clusters.

六库输入有 72,231 个条码，质控后保留 71,027 个细胞和 32,136 个基因，计数与归档对象一致。归档脚本计算了细胞周期分数，随后缩放表达时未指定回归变量；预印本方法提到回归。本次独立聚类得到 27 簇，归档 28 簇，调整兰德指数为 0.719。此前一次复跑为 29 簇，调整兰德指数为 0.763。绘制稿图点位需使用归档嵌入，计算 S5A 原 28 簇的统计量需使用归档分簇。

## Launcher for archived plot inputs / 使用归档作图表

From the repository root, run the launcher with Python 3. Its `all` set covers 13 panels through 15 commands. Use the individual panel guides for the independent analyses of 4B, 4E, 4F, 5G and 5H. The available plot tables are held separately. Supply the input root with `--data-root` or `SLC7A11_SOURCE_DATA_ROOT`, retaining the `<panel-directory>/Source_data/` layout.

在仓库根目录用 Python 3 运行启动器。`all` 通过 15 条命令绘制有归档输入的 13 个子图。4B、4E、4F、5G、5H 的独立分析入口见各子图 README。现存作图表另存于私有档案。通过 `--data-root` 或 `SLC7A11_SOURCE_DATA_ROOT` 指定输入根目录，并保留 `<子图目录>/Source_data/` 层级。

```bash
python3 scripts/plot_figures.py --set all --dry-run
python3 scripts/plot_figures.py --panel Figure_4H --data-root "/path/to/source-data"
python3 scripts/plot_figures.py --set core --data-root "/path/to/source-data"
python3 scripts/plot_figures.py --set cellchat --data-root "/path/to/source-data"
```

Use `--panel` repeatedly to select individual panels. R plots use R and ggplot2, and the CellChat panels use CellChat 2.1.2. Velocity vector rendering uses the Python standard library. `--rscript` selects Rscript and `--out` sets the output directory. The default `validation_outputs/` contains plots, logs and `run_status.json`.

重复指定 `--panel` 可选择多个子图。R 绘图需 R 和 ggplot2，CellChat 图另需 CellChat 2.1.2，速度矢量图使用 Python 标准库。用 `--rscript` 指定 Rscript，`--out` 选择输出目录。默认写入 `validation_outputs/`，其中含图、日志和 `run_status.json`。

## Run from public bulk counts / 从公开 bulk 计数运行

From the repository root, download the GSE316624 input files, then run DESeq2 and generate Figures 5G and 5H. Although the GEO filename includes `fpkm`, the script reads its 12 `count.*` integer columns. The output folder contains differential-expression and enrichment tables, plotted rows, PDF/PNG panels and R session information. The independent FASTQ route and its requirements are linked in the table above.

在仓库根目录下载 GSE316624 文件，运行 DESeq2 并绘制 5G、5H。GEO 文件名含 `fpkm`，程序读取其中 12 列 `count.*` 整数计数。输出包括差异与富集表、实际作图行、PDF/PNG 图和 R 环境信息。独立 FASTQ 路线及所需输入见上表。

```bash
python3 "Figure_5G_GO富集/Code/fetch_GSE316624.py" --run-manifest "validation_outputs/bulk/GEO_ENA_runs.tsv"
Rscript --vanilla "Figure_5G_GO富集/Code/analyze_figure5_GH.R" "validation_outputs/bulk"
```
