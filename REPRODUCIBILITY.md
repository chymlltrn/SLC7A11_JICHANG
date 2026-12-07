# 运行说明 / Run guide

## 数据分析入口 / Analysis entry points

从公开整数计数计算 5G/H、从六样本计数重跑单细胞流程及各子图对照结果，见 [逐图复核](CODE_AVAILABILITY.md)。The panel inventory links the upstream analyses and records what each run reproduced. [Panel results](CODE_AVAILABILITY.md)

## 归档作图输入启动器 / Plot-input launcher

`--set all` 重绘有归档作图输入的 13 个子图，共 15 条命令。4B、4E、4F、5G、5H 的状态及独立运行方式见各自子图页面。The `all` set covers 13 panels with archived plot inputs through 15 commands. For 4B, 4E, 4F, 5G and 5H consult the individual panel pages.

从仓库根目录运行。`--panel` 可指定一个或多个子图。`core` 运行 UMAP、差异基因计数、细胞组成、标记基因和 RNA velocity 图。`cellchat` 运行图 4D、4G、4H 和 4I。`all` 运行这两组。

Run from the repository root. Repeat `--panel` to select multiple panels. The `core` set draws UMAP, differential gene count, cell composition, marker gene, and RNA velocity panels. The `cellchat` set draws Figures 4D, 4G, 4H, and 4I. The `all` set runs both groups.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4H --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set core --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set cellchat --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set all --dry-run
```

启动器需要 Python 3。4G 使用 R 自带图形包。其他 R 绘图入口使用 ggplot2，4D、4H、4I 还需要 CellChat 2.1.2。RNA velocity 矢量图使用 Python 标准库。通过 `--data-root` 或 `SLC7A11_SOURCE_DATA_ROOT` 指定输入根目录，在该目录下保留各面板的 `<子图目录>/Source_data/` 结构。通过 `--rscript` 指定 Rscript 路径，通过 `--out` 指定输出目录。默认输出为 `validation_outputs/`，内含子图文件、运行日志及 `run_status.json`。`--dry-run` 显示命令。

The launcher requires Python 3. Figure 4G uses base R graphics. Other R plot entry points use ggplot2. Figures 4D, 4H and 4I additionally require CellChat 2.1.2. RNA velocity vector rendering uses the Python standard library. Set the input root with `--data-root` or `SLC7A11_SOURCE_DATA_ROOT` and keep the `<panel-directory>/Source_data/` layout. Use `--rscript` to choose the Rscript executable and `--out` to choose an output directory. The default `validation_outputs/` directory contains panel files, run logs, and `run_status.json`. Use `--dry-run` to display commands.

## 图 5G、5H 独立重分析 / Independent reanalysis for Figures 5G and 5H

[实跑命令、术语重合及参考版本 / Tested commands, agreement and references](Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)

将 [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) 的 `GSE316624_series_matrix.txt.gz` 和 `GSE316624_transcripts_fpkm.txt.gz` 放到 `Figure_5G_GO富集/data/`。使用 R 和 Bioconductor 的 DESeq2。原生 macOS R 用 Quartz，其他系统用 Cairo。脚本运行 CD4 和 CD8 的 DESeq2 处理组与对照组比较，绘制图 5G 的 GO 气泡图和图 5H 的 CD4 KEGG 条形图。

Place `GSE316624_series_matrix.txt.gz` and `GSE316624_transcripts_fpkm.txt.gz` from [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) in `Figure_5G_GO富集/data/`. Use R and Bioconductor DESeq2. Native macOS R uses Quartz, and other systems use Cairo. The independent reanalysis runs treatment-versus-control DESeq2 comparisons for CD4 and CD8, then draws the Figure 5G GO dot plot and the Figure 5H CD4 KEGG bar plot.

```bash
Rscript --vanilla "Figure_5G_GO富集/Code/reproduce_figure5_GH.R"
```

统计表、PDF 和 PNG 写入 `Figure_5G_GO富集/Code/output/from_counts/`。 / Tables, PDFs, and PNGs are written to `Figure_5G_GO富集/Code/output/from_counts/`.

## 重跑 12 个原始文库 / Reanalyse the 12 raw libraries

依次下载并运行逐端 FastQC，按 GEO 记载的方法剪切、比对和计数，再从 12 份基因计数计算差异、富集并绘制 5G/H。两个计数入口共用 DESeq2 和绘图函数。各步使用同一份 GEO–ENA 样本对应表。

Download and run FastQC on both mates of each library, trim and align the reads, count fragments, then run differential expression, enrichment and plotting for Figures 5G and 5H. Both count inputs use the same statistics and plotting functions. Carry the same GEO–ENA manifest across steps. [1. Download and FastQC](upstream/bulk_fastqc/README.md) · [2. Align and count](upstream/bulk_alignment/README.md) · [3. Analyse gene counts and draw both figures](upstream/bulk_alignment/README_gene_counts.md)
