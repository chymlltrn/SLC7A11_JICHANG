# 运行说明 / Run guide

## 子图启动器 / Panel launcher

从仓库根目录运行。`--panel` 可指定一个或多个子图。`core` 运行 UMAP、差异基因计数、细胞组成、标记基因和 RNA velocity 图。`cellchat` 运行图 4D、4G、4H 和 4I。`all` 运行这两组。

Run from the repository root. Repeat `--panel` to select multiple panels. The `core` set draws UMAP, differential gene count, cell composition, marker gene, and RNA velocity panels. The `cellchat` set draws Figures 4D, 4G, 4H, and 4I. The `all` set runs both groups.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4H --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set core --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set cellchat --data-root "/path/to/source-data"
python3 scripts/reproduce_figures.py --set all --dry-run
```

启动器需要 Python 3。R 图使用 R 和 ggplot2，CellChat 图还需要 CellChat 2.1.2；RNA velocity 矢量图使用 Python 标准库。通过 `--data-root` 或 `SLC7A11_SOURCE_DATA_ROOT` 指定输入根目录，在该目录下保留各面板的 `<子图目录>/Source_data/` 结构。通过 `--rscript` 指定 Rscript 路径，通过 `--out` 指定输出目录。默认输出为 `validation_outputs/`，内含子图文件、运行日志及 `run_status.json`。`--dry-run` 显示命令。

The launcher requires Python 3. R plots use R and ggplot2, and the CellChat panels also require CellChat 2.1.2. RNA velocity vector rendering uses the Python standard library. Set the input root with `--data-root` or `SLC7A11_SOURCE_DATA_ROOT` and keep the `<panel-directory>/Source_data/` layout. Use `--rscript` to choose the Rscript executable and `--out` to choose an output directory. The default `validation_outputs/` directory contains panel files, run logs, and `run_status.json`. Use `--dry-run` to display commands.

## 图 5G、5H / Figures 5G and 5H

将 [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) 的 `GSE316624_series_matrix.txt.gz` 和 `GSE316624_transcripts_fpkm.txt.gz` 放到 `Figure_5G_GO富集/data/`。使用支持 Cairo 的 R，并安装 Bioconductor 的 DESeq2。脚本运行 CD4 和 CD8 的 DESeq2 处理组与对照组比较，绘制图 5G 的 GO 气泡图和图 5H 的 CD4 KEGG 条形图。

Place `GSE316624_series_matrix.txt.gz` and `GSE316624_transcripts_fpkm.txt.gz` from [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) in `Figure_5G_GO富集/data/`. Use R with Cairo support and install Bioconductor DESeq2. The script runs treatment-versus-control DESeq2 comparisons for CD4 and CD8, then draws the Figure 5G GO dot plot and the Figure 5H CD4 KEGG bar plot.

```bash
Rscript --vanilla "Figure_5G_GO富集/Code/reproduce_figure5_GH.R"
```

统计表、PDF 和 PNG 写入 `Figure_5G_GO富集/Code/output/from_counts/`。 / Tables, PDFs, and PNGs are written to `Figure_5G_GO富集/Code/output/from_counts/`.
