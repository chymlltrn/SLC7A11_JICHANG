# Figure 5G–H — GO 和 KEGG 富集 / GO and KEGG enrichment

[`reproduce_figure5_GH.R`](reproduce_figure5_GH.R) 将转录本计数汇总至基因，使用 DESeq2 分别比较 CD4 和 CD8 T 细胞中的抗体处理组与对照组。对差异基因进行超几何检验，并使用 Benjamini–Hochberg 校正。Figure 5G 为 GO 富集气泡图，Figure 5H 为 CD4 的 KEGG 富集柱状图。

[`reproduce_figure5_GH.R`](reproduce_figure5_GH.R) sums transcript counts by gene and uses DESeq2 to compare antibody treatment with control separately in CD4 and CD8 T cells. It tests enrichment with hypergeometric tests and Benjamini–Hochberg correction, then draws the GO bubble plot for Figure 5G and the CD4 KEGG bar chart for Figure 5H.

## 运行 / Run

使用支持 Cairo 的 R 并安装 Bioconductor 的 `DESeq2`。从 [GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) 下载以下两个文件，放入 `Figure_5G_GO富集/data/`。

Use R with Cairo support and install Bioconductor’s `DESeq2` package. Download the following two files from [GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) and place them in `Figure_5G_GO富集/data/`.

- `GSE316624_series_matrix.txt.gz`
- `GSE316624_transcripts_fpkm.txt.gz`

在仓库根目录运行以下命令。差异表达和富集 TSV 表以及 PDF、PNG 图输出到 `Figure_5G_GO富集/Code/output/from_counts/`。

Run the command below from the repository root. The script writes differential expression and enrichment TSV tables along with PDF and PNG plots to `Figure_5G_GO富集/Code/output/from_counts/`.

```bash
Rscript --vanilla "Figure_5G_GO富集/Code/reproduce_figure5_GH.R"
```
