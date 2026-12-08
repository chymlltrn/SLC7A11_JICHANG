# Supplementary Figure 5A · marker dot plot · 标记基因气泡图

Run from the Code directory with six 10x matrix folders named C1, C2, C3, T1, T2 and T3, the archived annotated all-cell Seurat RDS, and an empty output directory. Each library folder contains matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz. Obtain the required input files separately.

从此 Code 目录运行，提供六个 10x 文库的父目录、全细胞注释 Seurat RDS 及空输出目录。各文库目录名为 C1、C2、C3、T1、T2 和 T3，其中应包含 matrix.mtx.gz、features.tsv.gz 和 barcodes.tsv.gz。运行时需另行取得输入文件。

```sh
Rscript run_panel.R inputs/six_libraries inputs/annotated_scRNAsub_harmony.rds results/S5A
```

The script repeats archived QC and matches every retained cell and gene count to the annotated reference using sample-qualified barcodes. It writes library QC and the R environment in the output directory.

脚本重新执行质控，再按含样本信息的条码将所有保留的细胞和基因计数与注释参考对象逐一核对。输出目录中同时保存各文库质控统计及 R 环境信息。

After Seurat normalization the script uses the archived 28-cluster assignment (seurat_clusters) and 39 marker genes in marker_genes.R. It writes the three statistics for all 1,092 gene–cluster pairs to marker_statistics.csv, and the styled figure to S5A.pdf and S5A.png. An independent upstream clustering can yield a different partition.

Seurat 归一化后，按历史 28 簇（seurat_clusters），对 marker_genes.R 中 39 个基因的全部 1,092 个基因–簇组合重算平均表达、阳性比例及缩放后的平均表达。输出 marker_statistics.csv、S5A.pdf 和 S5A.png。独立重聚类可能产生不同的分簇。

Verified environment · 已验证环境： R 4.5.1, Seurat 5.5.1, ggplot2 4.0.3, Matrix 1.7-6, cowplot.
