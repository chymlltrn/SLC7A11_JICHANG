# Supplementary Figure 5B · cell-type proportions · 细胞类型比例

Run from the Code directory with six 10x matrix folders named C1, C2, C3, T1, T2 and T3, the archived annotated all-cell Seurat RDS, and an empty output directory. Each library folder contains matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz. Obtain the required input files separately.

从此 Code 目录运行，提供六个 10x 文库的父目录、全细胞注释 Seurat RDS 及空输出目录。各文库目录名为 C1、C2、C3、T1、T2 和 T3，其中应包含 matrix.mtx.gz、features.tsv.gz 和 barcodes.tsv.gz。运行时需另行取得输入文件。

```sh
Rscript run_panel.R inputs/six_libraries inputs/annotated_scRNAsub_harmony.rds results/S5B
```

The script repeats archived QC and matches every retained cell and gene count to the annotated reference using sample-qualified barcodes. It writes library QC and the R environment in the output directory.

脚本重新执行质控，再按含样本信息的条码将所有保留的细胞和基因计数与注释参考对象逐一核对。输出目录中同时保存各文库质控统计及 R 环境信息。

Using the archived ALLTYPE labels, the script tallies all six libraries across all 13 annotated cell classes (S5B_all_six.csv). The manuscript panel shows C1 and T2 and 12 classes in a 2 × 6 layout. Epithelial cells count toward the denominator for both samples. The code writes S5B_from_10x.pdf and S5B_from_10x.png.

按历史 ALLTYPE 注释统计六个文库中全部 13 类细胞（S5B_all_six.csv）。原稿显示 C1、T2 两个样本中 12 类细胞的比例，排列为两行六列，每个样本的分母包括上皮细胞。输出 S5B_from_10x.pdf 和 S5B_from_10x.png。

Verified environment · 已验证环境： R 4.5.1, Seurat 5.5.1, ggplot2 4.0.3, Matrix 1.7-6.
