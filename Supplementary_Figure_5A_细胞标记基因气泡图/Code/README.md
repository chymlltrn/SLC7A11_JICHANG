# Supplementary Figure 5A · Marker gene expression / 标记基因表达

输入为六个 10x 矩阵目录（C1–C3、T1–T3）与全细胞注释 Seurat 对象。从本目录运行，指定空输出目录。 / Supply the six 10x matrix directories and the annotated all-cell Seurat object. Run from this directory with an empty output directory.

每个文库的输入文件 / Files per library · `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`

```bash
Rscript run_panel.R inputs/six_libraries inputs/annotated_scRNAsub_harmony.rds results/S5A
```

根据 `seurat_clusters` 分组计算 39 个标记基因的表达量和阳性比例。 / Calculate expression and detection rates for 39 markers by Seurat cluster.

输出 / Outputs · `marker_statistics.csv`, `S5A.pdf`, `S5A.png`
