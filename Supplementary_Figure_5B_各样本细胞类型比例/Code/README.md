# Supplementary Figure 5B · Cell-type proportions / 细胞类型比例

输入为六个 10x 矩阵目录（C1–C3、T1–T3）与全细胞注释 Seurat 对象。从本目录运行，指定空输出目录。 / Supply the six 10x matrix directories and the annotated all-cell Seurat object. Run from this directory with an empty output directory.

每个文库的输入文件 / Files per library · `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`

```bash
Rscript run_panel.R inputs/six_libraries inputs/annotated_scRNAsub_harmony.rds results/S5B
```

使用 `ALLTYPE` 统计六个文库的 13 类细胞。图中显示 C1、T2 两库中 12 类细胞，各样本的分母包含全部 13 类。 / Count all 13 cell types per library. The plot displays 12 types for C1 and T2, using all 13 types in each denominator.

输出 / Outputs · `S5B_all_six.csv`, `S5B_from_10x.pdf`, `S5B_from_10x.png`
