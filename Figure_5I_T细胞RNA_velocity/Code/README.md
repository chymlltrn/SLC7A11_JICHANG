# Figure 5I · T-cell RNA velocity / T 细胞 RNA 速度

提供六个文库（C1–C3、T1–T3）的 spliced/unspliced loom 文件和带 UMAP、亚型、样本标签的 T 细胞 Seurat 对象。每个 loom 文件以文库编号命名。 / Supply one loom per library and a T-cell Seurat object with UMAP coordinates, cell subtypes and library IDs.

从本目录运行，指定空输出目录。 / Run from this directory with an empty output directory.

```bash
Rscript run_velocity.R inputs/loom inputs/T_cells_final_annotated.rds results/5I strict 2
```

`strict` 按文库和条码匹配。可将其改为 `historical`，允许在无文库内匹配时按唯一条码跨文库匹配。最后一个参数指定 CPU 核数。 / The default `strict` option matches library and barcode. The `historical` option also allows a unique barcode match across libraries. The final argument sets the number of cores.

输出为每个处理组的速度模型 RDS 及速度场 PDF。 / Each condition produces a fitted velocity RDS and a velocity-field PDF.
