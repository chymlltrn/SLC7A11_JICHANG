# 单细胞聚类与注释 / Single-cell clustering and annotation

从仓库根目录运行。六个 10x 目录命名为 C1–C3、T1–T3；另需全细胞、巨噬细胞和 T 细胞的注释对象。 / Run from the repository root. Supply six 10x directories named C1–C3 and T1–T3, plus annotated all-cell, macrophage and T-cell Seurat objects.

```sh
cd upstream/single_cell
DATA=/path/to/10x
ALL=/path/to/all-cells.rds
MAC=/path/to/macrophages.rds
T=/path/to/t-cells.rds
OUT=/path/to/new-results
Rscript reprocess_10x.R "$DATA" "$ALL" "$OUT/all_cells"
Rscript figures_from_annotated_objects.R "$ALL" "$MAC" "$T" "$OUT/panels"
Rscript finish_all_cell_figures.R "$OUT/all_cells/new_embedding.csv" "$OUT/panels/Figure_4A.csv" "$OUT/annotated_cells"
Rscript reprocess_lineages.R "$ALL" "$MAC" "$T" "$OUT/lineages"
```
