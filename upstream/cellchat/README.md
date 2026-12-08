# Figures 4D, 4G–I · 细胞通讯 / Cell communication

输入为包含 RNA 计数、细胞类型和文库编号的 Seurat 对象。在仓库根目录运行。 / Supply a Seurat object with RNA counts, cell types and library IDs. Run from the repository root.

```sh
cd upstream/cellchat
ALL=/path/to/annotated-cells.rds
OUT=/path/to/new-cellchat-output
export R_LIBS=/path/to/cellchat-1.6.1-library
Rscript prepare_cellchat_expression.R "$ALL" "$OUT/prepared"
Rscript infer_cellchat.R "$OUT/prepared/Control_expression.rds" Control "$OUT/control" expression
Rscript infer_cellchat.R "$OUT/prepared/1A4_Antibody_expression.rds" 1A4_Antibody "$OUT/treated" expression
Rscript assemble_cellchat.R "$OUT/control/network.rds" "$OUT/treated/network.rds" "$OUT/aggregate.rds"
export R_LIBS=/path/to/cellchat-2.1.2-library
Rscript plot_cellchat_panels.R "$OUT/aggregate.rds" "$OUT/panels" all
```
