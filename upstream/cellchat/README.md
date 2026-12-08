# Figures 4D, 4G–I · 细胞通讯 / Cell communication

从已有全细胞对象推断通讯网络。读取 RNA 计数、`ALLTYPE` 细胞类型和 `old.ident` 文库编号。 / To infer the networks, use RNA counts and the existing `ALLTYPE` and `old.ident` labels in the all-cell object.

```sh
# From the repository root
cd upstream/cellchat
ALL=/path/to/annotated_scRNAsub_harmony.rds
OUT=/path/to/new-cellchat-output
export R_LIBS=/path/to/cellchat-1.6.1-library
Rscript prepare_cellchat_expression.R "$ALL" "$OUT/prepared"
Rscript infer_cellchat.R "$OUT/prepared/Control_expression.rds" Control "$OUT/control" expression
Rscript infer_cellchat.R "$OUT/prepared/1A4_Antibody_expression.rds" 1A4_Antibody "$OUT/treated" expression
Rscript assemble_cellchat.R "$OUT/control/network.rds" "$OUT/treated/network.rds" "$OUT/aggregate.rds"
export R_LIBS=/path/to/cellchat-2.1.2-library
Rscript plot_cellchat_panels.R "$OUT/aggregate.rds" "$OUT/panels" all
```
