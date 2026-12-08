# Figures 4K, 5I · RNA 速度 / RNA velocity

从仓库根目录拟合 RNA 速度。每个命令使用六个文库的 loom 文件及该谱系已保存的 Seurat 对象。 / To fit RNA velocity, run from the repository root with the six loom libraries and the saved object for the selected lineage.

```sh
LOOM=/path/to/loom
OUT=/path/to/new-results
python3 upstream/velocity/run_velocity_from_loom.py --historical-script Figure_4K_巨噬细胞RNA_velocity/Code/Original_Velocity_subgroup_Macro.R --loom-dir "$LOOM" --seurat /path/to/Macrophages_final_annotated.rds --out "$OUT/macrophages" --matching strict --cores 3
python3 upstream/velocity/run_velocity_from_loom.py --historical-script Figure_5I_T细胞RNA_velocity/Code/Original_Velocity_subgroup_Tcell.R --loom-dir "$LOOM" --seurat /path/to/T_cells_final_annotated.rds --out "$OUT/t-cells" --matching strict --cores 3
```

`strict` 同时匹配文库和细胞条码；`historical` 允许仅按条码回退匹配。 / `strict` matches both library and barcode. `historical` allows barcode-only fallback.
