# Figures 4K, 5I · RNA 速度 / RNA velocity

从仓库根目录运行。输入为六个文库的 loom 文件及对应谱系的 Seurat 对象。 / Run from the repository root with six library-specific loom files and the Seurat object for each lineage.

```sh
LOOM=/path/to/loom
OUT=/path/to/new-results
python3 upstream/velocity/run_velocity_from_loom.py --historical-script Figure_4K_巨噬细胞RNA_velocity/Code/Original_Velocity_subgroup_Macro.R --loom-dir "$LOOM" --seurat /path/to/macrophages.rds --out "$OUT/macrophages" --matching strict --cores 3
python3 upstream/velocity/run_velocity_from_loom.py --historical-script Figure_5I_T细胞RNA_velocity/Code/Original_Velocity_subgroup_Tcell.R --loom-dir "$LOOM" --seurat /path/to/t-cells.rds --out "$OUT/t-cells" --matching strict --cores 3
```

`strict` 同时匹配文库和细胞条码；`historical` 允许仅按条码回退匹配。 / `strict` matches both library and barcode. `historical` allows barcode-only fallback.
