# Figure 4K

从六个文库的 loom 文件和巨噬细胞 Seurat 对象拟合 RNA velocity。 / Fit RNA velocity by treatment group using six library-specific loom files and the macrophage Seurat object.

```sh
Rscript run_velocity.R loom_dir macrophages.rds new_output strict 2
```

条码匹配模式 / Barcode matching modes: `strict` (library and barcode), `historical` (includes a barcode-only fallback).
