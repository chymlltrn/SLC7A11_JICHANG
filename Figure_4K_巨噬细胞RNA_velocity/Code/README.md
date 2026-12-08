# Figure 4K · RNA velocity · RNA 速度分析

The workflow refits macrophage RNA velocity independently in the control and SLC7A11-antibody groups from six spliced/unspliced loom files. It uses the embedding and annotations in the corresponding lineage Seurat object.

从六个文库的已剪接与未剪接计数出发，分别在对照组和抗体组重新拟合巨噬细胞 RNA 速度，并投影至对应谱系对象中保存的 UMAP。

## Inputs and execution · 输入和运行

Provide a directory containing exactly one loom named for each library (C1–C3 and T1–T3), together with the macrophage Seurat RDS. Its UMAP, celltype, old.ident and sample-prefixed barcodes identify the displayed cells. The example uses relative input paths and two CPU cores.

输入目录中六个文库各有一个以样本名命名的 loom 文件，另外提供谱系注释 RDS，其中保存 UMAP、celltype、old.ident 及带有样本前缀的细胞条码。示例从当前 Code 文件夹运行，使用两个 CPU 核心。每次运行使用独立的空输出目录。

```sh
Rscript run_velocity.R inputs/loom inputs/Macrophages_final_annotated.rds results/strict strict 2
Rscript run_velocity.R inputs/loom inputs/Macrophages_final_annotated.rds results/historical historical 2
```

The default **strict** rule matches the library and barcode. **historical** replays the original barcode-only fallback and preserves its sample mismatches. The original rule selected 48 cells from a different library, including 30 from the other arm. After strict matching, the counts of common, nonzero grid arrows changing direction by more than 90° in control and antibody were 6/488, 23/490, respectively.

默认的 **strict** 按样本及条码匹配。**historical** 回放历史脚本的裸条码回退规则，曾有 48 个细胞取用了其他文库的计数，其中 30 个跨处理组。严格匹配后，对照及抗体组中方向改变超过 90° 的可比非零网格箭头分别为 6/488, 23/490。

The script writes one fitted R object and one PDF per condition, with the final field on the last PDF page. Projection arrows describe local movement in the embedding. The historical UMAP and annotations are inputs; the script starts at loom counts. The public code requires the indicated laboratory inputs.

每组输出一个拟合模型 RDS 和一份 PDF，末页为该组速度场。箭头描述在二维嵌入中的局部方向。复算以 loom 矩阵、历史 UMAP 和注释为输入。运行公开代码时需另行取得上述材料。

Verified environment · 已验证环境： R 4.5.1, Seurat 5.5.1, velocyto.R 0.6, Matrix 1.7-6, hdf5r 1.3.12, glue 1.8.0, scales 1.4.0.
