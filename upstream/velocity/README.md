# RNA velocity for Figures 4K and 5I | RNA 速度分析

Figure 4K uses the macrophage object and Figure 5I uses the T-cell object. Provide six original spliced/unspliced loom files (C1–C3 and T1–T3) and the matching annotated Seurat lineage object. The six loom files and annotated lineage objects are required laboratory inputs; the public code alone cannot supply them. The historical R scripts contain the inference parameters, original UMAP and graphical conventions. The runner accepts local paths, runs in an empty output directory and records the resolved R script, object fits and plots. The final figure components are on the last page of each group-specific PLOT_only.pdf. These PDFs are generated after condition-specific fitting within this run.

4K 使用巨噬细胞对象，5I 使用 T 细胞对象。输入为六个样本的 spliced/unspliced loom 及相应谱系的注释 Seurat 对象。这些文件是另外所需的实验室分析输入。运行器使用空输出文件夹，保存实际执行的 R 代码、分组重新拟合的模型和图。最终各组图位于本次生成的 PLOT_only.pdf 末页。

```sh
cd upstream/velocity
ARCHIVE=/path/to/study_archive
python3 run_velocity_from_loom.py --historical-script "../../Figure_4K_巨噬细胞RNA_velocity/Code/Original_Velocity_subgroup_Macro.R" --loom-dir "$ARCHIVE/1A4_scRNA/loom_unzip" --seurat "$ARCHIVE/1A4_scRNA/Macrophages_final_annotated.rds" --out ../../validation_outputs/macro_strict --matching strict --cores 3
python3 run_velocity_from_loom.py --historical-script "../../Figure_5I_T细胞RNA_velocity/Code/Original_Velocity_subgroup_Tcell.R" --loom-dir "$ARCHIVE/1A4_scRNA/loom_unzip" --seurat "$ARCHIVE/1A4_scRNA/T_cells_final_annotated.rds" --out ../../validation_outputs/tcell_strict --matching strict --cores 3
```

The default matching mode requires agreement of sample and barcode. The historical scripts also tried unqualified barcodes for unmatched cells, then retained the first matching matrix column. The archived T-cell workflow selected a column from a different sample for 43 of 2,946 cells, including 29 across treatment arms. The corresponding macrophage counts were 48 of 6,127 cells, including 30 across arms. All 2,946 and 6,127 cells have a valid sample-qualified barcode. Use `--matching historical` in a separate output directory to audit the submitted figure's computation. Use `audit_velocity_barcodes.R` to tabulate the matches and `compare_velocity_models.R` and `compare_velocity_arrows.py` for model and output geometry comparisons.

默认以“样本编号＋条码”唯一匹配。历史脚本还尝试仅用条码匹配，合并表达矩阵后采用首个匹配的列，T 细胞中有 43/2,946 选中了其他样本的列，其中 29 个跨处理组。巨噬细胞中为 48/6,127，其中 30 个跨处理组。严格匹配能保留全部细胞。在另一个输出文件夹使用 `--matching historical` 可使用投稿图的条码匹配规则。上述三个核查脚本分别检查样本匹配、拟合模型和新旧图的箭头几何。

To use the historical T-cell barcode rule, select its matcher and a separate output directory. / 按原条码规则计算 5I 时，请另建输出目录。

```sh
python3 run_velocity_from_loom.py --historical-script "../../Figure_5I_T细胞RNA_velocity/Code/Original_Velocity_subgroup_Tcell.R" --loom-dir "$ARCHIVE/1A4_scRNA/loom_unzip" --seurat "$ARCHIVE/1A4_scRNA/T_cells_final_annotated.rds" --out ../../validation_outputs/tcell_historical --matching historical --cores 3
```

The optional PDF geometry comparison uses PyMuPDF, NumPy and SciPy. Tabular export also uses pandas. The script for plotting archived vectors as SVG uses the Python standard library. / 可选的 PDF 箭头几何核查需要 PyMuPDF、NumPy 和 SciPy，导出图层表另需 pandas。由归档矢量绘制 SVG 使用 Python 标准库。

The original single-cell read-processing commands and custom reference were unavailable. Inputs for these analyses start at the six count matrices or six loom files. / 单细胞读段原始处理命令及定制参考未找回，复跑从六份计数矩阵或六份 loom 开始。[Raw runs and input records / 原始读段与输入记录](../../DATA_AVAILABILITY.md)

## Historical and sample-qualified arrows / 历史与严格匹配的箭头

| Panel / 子图 | Condition / 分组 | Historical arrows / 历史箭头 | Strict arrows / 严格匹配箭头 | Comparable positions / 可比位置 | Change >90° / 方向变化超过90° |
|---|---|---:|---:|---:|---:|
| 4K | IgG2b | 489 | 489 | 488 | 6 |
| 4K | SLC7A11-Ab | 495 | 492 | 490 | 23 |
| 5I | IgG2b | 401 | 399 | 397 | 71 |
| 5I | SLC7A11-Ab | 621 | 616 | 616 | 103 |

For each condition the historical fit matched every archived arrow and both endpoints exactly. After correction, grid size and location can change. The denominator in the final comparison includes only nonzero pairs at mutual nearest anchors within ¼ of the reference grid spacing. An angle greater than 90° indicates a negative dot product between directions. The arrows describe a two-dimensional projection and do not directly measure lineage transitions.

历史重跑中，两组两谱系的全部箭头起止点与归档图一致。严格匹配后，箭头网格的位置和数量可能改变。仅将距离小于原网格间距四分之一、互为最近邻且向量非零的箭头作为可比位置。角度超过 90° 表示两方向的点积为负。箭头表示二维投影，细胞谱系转换的解释需结合更正结果核对。

## Model sensitivity / 拟合结果的敏感性

All four historical fitted objects were identical to the saved models. For macrophages, strict matching changed the number of successfully fitted genes from 5,023 to 5,020 in control and from 5,309 to 5,254 after treatment. The correlation of the velocity shift on shared genes was 0.963 and 0.916, respectively. For T cells, the fit counts changed from 5,552 to 5,415 and from 4,537 to 4,449. The corresponding correlations were 0.864 and 0.802.

两谱系、两组的历史完整模型均与存档模型一致。改为按样本严格匹配后，巨噬细胞对照/抗体组成功拟合的基因数分别为 5,020/5,254，T 细胞为 5,415/4,449。共同基因的速度变化量相关系数分别为 0.963/0.916 和 0.864/0.802。
