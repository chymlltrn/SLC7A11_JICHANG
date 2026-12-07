# CellChat inference for Figures 4D, 4G, 4H and 4I | 单细胞通讯分析

## Inputs and execution | 输入与运行

Use the annotated Seurat object containing the six samples, RNA counts and the original 13-level ALLTYPE assignment. The archived model stores the legacy data.project slot. The original CellChat version is undocumented, and 1.6.1 was selected for its matching data model and mouse database. The original sample names are C1–C3 (IgG2b) and T1–T3 (SLC7A11-Ab). The optional archived two-condition CellChat object enables comparison to the original result. The expression inputs and output figures are generated locally. The full annotated Seurat object is a separate laboratory input.

输入为含六个样本、RNA counts 和原始 13 类 ALLTYPE 注释的 Seurat 对象。C1–C3 对应 IgG2b，T1–T3 对应 SLC7A11-Ab。如有原来的两组 CellChat 对象，可在第一步增加参数核对。完整已注释 Seurat 对象是另外所需的实验室分析输入，计算时本地生成表达输入和结果图。

Install CellChat 1.6.1 (sqjin/CellChat commit e4f68625b074247d619c2e488d33970cc531e17c) in a separate R library for expression preparation and inference. The rankNet visualizations use CellChat 2.1.2. The two weighted circles in 4G use base R graphics. Set R_LIBS to the appropriate library for each part. 概率推断使用 CellChat 1.6.1 和它自带的小鼠数据库，rankNet 绘图使用 CellChat 2.1.2，4G 双圈图使用 R 自带的绘图包。请按运行阶段切换 R 环境。

```sh
cd upstream/cellchat
ARCHIVE=/path/to/study_archive
OUT="$PWD/../../validation_outputs/cellchat"
mkdir -p "$OUT"
# CellChat 1.6.1 + Seurat 5.5.1
export R_LIBS=/path/to/R/library_cellchat_1.6.1
Rscript prepare_cellchat_expression.R "$ARCHIVE/originaldata/annotated_scRNAsub_harmony.rds" "$OUT/prepared"
Rscript infer_cellchat.R "$OUT/prepared/Control_expression.rds" Control "$OUT/control" expression
Rscript infer_cellchat.R "$OUT/prepared/1A4_Antibody_expression.rds" 1A4_Antibody "$OUT/treated" expression
Rscript assemble_cellchat.R "$OUT/control/network.rds" "$OUT/treated/network.rds" "$OUT/aggregate.rds"

# CellChat 2.1.2
export R_LIBS=/path/to/R/library_cellchat_2.1.2
Rscript redraw_cellchat_panels.R "$OUT/aggregate.rds" "$OUT/panels" all
```

The reconstructed settings use Seurat LogNormalize (scale factor 10,000), the complete archived mouse ligand–receptor database, CellChat overexpression selection, projection onto the mouse protein interaction network, trimean group expression, population-size weighting, 100 permutations, seed 1 and a minimum of 10 cells. The archived run used raw.use=FALSE and the complete mouse database. The preprint describes raw.use=TRUE and secreted signaling. Four panels use the resulting pathway flows and aggregate communication weights. Full-network counts and weights are available in each network.rds.

重建流程从原始表达计数重新归一化，以小鼠全配体-受体数据库筛选过表达基因及互作，对信号表达作 PPI 投影后，使用 trimean、按群体大小加权、100 次置换、种子 1、每组至少 10 个细胞计算通讯网络。图中除了分泌信号，还涉及 ECM 及细胞接触信号。历史对象设置为 raw.use=FALSE，与预印本中 raw.use=TRUE 的表述存在差异。

Figure 4D uses the 20 pathways with the largest total flow in Control. This reconstruction recovers the 20 labels in the manuscript. The historical selection code could not be recovered. Figure 4H uses all tumor-to-macrophage pathways. For Figure 4I the script outputs both the complete macrophage-to-tumor comparison and the 14 manuscript labels. The three additional default pathways are SEMA3, CD86 and LAMININ. Figure 4G uses the weighted network and group-specific cell counts. The renderer takes node colors from the submitted image. It draws curved directed edges and self-loops using a common linear edge-width scale. The original graphics parameters remain unverified.

4D 按对照组通路总流量取前 20，实际选出的通路与稿图相同，原始筛选代码未找回。4H 展示肿瘤细胞至巨噬细胞的全部信号。4I 同时导出反方向的完整结果和稿件中的 14 条通路，默认多出的 3 条为 SEMA3、CD86 和 LAMININ，原始排除规则未找回。4G 使用加权网络和分组细胞数，节点颜色取自稿图。两个网络共用同一线性边宽刻度，绘制有向曲线和自环；原始几何绘图参数尚未核实。

Starting with the original RNA count layer gave identical condition-specific networks to the independent restart from normalized expression. Ligand–receptor permutation P values and interaction counts agreed with the archived fit. Maximum absolute differences between recomputed control flow fractions and fractions measured on the manuscript image were F4D 0.0043, F4H 0.0046, F4I 0.0046. The image was used only for comparison.

从原 RNA 计数和从归档归一化表达分别重跑，两组得到的最终网络均一致。配体–受体检验 P 值和互作计数与归档拟合相同。以上误差为与稿图按像素估读的对照组比例之差。
