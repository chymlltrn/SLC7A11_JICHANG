# Figure 4C · 各细胞类型差异基因数量 / Differentially expressed gene counts by cell type

## 中文

读取各细胞类型的上调和下调差异基因数。使用 ggplot2 绘制带数值标注的热图。

## English

Reads upregulated and downregulated gene counts by cell type and uses ggplot2 to draw a heatmap with count labels.

## 运行 / Run

绘图脚本 / Plotting script · [`Replot_from_source.R`](Code/Replot_from_source.R)

依赖 / Requirements · Python 3、R 和 ggplot2 / Python 3, R, and ggplot2

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/DEG_statistics.csv`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/DEG_statistics.csv`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4C --data-root "/path/to/SLC7A11_JICHANG_SourceData" --rscript "/path/to/Rscript"
```

PDF、PNG 输出至 `validation_outputs/Figure_4C/`。 Output includes PDF and PNG in `validation_outputs/Figure_4C/`.

## Differential expression from RNA measurements / 从表达量计算差异基因

Run from this panel directory with Seurat and ggplot2. / 在此子图目录中运行。

```sh
Rscript Code/figure4c_from_expression.R /path/to/annotated_scRNAsub_harmony.rds ../validation_outputs/from_RDS_4C all_six
Rscript Code/figure4c_from_expression.R /path/to/originaldata ../validation_outputs/from_10x_4C all_six /path/to/Figure_4A.csv
```

Within each cell type, the workflow uses a Wilcoxon test of antibody versus control with min.pct and logfc.threshold both set to 0.25. Bonferroni correction across genes tested within each type reconstructs all 26 displayed counts. The comparison against correction across all assay genes matches 5/26. The original gene-level table has not been located, so gene identities cannot be independently matched.

按 13 类细胞分别比较抗体与对照组，两项筛选阈值均为 0.25。以每类实际检验基因数为 Bonferroni 校正分母，可重建图中全部 26 个上下调计数。使用整个 RNA assay 的基因数校正时有 5/26 个计数吻合。原始逐基因结果表尚未找到，无法核对每个基因的身份。

从六套 10x 计数重新质控、归一化，只引入归档细胞 ID、样本及细胞类型，也得到相同的 26 项计数。两条重建路线的 19,827 个基因×细胞类型结果逐项一致。[生成注释表及上游依赖](../upstream/single_cell/README.md)

Starting from the six 10x count matrices, using only archived cell IDs, sample IDs and cell types, reproduces the same 26 counts. All 19,827 gene-by-type test rows agree between the two reconstructed routes. [Generate the annotation table](../upstream/single_cell/README.md)
