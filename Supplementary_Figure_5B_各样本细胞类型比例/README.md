# Supplementary Figure 5B — 各样本细胞类型比例 / Per-sample cell-type proportions

图中 C1（IgG2b，13,805 个细胞）和 T2（SLC7A11-Ab，11,941 个细胞）各代表一个文库。分母包括每个样本全部 13 类细胞。稿图展示其中 12 类，分两行六列排列，条上百分比保留一位小数。Epithelial 计入分母。

C1 (IgG2b, 13,805 cells) and T2 (SLC7A11-Ab, 11,941 cells) each represent one library. Percentages use all 13 cell classes in the respective sample. The panel shows 12 classes in two rows of six, with values printed to one decimal place. Epithelial cells contribute to the denominators.

## 运行 / Run

在仓库根目录运行。需要 R 和 `ggplot2` 3.5.0 或以上，将 `--data-root` 指向数据根目录。输出为 PDF 和 PNG。

Run from the repository root with R and `ggplot2` 3.5.0 or later installed. Point `--data-root` at the source data root. The command writes PDF and PNG files.

```bash
python3 scripts/reproduce_figures.py --panel Supplementary_Figure_5B --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

## From the annotated data / 从注释对象生成结果

已从归档 Seurat 对象运行并对照该图输入。The shared workflow recalculates the panel tables and draws the results using the archived objects. [执行命令与逐项比对 / Commands and comparison](../upstream/single_cell/README.md)
