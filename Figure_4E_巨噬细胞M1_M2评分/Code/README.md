# Figure 4E

[巨噬细胞 M1、M2 评分及 M1/M2 比值绘图代码 / Plot macrophage M1 and M2 scores and their ratio](plot_scores.py)

```sh
python3 plot_scores.py results/whole_final6127 plots
```

从 Seurat 对象计算评分并绘图 / To calculate scores from Seurat objects and plot them

```sh
python3 prepare_genes.py Coates mouse_msigdb_symbols.gmt Coates.tsv
bash run.sh whole.rds macrophages.rds Coates.tsv results
```

[其他基因集 / Other gene sets](prepare_genes.py) · [参考标记基因评分 / Reference-marker scores](sensitivity_analysis/)
