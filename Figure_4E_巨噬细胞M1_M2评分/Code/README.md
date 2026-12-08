# Figure 4E

根据 MSigDB Coates 基因集的逐细胞评分及文库中位数，绘制 M1、M2 与 M1/M2。 / Plot M1, M2 and M1/M2 using per-cell MSigDB Coates scores and library medians.

[绘图脚本 / Plotting script](plot_scores.py)

输入文件 / Input files · `per_cell.csv.gz`, `sample_medians.tsv`, `results.tsv`

从代码库根目录运行。 / Run from the code repository root.

```sh
python3 scripts/plot_figures.py --panel Figure_4E --data-root /path/to/plot-inputs --out results
```

[从表达数据计算评分 / Calculate scores from expression data](run.sh) · [基因集选择 / Gene sets](prepare_genes.py)
