# Figure 5I

将已保存的两组速度图 PDF 矢量路径写入 SVG。 / Write the saved velocity-plot PDF paths for each group to SVG.

[绘图脚本 / Plotting script](plot_velocity_vectors.py)

输入文件 / Input files · `source_Control/pdf_vector_source.json.gz`, `source_1A4_Antibody/pdf_vector_source.json.gz`

从代码库根目录运行。 / Run from the code repository root.

```sh
python3 scripts/plot_figures.py --panel Figure_5I --data-root /path/to/plot-inputs --out results
```

[从 loom 文件计算 RNA 速度 / Estimate RNA velocity from loom files](../../upstream/velocity/README.md)
