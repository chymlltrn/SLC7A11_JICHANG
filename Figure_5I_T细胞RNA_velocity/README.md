# Figure 5I — T 细胞 RNA velocity / T-cell RNA velocity

[Python 脚本](Code/replot_velocity_from_source.py)用标准库读取压缩的绘图矢量，将 T 细胞的 UMAP 点和 velocity 箭头渲染为 SVG。

The [Python script](Code/replot_velocity_from_source.py) uses the standard library to read compressed vector data and render T-cell UMAP points and velocity arrows as SVG.

## 运行 / Run

在仓库根目录使用 Python 3 运行，将 `--data-root` 指向数据根目录。两组 SVG 分别为 `Control.svg` 和 `1A4_Antibody.svg`。

Run from the repository root with Python 3 and point `--data-root` at the source data root. The command writes `Control.svg` and `1A4_Antibody.svg`.

```bash
python3 scripts/reproduce_figures.py --panel Figure_5I --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

## 从 spliced/unspliced 计数重新拟合 / Refit from counts

使用六份 loom 及谱系对象可以分别运行投稿图的历史匹配方式和按样本严格匹配的更正分析。The six-loom workflow provides both the historical matching method and a corrected sample-qualified fit. [匹配核查、运行及差异 / Audit and refitting](../upstream/velocity/README.md)

## Arrow verification / 箭头核对

With sample-qualified barcodes, the corrected arrows differed in direction by more than 90° at 71/397 comparable control positions and 103/616 comparable antibody-treated positions. The historical fit reproduced all archived arrow endpoints.

按样本严格匹配后，对照组在 71/397 个可比位置、抗体组在 103/616 个可比位置出现方向变化超过 90° 的箭头。历史脚本则精确重现原图所有箭头端点。
