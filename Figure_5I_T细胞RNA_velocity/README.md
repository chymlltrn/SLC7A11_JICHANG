# Figure 5I — T 细胞 RNA velocity / T-cell RNA velocity

[Python 脚本](Code/replot_velocity_from_source.py)用标准库读取压缩的绘图矢量，将 T 细胞的 UMAP 点和 velocity 箭头渲染为 SVG。

The [Python script](Code/replot_velocity_from_source.py) uses the standard library to read compressed vector data and render T-cell UMAP points and velocity arrows as SVG.

## 运行 / Run

在仓库根目录使用 Python 3 运行，将 `--data-root` 指向数据根目录。两组 SVG 分别为 `Control.svg` 和 `1A4_Antibody.svg`。

Run from the repository root with Python 3 and point `--data-root` at the source data root. The command writes `Control.svg` and `1A4_Antibody.svg`.

```bash
python3 scripts/reproduce_figures.py --panel Figure_5I --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```
