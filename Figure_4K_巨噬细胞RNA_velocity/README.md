# Figure 4K · 巨噬细胞 RNA velocity / Macrophage RNA velocity

## 中文

使用 Python 标准库读取压缩的绘图矢量 JSON，将 RNA velocity 图中的路径、箭头和标签写入对照组与 1A4 抗体组的 SVG。

## English

Uses the Python standard library to read compressed vector JSON and render the RNA velocity paths, arrows, and labels as SVGs for the control and 1A4 antibody groups.

## 运行 / Run

绘图脚本 / Plotting script · [`replot_velocity_from_source.py`](Code/replot_velocity_from_source.py)

依赖 / Requirements · Python 3 / Python 3

`--data-root` 指向授权资料库的根目录，保留子图目录及其中的 `Source_data/source_Control/pdf_vector_source.json.gz`, `Source_data/source_1A4_Antibody/pdf_vector_source.json.gz`。从代码仓库根目录运行下面的命令。

Set `--data-root` to the root of the authorized data archive, keeping the panel directory and its `Source_data/source_Control/pdf_vector_source.json.gz`, `Source_data/source_1A4_Antibody/pdf_vector_source.json.gz`. Run the following command from the code repository root.

```bash
python3 scripts/reproduce_figures.py --panel Figure_4K --data-root "/path/to/SLC7A11_JICHANG_SourceData"
```

SVG 输出至 `validation_outputs/Figure_4K/`。 Output includes SVG in `validation_outputs/Figure_4K/`.

## 从 spliced/unspliced 计数重新拟合 / Refit from counts

使用六份 loom 及谱系对象可以分别运行投稿图的历史匹配方式和按样本严格匹配的更正分析。The six-loom workflow provides both the historical matching method and a corrected sample-qualified fit. [匹配核查、运行及差异 / Audit and refitting](../upstream/velocity/README.md)

## Arrow verification / 箭头核对

With sample-qualified barcodes, the corrected arrows differed in direction by more than 90° at 6/488 comparable control positions and 23/490 comparable antibody-treated positions. The historical fit reproduced all archived arrow endpoints.

按样本严格匹配后，对照组在 6/488 个可比位置、抗体组在 23/490 个可比位置出现方向变化超过 90° 的箭头。历史脚本则精确重现原图所有箭头端点。
