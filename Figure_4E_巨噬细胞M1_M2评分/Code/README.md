# Figure 4E

[Figure 4E 的代码 / Code for Figure 4E](run.sh)

从本目录运行。Coates 输入为 Mouse MSigDB 2026.2 的 symbols GMT。使用六文库全细胞 Seurat 对象与对应终版巨噬细胞对象。主分析结果在 `whole_final6127`。
Run from this directory with the Coates Mouse MSigDB 2026.2 symbols GMT, the six-library Seurat object and the final macrophage object. The primary analysis is in `whole_final6127`.

```sh
python3 prepare_genes.py Coates MOUSE_SYMBOLS.gmt Coates.tsv
bash run.sh WHOLE.rds FINAL_MACROPHAGES.rds Coates.tsv NEW_OUTPUT
```

[另一基因集的参数 / Alternative signature arguments](prepare_genes.py) · [核查结果 / Manuscript comparison](../../CODE_AVAILABILITY.md)
