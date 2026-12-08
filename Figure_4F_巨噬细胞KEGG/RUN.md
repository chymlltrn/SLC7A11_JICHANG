# Figure 4F · 从表达数据计算 KEGG 富集 / KEGG enrichment from expression data

从六个 10x 文库及巨噬细胞注释计算 KEGG 富集。 / Calculate mouse macrophage KEGG enrichment from six 10x libraries and a CSV with `cell_id`, `orig.ident` and `ALLTYPE`.

```sh
python3 Code/fetch_fig4f_references.py refs
bash Code/run_fig4f.sh six_10x_root annotation.csv refs results v4
```
