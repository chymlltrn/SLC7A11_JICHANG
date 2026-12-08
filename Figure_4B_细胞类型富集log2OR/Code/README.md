# Figure 4B

从六个文库的细胞注释计算各细胞类型的富集优势比。 / Calculate cell-type enrichment odds ratios from six libraries. Input can be a Seurat object or a CSV with `cell_id`, `orig.ident` and `ALLTYPE`.

```sh
Rscript analyze_celltype_odds.R annotated.rds results
```
