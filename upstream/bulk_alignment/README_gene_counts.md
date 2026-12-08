# Figures 5G–H · 差异表达与富集 / Differential expression and enrichment

从仓库根目录运行。 / Run from the repository root.

```sh
PANEL=Figure_5G_GO富集
OUT=/path/to/new-results
mkdir -p "$OUT"
python3 "$PANEL/Code/fetch_GSE316624.py" --data-dir "$PANEL/data" --run-manifest "$OUT/GEO_ENA_runs.tsv"
Rscript --vanilla "$PANEL/Code/analyze_figure5_GH.R" "$OUT/GEO"
```

使用 featureCounts 计数时，`COUNTS` 下每个文库应有一份 `<SRR>/gene_counts.tsv`。 / For featureCounts input, provide `<SRR>/gene_counts.tsv` for each library under `COUNTS`.

```sh
COUNTS=/path/to/align
Rscript --vanilla upstream/bulk_alignment/figure5_from_gene_counts.R "$PANEL/Code/analyze_figure5_GH.R" "$PANEL/data" "$OUT/GEO_ENA_runs.tsv" "$COUNTS" "$OUT/featureCounts"
```

输出为差异表达表、GO/KEGG 富集表及 PDF、PNG 图。 / Outputs include differential-expression tables, GO/KEGG tables and PDF/PNG figures. [多重检验 / Multiple testing](README_enrichment_families.md)
