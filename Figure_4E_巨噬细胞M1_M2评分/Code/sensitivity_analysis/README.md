# Figure 4E

巨噬细胞标记基因 / Macrophage markers. M1: Il6, Il12b, Nos2, Tnf. M2: Arg1, Mrc1, Il10.

```sh
Rscript score_polarization.R macrophages.rds results
```

可选第三个参数为包含 `module` 和 `gene` 两列的 TSV。 / An optional third argument supplies a signature TSV with `module` and `gene` columns.
