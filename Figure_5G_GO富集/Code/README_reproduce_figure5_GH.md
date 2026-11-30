# Figure 5G–H GO / KEGG enrichment

`reproduce_figure5_GH.R` runs the Figure 5G and 5H analysis from the GSE316624 RNA-seq count and annotation table. It estimates differential expression separately for CD4 and CD8 T cells, plots GO enrichment for both groups, and plots KEGG enrichment for CD4.

## Run

Use R with Cairo graphics support and install Bioconductor's `DESeq2` package. The script was verified with R 4.6.1 and DESeq2 1.50.2.

Download `GSE316624_series_matrix.txt.gz` and `GSE316624_transcripts_fpkm.txt.gz` from [GEO GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624). Place both files in the `data` directory beside this `Code` directory. From this `Code` directory, run:

```sh
Rscript --vanilla reproduce_figure5_GH.R
```

The script writes differential expression tables, enrichment tables, and PDF and PNG panels to `output/from_counts/`.

This is a reanalysis from public input. The manuscript panel values depend on the original differential-expression and enrichment settings. See the [study preprint](https://doi.org/10.21203/rs.3.rs-8946667/v1) for the reported differential-expression thresholds.
