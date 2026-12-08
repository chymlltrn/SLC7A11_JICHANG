# GSE316624 · 读段质控 / Read quality control

从仓库根目录运行，需 FastQC 0.12.1。 / Run from the repository root with FastQC 0.12.1 on PATH.

```sh
DATA=/path/to/bulk-inputs
python3 Figure_5G_GO富集/Code/fetch_GSE316624.py --data-dir "$DATA" --run-manifest "$DATA/GEO_ENA_runs.tsv"
python3 upstream/bulk_fastqc/download_fastqs.py "$DATA/GEO_ENA_runs.tsv" "$DATA/fastq"
python3 upstream/bulk_fastqc/fastqc_from_ena.py "$DATA/GEO_ENA_runs.tsv" "$DATA/fastq" "$DATA/fastqc" --jobs 2
```

`fastqc/` 保存每份 FASTQ 的 HTML 和 ZIP 报告。 / The `fastqc/` directory contains one HTML and ZIP report per FASTQ.
