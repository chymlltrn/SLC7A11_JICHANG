# Bulk 比对与片段计数 / Bulk alignment and fragment counting

从仓库根目录运行。输入为双端 FASTQ、GEO/ENA 文库清单和 GEO 转录本计数表。使用 fastp、HISAT2、samtools 和 featureCounts。 / From the repository root, supply paired FASTQs, the GEO/ENA run manifest and the GEO transcript count table. The pipeline uses fastp, HISAT2, samtools and featureCounts.

```sh
DATA=/path/to/bulk-inputs
REF=/path/to/new-gencode45
OUT=/path/to/new-bulk-output
bash upstream/bulk_alignment/prepare_reference.sh "$REF" 16
python3 upstream/bulk_alignment/run_manifest.py "$DATA/GEO_ENA_runs.tsv" "$DATA/fastq" "$REF" "$DATA/GSE316624_transcripts_fpkm.txt.gz" "$OUT" --threads 6
```

每个文库的计数表为 `$OUT/align/<SRR>/gene_counts.tsv`。 / Each library produces `$OUT/align/<SRR>/gene_counts.tsv`. [下载读段 / Download reads](../bulk_fastqc/README.md) · [Figures 5G–H](README_gene_counts.md)
