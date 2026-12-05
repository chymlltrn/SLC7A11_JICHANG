# Raw-read quality control for GSE316624 / GSE316624 原始读段质控

The two scripts retrieve the 24 ENA FASTQs for the 12 human CD4/CD8 RNA-seq libraries and run FastQC 0.12.1 on each mate separately. The sample manifest cross-checks GEO sample titles, SRA experiment accessions and BioSample identifiers. Both the manuscript and the GEO processing record describe FastQC. The historical reference, aligner and quantifier are documented separately in the [bulk analysis guide](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md). [GSE316624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624) · [ENA project PRJNA1403489](https://www.ebi.ac.uk/ena/browser/view/PRJNA1403489) · [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)

这两个脚本下载人 CD4/CD8 T 细胞 12 个文库的 24 份 ENA FASTQ，对双端分别运行 FastQC 0.12.1。样本表交叉核对 GEO 样本名、SRA 实验号和 BioSample 号。稿件与 GEO 对 FastQC 的记载一致。比对与定量方法的差异及可核查的范围见[bulk 分析说明](../../Figure_5G_GO富集/Code/README_reproduce_figure5_GH.md)。

## Run / 运行

Use Python 3.9 or later and curl. Install the [FastQC 0.12.1 release](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v0.12.1.zip) and a compatible Java runtime. The example runs from the repository root. The compressed FASTQs occupy 29,523,961,722 bytes. Allow at least 35 GB of working space for the inputs and transient download files. ENA range downloads resume in place after interruption.

需要 Python 3.9 或以上版本、curl、FastQC 0.12.1 及兼容的 Java 运行时。以下示例在仓库根目录运行。24 份压缩文件共 29,523,961,722 字节，计入临时下载文件建议预留至少 35 GB。下载中断后可以使用同一目录续传。

```bash
WORK=/path/to/GSE316624-work
python3 "Figure_5G_GO富集/Code/fetch_GSE316624.py" \
  --data-dir "$WORK/processed" --run-manifest "$WORK/GEO_ENA_runs.tsv"
python3 upstream/bulk_fastqc/download_fastqs.py \
  "$WORK/GEO_ENA_runs.tsv" "$WORK/fastq"
python3 upstream/bulk_fastqc/fastqc_from_ena.py \
  "$WORK/GEO_ENA_runs.tsv" "$WORK/fastq" "$WORK/fastqc" \
  --fastqc /path/to/FastQC/fastqc --jobs 2
```

The downloader checks the compressed file size and full-file MD5 against ENA. The QC command independently recomputes these checks before processing the entire FASTQ. It uses FastQC's default analytical parameters. It then checks the filename, FastQC version, and total sequences reported for each mate against the run manifest. Each input produces an HTML and ZIP report. The final `fastq_checks.tsv` records per-file MD5, length, GC content and sequence count. The `fastqc_modules.tsv` table contains the PASS, WARN and FAIL calls made by FastQC for each module.

下载脚本按 ENA 的压缩文件字节数和整文件 MD5 校验。质控命令在完整 FASTQ 上独立复算校验后，以默认分析参数运行 FastQC，并对照清单核查两端各自的文件名、FastQC 版本和总读段数。每份输入生成 HTML 和 ZIP 报告。汇总表 `fastq_checks.tsv` 记录逐文件 MD5、读长、GC 含量及读段数，`fastqc_modules.tsv` 记录各质控模块的 PASS、WARN 与 FAIL。

## Verification on the deposited files / 公开 FASTQ 实跑结果

All 24 FastQC reports passed the independent filename, full-file MD5, compressed size and per-mate read-count checks. Each of the 12 libraries had matching mate counts. In total, FastQC read 441,111,912 sequences (220,555,956 pairs) from 29,523,961,722 compressed bytes. Every file contained reads ranging from 100 to 150 nt. GC content was 49–50%. FastQC flagged sequence duplication as FAIL in all 24 files and sequence-length distribution as WARN in all 24. Per-base sequence content was FAIL in 12 and WARN in 12. Per-tile sequence quality was WARN in 12 and PASS in 12. The seven other modules passed in every file. Agreement with the archive verifies file integrity and counts. The module calls describe properties of the untrimmed reads.

24 份报告的文件名、整文件 MD5、压缩字节数和每端读段数均通过独立核查。12 个文库的两端读数分别相等，共 220,555,956 对、441,111,912 条。每份 FASTQ 均包含 100–150 nt 的读段，GC 为 49–50%。FastQC 的重复序列模块在 24 份中均为 FAIL，读长分布模块均为 WARN。逐碱基序列组成在 12 份中为 FAIL、12 份中为 WARN。分测序区块质量在 12 份中为 WARN、12 份中为 PASS。其余七项在全部文件中均为 PASS。整文件校验反映传输完整性，FastQC 模块状态描述修剪前读段的质量特征。
