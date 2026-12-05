# Bulk RNA-seq from paired-end FASTQ to gene counts
# Bulk RNA-seq 双端测序数据至基因计数

## English

This independent reconstruction processes the 12 public paired-end libraries in GSE316624. It reports agreement with the deposited table for each library. GENCODE v45 gene counts and the GEO transcript-level columns are distinct measurements. The figures' historical input and parameters should be assessed using the panel-specific validation reports.

The GEO sample records document fastp 0.22.0 with `-q 15 -u 40 -l 25`, HISAT2 2.2.1 with concordant pairs, featureCounts 2.0.6, and GRCh38.p14/GENCODE v45. The GEO entry has a spacing error between the two HISAT2 options. The script uses `--no-mixed --no-discordant`. The library description specifies dUTP incorporation into the second strand followed by UDG treatment. This motivated the predetermined reverse-stranded setting (`--rna-strandness RF` and `-s 2`). We used a linear genome index without variants or transcripts, annotated splice sites supplied at alignment time, and counted paired fragments across exons grouped by `gene_id`. The command uses featureCounts defaults for multimapping and overlap ambiguity. The original reference index, exact splice-site choices and count-assignment flags were unavailable. [GEO sample methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9457109) · [GENCODE release 45](https://www.gencodegenes.org/human/release_45.html)

Use Linux with bash, Python 3, R, fastp 0.22.0, HISAT2 2.2.1, samtools and featureCounts 2.0.6. Download the paired FASTQs associated with the run manifest and the GEO expression file. The batch script validates the size and MD5 of both reads in ENA order. It stops on an error. Use a new, adequately sized working directory for each execution. The manuscript QC workflow also includes FastQC, provided as a separate step in the repository. [GEO series and expression table](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316624)

## 中文

本流程从 GSE316624 的 12 份双端测序文库独立重算基因计数，并逐样本与 GEO 转录本表汇总后的基因计数比较。各图的验证报告说明实测结果与稿图的一致程度。

GEO 写明了 fastp、HISAT2、featureCounts 的版本及上述剪切、配对比对参数。测序文库对含 dUTP 的第二链进行了 UDG 消化，据此预先固定反向链特异计数。流程使用 GRCh38.p14 主组装和 GENCODE v45 注释，按外显子重叠将双端片段计入基因。基因组索引、注释剪接位点的使用方式和 featureCounts 的部分历史参数没有归档。

Linux 下安装上述软件，并从 GEO、ENA 获取表达表和两端 FASTQ。脚本按 ENA 校验每个文件的大小及 MD5，将剪切中间文件和 BAM 留在运行目录。公开代码和图来源数据的交付包无需包括这些大型中间文件。

## Commands / 命令

Start at the repository root. The following commands use the bulk alignment directory as their working directory. / 从仓库根目录开始，此页后续示例在 bulk 比对目录执行。

```bash
cd upstream/bulk_alignment
bash prepare_reference.sh /scratch/gencode45 16
python3 run_manifest.py /path/GEO_ENA_runs.tsv /scratch/reads /scratch/gencode45 \
    /scratch/GSE316624_transcripts_fpkm.txt.gz /scratch/bulk-rerun --threads 6
```

The validated count table for each library is `align/<SRR>/gene_counts.tsv`. The per-gene comparison and summary are under `validation/<SRR>/`. Version suffixes are removed from Ensembl gene IDs while retaining the PAR_Y suffix. Metrics are calculated separately for all shared genes and genes expressed in at least one of the two tables. A missing gene retains its absent status. The GEO comparison uses the raw `count.<sample>` column, sums transcript rows by gene and reports differences without rescaling the two tables.

每个文库的 featureCounts 输出在 `align/<SRR>/gene_counts.tsv`，逐基因对照和汇总表在 `validation/<SRR>/`。比较时去除 Ensembl 基因版本后缀、保留 PAR_Y 标签，并分别记录两张表覆盖的基因。GEO 使用 `count.<样本>` 原始计数列按基因求和；比较时保留实际片段数，不按文库大小缩放。

If the GENCODE FASTA mirror is inaccessible, `assemble_primary_reference.py` can reconstruct the same primary contig set from NCBI assembly GCA_000001405.29 and the ReUseData mirror's GENCODE primary assembly sequence dictionary / FASTA index. The script verifies the length and sequence MD5 of each of the 194 contigs, including mitochondria. GENCODE names and order are preserved. File wrapping and sequence letter case can differ between FASTA distributions. The standard entry point above validates the compressed GENCODE FASTA and GTF directly.

若 GENCODE FASTA 镜像不可达，备用脚本按 NCBI 组装清单选择包括线粒体的 194 条主序列，逐条核对长度及碱基序列 MD5。保留 GENCODE 的序列名称与顺序，文件换行及碱基大小写可能因 FASTA 来源不同而不同。常规入口直接校验 GENCODE 的压缩 FASTA 和 GTF。 [NCBI assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000001405.29/) · [GENCODE reference sequence dictionary](https://storage.googleapis.com/reusedata/reference_genome/GRCh38.primary_assembly.genome.dict)

The optional strand diagnostic uses the first manifest library and a fixed 1% template sample from its BAM. Reads in this BAM were aligned with RF fixed. Counting the same reads in three modes assesses assignment sensitivity conditional on that alignment. An unconditioned inference of library strandedness would require a separate alignment with the strand option omitted. The study-wide choice of reverse-stranded counting was fixed from the dUTP library protocol before seeing this diagnostic. For `featureCounts`, modes 0, 1 and 2 denote unstranded, forward and reverse, respectively.

可选的链特异性检查从清单首个文库的 BAM 中以固定种子按模板抽取约 1%，在三个方向上重复计数。这个 BAM 的比对阶段已固定 RF，该检查仅评估既定比对结果的计数方向敏感性；独立于方向先验的判断需另行进行无方向比对。正式全队列的反向计数设置已在检查前根据 dUTP 实验记录固定。模式 0、1、2 分别为无方向、正向、反向。

```bash
bash check_library_strand.sh /scratch/bulk-rerun/align/SRR36851362/aligned.bam \
    /scratch/gencode45/annotation.gtf /scratch/SRR36851362-strand-check
```

### Reference fallback / 备用参考入口

The following path uses the GENCODE primary sequence dictionary (`d7519625bf5ec3962615d767145af87e`, MD5) and its matching FASTA index. Optional `--local-fasta` arguments seed the cache with existing sequences. All accepted sequences must match the GENCODE contig name (or an assembly-report alias), length and MD5. The resulting 194 sequences have the same sequence content and ordering used in the validation.

下面的备用入口校验镜像中的字典与索引，然后按 GENCODE 字典逐条确认长度和序列 MD5。若已有本地 FASTA，可向重建脚本多次传入 `--local-fasta 文件`，只保留核验通过的序列。

```bash
scripts=/path/to/SLC7A11_JICHANG/upstream/bulk_alignment
mkdir -p /scratch/gencode45-fallback
cd /scratch/gencode45-fallback
curl -fL -O https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.29_GRCh38.p14/GCA_000001405.29_GRCh38.p14_assembly_report.txt
mirror=https://storage.googleapis.com/reusedata/reference_genome
curl -fL "$mirror/GRCh38.primary_assembly.genome.dict" -o gencode.dict
curl -fL "$mirror/GRCh38.primary_assembly.genome.fa.fai" -o gencode.fai
printf '%s  %s\n' d7519625bf5ec3962615d767145af87e gencode.dict 836914cbb995cc00995f87bae42d5afd gencode.fai | md5sum -c -
python3 "$scripts/assemble_primary_reference.py" GCA_000001405.29_GRCh38.p14_assembly_report.txt gencode.dict gencode.fai .
curl -fL -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/gencode.v45.primary_assembly.annotation.gtf.gz
echo '1095998c1d72ed4c64d616b038486012  gencode.v45.primary_assembly.annotation.gtf.gz' | md5sum -c -
gzip -dc gencode.v45.primary_assembly.annotation.gtf.gz > annotation.gtf
hisat2_extract_splice_sites.py annotation.gtf > splice_sites.tsv
hisat2-build -p 16 genome.fa genome >build.log 2>&1
hisat2-inspect -s genome >index_summary.txt
```

For a strand check independent of RF alignment, the following command uses reservoir sampling over all raw paired reads of the first library (50,000 pairs, seed 42), trims the sample with the same fastp options, and runs HISAT2 with no strand option. It then counts the identical resulting alignments in modes 0, 1 and 2. This diagnostic was specified before the first production alignment completed.

第二种核验从首个文库的所有原始双端 FASTQ 中以固定种子 42 等概率抽取 50,000 对片段，按相同 fastp 参数剪切，随后用 HISAT2 不设链向参数比对，并对同一组比对片段按三种方向计数。这项核验在首个文库正式比对完成前确定。

```bash
python3 check_strand_from_reads.py /scratch/reads/SRR36851362_1.fastq.gz \
    /scratch/reads/SRR36851362_2.fastq.gz /scratch/gencode45 /scratch/SRR36851362-unstranded
```

## Execution results / 实测结果

All 12 GEO libraries were rerun from the 24 original ENA FASTQs (220,555,956 read pairs). After fastp, 220,524,626 pairs remained. HISAT2 alignment rates were 96.34–96.68%. FeatureCounts assigned 181,399,493 fragments across 12 libraries. The reference contained 63,241 exon-associated gene IDs. The comparison covered 37,194 stable gene IDs present in both the new counts and the deposited transcript table. Among genes expressed in at least one table, the per-sample Spearman correlations were 0.9148–0.9192 and log1p Pearson correlations were 0.9400–0.9420. Summing transcripts within genes gave deposited library totals 3.987–4.044 times the independently assigned fragment totals. Only 273–340 of the genes expressed in either table had the same count in a given sample. These results establish a working independent workflow. The historical count-assignment procedure and the precise numerical source for plotted enrichment values remain unresolved.

12 个文库、24 个 ENA 原始 FASTQ 均已实跑，输入 220,555,956 对读段，fastp 保留 220,524,626 对。各样本比对率 96.34%–96.68%，合计有 181,399,493 个片段成功分配至基因。GENCODE 注释含 63,241 个具有外显子的基因，与 GEO 表共有 37,194 个稳定基因 ID。两表至少一侧表达的基因在各文库的 Spearman 相关系数为 0.9148–0.9192，log1p Pearson 相关系数为 0.9400–0.9420。GEO 转录本计数按基因求和后的文库总量为重算片段总量的 3.987–4.044 倍，每个文库只有 273–340 个两表至少一侧表达的基因计数完全相同。此流程可用于独立重算；历史计数的具体实现及富集稿图的精确数值来源仍有待确认。

In the prespecified raw-read strand audit, unstranded HISAT2 alignment of 50,000 randomly sampled pairs from C1_1 yielded 39,853 assigned fragments with unstranded counting, 3,359 forward-stranded and 40,994 reverse-stranded. The paired results support the protocol-derived reverse orientation. In the separate diagnostic conditional on the RF-aligned production BAM (approximately 1% of templates), the respective assigned counts were 140,747, 11,844 and 144,952.

从 C1_1 原始测序文件固定随机抽取 50,000 对读段，在 HISAT2 不设链向约束时，按无链向、正向、反向三个模式分别分配了 39,853、3,359、40,994 个片段，支持按 dUTP 建库记录预先选定的反向计数。对正式 RF 比对 BAM 再取约 1% 模板作为条件性核查，三种模式分别为 140,747、11,844 和 144,952。

Applied to the panel-specific downstream workflow, the raw-read recalculation placed 5 of the 20 manuscript GO labels in the Figure 5G display, with the printed cell type. Its Figure 5H CD4 top-20 set contained 14 of the 20 manuscript KEGG labels. With the deposited GEO table as the input, the corresponding overlaps were 10/20 and 17/20. Both branches produced figures. The computed ranks, enrichment magnitudes and label subsets retained differences from the manuscript. See the per-panel comparison code and tables for the matched terms.

接入相同的逐图下游流程后，以 FASTQ 重算计数为输入，Figure 5G 显示的 GO 条目按印刷稿细胞类型匹配 5/20，Figure 5H 的 CD4 前 20 条 KEGG 通路匹配稿图 14/20。以 GEO 存档表达表为起点，相应结果为 10/20 和 17/20。两条流程均已输出图形，所选条目、排序及富集数值与稿图存在差异。具体对应关系见逐图比较表。
