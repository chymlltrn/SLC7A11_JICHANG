#!/usr/bin/env bash
# Single-library reconstruction from matched paired-end RNA-seq reads.
# 按文库从双端 FASTQ 重新剪切、比对和进行基因级片段计数。
set -euo pipefail
if [[ $# -ne 7 ]]; then
  echo "Usage: align_and_count.sh RUN R1.fq.gz R2.fq.gz REFERENCE_DIR OUTPUT_ROOT THREADS reverse|unstranded" >&2
  exit 2
fi
run=$1
r1=$(realpath "$2")
r2=$(realpath "$3")
ref=$(realpath "$4")
root=$5
threads=$6
strand=$7
samtools_bin=${SAMTOOLS_BIN:-samtools}
[[ $run =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ && $threads =~ ^[1-9][0-9]*$ ]]
case "$strand" in
  reverse) strand_code=2; hisat_strand=(--rna-strandness RF) ;;
  unstranded) strand_code=0; hisat_strand=() ;;
  *) echo "Select reverse or unstranded" >&2; exit 2 ;;
esac
for tool in fastp hisat2 "$samtools_bin" featureCounts; do command -v "$tool" >/dev/null; done
mkdir -p "$root"
output="$root/$run"
if [[ -e "$output" ]]; then echo "Output already exists: $output" >&2; exit 1; fi
tmp=$(mktemp -d "$root/.${run}.XXXXXXX")
# A failed partial run is retained under its unique temporary directory.
trap 'echo "Run failed. Inspect temporary output in $tmp" >&2' ERR
{
  fastp --version 2>&1
  hisat2 --version | head -n 1
  "$samtools_bin" --version | head -n 1
  featureCounts -v 2>&1
} > "$tmp/versions.txt"
fastp -i "$r1" -I "$r2" -o "$tmp/R1.trimmed.fq.gz" -O "$tmp/R2.trimmed.fq.gz" \
  -q 15 -u 40 -l 25 -w "$threads" -j "$tmp/fastp.json" -h "$tmp/fastp.html" 2>"$tmp/fastp.log"
if [[ ${WAIT_FOR_INDEX:-0} == 1 ]]; then
  until [[ -s "$ref/index_summary.txt" ]]; do sleep 10; done
fi
# The GEO entry spells the two options with a missing space; use their documented forms.
# GEO 将两个参数间的空格写错，命令采用 HISAT2 定义的有效参数。
hisat2 -p "$threads" -x "$ref/genome" -1 "$tmp/R1.trimmed.fq.gz" -2 "$tmp/R2.trimmed.fq.gz" \
  --no-mixed --no-discordant "${hisat_strand[@]}" --known-splicesite-infile "$ref/splice_sites.tsv" \
  2>"$tmp/hisat2.log" | "$samtools_bin" view -b -@ 1 -o "$tmp/aligned.bam" -
"$samtools_bin" quickcheck -v "$tmp/aligned.bam"
# Count paired fragments at exon features grouped by gene_id. Unique assignments only.
# 第二链 dUTP/UDG 文库按 reverse (2) 计，排除多重比对/多基因重叠片段。
featureCounts -T "$threads" -p --countReadPairs -s "$strand_code" -t exon -g gene_id \
  -a "$ref/annotation.gtf" -o "$tmp/gene_counts.tsv" "$tmp/aligned.bam" >"$tmp/featureCounts.log" 2>&1
printf '%s\t%s\n' analysis_strand "$strand" > "$tmp/settings.tsv"
awk -F '\t' 'BEGIN{ok=0} $1=="Assigned" && $2+0>0 {ok=1} END{exit !ok}' "$tmp/gene_counts.tsv.summary"
mv "$tmp" "$output"
trap - ERR
