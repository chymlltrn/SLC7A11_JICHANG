#!/usr/bin/env bash
# Download and validate the GENCODE v45 primary assembly, then build a plain
# HISAT2 genome index. 下载并校验人参考基因组，构建无 SNP 的基因组索引。
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "Usage: prepare_reference.sh REFERENCE_DIR [threads]" >&2
  exit 2
fi
out=$1
threads=${2:-8}
mkdir -p "$out"
cd "$out"
url=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45
fa=GRCh38.primary_assembly.genome.fa.gz
gtf=gencode.v45.primary_assembly.annotation.gtf.gz
fetch() {
  local name=$1 digest=$2
  if [[ ! -f $name ]]; then
    curl -fL --retry 4 -C - "$url/$name" -o "$name.part"
    printf '%s  %s\n' "$digest" "$name.part" | md5sum -c -
    mv "$name.part" "$name"
  fi
  printf '%s  %s\n' "$digest" "$name" | md5sum -c -
}
fetch "$fa" ad62ff4d71d0b5b8d7feabbec5ce86bf
fetch "$gtf" 1095998c1d72ed4c64d616b038486012
gzip -dc "$fa" > genome.fa.tmp
mv genome.fa.tmp genome.fa
gzip -dc "$gtf" > annotation.gtf.tmp
mv annotation.gtf.tmp annotation.gtf
hisat2_extract_splice_sites.py annotation.gtf > splice_sites.tsv.tmp
mv splice_sites.tsv.tmp splice_sites.tsv
hisat2-build -p "$threads" genome.fa genome >build.log 2>&1
hisat2-inspect -s genome >index_summary.tmp
[[ $(grep -c "^Sequence-" index_summary.tmp) == 194 ]]
mv index_summary.tmp index_summary.txt
