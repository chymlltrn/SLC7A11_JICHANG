#!/usr/bin/env bash
# Secondary diagnostic on one library. Reuse the exact same sampled pairs.
# 固定首个文库及随机种子，对同一抽样片段比较三个计数方向。
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo "Usage: check_library_strand.sh aligned.bam annotation.gtf NEW_OUTPUT_DIR" >&2
  exit 2
fi
bam=$1
gtf=$2
out=$3
samtools_bin=${SAMTOOLS_BIN:-samtools}
mkdir "$out"
"$samtools_bin" view -b -s 42.01 -o "$out/subsample.bam" "$bam"
# samtools samples by template name, thereby retaining both mates. 42 is
# the seed and .01 is the subsampling fraction. / 按模板名称抽取约 1%。
printf 'strand\tassigned_fragments\n' > "$out/strand_summary.tsv"
for s in 0 1 2; do
  featureCounts -T 2 -p --countReadPairs -s "$s" -t exon -g gene_id -a "$gtf" \
    -o "$out/strand_${s}.tsv" "$out/subsample.bam" >"$out/strand_${s}.log" 2>&1
  awk -v strand="$s" -F '\t' '$1 == "Assigned" { print strand "\t" $2 }' \
    "$out/strand_${s}.tsv.summary" >> "$out/strand_summary.tsv"
done
