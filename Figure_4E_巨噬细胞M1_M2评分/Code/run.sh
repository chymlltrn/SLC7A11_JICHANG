#!/usr/bin/env bash
# Recalculate all four prespecified macrophage comparisons, then plot each.
# 按四个预设范围重算巨噬细胞评分，再分别绘图。
set -euo pipefail
if [[ $# -lt 4 || $# -gt 5 || ${1:-} == --help ]]; then
    echo 'Usage: bash run.sh WHOLE.rds FINAL_MACROPHAGE.rds GENES.tsv NEW_OUTDIR [FINAL_CELLS.tsv]'
    if [[ ${1:-} == --help ]]; then exit 0; fi
    exit 2
fi
code_dir=$(cd -- "$(dirname -- "$0")" && pwd)
output=$4
Rscript "$code_dir/score.R" "$@"
signature=$(basename -- "$3" .tsv)
for branch in whole_final6127 whole_parent8368 within_final6127 within_parent8368; do
    python3 "$code_dir/plot_scores.py" "$output/$branch" "$output/$branch/plots" \
        --title "Figure 4E macrophage reanalysis | $signature | $branch"
done
