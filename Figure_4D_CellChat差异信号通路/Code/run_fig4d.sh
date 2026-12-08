#!/usr/bin/env bash
# Recompute group networks from the Seurat RNA counts and draw 4D.
# 读取 Seurat 的 RNA counts，重推两组 CellChat 网络后绘制 4D。
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "Usage: bash run_fig4d.sh <annotated_seurat.rds> <output_dir>" >&2
    exit 2
fi
here=$(cd -- "$(dirname -- "$0")" && pwd)
out=$2
r1=${CELLCHAT1_RSCRIPT:-Rscript}
r2=${CELLCHAT2_RSCRIPT:-Rscript}
mkdir -p "$out"
(
    if [[ -n ${CELLCHAT1_LIB:-} ]]; then export R_LIBS="$CELLCHAT1_LIB"; fi
    "$r1" "$here/prepare_cellchat_expression.R" "$1" "$out/prepared"
    for cond in Control 1A4_Antibody; do
        "$r1" "$here/infer_cellchat.R" "$out/prepared/${cond}_expression.rds" "$cond" "$out/$cond" expression
    done
    "$r1" "$here/assemble_cellchat.R" "$out/Control/network.rds" "$out/1A4_Antibody/network.rds" "$out/aggregate.rds"
)
if [[ -n ${CELLCHAT2_LIB:-} ]]; then export R_LIBS="$CELLCHAT2_LIB"; fi
"$r2" "$here/plot_4d.R" "$out/aggregate.rds" "$out/panels"
