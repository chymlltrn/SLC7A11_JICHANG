#!/usr/bin/env bash
# Run after obtaining the annotated cell IDs, six mouse 10x matrices and a KEGG/BioMart snapshot.
set -euo pipefail
if [[ $# -lt 4 || $# -gt 5 ]]; then
    echo 'Usage: bash run_fig4f.sh <six-sample 10x root> <annotation.csv> <reference dir> <output dir> [v4|v5]' >&2
    exit 2
fi
here=$(cd -- "$(dirname -- "$0")" && pwd)
Rscript "$here/fig4f_counts_to_deg.R" "$1" "$2" "$4" "${5:-v4}"
Rscript "$here/fig4f_deg_to_kegg.R" "$4/macrophage_wilcoxon.csv" "$3" "$4"
