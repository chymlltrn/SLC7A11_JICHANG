#!/usr/bin/env bash
# Draw 4A from the saved or freshly recalculated embedding. / 归档坐标复绘或六文库独立重算。
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# == 3 && $1 == saved ]]; then
    out=$3
    Rscript "$here/export_archived_embedding.R" "$2" "$out"
    python3 "$here/plot_umap.py" "$out/Figure_4A.csv" "$out/Figure4A.png"
elif [[ $# == 4 && $1 == counts ]]; then
    out=$4
    Rscript "$here/reprocess_10x.R" "$2" "$3" "$out"
else
    echo "Usage: bash run_fig4a.sh saved <annotated.rds> <new_output_dir> | counts <six_10x_root> <annotated.rds> <new_output_dir>" >&2
    exit 2
fi
