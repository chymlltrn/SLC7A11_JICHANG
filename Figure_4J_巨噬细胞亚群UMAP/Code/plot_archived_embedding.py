"""Plot cell subtypes using the supplied UMAP coordinates."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 1,
        "savefig.facecolor": "white",
    }
)
PALETTE = {
    "Macro_Cd14": "#fb5483",
    "Macro_Cox5a": "#bb8a00",
    "Macro_Rps8": "#6bd300",
    "Macro_Top2a": "#47ff3d",
    "Macro_Mmp12": "#4afbae",
    "Macro_Lrmda": "#4ac4ff",
    "Macro_Ednrb": "#9274ff",
    "Macro_Ifit3b": "#da4eff",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Input CSV / 输入 CSV")
    parser.add_argument(
        "--output", type=Path, required=True, help="Output PNG / 输出 PNG"
    )
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(args.input)
    # The upstream Seurat export and the archived plot CSV use different column names.
    # 兼容上游 Seurat 导出表和历史绘图 CSV 的坐标列名。
    if {"UMAP1", "UMAP2"}.issubset(d.columns) and "saved_umap_1" not in d:
        d = d.rename(columns={"UMAP1": "saved_umap_1", "UMAP2": "saved_umap_2"})
    if (
        d.cell_id.isna().any()
        or d.cell_id.duplicated().any()
        or set(d.celltype) != set(PALETTE)
    ):
        raise ValueError("Expected unique cell IDs and the archived subtype labels")
    if not np.isfinite(d[["saved_umap_1", "saved_umap_2"]]).all().all():
        raise ValueError("UMAP coordinates must be finite")
    fig = plt.figure(figsize=(5.97, 4.93), dpi=180)
    box = [0.129, 0.087, 0.596, 0.75]
    ax = fig.add_axes(box)
    cats = PALETTE
    ax.scatter(d.saved_umap_1, d.saved_umap_2, s=3, c=d.celltype.map(cats), lw=0)
    for name, g in d.groupby("celltype"):
        xy = np.median(g[["saved_umap_1", "saved_umap_2"]], axis=0)
        ax.text(*xy, name, ha="center", va="center", fontsize=5.8, color="black")
    ax.set(
        xlim=(-9.05, 6.67), ylim=(-6.59, 5.26), xticks=[-5, 0, 5], yticks=[-6, -3, 0, 3]
    )
    ax.set(xlabel="umap_1", ylabel="umap_2", title="celltype")
    ax.tick_params(length=2, labelsize=6.5, pad=1)
    handles = [
        Line2D([], [], color=c, marker="o", linestyle="", markersize=5.2, lw=0)
        for c in cats.values()
    ]
    ax.legend(
        handles,
        list(cats),
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        frameon=False,
        handletextpad=0.25,
        labelspacing=0.24,
        borderpad=0,
        fontsize=6.1,
    )
    fig.savefig(args.output)
    plt.close(fig)


if __name__ == "__main__":
    main()
