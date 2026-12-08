"""Plot cell subtypes by UMAP coordinates / 按 UMAP 坐标绘制细胞亚型。"""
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
    "CD8_Tex": "#fb5483",
    "CD8_Tem": "#c38202",
    "CD4_Tn": "#7dc200",
    "CD8_Proliferation": "#43ff0a",
    "CD4_Treg": "#49ff7f",
    "CD8_Tcm": "#4be9df",
    "CD4_Th": "#60a6ff",
    "mt-high_T": "#9e6bff",
    "GammaDelta_T": "#e34bff",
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
    # The upstream Seurat export and the plot CSV use different column names.
    # 兼容Seurat 导出表和绘图 CSV 的坐标列名。
    if {"UMAP1", "UMAP2"}.issubset(d.columns) and "saved_umap_1" not in d:
        d = d.rename(columns={"UMAP1": "saved_umap_1", "UMAP2": "saved_umap_2"})
    if (
        d.cell_id.isna().any()
        or d.cell_id.duplicated().any()
        or set(d.celltype) != set(PALETTE)
    ):
        raise ValueError("Expected unique cell IDs and the specified subtype labels")
    if not np.isfinite(d[["saved_umap_1", "saved_umap_2"]]).all().all():
        raise ValueError("UMAP coordinates must be finite")
    fig = plt.figure(figsize=(4.85, 4.31), dpi=180)
    box = [0.213, 0.121, 0.535, 0.665]
    ax = fig.add_axes(box)
    cats = PALETTE
    ax.scatter(d.saved_umap_1, d.saved_umap_2, s=4, c=d.celltype.map(cats), lw=0)
    for name, g in d.groupby("celltype"):
        xy = np.median(g[["saved_umap_1", "saved_umap_2"]], axis=0)
        ax.text(*xy, name, ha="center", va="center", fontsize=5.8, color="black")
    ax.set(
        xlim=(-6.14, 7.3),
        ylim=(-5.4, 5.85),
        xticks=[-6, -3, 0, 3, 6],
        yticks=[-5, -2.5, 0, 2.5, 5],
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
