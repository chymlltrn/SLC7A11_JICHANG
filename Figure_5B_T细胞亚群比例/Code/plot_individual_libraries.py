"""Plot T-cell composition for C1 and T2 / 绘制 C1 和 T2 文库的亚型比例。"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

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
SUBTYPES = [
    "CD8_Tex",
    "CD8_Tem",
    "CD4_Tn",
    "CD8_Proliferation",
    "CD4_Treg",
    "CD8_Tcm",
    "CD4_Th",
    "mt-high_T",
    "GammaDelta_T",
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Input CSV / 输入 CSV")
    parser.add_argument(
        "--output", type=Path, required=True, help="Output PNG / 输出 PNG"
    )
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(args.input).set_index(["sample", "celltype"])
    if "proportion_percent" not in d.columns:
        d = d.rename(columns={"proportion": "proportion_percent"})
    subset = d.loc[["C1", "T2"]]
    if not subset.index.is_unique or not all(
        set(subset.loc[s].index) == set(SUBTYPES) for s in ["C1", "T2"]
    ):
        raise ValueError("Expected one row per displayed library and T-cell subtype")
    pct = subset["proportion_percent"]
    if (
        not np.isfinite(pct).all()
        or (pct < 0).any()
        or not np.allclose(pct.groupby(level="sample").sum(), 100)
    ):
        raise ValueError("Per-library percentages must sum to 100")
    colors = [
        "#e42b36",
        "#59e5cf",
        "#39cf70",
        "#2849b3",
        "#f37e8a",
        "#7395d1",
        "#85f7b0",
        "#63533a",
        "#a09a87",
    ]
    fig = plt.figure(figsize=(5.3, 4.5), dpi=170)
    ax = fig.add_axes([0.12, 0.18, 0.60, 0.66])
    bottom = np.zeros(2)
    for name, c in reversed(list(zip(SUBTYPES, colors))):
        vals = np.array([d.loc[(s, name), "proportion_percent"] for s in ["C1", "T2"]])
        ax.bar([0, 1], vals, 0.60, bottom=bottom, color=c, linewidth=0)
        bottom += vals
    ax.set(
        xticks=[0, 1],
        xticklabels=["C1 (IgG2b)", "T2 (SLC7A11-Ab)"],
        xlim=(-0.6, 1.60),
        ylim=(0, 103),
        yticks=[0, 25, 50, 75, 100],
        ylabel="T-cell proportion (%)",
        title="T-cell subtype composition",
    )
    ax.legend(
        [Patch(facecolor=c, lw=0) for c in colors],
        SUBTYPES,
        title="T-cell subtype",
        fontsize=6.5,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        frameon=False,
    )
    fig.savefig(args.output)
    plt.close(fig)


if __name__ == "__main__":
    main()
