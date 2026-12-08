"""Plot relative CellChat information flow / 绘制两组相对信息流。"""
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
PATHWAYS = [
    "MIF",
    "MHC-I",
    "GALECTIN",
    "VISTA",
    "CSF",
    "CD45",
    "VISFATIN",
    "VCAM",
    "CADM",
    "IL2",
    "ICAM",
    "SN",
    "CD34",
    "APP",
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Input CSV / 输入 CSV")
    parser.add_argument(
        "--output", type=Path, required=True, help="Output PNG / 输出 PNG"
    )
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table = pd.read_csv(args.input)
    d = table.pivot(index="name", columns="group", values="contribution")
    if not set(PATHWAYS).issubset(d.index) or set(d.columns) != {"IgG2b", "SLC7A11-Ab"}:
        raise ValueError("Missing displayed pathways or invalid condition labels")
    d = d.loc[PATHWAYS, ["IgG2b", "SLC7A11-Ab"]]
    if (
        not np.isfinite(d.to_numpy()).all()
        or (d < 0).any().any()
        or (d.sum(axis=1) <= 0).any()
    ):
        raise ValueError(
            "Pathway contributions must be finite, nonnegative and sum to a positive value"
        )
    frac = d["IgG2b"] / d.sum(axis=1)
    y = np.arange(len(d))
    fig = plt.figure(figsize=(6.2, 5.2), dpi=180)
    ax = fig.add_axes([0.18, 0.12, 0.70, 0.75])
    ax.barh(y, frac, color="#fb5483", height=0.76)
    ax.barh(y, 1 - frac, left=frac, color="#4afbae", height=0.76)
    ax.axvline(0.5, ls=(0, (7, 7)), color="#939393", lw=1)
    ax.set(
        yticks=y,
        yticklabels=d.index,
        xticks=[0, 0.25, 0.5, 0.75, 1],
        xlim=(-0.05, 1.03),
        ylim=(len(d) - 0.5, -0.5),
        xlabel="Relative information flow",
        title="Macrophage  —  Tumor",
    )
    ax.tick_params(labelsize=7, length=2)
    ax.tick_params(axis="y", length=0)
    ax.legend(
        [Patch(facecolor="#fb5483"), Patch(facecolor="#4afbae")],
        ["IgG2b", "SLC7A11-Ab"],
        fontsize=5,
        loc="center left",
        bbox_to_anchor=(1, 0.5),
        frameon=False,
    )
    fig.savefig(args.output)
    plt.close(fig)


if __name__ == "__main__":
    main()
