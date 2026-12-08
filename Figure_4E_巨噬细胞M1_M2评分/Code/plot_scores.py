#!/usr/bin/env python3
"""Plot macrophage module scores for individual cells and library medians.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("branch", type=Path, help="Directory containing per_cell.csv.gz, sample_medians.tsv and results.tsv.")
parser.add_argument("output", type=Path, help="Directory for the plots and P-value table.")
parser.add_argument("--title", default="Figure 4E macrophage signature scores")
parser.add_argument("--overwrite", action="store_true", help="Allow the figure and its P-value table to be written in a nonempty directory.")
args = parser.parse_args()
if not args.overwrite and args.output.is_dir() and any(args.output.iterdir()):
    parser.error("Provide a new or empty output directory.")
args.output.mkdir(parents=True, exist_ok=True)
groups = ["IgG2b", "SLC7A11-Ab"]
metrics = {"M1": "M1 score", "M2": "M2 score", "signed_quotient": "M1 / M2"}
colors = ["#98578a", "#339aa9"]
cell = pd.read_csv(args.branch / "per_cell.csv.gz")
lib = pd.read_csv(args.branch / "sample_medians.tsv", sep="\t")
results = pd.read_csv(args.branch / "results.tsv", sep="\t").set_index("metric")
assert not cell.cell_id.duplicated().any()
assert set(cell.group) == set(groups) and set(lib.group) == set(groups)
assert lib.groupby("group").size().eq(3).all()
assert cell.groupby("sample").size().to_dict() == lib.set_index("sample").n.to_dict()
assert cell.groupby("sample").group.nunique().eq(1).all()
np.testing.assert_allclose(cell.M1.div(cell.M2.mask(cell.M2.eq(0))), cell.signed_quotient,
                           rtol=2e-9, atol=1e-9, equal_nan=True)

fig, axes = plt.subplots(2, 3, figsize=(12.5, 7.8), height_ratios=[1, .82])
jitter = np.random.default_rng(141)
checks = []
for j, (metric, title) in enumerate(metrics.items()):
    ax, sample_ax = axes[:,j]
    values = [cell.loc[cell.group.eq(g), metric].dropna().to_numpy() for g in groups]
    summaries = [lib.loc[lib.group.eq(g), ["sample", metric]] for g in groups]
    medians = [s[metric].to_numpy() for s in summaries]
    expected_lib = cell.groupby("sample")[metric].median().sort_index()
    saved_lib = lib.set_index("sample")[metric].sort_index()
    np.testing.assert_allclose(expected_lib, saved_lib, rtol=1e-9, atol=1e-11)
    cell_p = mannwhitneyu(*values, method="asymptotic", alternative="two-sided").pvalue
    lib_p = mannwhitneyu(*medians, method="exact", alternative="two-sided").pvalue
    row = results.loc[metric]
    np.testing.assert_allclose([row.C, row["T"]], [np.median(v) for v in values], atol=2e-11)
    np.testing.assert_allclose(row.cell_p, cell_p, rtol=2e-8, atol=1e-300)
    np.testing.assert_allclose(row.lib_p, lib_p, atol=1e-12)
    checks.append([metric, len(values[0]), len(values[1]), cell_p, lib_p])
    for x, (v, summary, color) in enumerate(zip(values, summaries, colors), start=1):
        ax.scatter(x+jitter.uniform(-.14, .14, len(v)), v, s=1.5, alpha=.19, c=color,
                   rasterized=True, linewidth=0)
        ax.boxplot([v], positions=[x], widths=.33, showfliers=False, patch_artist=True,
                   boxprops={"facecolor":"white","edgecolor":color,"linewidth":1.4},
                   medianprops={"color":"black","linewidth":1.6})
        for offset, (sample, value) in zip([-.14, 0, .14], summary.itertuples(index=False, name=None)):
            sample_ax.scatter(x+offset, value, c=color, s=28)
            sample_ax.annotate(sample, (x+offset,value), xytext=(0,4),
                               textcoords="offset points", ha="center", fontsize=8)
        sample_ax.plot([x-.22,x+.22], [summary[metric].median()]*2, c="black", lw=1.6)
    if metric == "signed_quotient":
        ax.set_yscale("symlog", linthresh=1)
    ax.set_title(f"{title}\nCell-level P = {cell_p:.3g}", fontsize=12)
    sample_ax.set_title(f"Library-level exact P = {lib_p:.3g}", fontsize=11)
    for subplot in (ax, sample_ax):
        subplot.set_xlim(.5,2.5)
        subplot.set_xticks([1,2],groups)
        subplot.spines[["right","top"]].set_visible(False)
        subplot.margins(y=.18)
    ax.set_ylabel("Per cell (symlog)" if metric == "signed_quotient" else "Per cell")
    sample_ax.set_ylabel("Median per library")
fig.suptitle(args.title, fontsize=16)
fig.tight_layout(rect=[0,0,1,.97])
for ext in ("png","pdf"):
    fig.savefig(args.output / f"macrophage_scores.{ext}", dpi=150)
plt.close(fig)
pd.DataFrame(checks, columns=["metric","n_C","n_T","independent_cell_p","independent_library_p"]).to_csv(
    args.output / "independent_checks.tsv", sep="\t", index=False)
