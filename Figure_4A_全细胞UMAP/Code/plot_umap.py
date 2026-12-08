"""Plot Figure 4A from exported coordinates with the manuscript display palette."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("coordinates", type=Path, help="CSV containing celltype, UMAP1 and UMAP2")
parser.add_argument("output", type=Path, help="Output image, such as Figure4A.png")
args = parser.parse_args()
d = pd.read_csv(args.coordinates)
names = ["Tumor cell", "Fibroblast", "Epithelial", "Endothelial", "Macrophage", "T cell", "NK",
         "Neutrophil", "DC", "B cell", "Mast cell", "Tuft cell", "Monocyte"]
colors = ["#e42b36", "#59e5cf", "#2f75dc", "#eea5a7", "#f37e8a", "#2849b3", "#39cf70",
          "#7395d1", "#85f7b0", "#8d0200", "#63533a", "#a09a87", "#ff5e1c"]
if set(d["celltype"]) != set(names):
    raise ValueError("Expected all 13 archived annotation labels")
fig=plt.figure(figsize=(8.85,5.70));ax=fig.add_axes([.10,.10,.665,.79])
palette = dict(zip(names, colors))
ax.scatter(d.UMAP1,d.UMAP2,s=2.15,c=d.celltype.map(palette).tolist(),edgecolors="none",rasterized=True)
for n in names:
    g=d.loc[d.celltype==n]
    ax.text(g.UMAP1.median(),g.UMAP2.median(),n,ha='center',va='center',fontsize=6.3,fontweight='bold')
handles=[plt.Line2D([],[],marker='o',ls='',markersize=8,mfc=color,mec='none',label=n) for n,color in zip(names,colors)]
ax.legend(handles=handles,bbox_to_anchor=(1.03,1.02),loc='upper left',frameon=False,prop={'weight':'bold','size':10},handletextpad=.15,labelspacing=.75,borderpad=.15)
ax.spines[['right','top']].set_visible(False)
ax.set(xticks=[-10,-5,0,5,10,15],yticks=[-10,-5,0,5,10],xlim=(-13.9,15.1),ylim=(-12,10.2),xlabel='UMAP_1',ylabel='UMAP_2',title='Cell Type Composition')
fig.savefig(args.output, dpi=175)
