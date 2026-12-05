"""Export derived arrow endpoints and UMAP display points from a new velocyto PDF.
The cells CSV must contain UMAP1 and UMAP2 in exact input order for this condition.
Uses the last page of the PDF after fitting and validates every cell's calibration.
Usage: python export_velocity_plot_data.py plot.pdf cells_umap_labels.csv output_dir
"""
import argparse
from pathlib import Path

import fitz
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf",type=Path)
    parser.add_argument("cells",type=Path)
    parser.add_argument("out",type=Path)
    a = parser.parse_args()
    data = pd.read_csv(a.cells).drop(columns=["pdf_x_pt","pdf_y_pt"], errors="ignore")
    with fitz.open(a.pdf) as pdf:
        paths = pdf[-1].get_drawings()
    circles = [p["rect"] for p in paths if p["type"]=="s" and len(p["items"])==4 and all(i[0]=="c" for i in p["items"])]
    if len(circles)!=len(data):
        raise ValueError("Mismatch between UMAP rows and plotted points")
    xy = np.array([[(b.x0+b.x1)/2,(b.y0+b.y1)/2] for b in circles])
    u = data[["UMAP1","UMAP2"]].to_numpy()
    x = np.column_stack([u, np.ones(len(u))])
    affine = np.linalg.lstsq(x,xy,rcond=None)[0]
    residual = np.einsum("ij,jk->ik",x,affine) - xy
    error = np.linalg.norm(residual,axis=1).max()
    if not np.isfinite(error) or error > .02:
        raise ValueError("UMAP vs PDF calibration error exceeds 0.02 pt")
    def to_umap(pt):
        return (np.array(pt)-affine[2])@np.linalg.inv(affine[:2])
    arrows=[]
    for p in paths:
        if p["type"]=="s" and len(p["items"])==1 and p["items"][0][0]=="l" and abs(p["width"]-.75)<1e-5:
            _, begin, end = p["items"][0]
            arrows.append((len(arrows)+1,*to_umap(begin),*to_umap(end),begin.x,begin.y,end.x,end.y))
    if not arrows:
        raise ValueError("No grid velocity arrows found")
    a.out.mkdir(parents=True,exist_ok=True)
    data["pdf_x_pt"], data["pdf_y_pt"] = xy[:,0], xy[:,1]
    data.to_csv(a.out/"cells_umap.tsv",sep="\t",index=False)
    pd.DataFrame(arrows,columns=["arrow","umap_x0","umap_y0","umap_x1","umap_y1","pdf_x0_pt","pdf_y0_pt","pdf_x1_pt","pdf_y1_pt"]).to_csv(a.out/"grid_arrows.tsv",sep="\t",index=False)
    pd.DataFrame([dict(cells=len(data),arrows=len(arrows),max_affine_residual_pt=error,source=a.pdf.name)]).to_csv(a.out/"calibration.tsv",sep="\t",index=False)


if __name__ == "__main__":
    main()
