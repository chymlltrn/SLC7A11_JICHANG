"""Compare final grid arrows in a refitted PDF to the archived PDF, on page 2.
The PDFs are outputs of the computational analysis. This program audits their agreement.
Usage: python compare_velocity_arrows.py historical.pdf refitted.pdf output.tsv
"""
import argparse
import csv

import fitz
import numpy as np
from scipy.spatial import cKDTree


def geometry(filename):
    with fitz.open(filename) as doc:
        page = doc[-1]
        arrows = []
        for path in page.get_drawings():
            items = path["items"]
            if path["type"] == "s" and len(items) == 1 and items[0][0] == "l" and abs(path["width"]-.75)<1e-5:
                _, start, end = items[0]
                arrows.append([start.x, start.y, end.x, end.y])
        return np.asarray(arrows), tuple(page.rect)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "refit", "out"):
        parser.add_argument(name)
    args = parser.parse_args()
    ref, a = geometry(args.reference)
    fit, b = geometry(args.refit)
    if a != b or min(len(ref),len(fit)) == 0:
        raise ValueError("Incompatible page sizes or no matching velocity arrows")
    ref_grid = cKDTree(ref[:,:2])
    fit_grid = cKDTree(fit[:,:2])
    # The plotted window can shift slightly during a refit. Resolve only mutual nearest
    # arrow anchors closer than one quarter of the median spacing of the reference grid.
    spacing = float(np.median(ref_grid.query(ref[:,:2], k=2)[0][:,1]))
    distance, ref_id = ref_grid.query(fit[:,:2])
    _, reverse = fit_grid.query(ref[:,:2])
    linked = (distance < .25 * spacing) & (reverse[ref_id] == np.arange(len(fit)))
    if not linked.any():
        raise ValueError("No unambiguous grid correspondences")
    x = ref[ref_id[linked]]
    y = fit[linked]
    ref_vec = x[:,2:] - x[:,:2]
    fit_vec = y[:,2:] - y[:,:2]
    norm = np.linalg.norm(ref_vec,axis=1)*np.linalg.norm(fit_vec,axis=1)
    ok = norm>0
    cosine = np.sum(ref_vec[ok]*fit_vec[ok],axis=1)/norm[ok]
    vector_change = np.linalg.norm(ref_vec-fit_vec,axis=1)
    endpoint_change = np.linalg.norm(x[:,2:] - y[:,2:],axis=1)
    coincident = (distance[linked] <= .015) & (endpoint_change <= .015)
    fields = dict(archived_arrows=len(ref), refit_arrows=len(fit), shared_anchors=int(sum(linked)),
                  nonzero_pairs=int(sum(ok)), anchors_and_ends_within_0015pt=int(sum(coincident)),
                  median_cosine=np.median(cosine), opposite_direction=int(sum(cosine<0)),
                  median_vector_difference_pt=np.median(vector_change),
                  maximum_vector_difference_pt=max(vector_change),
                  median_anchor_distance_pt=np.median(distance[linked]),
                  maximum_matched_anchor_distance_pt=max(distance[linked]), ref_grid_spacing_pt=spacing)
    with open(args.out,"w") as handle:
        writer=csv.DictWriter(handle,fields,delimiter="\t")
        writer.writeheader()
        writer.writerow(fields)


if __name__ == "__main__":
    main()
