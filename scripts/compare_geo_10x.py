#!/usr/bin/env python3
"""Compare one GEO dense count table with its archived 10x matrix, gene by gene."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.io import mmread


def first_column(path):
    with gzip.open(path, "rt", newline="") as handle:
        return [row[0] for row in csv.reader(handle, delimiter="\t")]


def index(values, label):
    lookup = {value: i for i, value in enumerate(values)}
    if len(lookup) != len(values):
        raise ValueError(f"Duplicate {label}")
    return lookup


def compare(geo, tenx):
    genes = first_column(tenx / "features.tsv.gz")
    barcodes = first_column(tenx / "barcodes.tsv.gz")
    feature_index = index(genes, "10x feature ID")
    barcode_index = index(barcodes, "10x barcode")
    with gzip.open(tenx / "matrix.mtx.gz", "rb") as handle:
        matrix = mmread(handle).tocsr()
    if matrix.shape != (len(genes), len(barcodes)):
        raise ValueError("10x dimensions do not match the feature and barcode tables")
    seen = set()
    shared_genes = unequal = geo_total = ref_shared_total = matched_rows_unequal = 0
    with gzip.open(geo, "rb") as handle:
        header = handle.readline().rstrip(b"\r\n").decode().split("\t")
        if header[:2] != ["GeneID", "GeneName"]:
            raise ValueError("Expected a GeneID/GeneName header")
        cells = header[2:]
        index(cells, "GEO barcode")
        shared = [(i, barcode_index[b]) for i, b in enumerate(cells) if b in barcode_index]
        if not shared:
            raise ValueError("No shared barcodes")
        geo_cols, ref_cols = np.array(shared).T
        for row in handle:
            gene, _, numbers = row.rstrip(b"\r\n").split(b"\t", 2)
            gene = gene.decode()
            if gene in seen:
                raise ValueError(f"Duplicate GEO feature ID {gene}")
            seen.add(gene)
            values = np.fromstring(numbers, dtype=np.int64, sep="\t")
            if len(values) != len(cells) or np.any(values < 0):
                raise ValueError(f"Invalid GEO count row for {gene}")
            geo_total += int(values.sum())
            if gene in feature_index:
                shared_genes += 1
                reference = matrix.getrow(feature_index[gene]).toarray()[0, ref_cols]
                ref_shared_total += int(reference.sum())
                changes = int(np.count_nonzero(values[geo_cols] != reference))
                unequal += changes
                matched_rows_unequal += int(changes > 0)
    shared_entries = shared_genes * len(shared)
    return dict(geo_features=len(seen), tenx_features=len(genes), shared_features=shared_genes,
                geo_barcodes=len(cells), tenx_barcodes=len(barcodes), shared_barcodes=len(shared),
                shared_entries=shared_entries, differing_entries=unequal,
                shared_genes_with_differences=matched_rows_unequal, geo_total_umi=geo_total,
                tenx_total_umi=int(matrix.sum()), tenx_shared_umi=ref_shared_total,
                identical_counts_on_both_full_axes=(len(seen) == shared_genes == len(genes) and
                    len(cells) == len(shared) == len(barcodes) and unequal == 0))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geo_expression", type=Path)
    parser.add_argument("tenx_directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.geo_expression, args.tenx_directory), indent=2))


if __name__ == "__main__":
    main()
