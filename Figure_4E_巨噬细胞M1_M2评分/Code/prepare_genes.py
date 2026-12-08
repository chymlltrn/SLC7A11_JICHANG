#!/usr/bin/env python3
"""Prepare the mouse signatures used for Figure 4E. 提取小鼠基因集或将人源集合映射到小鼠。
Coates: Mouse MSigDB 2026.2 symbols GMT. GSE5099: the two Human MSigDB 2026.2
signature GMT files and the June 2026 Ensembl human-to-mouse BioMart export,
without header, in this order: human Ensembl ID, human symbol, mouse Ensembl ID,
mouse symbol, orthology type, confidence. Retain unambiguous one-to-one mappings.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
sub = parser.add_subparsers(dest="signature", required=True)
coates = sub.add_parser("Coates")
coates.add_argument("mouse_gmt", type=Path)
gse = sub.add_parser("GSE5099")
gse.add_argument("up_gmt", type=Path)
gse.add_argument("down_gmt", type=Path)
gse.add_argument("compara", type=Path)
for p in [coates, gse]:
    p.add_argument("output", type=Path, help="Output signature TSV, typically Coates.tsv or GSE5099.tsv.")
args = parser.parse_args()

def read_sets(paths, prefix):
    selected = {}
    name_to_module = {prefix+"_UP":"M1", prefix+"_DN":"M2"}
    for path in paths:
        with path.open() as source:
            for row in csv.reader(source, delimiter="\t"):
                if row[0] in name_to_module:
                    module = name_to_module[row[0]]
                    if module in selected or len(set(row[2:])) != len(row[2:]):
                        raise ValueError(f"Duplicate entry or gene for {row[0]}")
                    selected[module] = row[2:]
    if set(selected) != {"M1","M2"}:
        raise ValueError(f"Both {prefix} UP and DN sets are required")
    return selected

if args.signature == "Coates":
    modules = read_sets([args.mouse_gmt], "COATES_MACROPHAGE_M1_VS_M2")
else:
    human = read_sets([args.up_gmt, args.down_gmt], "GSE5099_CLASSICAL_M1_VS_ALTERNATIVE_M2_MACROPHAGE")
    symbols = defaultdict(set)
    mouse_ids = defaultdict(set)
    with args.compara.open() as table:
        for row in csv.reader(table, delimiter="\t"):
            human_id, human_name, mouse_id, mouse_name, relation, confidence = row
            symbols[human_name].add(tuple(row))
            if mouse_name:
                mouse_ids[mouse_name].add(mouse_id)
    modules = {}
    for module, source_genes in human.items():
        retained = []
        for gene in source_genes:
            rows = symbols.get(gene, set())
            human_id, mouse_id, mouse_name, relation = [
                {r[i] for r in rows if r[i]} for i in (0,2,3,4)]
            if len(human_id)==1 and relation=={"ortholog_one2one"} and len(mouse_id)==1 and len(mouse_name)==1:
                match = next(iter(mouse_name))
                if len(mouse_ids[match])==1:
                    retained.append(match)
        if len(set(retained)) != len(retained):
            raise ValueError(f"Several human genes map to the same mouse gene in {module}")
        modules[module] = retained
with args.output.open("x") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["module","gene"])
    for module in ("M1", "M2"):
        w.writerows((module, g) for g in sorted(modules[module]))
